// Included in Store. Only the current on-disk manifest is scanned. The
// previous payload offsets are merged in key order without a RAM path index.
private:
    using CheckpointHead=FullAutoCheckpointIndex::Head;
    dev_t checkpointDevice=0;
    ino_t checkpointInode=0;
    uint64_t checkpointSerial=0,checkpointEpoch=0;
    void RememberCheckpoint(const struct stat& st,const CheckpointHead& head){
        checkpointDevice=st.st_dev;checkpointInode=st.st_ino;
        checkpointSerial=head.serial;checkpointEpoch=epoch;
    }
    template<class Visitor> void CheckpointRows(Visitor visit){
        if(catalog)catalog->All(visit);
        else for(const auto& item:entries)visit(item.first,Row(item.second));
    }
public:
    struct CheckpointBytes {uint64_t written=0,reused=0;bool compacted=false;const char* deferredReason=nullptr;};
    CheckpointBytes SnapshotIncremental(const std::string& path,const std::string& metadata){
        using namespace FullAutoCheckpointIndex;
        std::lock_guard<std::recursive_mutex> guard(mutex);RequireHealthy();
        Require(Canonical(path)==path&&metadata.size()<=16*1024*1024,"invalid checkpoint path or metadata");
        Descriptor old(::open(path.c_str(),O_RDWR|O_CLOEXEC|O_NOFOLLOW));
        bool writable=old.fd>=0;
        if(!writable&&errno==EACCES)old.fd=::open(path.c_str(),O_RDONLY|O_CLOEXEC|O_NOFOLLOW);
        Require(old.fd>=0||errno==ENOENT,"cannot open previous checkpoint");
        struct stat st{};Head previous;
        if(old.fd>=0){
            Require(fstat(old.fd,&st)==0&&S_ISREG(st.st_mode),"invalid checkpoint descriptor");
            previous=FullAutoCheckpointIndex::read(old.fd,st.st_size);
        }
        // Preserve external hard-linked backups and allow a read-only V1 input.
        bool append=writable&&st.st_nlink==1&&previous.serial&&previous.serial==checkpointSerial&&
            st.st_dev==checkpointDevice&&st.st_ino==checkpointInode;
        CheckpointBytes cost;
        if(append&&epoch==checkpointEpoch){
            Reader header(old.fd,previous.end);header.offset=previous.index;
            Require(header.Text(64)=="MBS_FULLAUTO_INDEX_V2"&&header.Text(4096)==root,"previous checkpoint header changed");
            if(header.Text(16*1024*1024)==metadata){
                Require(header.Number()==epoch,"previous checkpoint epoch changed");
                cost.reused=previous.live;
                return cost;
            }
        }
        // A compaction temporarily needs both complete generations. Check the
        // live size, including the new manifest, rather than the old file size:
        // deleting a large subtree can make the compacted image very small.
        if(append&&previous.index-start-previous.live>std::max<uint64_t>(8*1024*1024,previous.live/2)){
            if(BtrfsOutput(path)){
                struct statvfs space{};
                if(fstatvfs(old.fd,&space)==0&&space.f_frsize){
                    uint64_t bytes=start+48+std::strlen("MBS_FULLAUTO_INDEX_V2")+root.size()+metadata.size();
                    CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& r){
                        bytes+=48+Relative(key).size()+r.size;
                    });
                    if(bytes/space.f_frsize+(bytes%space.f_frsize!=0)>space.f_bavail)
                        cost.deferredReason="available_data";
                    else if(bytes>8*1024*1024&&BtrfsMetadataTight(old.fd))
                        cost.deferredReason="metadata_reserve";
                }
            }
            if(!cost.deferredReason){append=false;cost.compacted=true;}
        }
        std::string name=path+".tmp.XXXXXX";std::vector<char> temp(name.begin(),name.end());temp.push_back(0);
        Descriptor fresh(append?-1:mkstemp(temp.data()));Require(append||fresh.fd>=0,"cannot create checkpoint");
        int fd=append?old.fd:fresh.fd;
        if(!append)::fcntl(fd,F_SETFD,FD_CLOEXEC);
        try{
            const uint64_t begin=append?previous.end:start;
            // Overwrite any abandoned tail from the last committed boundary; trim it once the
            // replacement generation is durable. Both old heads precede begin.
            Require(lseek(fd,begin,SEEK_SET)==off_t(begin),"checkpoint seek failed");
            Writer data(fd);
            uint64_t live=0;
            auto reuse=[&](const FullAutoMemoryCatalog::Row& r){return append&&r.generation<=checkpointEpoch;};
            CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& r){
                if(r.directory)return;
                live+=r.size;
                if(reuse(r)){cost.reused+=r.size;return;}
                auto reads=spillReads;
                ReadStream(key,[&](const char* bytes,size_t size){data.Raw(bytes,size);});
                snapshotReads+=spillReads-reads;
            });
            data.Flush();
            const auto index=lseek(fd,0,SEEK_CUR);Require(index>=0,"cannot locate checkpoint manifest");
            Reader prior(old.fd,previous.end);prior.offset=previous.index;
            uint64_t left=0,offset=0,gen=0,size=0,digest=0,kind=0;
            std::string priorKey;
            auto advance=[&](){
                priorKey=prior.Text(4096);kind=prior.Number();gen=prior.Number();size=prior.Number();digest=prior.Number();offset=prior.Number();--left;
            };
            bool havePrior=false;
            if(append){
                Require(prior.Text(64)=="MBS_FULLAUTO_INDEX_V2"&&prior.Text(4096)==root,"previous checkpoint index changed");
                prior.Text(16*1024*1024);Require(prior.Number()==checkpointEpoch,"previous checkpoint epoch changed");left=prior.Number();
                if(left){advance();havePrior=true;}
            }
            Writer manifest(fd);manifest.Text("MBS_FULLAUTO_INDEX_V2");manifest.Text(root);manifest.Text(metadata);
            manifest.Number(epoch);manifest.Number(fileCount+directoryCount);
            uint64_t next=begin;
            CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& r){
                const auto relative=Relative(key);uint64_t where=0;
                if(!r.directory){
                    if(reuse(r)){
                        while(havePrior&&priorKey<relative){if(left)advance();else havePrior=false;}
                        Require(havePrior&&priorKey==relative&&kind==0&&gen==r.generation&&size==r.size&&digest==r.digest
                            &&offset>=start&&offset<=previous.index&&size<=previous.index-offset,"previous checkpoint member changed");
                        where=offset;
                    }else{where=next;next+=r.size;}
                }
                manifest.Text(relative);manifest.Number(r.directory?1:0);manifest.Number(r.generation);
                manifest.Number(r.size);manifest.Number(r.digest);manifest.Number(where);
            });
            if(append){while(left)advance();prior.Finish();}
            Require(next==uint64_t(index),"checkpoint payload length changed");
            manifest.Finish();
            const auto end=lseek(fd,0,SEEK_CUR);Require(end>=index,"checkpoint manifest length invalid");
            Head h;h.serial=append?previous.serial+1:1;Require(h.serial>0,"checkpoint serial overflow");
            h.index=index;h.end=end;h.live=live;
            MBS_MEMORY_STORE_EVENT("before_snapshot_fsync",path);Sync(fd);
            MBS_MEMORY_STORE_EVENT("before_snapshot_publish",path);publish(fd,h);Sync(fd);
            if(!append){
                Require(::rename(temp.data(),path.c_str())==0,"cannot publish checkpoint");
                Descriptor dir(::open(Parent(path).c_str(),O_RDONLY|O_DIRECTORY));Require(dir.fd>=0,"cannot open checkpoint directory");Sync(dir.fd);
            }else if(uint64_t(st.st_size)>h.end){
                Require(ftruncate(fd,end)==0,"cannot trim interrupted checkpoint tail");
            }
            Require(fstat(fd,&st)==0,"cannot identify new checkpoint");RememberCheckpoint(st,h);
            ++snapshots;cost.written=h.end-begin+48;return cost;
        }catch(...){if(!append)::unlink(temp.data());throw;}
    }

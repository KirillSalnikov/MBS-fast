// Included in Store. Reuse prior payload offsets by merging the current
// manifest in key order. Fresh files may share verified working extents.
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
#include "FullAutoCheckpointClone.inc"
#include "FullAutoCheckpointBacking.inc"
public:
    // Called with controller.lock held, after the final matrix has been verified.
    // No caller-supplied path. A shared, switched, missing or foreign checkpoint
    // must not be unlinked, even if its basename happens to match.
    uint64_t RetireCommittedCheckpoint(){
        std::lock_guard<std::recursive_mutex> guard(mutex);
        RequireHealthy();
        Descriptor dir(::open(root.c_str(),O_RDONLY|O_DIRECTORY|O_NOFOLLOW|O_CLOEXEC));
        Require(dir.fd>=0,"cannot open checkpoint directory");
        const char* name="fullauto_checkpoint.bin";
        Descriptor file(::openat(dir.fd,name,O_RDONLY|O_CLOEXEC|O_NOFOLLOW|O_NONBLOCK));
        if(file.fd<0&&!checkpointSerial&&errno==ENOENT)return 0; // finished before first timer
        struct stat st{},now{};
        Require(file.fd>=0&&checkpointSerial&&::fstat(file.fd,&st)==0&&S_ISREG(st.st_mode)
            &&st.st_nlink==1&&st.st_uid==::geteuid()&&st.st_dev==checkpointDevice&&st.st_ino==checkpointInode,
            "refusing to remove an unowned or shared checkpoint");
        const auto h=FullAutoCheckpointIndex::read(file.fd,st.st_size);
        Require(h.serial==checkpointSerial&&h.end==uint64_t(st.st_size)
            &&::fstatat(dir.fd,name,&now,AT_SYMLINK_NOFOLLOW)==0&&now.st_dev==st.st_dev&&now.st_ino==st.st_ino
            &&now.st_nlink==1&&now.st_size==st.st_size,"checkpoint changed before cleanup");
        Require(::unlinkat(dir.fd,name,0)==0,"cannot remove completed checkpoint");
        checkpointSerial=0;
        Sync(dir.fd);
        return h.end;
    }
    struct CheckpointBytes {uint64_t written=0,reused=0,cloned=0,encoded=0,changed=0;bool compacted=false,packed=false;const char* deferredReason=nullptr;};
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
        if(previous.packed)return SnapshotPacked(path,metadata);
        // Preserve external hard-linked backups and allow a read-only V1 input.
        bool append=writable&&st.st_nlink==1&&previous.serial&&previous.serial==checkpointSerial&&
            st.st_dev==checkpointDevice&&st.st_ino==checkpointInode;
        CheckpointBytes cost;
        if(append&&epoch==checkpointEpoch){
            Reader header(old.fd,previous.end);header.offset=previous.index;
            Require(header.Text(64)=="MBS_FULLAUTO_INDEX_V2"&&MatchesRoot(header.Text(4096)),"previous checkpoint header changed");
            if(header.Text(16*1024*1024)==metadata){
                Require(header.Number()==epoch,"previous checkpoint epoch changed");
                cost.reused=previous.live;
                return cost;
            }
        }
        // A VHD can run out of host space even when the guest has space.
        // Query a configured host volume before growing a checkpoint. Do not
        // guess the Windows drive. Without it normal appends stay unchanged.
        const char* backing=std::getenv("MBS_FULLAUTO_BACKING_VOLUME");
        const bool hosted=backing&&*backing;
        const bool compact=append&&previous.index-start-previous.live>
            std::max<uint64_t>(8*1024*1024,previous.live/2);
        if(compact||hosted){
            struct statvfs space{},host{};
            const bool guestKnown=compact&&fstatvfs(old.fd,&space)==0&&space.f_frsize;
            if(hosted)Require(backing[0]=='/'&&statvfs(backing,&host)==0&&host.f_frsize,
                              "cannot inspect MBS_FULLAUTO_BACKING_VOLUME");
            auto fits=[](const struct statvfs& fs,uint64_t bytes,uint64_t reserve){
                const auto blocks=[&](uint64_t n){return n/fs.f_frsize+(n%fs.f_frsize!=0);};
                return blocks(reserve)<=fs.f_bavail&&blocks(bytes)<=fs.f_bavail-blocks(reserve);
            };
            // Leave 2 GiB on the host. This preflight cannot reserve space
            // against competing writers, so the two-phase commit still applies.
            const uint64_t reserve=UINT64_C(2)<<30;
            const uint64_t header=start+48+std::strlen("MBS_FULLAUTO_INDEX_V2")+root.size()+metadata.size();
            const uint64_t rows=fileCount+directoryCount;
            const bool metadataTight=compact&&BtrfsOutput(path)&&BtrfsMetadataTight(old.fd);
            // Bound every path by Canonical's limit. An evicted payload that
            // is cached again may be counted twice, which is conservative.
            uint64_t upper=UINT64_MAX;
            if(rows<=(UINT64_MAX-header)/4144){
                const auto index=header+rows*4144; // 48-byte entry and 4096-byte path
                if(residentBytes<=UINT64_MAX-index&&liveSpill<=UINT64_MAX-index-residentBytes)
                    upper=index+residentBytes+liveSpill;
            }
            // Only scan the complete catalogue under pressure. Removing a
            // subtree can make the current generation much smaller than the old.
            if(metadataTight||(guestKnown&&!fits(space,upper,0))||(hosted&&!fits(host,upper,reserve))){
                uint64_t full=header,reusable=0;
                CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& r){
                    const uint64_t overhead=48+Relative(key).size();
                    Require(full<=UINT64_MAX-overhead&&r.size<=UINT64_MAX-overhead-full,
                            "checkpoint size overflow");
                    full+=overhead+r.size;
                    if(append&&!r.directory&&r.generation<=checkpointEpoch)reusable+=r.size;
                });
                if(guestKnown&&!fits(space,full,0))cost.deferredReason="available_data";
                else if(metadataTight&&full>8*1024*1024)cost.deferredReason="metadata_reserve";
                if(hosted&&!fits(host,full,reserve)){
                    if(compact)cost.deferredReason="backing_volume";
                    const uint64_t needed=append?full-reusable-start+48:full;
                    Require(fits(host,needed,reserve),"insufficient backing volume space for checkpoint on "+
                            std::string(backing)+" (need "+std::to_string(needed)+" bytes plus 2 GiB reserve)");
                }
            }
            if(compact&&!cost.deferredReason){append=false;cost.compacted=true;}
        }
        std::string name=path+".tmp.XXXXXX";std::vector<char> temp(name.begin(),name.end());temp.push_back(0);
        Descriptor fresh(append?-1:mkstemp(temp.data()));Require(append||fresh.fd>=0,"cannot create checkpoint");
        int fd=append?old.fd:fresh.fd;
        if(!append)::fcntl(fd,F_SETFD,FD_CLOEXEC);
        try{
            // Only reuse extents on a rewrite. A first save usually reads a
            // hot, dirty working set. Cloning it can serialize writeback and
            // cold destination reads before the first generation is durable.
            const auto clones=append||!previous.serial?ClonePlan():CloneLiveRanges(fd,temp.data());
            PendingBacking pending(*this,fd,append?path.c_str():temp.data(),append,st);
            const uint64_t begin=append?previous.end:clones.end;
            cost.cloned=clones.shared;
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
                if(const auto where=clones.Locate(r)){VerifyClone(fd,where,r);return;}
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
                Require(prior.Text(64)=="MBS_FULLAUTO_INDEX_V2"&&MatchesRoot(prior.Text(4096)),"previous checkpoint index changed");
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
                    }else if(!(where=clones.Locate(r))){where=next;next+=r.size;}
                }
                manifest.Text(relative);manifest.Number(r.directory?1:0);manifest.Number(r.generation);
                manifest.Number(r.size);manifest.Number(r.digest);manifest.Number(where);
                pending.Stage(key,r,where);
            });
            pending.Check();
            if(append){while(left)advance();prior.Finish();}
            Require(next==uint64_t(index),"checkpoint payload length changed");
            manifest.Finish();
            const auto end=lseek(fd,0,SEEK_CUR);Require(end>=index,"checkpoint manifest length invalid");
            Head h;h.serial=append?previous.serial+1:1;Require(h.serial>0,"checkpoint serial overflow");
            h.index=index;h.end=end;h.live=live;
            MBS_MEMORY_STORE_EVENT("before_snapshot_fsync",path);Sync(fd);
            MBS_MEMORY_STORE_EVENT("before_snapshot_publish",path);publish(fd,h);Sync(fd);
            if(!append){
                PublishFreshCheckpoint(temp.data(),path,fresh,pending,st);
            }else if(uint64_t(st.st_size)>h.end){
                Require(ftruncate(fd,end)==0,"cannot trim interrupted checkpoint tail");
            }
            if(append)Require(fstat(fd,&st)==0,"cannot identify new checkpoint");
            RememberCheckpoint(st,h);
            pending.Commit(h);ResetChanges(false);
            ++snapshots;cost.written=h.end-(append?previous.end:start)-cost.cloned+48;return cost;
        }catch(...){if(!append)::unlink(temp.data());throw;}
    }

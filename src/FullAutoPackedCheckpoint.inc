// Included in Store. A V3 generation is a sorted stream of exact records,
// followed by a small, checksummed footer. A delta points back to its parent.
// We never re-emit a list of millions of unchanged paths at a timer tick.
private:
    struct PackedFooter {
        CheckpointHead head,parent;
        uint64_t epoch=0,total=0,changes=0,bytes=0,history=0,hash=0;
        std::string root,metadata;
        uint64_t Begin()const{return parent.serial?parent.end:Packed::start;}
        void Write(int fd)const{
            Writer w(fd);w.Text("MBS_FULLAUTO_INDEX_V3");w.Text(root);w.Text(metadata);
            w.Number(head.serial);w.Number(head.live);w.Number(parent.index);w.Number(parent.end);
            w.Number(parent.live);w.Number(epoch);w.Number(total);w.Number(changes);
            w.Number(bytes);w.Number(history);w.Number(hash);w.Finish();
        }
        void Read(int fd,const CheckpointHead& h){
            Require(h.packed&&h.serial&&h.index>=Packed::start&&h.end>h.index,"invalid packed footer location");
            Reader r(fd,h.end);r.offset=h.index;
            Require(r.Text(64)=="MBS_FULLAUTO_INDEX_V3","unsupported packed checkpoint schema");
            head=h;root=r.Text(4096);metadata=r.Text(16*1024*1024);
            Require(r.Number()==h.serial&&r.Number()==h.live,"packed commit identity mismatch");
            parent.serial=h.serial-1;parent.packed=true;parent.index=r.Number();parent.end=r.Number();
            parent.live=r.Number();epoch=r.Number();total=r.Number();changes=r.Number();
            bytes=r.Number();history=r.Number();hash=r.Number();r.Finish();
            Require(parent.serial?(parent.index>=Packed::start&&parent.end>parent.index&&parent.end<=h.index):
                    (!parent.index&&!parent.end&&!parent.live),"invalid packed parent bounds");
            Require(epoch&&total&&changes<=bytes/40&&bytes<=history&&history<=uint64_t(INT64_MAX)-Packed::start&&
                    total<=history/40&&h.live<=history-total*40,"invalid packed counters");
        }
    };
    uint64_t LiveBytes()const{
        uint64_t sum=liveSpill;
        for(const auto& item:entries){
            const auto& e=item.second;
            if(!e.directory&&!e.spilled){
                Require(e.resident&&e.size<=uint64_t(INT64_MAX)-sum,"invalid live payload size");
                sum+=e.size;
            }
        }
        return sum;
    }
    // Newly written files are the only possible users of the private spill
    // after a committed base. Repoint just these rows, and only after fsync.
    void AttachDelta(const PackedFooter& footer,const Packed::Frames& frames){
        Mutation mutation(*this,true);
        Require(packedBacking&&backingEnd==packedBacking->End()&&
                backingEnd==Packed::start+(footer.history-footer.bytes),"stale packed backing");
        uint64_t at=backingEnd;
        Changes([&](const std::string& path){
            FullAutoMemoryCatalog::Row row;at+=40+Relative(path).size();
            if(!Lookup(path,row)||row.directory)return;
            row.offset=at;at+=row.size;
            if(catalog)catalog->Put(path,row);
            const auto it=entries.find(path);
            if(it!=entries.end()){it->second.offset=row.offset;it->second.spilled=true;}
        });
        packedBacking->Join(frames);Require(packedBacking->End()==at,"packed delta offset mismatch");
        if(spill>=0){::close(spill);spill=-1;}
        spillEnd=backingEnd=at;liveSpill=backingLive=footer.head.live;++backingChanges;
    }
    static void CheckPackedSource(int file,const struct stat& original){
        struct stat st{};
        Require(!::fstat(file,&st)&&original.st_ino==st.st_ino&&original.st_size==st.st_size
            &&original.st_mtime==st.st_mtime
#ifdef __linux__
            &&original.st_mtim.tv_nsec==st.st_mtim.tv_nsec
#endif
            ,"packed checkpoint changed during restore");
    }
    void RestorePackedRow(Packed::Cursor& reader,const PackedFooter& f,uint64_t lastEpoch,
                          std::string& previous,uint64_t ordinal){
        const auto relative=reader.Text(4096);
        Require(relative.empty()||relative[0]=='/',"invalid packed relative path");
        const auto absolute=Absolute(relative),key=Key(absolute);
        Require(key==absolute&&(!ordinal||key>previous),"packed paths are not sorted or canonical");
        previous=key;
        const auto kind=reader.Number();Entry e;e.generation=reader.Number();e.size=reader.Number();
        e.digest=reader.Number();e.directory=kind==1;e.metadata=Charge(key);
        Require(kind<=2&&e.generation>lastEpoch&&e.generation<=f.epoch,
                "invalid packed member generation");
        Require(kind==0||(e.size==0&&e.digest==Packed::basis),"invalid packed directory or tombstone");
        Require(key!=root||(!lastEpoch&&!ordinal&&e.directory),"invalid packed root record");
        if(lastEpoch){
            FullAutoMemoryCatalog::Row old;
            if(Lookup(key,old)){
                if(catalog){
                    DropResident(key);catalog->Erase(key);
                    if(old.directory)--directoryCount;
                    else{--fileCount;ReleaseRange(old.offset,old.size);}
                }else Drop(entries.find(key));
            }
        }
        if(kind==2){Require(lastEpoch!=0,"deletion in packed base");return;}
        if(key!=root){
            FullAutoMemoryCatalog::Row parent;
            Require(Lookup(Parent(key),parent)&&parent.directory,"packed member has no parent");
        }
        Preflight(key,{});
        if(e.directory)++directoryCount;
        else{
            Require(e.size<=reader.end-reader.offset,"packed member exceeds payload");
            e.offset=reader.offset;e.spilled=true;
            char buffer[65536];uint64_t left=e.size,digest=Packed::basis;
            while(left){
                const auto n=size_t(std::min<uint64_t>(left,sizeof(buffer)));
                reader.Bytes(buffer,n);digest=HashBytes(buffer,n,digest);left-=n;
            }
            Require(digest==e.digest,"packed member checksum mismatch");
            ++fileCount;liveSpill+=e.size;backingLive+=e.size;
        }
        if(catalog)catalog->Put(key,Row(e));
        else{metadataBytes+=e.metadata;entries.emplace(key,std::move(e));}
    }
    std::string RestorePacked(int fd,const struct stat& source,const CheckpointHead& head){
        FullAutoCheckpointCodec::Library().Require();
        std::vector<CheckpointHead> chain;
        for(auto h=head;h.serial;){
            PackedFooter f;f.Read(fd,h);Require(MatchesRoot(f.root),"packed checkpoint root differs");
            chain.push_back(h);h=f.parent;
        }
        Store staged(root,limit,spillDirectory,metadataLimit);
        staged.entries.clear();staged.metadataBytes=0;staged.epoch=0;staged.directoryCount=0;
        if(borrowCommitted&&source.st_nlink==1)
            staged.backing.fd=::fcntl(fd,F_DUPFD_CLOEXEC,0);
        // Outside a controller lock use a private compressed working copy.
        if(staged.backing.fd<0){
            staged.backing.fd=staged.NewSpill();
            char buf[65536];
            for(uint64_t at=0;at<head.end;){
                const auto n=size_t(std::min<uint64_t>(sizeof(buf),head.end-at));
                ReadAt(fd,at,buf,n);WriteAll(staged.backing.fd,buf,n);at+=n;
            }
            staged.spillWrites=head.end;
        }
        staged.packedBacking.reset(new Packed::Frames());
        std::string metadata;
        for(auto it=chain.rbegin();it!=chain.rend();++it){
            PackedFooter f;f.Read(staged.backing.fd,*it);
            Require(f.epoch>=staged.epoch&&f.history-f.bytes==staged.packedBacking->End()-Packed::start,
                    "broken packed generation chain");
            Packed::Cursor reader(staged.backing.fd,*staged.packedBacking,f.Begin(),f.head.index,f.bytes,f.hash);
            staged.spillEnd=staged.backingEnd=reader.end;
            if(!f.parent.serial)staged.packedBaseOverhead=f.bytes-f.head.live;
            std::string previous;
            for(uint64_t i=0;i<f.changes;++i)staged.RestorePackedRow(reader,f,staged.epoch,previous,i);
            reader.Finish();
            Require(staged.fileCount+staged.directoryCount==f.total&&
                    staged.liveSpill==f.head.live,"incomplete packed checkpoint");
            staged.epoch=f.epoch;metadata.swap(f.metadata);
        }
        staged.packedBacking->EnableRecent(limit);
        CheckPackedSource(fd,source);AdoptRestored(staged,source,head,false);
        return metadata;
    }
public:
    static std::string CheckpointRoot(const std::string& path){
        Descriptor file(::open(path.c_str(),O_RDONLY|O_CLOEXEC|O_NOFOLLOW));struct stat st{};
        Require(file.fd>=0&&!fstat(file.fd,&st)&&S_ISREG(st.st_mode)&&st.st_size>=8,"invalid checkpoint file");
        const auto h=FullAutoCheckpointIndex::read(file.fd,st.st_size);
        Reader reader(file.fd,h.serial?h.end:uint64_t(st.st_size));
        if(h.serial)reader.offset=h.index;
        const char* type=h.packed?"MBS_FULLAUTO_INDEX_V3":(h.serial?"MBS_FULLAUTO_INDEX_V2":"MBS_FULLAUTO_MEMORY_STORE_V1");
        Require(reader.Text(64)==type,"unsupported checkpoint schema");
        const auto name=reader.Text(4096);
        Require(Canonical(name)==name,"invalid checkpoint root");
        return name;
    }
    // Both stores have just been independently restored and all file digests
    // checked. Verify the catalogue, including empty directories and all seeds.
    void VerifySameState(Store& other){
        std::lock_guard<std::recursive_mutex> guard(mutex);
        std::lock_guard<std::recursive_mutex> second(other.mutex);
        RequireHealthy();other.RequireHealthy();
        Require(root==other.root&&epoch==other.epoch&&fileCount==other.fileCount&&
                directoryCount==other.directoryCount,"repacked checkpoint totals differ");
        CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& r){
            FullAutoMemoryCatalog::Row target;
            Require(other.Lookup(key,target)&&r.directory==target.directory&&r.size==target.size&&
                    r.digest==target.digest&&r.generation==target.generation,"repacked member changed: "+key);
        });
    }
    CheckpointBytes SnapshotPacked(const std::string& path,const std::string& metadata,bool exportCopy=false){
        using namespace FullAutoCheckpointIndex;
        std::lock_guard<std::recursive_mutex> guard(mutex);RequireHealthy();
        FullAutoCheckpointCodec::Library().Require();
        Require(Canonical(path)==path&&metadata.size()<=16*1024*1024,"invalid packed checkpoint path or metadata");
        Descriptor old(::open(path.c_str(),O_RDWR|O_CLOEXEC|O_NOFOLLOW));
        const bool writable=old.fd>=0;
        if(exportCopy)Require(old.fd<0&&errno==ENOENT,"refusing to overwrite an existing export");
        if(!writable&&errno==EACCES)old.fd=::open(path.c_str(),O_RDONLY|O_CLOEXEC|O_NOFOLLOW);
        Require(old.fd>=0||errno==ENOENT,"cannot open previous packed checkpoint");
        struct stat st{};Head previous;
        if(old.fd>=0){
            Require(!fstat(old.fd,&st)&&S_ISREG(st.st_mode),"invalid checkpoint descriptor");
            previous=FullAutoCheckpointIndex::read(old.fd,st.st_size);
        }
        bool append=trackPacked&&writable&&st.st_nlink==1&&previous.packed&&
            previous.serial==checkpointSerial&&st.st_dev==checkpointDevice&&st.st_ino==checkpointInode;
        CheckpointBytes cost;cost.packed=true;
        Packed::Space space;PackedFooter parent;
        const uint64_t live=LiveBytes();
        if(append){
            parent.Read(old.fd,previous);
            Require(MatchesRoot(parent.root)&&parent.epoch==checkpointEpoch,"packed parent changed");
            if(parent.epoch==epoch&&metadata==parent.metadata){cost.reused=live;return cost;}
            // Charge obsolete records and generation footers, but not a full
            // live path index on every tick. Optional rebases never displace a
            // small delta just because the previous image barely fits.
            // The base already contains all its member names. Counting
            // those names as garbage triggers full rewrites on small files.
            const uint64_t overhead=parent.history-previous.live;
            const uint64_t stale=overhead-std::min(overhead,packedBaseOverhead)+previous.serial*256;
            if(stale>std::max<uint64_t>(16<<20,parent.history/3)){
                struct statvfs fs{};
                if(BtrfsOutput(path)&&BtrfsMetadataTight(old.fd))cost.deferredReason="metadata_reserve";
                else if(previous.end>space.Budget())cost.deferredReason="backing_volume";
                else if(!fstatvfs(old.fd,&fs)&&fs.f_frsize&&previous.end/fs.f_frsize>=fs.f_bavail)
                    cost.deferredReason="available_data";
                else append=false;
            }
        }
        cost.compacted=!append&&previous.serial;
        std::string pattern=path+".tmp.XXXXXX";
        std::vector<char> temp(pattern.begin(),pattern.end());temp.push_back(0);
        Descriptor fresh(append?-1:mkstemp(temp.data()));Require(append||fresh.fd>=0,"cannot create packed checkpoint");
        const int fd=append?old.fd:fresh.fd;
        if(!append)::fcntl(fd,F_SETFD,FD_CLOEXEC);
        try{
            PackedFooter next;next.root=root;next.metadata=metadata;next.epoch=epoch;
            next.total=fileCount+directoryCount;if(append)next.parent=previous;
            next.head.packed=true;next.head.serial=next.parent.serial+1;
            Require(next.head.serial,"packed checkpoint serial overflow");next.head.live=live;
            if(!append)space.Charge(start);
            Require(lseek(fd,next.Begin(),SEEK_SET)==off_t(next.Begin()),"cannot seek packed output");
            Packed::Encoder data(fd,space,next.Begin());
            PendingBacking pending(*this,fd,append?path.c_str():temp.data(),append||exportCopy,st,true);
            auto emit=[&](const std::string& key,const FullAutoMemoryCatalog::Row& r,bool removed){
                const auto relative=Relative(key);
                data.Text(relative);data.Number(removed?2:(r.directory?1:0));
                data.Number(removed?epoch:r.generation);data.Number(removed?0:r.size);
                data.Number(removed?Packed::basis:r.digest);++next.changes;
                if(!append)pending.Stage(key,r,Packed::start+data.Length());
                if(removed||r.directory)return;
                Require(r.generation>0&&r.generation<=epoch&&(!append||r.generation>checkpointEpoch),
                        "invalid changed member generation");
                const auto reads=spillReads;
                ReadStream(key,[&](const char* bytes,size_t n){data.Bytes(bytes,n);});
                snapshotReads+=spillReads-reads;cost.encoded+=r.size;
            };
            if(append)Changes([&](const std::string& key){
                FullAutoMemoryCatalog::Row row;const bool exists=Lookup(key,row);
                emit(key,row,!exists);
            });
            else CheckpointRows([&](const std::string& key,const FullAutoMemoryCatalog::Row& row){
                emit(key,row,false);
            });
            pending.Check();data.Flush();next.bytes=data.Length();next.hash=data.checksum;
            next.history=next.bytes+(append?parent.history:0);
            Require(next.history>=next.bytes&&next.history<=uint64_t(INT64_MAX)-start,"packed history too large");
            Require(cost.encoded<=live&&(append||cost.encoded==live),"invalid packed live size");
            cost.reused=live-cost.encoded;cost.changed=next.changes;
            next.head.index=data.physical;
            space.Charge(256+root.size()+metadata.size());
            next.Write(fd);
            const off_t end=lseek(fd,0,SEEK_CUR);
            Require(end>=0&&uint64_t(end)>=next.head.index,"packed footer length invalid");next.head.end=end;
            MBS_MEMORY_STORE_EVENT("before_snapshot_fsync",path);Sync(fd);
            MBS_MEMORY_STORE_EVENT("before_snapshot_publish",path);publish(fd,next.head);Sync(fd);
            if(!append){
                PublishFreshCheckpoint(temp.data(),path,fresh,pending,st);
            }else if(uint64_t(st.st_size)>next.head.end)
                Require(ftruncate(fd,end)==0,"cannot trim interrupted packed checkpoint tail");
            const bool attached=append&&packedBacking&&SameBacking(st);
            if(append)Require(fstat(fd,&st)==0,"cannot identify new packed checkpoint");
            if(!append&&pending.input.fd>=0){
                std::unique_ptr<Packed::Frames> view(new Packed::Frames(std::move(data.frames)));
                view->EnableRecent(limit);
                Head logical=next.head;logical.index=view->End();
                pending.Commit(logical);packedBacking.swap(view);
            }else if(attached)AttachDelta(next,data.frames);
            if(!exportCopy){
                if(!append)packedBaseOverhead=next.bytes-live;
                RememberCheckpoint(st,next.head);ResetChanges(true);++snapshots;
            }
            cost.written=next.head.end-next.Begin()+48;return cost;
        }catch(...){if(!append)::unlink(temp.data());throw;}
    }

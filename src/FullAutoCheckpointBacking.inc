// Included in Store. Only a locked controller can opt in. V2 and V3 appends begin
// *after* the previous manifest, so payloads of a committed generation stay
// immutable. Keep that inode open read-only, even across a rename. A failed
// publication leaves all offsets and the previous read descriptor intact.
struct PendingBacking {
    Store& store;
    Descriptor input;
    std::map<std::string,Entry>::iterator cursor;
    std::unique_ptr<FullAutoMemoryCatalog::Catalog> next;

    PendingBacking(Store& s,int target,const char* path,bool append,const struct stat& prior,bool packed=false)
        :store(s),cursor(s.entries.end()){
        if(!s.borrowCommitted||(packed&&append))return;
        // Moving the in-memory index requires only one extra integer per
        // entry. Rebuilding the bounded SQLite index costs more. Amortise it
        // over a sizeable batch instead of copying the catalogue every save.
        const uint64_t tail=s.spillEnd-s.backingEnd;
        const uint64_t batch=s.catalog?std::max<uint64_t>(256ULL<<20,s.liveSpill/8):64ULL<<20;
        const bool same=append&&s.backing.fd>=0&&s.SameBacking(prior);
        if(!packed&&(s.backing.fd<0||same)&&(tail<batch||s.liveSpill<=s.limit))return;
        if(!packed&&!ExtOutput(path))return;
        Descriptor fd(::open(path,O_RDONLY|O_CLOEXEC|O_NOFOLLOW));
        struct stat source{},written{};
        if(fd.fd<0||fstat(fd.fd,&source)||fstat(target,&written)||!S_ISREG(source.st_mode)||
           source.st_nlink!=1||source.st_ino!=written.st_ino||source.st_dev!=written.st_dev)return;
        if(s.catalog){
            // Reserve room from the existing cache. Never evict a dirty
            // entry just to switch backing stores, especially on ENOSPC.
            while(s.residentBytes+s.metadataBytes>s.limit-s.CatalogReservation()){
                if(s.recent.empty())return;
                const auto key=s.recent.back();
                if(!s.entries.at(key).spilled)return;
                s.DropResident(key);
            }
            try{
                next.reset(new FullAutoMemoryCatalog::Catalog(s.catalogDirectory,s.CatalogCache(),s.root));
            }catch(const std::exception&){return;} // Optional. The current cache remains valid.
        }
        cursor=s.entries.begin();input.fd=fd.Release();
    }

    void Stage(const std::string& key,FullAutoMemoryCatalog::Row row,uint64_t offset){
        if(input.fd<0)return;
        if(next){
            row.offset=offset;
            try{next->Put(key,row);}
            catch(const std::exception&){
                next.reset();::close(input.Release());return;
            }
        }
        // With a catalogue only the resident subset has entries. Both
        // iterators are in key order. Stage offsets without changing reads.
        if(cursor!=store.entries.end()&&cursor->first==key){
            cursor->second.nextOffset=offset;++cursor;
        }
    }
    void Check()const{
        if(input.fd>=0)Require(cursor==store.entries.end(),"checkpoint omitted working entry");
    }
    void Commit(const CheckpointHead& head)noexcept{
        if(input.fd<0)return;
        for(auto& item:store.entries){
            auto& e=item.second;
            if(!e.directory){e.offset=e.nextOffset;e.spilled=true;}
        }
        if(next)store.catalog.swap(next);
        std::swap(store.backing.fd,input.fd);store.packedBacking.reset();
        if(store.spill>=0){::close(store.spill);store.spill=-1;}
        store.spillEnd=store.backingEnd=head.index;
        store.liveSpill=store.backingLive=head.live;
        ++store.backingChanges;
    }
};

bool SameBacking(const struct stat& source)const{
    struct stat stored{};
    return backing.fd>=0&&fstat(backing.fd,&stored)==0&&
           stored.st_dev==source.st_dev&&stored.st_ino==source.st_ino;
}

// WSL DrvFS can hide a renamed file until every descriptor opened under
// its temporary name has closed. Close the staging handles before rename,
// then pin the published inode. The previous working descriptor stays live.
void PublishFreshCheckpoint(const char* temp,const std::string& path,Descriptor& fresh,
                            PendingBacking& pending,struct stat& state){
    Require(fstat(fresh.fd,&state)==0,"cannot identify new checkpoint");
    const bool pin=pending.input.fd>=0;
    if(pin)Require(!::close(pending.input.Release()),"cannot close checkpoint staging reader");
    Require(!::close(fresh.Release()),"cannot close checkpoint staging writer");
    Require(::rename(temp,path.c_str())==0,"cannot publish checkpoint");
    Descriptor dir(::open(Parent(path).c_str(),O_RDONLY|O_DIRECTORY|O_CLOEXEC));
    Require(dir.fd>=0,"cannot open checkpoint directory");Sync(dir.fd);
    if(pin){
        pending.input.fd=::open(path.c_str(),O_RDONLY|O_CLOEXEC|O_NOFOLLOW);
        struct stat st{};
        Require(pending.input.fd>=0&&!fstat(pending.input.fd,&st)&&st.st_dev==state.st_dev&&
                st.st_ino==state.st_ino&&st.st_size==state.st_size,
                "published checkpoint changed before opening backing");
    }
}

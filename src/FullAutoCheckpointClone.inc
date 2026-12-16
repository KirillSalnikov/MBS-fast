// Included in Store. Only large V2 checkpoints on Btrfs can take this path.
// The working file remains private and unlinked. Never retain a descriptor
// for the published file as writable working storage.
bool CloneForRestore(int source,const CheckpointHead& head,const std::string& path){
#if defined(__linux__) && defined(BTRFS_IOC_CLONE)
    if(!head.serial||head.live<(64ULL<<20)||head.live<=limit||
       head.index-FullAutoCheckpointIndex::start-head.live>head.live/2||
       !BtrfsOutput(path)||BtrfsMetadataTight(source))return false;
    Descriptor copy(NewSpill());
    if(::ioctl(copy.fd,BTRFS_IOC_CLONE,source)!=0||::ftruncate(copy.fd,off_t(head.index))!=0)
        return false;
    spill=copy.Release();spillEnd=head.index;
    return true;
#else
    (void)source;(void)head;(void)path;return false;
#endif
}

// Coalesce the physical intervals of *live* rows only. An old generation,
// a deleted row, an old manifest or a header must never enter a new snapshot.
struct ClonePlan {
    struct Range {uint64_t first,last,dest;};
    std::vector<Range> ranges;
    uint64_t end=FullAutoCheckpointIndex::start,shared=0;
    uint64_t Locate(const FullAutoMemoryCatalog::Row& row)const{
        if(!row.size||!Spilled(row)||ranges.empty())return 0;
        auto it=std::upper_bound(ranges.begin(),ranges.end(),row.offset,
            [](uint64_t off,const Range& r){return off<r.first;});
        if(it==ranges.begin())return 0;
        --it;
        if(row.offset>=it->last||row.size>it->last-row.offset)return 0;
        return it->dest+(row.offset-it->first);
    }
};

ClonePlan CloneLiveRanges(int fd,const char* path){
    ClonePlan plan;
#if defined(__linux__) && defined(BTRFS_IOC_CLONE_RANGE)
    if(backing.fd>=0||spill<0||liveSpill<(64ULL<<20)||!fileCount||
       fileCount>std::min<size_t>(limit/32,32ULL<<20)/sizeof(ClonePlan::Range)||
       !BtrfsOutput(path)||BtrfsMetadataTight(fd))return plan;
    auto& ranges=plan.ranges;
    ranges.reserve(fileCount);
    CheckpointRows([&](const std::string&,const FullAutoMemoryCatalog::Row& row){
        if(!Spilled(row)||!row.size)return;
        Require(row.offset<=spillEnd&&row.size<=spillEnd-row.offset,"invalid clone source range");
        ranges.push_back({row.offset,row.offset+row.size,0});
    });
    std::sort(ranges.begin(),ranges.end(),[](const ClonePlan::Range& a,const ClonePlan::Range& b){
        return a.first<b.first;
    });
    size_t merged=0;
    for(auto r:ranges){
        if(merged&&ranges[merged-1].last>r.first)return {};
        if(merged&&ranges[merged-1].last==r.first)ranges[merged-1].last=r.last;
        else ranges[merged++]=r;
    }
    // Both offsets must have the same page displacement. Only write the two
    // partial pages at the edges. Seek holes are zeroes in the fresh inode.
    constexpr uint64_t page=FullAutoCheckpointIndex::page;
    auto align=[](uint64_t n){return (n+page-1)/page*page;};
    size_t kept=0;
    for(size_t i=0;i<merged;++i){
        auto r=ranges[i];
        if(r.last-r.first<(512ULL<<10))continue;
        if(kept>=4096)return {};
        r.dest=align(plan.end)+r.first%page;
        if(r.dest>uint64_t(std::numeric_limits<off_t>::max())-(r.last-r.first))return {};
        plan.end=r.dest+(r.last-r.first);
        ranges[kept++]=r;
    }
    ranges.resize(kept);
    if(!kept)return {};
    for(const auto& r:ranges){
        const uint64_t first=align(r.first),last=r.last/page*page;
        struct btrfs_ioctl_clone_range_args args{};
        args.src_fd=spill;args.src_offset=first;args.src_length=last-first;
        args.dest_offset=r.dest+(first-r.first);
        if(::ioctl(fd,BTRFS_IOC_CLONE_RANGE,&args)!=0){
            // A different volume, filesystem policy or kernel may reject
            // even a later range. Discard the entire private trial.
            Require(::ftruncate(fd,0)==0,"cannot reset partial clone");
            return {};
        }
        plan.shared+=last-first;
        auto edge=[&](uint64_t offset,size_t n){
            if(!n)return;
            char bytes[page];
            ReadAt(spill,offset,bytes,n);spillReads+=n;snapshotReads+=n;
            const auto target=off_t(r.dest+(offset-r.first));
            Require(::lseek(fd,target,SEEK_SET)==target,"cannot seek partial clone page");
            WriteAll(fd,bytes,n);
        };
        edge(r.first,first-r.first);edge(last,r.last-last);
    }
#else
    (void)fd;(void)path;
#endif
    return plan;
}

// Reflink avoids writing the payload. Still verify the *destination* against
// every original row digest before committing either the index or the name.
static void VerifyClone(int fd,uint64_t at,const FullAutoMemoryCatalog::Row& row){
    char bytes[65536];uint64_t digest=UINT64_C(14695981039346656037);
    for(uint64_t done=0;done<row.size;){
        const size_t n=size_t(std::min<uint64_t>(sizeof(bytes),row.size-done));
        ReadAt(fd,at+done,bytes,n);digest=HashBytes(bytes,n,digest);done+=n;
    }
    Require(digest==row.digest,"cloned checkpoint member checksum mismatch");
}

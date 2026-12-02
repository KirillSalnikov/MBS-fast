#include "../src/FullAutoMemoryStore.h"
// Run on a private Btrfs path. Only this process sees the injected space reports.
#include <cassert>
#include <cstdarg>
#include <iostream>
using namespace FullAutoMemoryStore;
static int pressure=0;
extern "C" int __real_fstatvfs(int,struct statvfs*);
extern "C" int __wrap_fstatvfs(int fd,struct statvfs* v){
    int rc=__real_fstatvfs(fd,v);if(rc==0&&pressure==1)v->f_bavail=0;return rc;
}
extern "C" int __real_ioctl(int,unsigned long,...);
extern "C" int __wrap_ioctl(int fd,unsigned long req,...){
    va_list ap;va_start(ap,req);void* arg=va_arg(ap,void*);va_end(ap);
    if(req!=BTRFS_IOC_SPACE_INFO||(pressure!=2&&pressure!=3))return __real_ioctl(fd,req,arg);
    auto* a=static_cast<btrfs_ioctl_space_args*>(arg);assert(a->space_slots>=2);
    a->total_spaces=2;a->spaces[0]={BTRFS_BLOCK_GROUP_METADATA,4ULL<<30,(4ULL<<30)-(pressure==2?(750ULL<<20):(2ULL<<30))};
    a->spaces[1]={BTRFS_SPACE_INFO_GLOBAL_RSV,512ULL<<20,0};return 0;
}
int main(int argc,char** argv){
    assert(argc==2);std::string f=argv[1],root="/logical";std::string bytes(10<<20,'A');
    Store s(root,32<<20);s.Write(root+"/keep",bytes);s.Write(root+"/drop",bytes);
    s.SnapshotIncremental(f,"one");assert(BtrfsOutput(f));
    s.Remove(root+"/drop");s.SnapshotIncremental(f,"two");assert(!s.SnapshotIncremental(f,"two").written);
    for(pressure=1;pressure<=2;++pressure){
        auto m=std::to_string(pressure);s.Write(root+"/current",m);auto r=s.SnapshotIncremental(f,m);
        assert(!r.compacted&&r.deferredReason&&r.reused==bytes.size());
        assert(std::string(r.deferredReason)==(pressure==1?"available_data":"metadata_reserve"));
        Store restored(root,32<<20);assert(restored.Restore(f)==m&&restored.Read(root+"/keep")==bytes&&restored.Read(root+"/current")==m);
        std::cout<<r.deferredReason<<" new="<<r.written<<" reused="<<r.reused<<" restored\n";
    }
    pressure=3;s.Write(root+"/current","after");auto r=s.SnapshotIncremental(f,"healthy");
    assert(r.compacted);std::cout<<"compacted after pressure cleared\n";
}

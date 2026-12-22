// Simulate a full WSL host volume without filling any real disk.
// Link with -Wl,--wrap=statvfs -Wl,--wrap=fstatvfs.
#include "../src/FullAutoMemoryStore.h"
#include <cassert>
#include <iostream>

using namespace FullAutoMemoryStore;
static const char* backing="/test/host-volume";
static const uint64_t reserve=UINT64_C(2)<<30;
static uint64_t hostFree=reserve;
static bool guestFull=false;
extern "C" int __real_statvfs(const char*,struct statvfs*);
extern "C" int __wrap_statvfs(const char* path,struct statvfs* out){
    if(std::strcmp(path,backing)!=0)return __real_statvfs(path,out);
    std::memset(out,0,sizeof(*out));
    out->f_frsize=4096;out->f_bavail=hostFree/4096;return 0;
}
extern "C" int __real_fstatvfs(int,struct statvfs*);
extern "C" int __wrap_fstatvfs(int fd,struct statvfs* out){
    const int rc=__real_fstatvfs(fd,out);if(!rc&&guestFull)out->f_bavail=0;return rc;
}
int main(int argc,char** argv){
    assert(argc==2);const std::string file=argv[1],root="/host-guard-test";
    assert(access(file.c_str(),F_OK)!=0);
    setenv("MBS_FULLAUTO_BACKING_VOLUME",backing,1);
    Store s(root,1024*1024);
    const std::string keep(10*1024*1024,'k');
    s.Write(root+"/keep",keep);s.Write(root+"/discard",keep);
    auto blocked=[&](){
        try{s.SnapshotIncremental(file,"rejected");}
        catch(const std::runtime_error& e){return std::string(e.what()).find("backing volume")!=std::string::npos;}
        return false;
    };
    assert(blocked()&&access(file.c_str(),F_OK)!=0);
    hostFree=reserve+(64ULL<<20);s.SnapshotIncremental(file,"first");
    s.Remove(root+"/discard");s.SnapshotIncremental(file,"second");
    hostFree=reserve;
    assert(s.SnapshotIncremental(file,"second").written==0);
    struct stat a{},b{};assert(!stat(file.c_str(),&a));
    s.Write(root+"/delta","D");assert(blocked());assert(!stat(file.c_str(),&b));
    assert(a.st_size==b.st_size&&a.st_ino==b.st_ino);
    Store restored(root,1024*1024);
    assert(restored.Restore(file)=="second"&&!restored.Exists(root+"/delta"));
    hostFree=reserve+4096;
    auto delta=s.SnapshotIncremental(file,"third");
    assert(!delta.compacted&&delta.deferredReason&&std::string(delta.deferredReason)=="backing_volume");
    assert(delta.reused==keep.size()&&delta.written<4096);
    assert(restored.Restore(file)=="third"&&restored.Read(root+"/keep")==keep&&restored.Read(root+"/delta")=="D");
    unsetenv("MBS_FULLAUTO_BACKING_VOLUME");
    guestFull=true;auto deferred=s.SnapshotIncremental(file,"fourth");
    assert(deferred.deferredReason&&std::string(deferred.deferredReason)=="available_data");
    guestFull=false;assert(s.SnapshotIncremental(file,"fifth").compacted);
    assert(restored.Restore(file)=="fifth"&&restored.Read(root+"/delta")=="D");
    if(FullAutoCheckpointCodec::Library().Available()){
        const std::string packed=file+".zstd";
        setenv("MBS_FULLAUTO_BACKING_VOLUME",backing,1);
        // Space for the compressed representation, not for the raw payload.
        hostFree=reserve+(1<<20);
        Store v(root,1024*1024,"/tmp",0,true);
        const std::string large(18*1024*1024,'z');
        v.Write(root+"/large",large);v.Write(root+"/repeat",large);
        assert(v.SnapshotPacked(packed,"start").written<1<<20);
        v.Remove(root+"/repeat");v.SnapshotPacked(packed,"removed");
        hostFree=reserve;
        assert(v.SnapshotPacked(packed,"removed").written==0);
        v.Write(root+"/one","x");
        bool outOfSpace=false;
        try{v.SnapshotPacked(packed,"full");}catch(const std::runtime_error&){outOfSpace=true;}
        assert(outOfSpace&&restored.Restore(packed)=="removed"&&!restored.Exists(root+"/one"));
        hostFree=reserve+4096;
        auto d=v.SnapshotPacked(packed,"delta");
        assert(d.written<4096&&d.encoded==1&&d.deferredReason&&std::string(d.deferredReason)=="backing_volume");
        assert(restored.Restore(packed)=="delta"&&restored.Read(root+"/large")==large);
        hostFree=reserve+(1<<20);
        v.Write(root+"/one","new");
        assert(v.SnapshotPacked(packed,"compact").compacted);
        assert(restored.Restore(packed)=="compact"&&restored.Read(root+"/one")=="new");
        unsetenv("MBS_FULLAUTO_BACKING_VOLUME");
    }
    std::cout<<"PASS bounded VHD compaction, tiny update, unchanged last good generation and recovery\n";
}

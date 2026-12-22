// Pass an empty private directory. On Btrfs test the kernel's real clone
// operation. Elsewhere exercise the identical V2 layout via the stream path.
#include <cassert>
#include <cstdarg>
#include <iostream>
static int spillDescriptor=-1;
#define MBS_MEMORY_STORE_SPILL_OPEN(fd) (spillDescriptor=(fd))
#include "../src/FullAutoMemoryStore.h"
using namespace FullAutoMemoryStore;

#ifdef MBS_TEST_CLONE_FAILURE
// Link with -Wl,--wrap=ioctl. Inject a failure after the first range, then
// reject whole-file restore. Neither operation may leak a partially cloned file.
static int calls=0;
extern "C" int __real_ioctl(int,unsigned long,...);
extern "C" int __wrap_ioctl(int fd,unsigned long req,...){
    if(req==BTRFS_IOC_CLONE){errno=EOPNOTSUPP;return -1;}
    if(req==BTRFS_IOC_CLONE_RANGE&&++calls>=2){errno=EINVAL;return -1;}
    va_list ap;va_start(ap,req);void* arg=va_arg(ap,void*);va_end(ap);
    return __real_ioctl(fd,req,arg);
}
#endif

int main(int argc,char** argv){
    assert(argc==2);
    const std::string dir=argv[1],root="/test-clone",path=dir+"/recovery.bin";
    assert(::access(path.c_str(),F_OK)!=0);
    Store marker(root,4<<20,dir,8192);
    marker.Write(root+"/initial","first generation");
    marker.SnapshotIncremental(path,"initial");
    bool clone=BtrfsOutput(dir);
    if(clone){
        Descriptor fd(::open(dir.c_str(),O_RDONLY|O_DIRECTORY));assert(fd.fd>=0);
        clone=!BtrfsMetadataTight(fd.fd);
    }
    Store saved(root,4<<20,dir,8192);
    std::string bytes(1024*1024+313,'x');
    for(size_t i=0;i<bytes.size();++i)bytes[i]=char(31*i+(i>>10));
    auto key=[&](int i){return root+"/records/"+std::to_string((31*i)%103);};
    for(int i=0;i<100;++i){
        bytes[0]=char(i);saved.Write(key(i),bytes);
        if(i==32||i==65)saved.Write(root+"/discard",std::string(9089,'!'));
    }
    saved.Remove(root+"/discard");
    saved.Write(root+"/separator","123456789");saved.Write(root+"/short","abc");
    saved.Remove(root+"/separator");saved.Write(root+"/empty","");
    assert(saved.Stats().catalogActive);
    const auto full=saved.SnapshotIncremental(path,"one");
#ifdef MBS_TEST_CLONE_FAILURE
    if(clone)assert(calls==2);
    clone=false;
#endif
    assert(clone?full.cloned>99u<<20:!full.cloned);
    assert(full.written+full.cloned>=100*bytes.size());
    Store r(root,4<<20,dir,8192);
    assert(r.Restore(path)=="one");
    assert(r.Stats().restoreClonedBytes==(clone?100*bytes.size()+3:0));
    assert(clone?r.Stats().spillWriteBytes==0:r.Stats().spillWriteBytes>=100*bytes.size());
    assert(r.Read(root+"/short")=="abc"&&r.Read(root+"/empty").empty()&&!r.Exists(root+"/discard"));
    for(int i=0;i<100;++i){bytes[0]=char(i);assert(r.Read(key(i))==bytes);}
    for(int i=0;i<27;++i)r.Remove(key(i));
    for(int i=27;i<48;++i)r.Write(key(i),bytes);
    const auto delta=r.SnapshotIncremental(path,"two");
    assert(delta.reused>=52*bytes.size()&&!delta.cloned&&delta.written<22u<<20);
    r.Write(root+"/short","changed");
    const auto compact=r.SnapshotIncremental(path,"three");
    assert(compact.compacted);
    assert(clone?compact.cloned>72u<<20:!compact.cloned);
    Store z(root,4<<20,dir,8192);assert(z.Restore(path)=="three");
    for(int i=0;i<27;++i)assert(!z.Exists(key(i)));
    for(int i=27;i<100;++i){if(i>=48)bytes[0]=char(i);assert(z.Read(key(i))==bytes);}
    assert(z.Read(root+"/short")=="changed");
    // The restored spill and the committed file have separate lifetimes.
    // Corrupt several interior blocks in the private spill. Republishing
    // to a new name must fail, even if a clone operation itself succeeded.
    const int privateFile=spillDescriptor;assert(privateFile>=0);
    std::string bad(65536,'!');
    for(off_t pos=4<<20;pos<64<<20;pos+=8<<20)
        assert(::pwrite(privateFile,bad.data(),bad.size(),pos)==ssize_t(bad.size()));
    bool failed=false;
    try{z.SnapshotIncremental(path+".bad","corrupt");}catch(const std::runtime_error&){failed=true;}
    assert(failed&&::access((path+".bad").c_str(),F_OK)!=0);
    Store original(root,4<<20,dir,8192);assert(original.Restore(path)=="three");
    assert(original.Read(key(99))==bytes&&::unlink(path.c_str())==0);
    assert(original.Read(key(99))==bytes);
    std::cout<<"PASS clone="<<clone<<" full_shared="<<full.cloned<<" rewrite_shared="<<compact.cloned
             <<" written="<<compact.written<<" restore_writes="<<original.Stats().spillWriteBytes<<"\n";
}

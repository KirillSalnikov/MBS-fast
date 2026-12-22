// Simulate WSL 9P buffer pressure without exhausting any real memory.
#include "../src/FullAutoMemoryStore.h"
#include <cassert>
#include <iostream>
using namespace FullAutoMemoryStore;
static bool inject=false,fail=false;
static unsigned writes=0,reads=0,commits=0;
extern "C" ssize_t __real_write(int,const void*,size_t);
extern "C" ssize_t __real_pwrite(int,const void*,size_t,off_t);
extern "C" ssize_t __real_pread(int,void*,size_t,off_t);
extern "C" ssize_t __wrap_write(int fd,const void* p,size_t n){
    if(fail){errno=EIO;return -1;}
    if(inject&&n>4096){++writes;errno=ENOMEM;return -1;}
    return __real_write(fd,p,inject?std::min(n,size_t(1951)):n);
}
extern "C" ssize_t __wrap_pread(int fd,void* p,size_t n,off_t offset){
    if(inject&&n>4096){++reads;errno=ENOMEM;return -1;}
    return __real_pread(fd,p,inject?std::min(n,size_t(1019)):n,offset);
}
extern "C" ssize_t __wrap_pwrite(int fd,const void* p,size_t n,off_t offset){
    if(inject&&commits++==0){errno=ENOMEM;return -1;}
    return __real_pwrite(fd,p,inject?std::min(n,size_t(17)):n,offset);
}
int main(int argc,char** argv){
    assert(argc==2);
    if(!FullAutoCheckpointCodec::Library().Available())return 0;
    const std::string file=argv[1],root="/io-test";
    Store store(root,2<<20,"/tmp",0,true);
    std::string data(512*1024+107,'y');
    uint32_t v=1;
    for(char& c:data){v=v*1664525u+1013904223u;c=char(v>>24);}
    store.Write(root+"/first",data);
    inject=true;
    store.SnapshotPacked(file,"one");
    store.Write(root+"/second","two");
    store.SnapshotPacked(file,"two");
    Store r(root,2<<20,"/tmp",0,true);assert(r.Restore(file)=="two");
    assert(r.Read(root+"/first")==data&&r.Read(root+"/second")=="two");
    inject=false;assert(writes>0&&reads>0&&commits>=3);
    store.Write(root+"/second","bad");fail=true;
    bool caught=false;
    try{store.SnapshotPacked(file,"bad");}catch(const std::runtime_error&){caught=true;}
    fail=false;assert(caught&&r.Restore(file)=="two"&&r.Read(root+"/second")=="two");
    std::cout<<"PASS bounded ENOMEM recovery, short transfers and EIO preserve old commit\n";
}

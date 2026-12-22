// Use a private ext4 test directory. Never mutate a production checkpoint.
#include <cassert>
#include <cstring>
#include <iostream>
#include <stdexcept>
static bool rejectPublish=false,rejectCatalogue=false;
#define MBS_MEMORY_STORE_EVENT(name,path) do{if(rejectPublish&&!std::strcmp(name,"before_snapshot_publish"))throw std::runtime_error("interrupted");}while(false)
#define MBS_MEMORY_CATALOG_EVENT(name,path) do{if(rejectCatalogue&&!std::strcmp(name,"before_put"))throw std::runtime_error("catalogue full");}while(false)
#include "../src/FullAutoMemoryStore.h"
using namespace FullAutoMemoryStore;

template<class F> void Throws(F f){
    try{f();}catch(const std::exception&){return;}
    assert(false);
}
static void Verify(Store& s,const std::string& key,const std::string& value){
    size_t read=0;
    s.ReadStream(key,[&](const char* data,size_t n){
        assert(read+n<=value.size()&&!std::memcmp(data,value.data()+read,n));read+=n;
    });
    assert(read==value.size()&&s.Read(key)==value&&s.Digest(key)==Hash(value));
}
static void Stream(Store& s,const std::string& key,const std::string& value,bool fail=false){
    size_t pos=0;
    s.WriteStream(key,value.size(),Hash(value)+(fail?1:0),[&](char* bytes,size_t n){
        const auto count=std::min(n,value.size()-pos);
        std::memcpy(bytes,value.data()+pos,count);pos+=count;return count;
    });
}
static void Run(const std::string& dir,bool catalog){
    const std::string root="/test/backing",file=dir+"/state.bin",linkname=file+".saved";
    const size_t memory=4ULL<<20,meta=catalog?8192:memory;
    const std::string body(8<<20,'A'),changed(body.size(),'B');
    const auto key=root+"/data/0",other=root+"/fresh",small=root+"/resident";
    {
        Store in(root,memory,dir,meta);
        for(int i=0;i<10;++i)in.Write(root+"/data/"+std::to_string(i),body);
        for(int i=0;i<48;++i)in.Write(root+"/tiny/"+std::to_string(i),"test");
        in.Write(root+"/empty","");
        in.SnapshotIncremental(file,"before");
    }
    Store s(root,memory,dir,meta,true);
    assert(s.Restore(file)=="before");
    const auto st=s.Stats();
    assert(st.restoreBackedBytes==10*body.size()+48*4&&st.checkpointBackedBytes==st.restoreBackedBytes);
    assert(st.catalogActive==catalog&&!st.spillBytes&&!st.spillWriteBytes&&!st.liveSpillBytes);
    Verify(s,key,body);Verify(s,root+"/empty","");
    assert(s.SnapshotIncremental(file,"before").written==0);
    // Both sides of the boundary are readable after a failed private append.
    Stream(s,other,changed);Stream(s,small,"warm");
    Throws([&]{Stream(s,key,changed,true);});
    assert(s.Healthy());Verify(s,key,body);Verify(s,other,changed);
    for(int i=0;i<12;++i)s.Write(other,i%2?changed:body);
    assert(s.Stats().spillBytes<64ULL<<20);
    Verify(s,key,body);Verify(s,other,changed);Verify(s,small,"warm");
    s.Remove(root+"/data/1");s.Rename(root+"/tiny",root+"/renamed");
    assert(s.Stats().checkpointBackedBytes==st.checkpointBackedBytes-body.size());
    s.Write(key,changed);s.Write(root+"/empty","now");
    assert(s.Stats().checkpointBackedBytes==st.checkpointBackedBytes-2*body.size());
    auto delta=s.SnapshotIncremental(file,"delta");
    assert(delta.reused==8*body.size()&&delta.written<17ULL<<20);
    // A hard-linked backup forces atomic replacement. No publication or
    // offset changes may escape from an unsuccessful attempt.
    assert(link(file.c_str(),linkname.c_str())==0);
    Stream(s,small,"warm2");const auto state=s.Stats();
    rejectPublish=true;Throws([&]{s.SnapshotIncremental(file,"failed");});rejectPublish=false;
    assert(s.Stats().backingChanges==state.backingChanges);
    Verify(s,key,changed);Verify(s,root+"/data/9",body);Verify(s,small,"warm2");
    Store detached(root,memory,dir,meta,true);
    assert(detached.Restore(linkname)=="delta"&&!detached.Stats().restoreBackedBytes);
    Verify(detached,small,"warm");
    if(catalog){
        // A failed optional catalogue allocation must not prevent a durable
        // snapshot or spoil the original working catalogue.
        rejectCatalogue=true;s.SnapshotIncremental(file,"fallback");rejectCatalogue=false;
        assert(s.Healthy()&&s.Stats().backingChanges==state.backingChanges);
        Verify(s,other,changed);Verify(s,root+"/data/9",body);
        Stream(s,small,"warm2");
    }
    s.SnapshotIncremental(file,"ok");
    assert(s.Stats().backingChanges==state.backingChanges+1&&s.Stats().spillBytes==0);
    Verify(s,small,"warm2");Verify(s,key,changed);Verify(s,root+"/data/9",body);
    Verify(s,root+"/renamed/3","test");
    assert(unlink(linkname.c_str())==0);
    Store detached2(root,memory,dir,meta);
    assert(detached2.Restore(file)=="ok"&&!detached2.Stats().restoreBackedBytes);
    s.Snapshot(linkname,"legacy");
    Store old(root,memory,dir,meta,true);
    assert(old.Restore(linkname)=="legacy"&&!old.Stats().restoreBackedBytes);Verify(old,other,changed);
    // Swap the pathname. The store must retain the original inode and
    // continue checking each payload. The default standalone store is private.
    Descriptor corrupt(open(file.c_str(),O_RDWR));assert(corrupt.fd>=0);
    assert(rename(linkname.c_str(),file.c_str())==0);
    Verify(s,key,changed);
    const auto head=FullAutoCheckpointIndex::read(corrupt.fd,lseek(corrupt.fd,0,SEEK_END));
    assert(head.serial);
    // The full rewrite put the first file (/data/0) at offset start.
    char first=0;ReadAt(corrupt.fd,FullAutoCheckpointIndex::start,&first,1);assert(first=='B');
    assert(pwrite(corrupt.fd,"X",1,FullAutoCheckpointIndex::start)==1);
    Throws([&]{s.Read(key);});
    Throws([&]{s.ReadStream(key,[](const char*,size_t){});});
    Verify(detached2,key,changed);
    assert(s.Restore(file)=="legacy"&&s.Stats().checkpointBackedBytes==0);
    Verify(s,key,changed);assert(unlink(file.c_str())==0);
}
static void Append(const std::string& dir,bool catalog){
    const std::string root="/test/forward",file=dir+"/fresh.bin",value(8<<20,'m');
    const size_t count=catalog?32:8;
    Store s(root,4<<20,dir,catalog?8192:0,true);
    for(size_t i=0;i<32;++i)s.Write(root+"/tiny/"+std::to_string(i),"");
    for(size_t round=0;round<2;++round){
        for(size_t i=0;i<count;++i)Stream(s,root+"/"+std::to_string(count*round+i),value);
        Stream(s,root+"/hot",round?"two":"one");
        assert(s.Stats().catalogActive==catalog);
        const auto before=s.Stats();
        rejectPublish=true;Throws([&]{s.SnapshotIncremental(file,"interrupted");});rejectPublish=false;
        Verify(s,root+"/0",value);
        assert(before.spillBytes==s.Stats().spillBytes);
        assert(before.checkpointBackedBytes==s.Stats().checkpointBackedBytes);
        if(round){
            Store prior(root,4<<20,dir,8192,true);assert(prior.Restore(file)=="good");
            Verify(prior,root+"/hot","one");assert(!prior.Exists(root+"/"+std::to_string(count)));
        }
        const auto saved=s.SnapshotIncremental(file,"good");
        assert(saved.reused==round*count*value.size());
        const auto state=s.Stats();
        assert(state.backingChanges==round+1&&state.spillBytes==0);
        assert(state.checkpointBackedBytes==(round+1)*count*value.size()+3);
        Verify(s,root+"/0",value);Verify(s,root+"/hot",round?"two":"one");
    }
    Store resumed(root,4<<20,dir,catalog?8192:0,true);
    assert(resumed.Restore(file)=="good"&&!resumed.Stats().spillWriteBytes);
    Verify(resumed,root+"/0",value);Verify(resumed,root+"/hot","two");
    // Shrinking a bound snapshot must compact only live files, then
    // release the retired inode without writing a full private copy.
    for(size_t i=1;i<2*count;++i)s.Remove(root+"/"+std::to_string(i));
    s.SnapshotIncremental(file,"small");
    auto compact=s.SnapshotIncremental(file,"packed");
    assert(compact.compacted&&s.Stats().spillBytes==0&&s.Stats().checkpointBackedBytes==value.size()+3);
    Verify(s,root+"/0",value);Verify(s,root+"/hot","two");
    assert(unlink(file.c_str())==0);
}
int main(int argc,char** argv){
    assert(argc==2);
    if(!ExtOutput(argv[1])){std::cout<<"Need a local ext filesystem for backing tests\n";return 0;}
    for(bool catalog:{false,true}){Run(argv[1],catalog);Append(argv[1],catalog);}
    std::cout<<"Committed backing, private tail, checksums and atomic replacement passed\n";
}

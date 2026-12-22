// Lossless V1/V2 migration, V3 delta replay and interrupted writes.
#include <cassert>
#include <csignal>
#include <cstdlib>
#include <iostream>
#include <random>
#include <sys/wait.h>
#include <string>
static bool interruptCommit=false;
static void testEvent(const std::string& stage){
    if(interruptCommit&&stage=="before_snapshot_publish")raise(SIGKILL);
}
#define MBS_MEMORY_STORE_EVENT(name,path) testEvent(name)
#include "../src/FullAutoMemoryStore.h"
using namespace FullAutoMemoryStore;
static const std::string root="/packed-test",key=root+"/seed/";
static const size_t mib=1U<<20;
static void stream(Store& s,const std::string& name,const std::string& value){
    size_t i=0;
    s.WriteStream(name,value.size(),Hash(value),[&](char* b,size_t n){
        n=std::min(n,value.size()-i);n=std::min(n,size_t(3011));
        memcpy(b,value.data()+i,n);i+=n;return n;
    });
    assert(i==value.size());
}
static FullAutoCheckpointIndex::Head head(const std::string& file){
    Descriptor d(open(file.c_str(),O_RDONLY));struct stat st{};assert(!fstat(d.fd,&st));
    return FullAutoCheckpointIndex::read(d.fd,st.st_size);
}
static void bad(const std::string& file){
    Store saved(root,2*mib);
    saved.Write(key+"old","still here");
    bool caught=false;
    try{saved.Restore(file);}catch(const std::runtime_error&){caught=true;}
    assert(caught&&saved.Read(key+"old")=="still here"&&saved.Stats().files==1);
}
static void flip(int fd,off_t offset){
    char c=0;assert(pread(fd,&c,1,offset)==1);c^=1;assert(pwrite(fd,&c,1,offset)==1);
}
static void exercise(const std::string& dir,bool useCatalog,bool locked){
    const auto file=dir+"/data-"+(useCatalog?"sqlite":"ram")+(locked?"-locked":"-private");
    const auto budget=useCatalog?size_t(32768):2*mib;
    Store s(root,2*mib,dir,budget,locked);
    std::mt19937 rnd(951);
    std::string raw(mib+1,'\0');for(auto& byte:raw)byte=char(rnd());
    stream(s,root+"/binary",raw);
    std::vector<std::string> seeds;
    for(int i=0;i<8;++i){
        std::string seed("0\0,1.0000000000000002\n",22);
        for(int row=0;row<12000;++row)seed+=std::to_string(i)+" -0.000000023355623551 1.0 0.12345678901234567\n";
        seeds.push_back(seed);stream(s,key+std::to_string(i),seed);
    }
    for(int i=0;i<520;++i)s.Write(root+"/jobs/"+std::to_string(i)+"/r","j"+std::to_string(i));
    s.Directory(root+"/unchanged/empty");s.Write(root+"/empty","");
    assert(s.Stats().catalogActive==useCatalog);
    s.Snapshot(file,"V1");
    assert(Store::CheckpointRoot(file)==root);
    Store r(root,2*mib,dir,budget,locked);
    assert(r.Restore(file)=="V1");
    r.SnapshotIncremental(file,"V2");assert(!head(file).packed&&head(file).serial==1);
    Store b(root,2*mib,dir,budget,locked);
    assert(b.Restore(file)=="V2");s.VerifySameState(b);
    const auto full=b.SnapshotPacked(file,"base");
    assert(full.packed&&full.encoded>4*mib&&full.written<2*mib);
    assert(head(file).packed&&head(file).serial==1&&Store::CheckpointRoot(file)==root);
    assert(b.SnapshotPacked(file,"base").written==0);
    assert(b.SnapshotPacked(file,"new metadata").changed==0);
    assert(head(file).serial==2);
    b.Rename(root+"/jobs",root+"/z/new");
    b.Rename(root+"/z/new/1/r",root+"/a");
    b.Remove(root+"/z/new/11",true);
    b.Write(root+"/gone","temporary");b.Remove(root+"/gone");
    b.Write(root+"/a","old");stream(b,root+"/a",std::string("new\0",4));
    b.Write(root+"/empty","not empty");stream(b,root+"/empty","");
    auto change=b.SnapshotPacked(file,"tree");
    assert(change.changed>2000&&change.encoded<8192&&change.reused>4*mib);
    if(locked)assert(!b.Stats().spillBytes);
    Store x(root,2*mib,dir,budget,locked);assert(x.Restore(file)=="tree");b.VerifySameState(x);
    assert(x.IsDirectory(root+"/unchanged/empty")&&x.Read(root+"/empty").empty());
    assert(!x.Exists(root+"/jobs")&&!x.Exists(root+"/z/new/11")&&!x.Exists(root+"/gone"));
    assert(x.Read(root+"/a")==std::string("new\0",4));
    for(unsigned i=0;i<8;++i)assert(x.Read(key+std::to_string(i))==seeds[i]);
    assert(x.Read(root+"/binary")==raw);
    if(locked)assert(x.Stats().spillWriteBytes==0);
    size_t maxBytes=0;
    for(unsigned j=0;j<110;++j){
        auto path=root+"/delta";std::string v=std::to_string(j);
        x.Write(path,v);
        auto d=x.SnapshotPacked(file,"progress");
        assert(d.changed==1&&d.encoded==v.size()&&d.written<600);
        maxBytes=std::max<size_t>(maxBytes,d.written);
        assert(x.Read(root+"/binary")==raw);
    }
    Store back(root,2*mib,dir,budget,locked);
    assert(back.Restore(file)=="progress");x.VerifySameState(back);
    assert(back.Read(root+"/delta")=="109");
    const auto good=head(file);
    auto pid=fork();assert(pid>=0);
    if(pid==0){
        // Reopen in the child rather than sharing a working SQLite connection.
        Store child(root,2*mib,dir,budget,locked);child.Restore(file);
        child.Write(root+"/delta",raw);interruptCommit=true;
        child.SnapshotPacked(file,"torn");_exit(42);
    }
    int status=0;
    assert(waitpid(pid,&status,0)==pid&&WIFSIGNALED(status)&&WTERMSIG(status)==SIGKILL);
    assert(head(file).serial==good.serial&&back.Restore(file)=="progress"&&back.Read(root+"/delta")=="109");
    back.Write(root+"/delta","done");back.SnapshotPacked(file,"last");
    struct stat st{};assert(!stat(file.c_str(),&st)&&uint64_t(st.st_size)==head(file).end);
    assert(x.Restore(file)=="last"&&x.Read(root+"/delta")=="done");
    {
        Descriptor d(open(file.c_str(),O_RDWR));assert(d.fd>=0);
        const auto h=head(file);
        for(uint64_t a:{FullAutoCheckpointIndex::start,FullAutoCheckpointIndex::start+31,
                        good.end+25,h.end-1}){
            flip(d.fd,a);bad(file);flip(d.fd,a);
        }
        const auto record=(h.serial%2)*FullAutoCheckpointIndex::page;
        flip(d.fd,record);
        assert(x.Restore(file)=="progress"&&x.Read(root+"/delta")=="109");
        flip(d.fd,record);
    }
    assert(x.Restore(file)=="last");
    const auto orig=file+".linked";assert(link(file.c_str(),orig.c_str())==0);
    x.Write(root+"/delta","successor");auto c=x.SnapshotPacked(file,"successor");
    assert(c.compacted&&head(file).serial==1&&back.Restore(orig)=="last"&&back.Read(root+"/delta")=="done");
    assert(!unlink(orig.c_str()));
    Store relocated("/other-test",2*mib,dir,budget,locked);
    relocated.RelocateFrom(root);
    assert(relocated.Restore(file)=="successor"&&relocated.Read("/other-test/delta")=="successor");
    relocated.Write("/other-test/delta","relocated");relocated.SnapshotPacked(file,"new");
    assert(relocated.Restore(file)=="new"&&relocated.Read("/other-test/delta")=="relocated");
    for(unsigned i=0;i<8;++i)assert(relocated.Read("/other-test/seed/"+std::to_string(i))==seeds[i]);
    std::cout<<"PASS packed catalogue="<<useCatalog<<" borrowed="<<locked
             <<" base="<<full.written<<" tree="<<change.written<<" small_delta_max="<<maxBytes<<std::endl;
}
// Invalid descriptors make an unexpected physical read fail the test.
static void recentFrames(const std::string& dir){
    const auto file=dir+"/four.tmp";
    Descriptor d(open(file.c_str(),O_RDWR|O_CREAT|O_EXCL|O_CLOEXEC,0600));
    assert(d.fd>=0);assert(::unlink(file.c_str())==0);
    assert(lseek(d.fd,Packed::start,SEEK_SET)==off_t(Packed::start));
    Packed::Space space;Packed::Encoder enc(d.fd,space,Packed::start);
    const size_t n=Packed::blockSize;
    std::vector<char> buf(n);
    for (unsigned j=0;j<20;++j) {
        std::fill(buf.begin(),buf.end(),char(11+j));enc.Bytes(buf.data(),n);
    }
    enc.Flush();
    auto& frames=enc.frames;assert(frames.Count()==20);frames.EnableRecent(64u<<20);
    auto probe=[&](int fd,int j){
        std::fill(buf.begin(),buf.end(),char(0));
        frames.Read(fd,Packed::start+j*n,buf.data(),buf.size());
        for(auto b:buf)assert(b==11+j);
    };
    for(int j=0;j<4;++j)probe(d.fd,j);
    for(int j=0;j<200;++j)probe(-1,(31*j)%4);
    for(int i=0;i<128;++i){
        auto j=(i*17+2)%20;probe(d.fd,j);
        if(j<19){
            frames.Read(d.fd,Packed::start+(j+1)*n-131,buf.data(),800);
            for(int a=0;a<800;a++)assert(buf[a]==(a<131?11+j:12+j));
        }
    }
    Packed::Encoder tail(d.fd,space,enc.physical);
    std::fill(buf.begin(),buf.end(),char(31));tail.Bytes(buf.data(),n);
    std::fill(buf.begin(),buf.end(),char(32));tail.Bytes(buf.data(),n);tail.Flush();
    frames.Join(tail.frames);probe(d.fd,20);probe(d.fd,0);
    bool rejected=false;try{ probe(-1,21); }catch(std::runtime_error const&){rejected=true;}
    assert(rejected);probe(d.fd,21);
    std::cout<<"PASS 4-frame rotation, cross-frame reads, new generation and failed fetch"<<std::endl;
}
static void retention(const std::string& dir){
    const std::string file=dir+"/fullauto_checkpoint.bin",copy=dir+"/external";
    Store owner(dir,2*mib);
    assert(owner.RetireCommittedCheckpoint()==0);
    owner.Write(dir+"/seeds","unchanged");
    owner.SnapshotPacked(file,"cfg");
    const auto bytes=head(file).end;
    auto reject=[&](Store& s){
        bool refused=false;
        try{s.RetireCommittedCheckpoint();}catch(const std::exception&){refused=true;}
        assert(refused&&head(file).end==bytes);
    };
    Store unrelated(dir,2*mib);
    reject(unrelated);
    assert(!link(file.c_str(),copy.c_str()));
    reject(owner);
    assert(!unlink(copy.c_str()));
    assert(!rename(file.c_str(),copy.c_str())&&!symlink(copy.c_str(),file.c_str()));
    reject(owner);
    assert(!unlink(file.c_str())&&!rename(copy.c_str(),file.c_str()));
    Store resumed(dir,2*mib);
    assert(resumed.Restore(file)=="cfg");
    assert(resumed.RetireCommittedCheckpoint()==bytes);
    assert(access(file.c_str(),F_OK)<0&&errno==ENOENT);
    assert(resumed.Read(dir+"/seeds")=="unchanged");
    std::cout<<"PASS opt-in checkpoint ownership, link and resume guards"<<std::endl;
}
int main(int argc,char** argv){
    assert(argc==2);
    if(!FullAutoCheckpointCodec::Library().Available()){
        std::cout<<"SKIP libzstd unavailable, test the V2 fallback separately\n";return 0;
    }
    recentFrames(argv[1]);
    retention(argv[1]);
    for(bool catalog:{false,true})for(bool locked:{true,false})exercise(argv[1],catalog,locked);
}

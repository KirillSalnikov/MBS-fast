#include <cassert>
#include <csignal>
#include <cstdlib>
#include <sys/wait.h>
#include <string>
static bool interruptCommit=false;
static void event(const std::string& stage){
    if(interruptCommit&&stage=="before_snapshot_publish")raise(SIGKILL);
}
#define MBS_MEMORY_STORE_EVENT(name,path) event(name)
#include "../src/FullAutoMemoryStore.h"
#include <iostream>
using namespace FullAutoMemoryStore;
int main(int argc,char** argv){
    assert(argc==2);const std::string file=argv[1],root="/incremental-test";
    const std::string stable(12*1024*1024,'z');Store s(root,1024*1024);
    s.Write(root+"/seed0",stable);s.Write(root+"/seed1","A");
    s.Snapshot(file,"old");
    Store r(root,1024*1024);assert(r.Restore(file)=="old");
    auto full=r.SnapshotIncremental(file,"sample");assert(!full.reused);
    r.Write(root+"/seed1","B");auto delta=r.SnapshotIncremental(file,"sample");
    assert(delta.reused==stable.size()&&delta.written<1024);
    assert(r.SnapshotIncremental(file,"sample").written==0);
    auto pid=fork();assert(pid>=0);
    if(!pid){
        interruptCommit=true;r.Remove(root+"/seed0");r.Write(root+"/seed1","incomplete");
        r.SnapshotIncremental(file,"interrupted");_exit(92);
    }
    int status=0;assert(waitpid(pid,&status,0)==pid&&WIFSIGNALED(status)&&WTERMSIG(status)==SIGKILL);
    Store after(root,1024*1024);assert(after.Restore(file)=="sample");
    assert(after.Read(root+"/seed1")=="B"&&after.Read(root+"/seed0")==stable);
    after.Rename(root+"/seed1",root+"/sub/renamed");after.Write(root+"/sub/empty","");
    auto next=after.SnapshotIncremental(file,"renamed");assert(next.reused==stable.size());
    Store last(root,1024*1024);assert(last.Restore(file)=="renamed");
    assert(!last.Exists(root+"/seed1")&&last.Read(root+"/sub/renamed")=="B"&&last.Read(root+"/sub/empty").empty());
    last.Remove(root+"/seed0");last.Remove(root+"/sub",true);last.Write(root+"/new","C");
    last.SnapshotIncremental(file,"drop");
    assert(last.SnapshotIncremental(file,"drop").written==0);
    auto compact=last.SnapshotIncremental(file,"compacted");assert(compact.compacted);
    Store final(root,1024*1024);assert(final.Restore(file)=="compacted"&&final.Read(root+"/new")=="C"&&!final.Exists(root+"/seed0")&&!final.Exists(root+"/sub"));
    // A changed member invalidates recovery without replacing the live store.
    int fd=open(file.c_str(),O_RDWR);assert(fd>=0);
    assert(pwrite(fd,"X",1,FullAutoCheckpointIndex::start)==1);
    bool rejected=false;try{final.Restore(file);}catch(const std::runtime_error&){rejected=true;}
    assert(rejected&&final.Read(root+"/new")=="C");
    assert(pwrite(fd,"C",1,FullAutoCheckpointIndex::start)==1);close(fd);
    // A torn new commit record leaves the previous complete generation usable.
    final.Write(root+"/new","D");final.SnapshotIncremental(file,"updated");
    fd=open(file.c_str(),O_RDWR);assert(fd>=0);assert(pwrite(fd,"!",1,0)==1);close(fd);
    assert(final.Restore(file)=="compacted"&&final.Read(root+"/new")=="C");
    // Run the same append/restore through the spill-backed SQLite path catalog.
    Store indexed(root,2*1024*1024,"/tmp",16384);
    for(int i=0;i<1200;++i)indexed.Write(root+"/jobs/"+std::to_string(i),std::to_string(i));
    assert(indexed.Stats().catalogActive);
    indexed.SnapshotIncremental(file,"catalog");indexed.Remove(root+"/jobs/1");
    indexed.Write(root+"/jobs/2","changed");auto ix=indexed.SnapshotIncremental(file,"catalog delta");
    assert(ix.reused>3000);
    Store catalogueCopy(root,2*1024*1024,"/tmp",16384);
    assert(catalogueCopy.Restore(file)=="catalog delta"&&!catalogueCopy.Exists(root+"/jobs/1"));
    for(int i=2;i<1200;++i)assert(catalogueCopy.Read(root+"/jobs/"+std::to_string(i))==(i==2?"changed":std::to_string(i)));
    const std::string backup=file+".linked";
    assert(link(file.c_str(),backup.c_str())==0);
    catalogueCopy.Write(root+"/jobs/2","successor");catalogueCopy.SnapshotIncremental(file,"successor");
    assert(indexed.Restore(backup)=="catalog delta"&&indexed.Read(root+"/jobs/2")=="changed");
    assert(unlink(backup.c_str())==0);
    std::cout<<"full_bytes="<<full.written<<" delta_bytes="<<delta.written<<" reused="<<delta.reused<<" compact_bytes="<<compact.written<<"\n";
}

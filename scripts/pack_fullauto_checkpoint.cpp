// Offline lossless repack. Never replace or truncate the operator's input.
// g++ -O2 -std=c++11 scripts/pack_fullauto_checkpoint.cpp -ldl -pthread -o pack_fullauto_checkpoint
#include "../src/FullAutoMemoryStore.h"
#include <iostream>
#include <sys/file.h>
using namespace FullAutoMemoryStore;

static std::string absolute(std::string path){
    if(!path.empty()&&path[0]=='/')return Canonical(path);
    char wd[4096];Require(::getcwd(wd,sizeof(wd)),"cannot locate working directory");
    return Canonical(std::string(wd)+"/"+path);
}
static std::string parent(const std::string& p){
    const auto pos=p.rfind('/');return pos?p.substr(0,pos):"/";
}
static void syncdir(const std::string& p){
    Descriptor d(open(p.c_str(),O_RDONLY|O_DIRECTORY|O_CLOEXEC));
    Require(d.fd>=0,"cannot open destination directory");Sync(d.fd);
}
int main(int argc,char** argv){
    std::string folder,file;
    try{
        Require(argc==3||argc==4,"usage: pack_fullauto_checkpoint INPUT NEW_FILE [SCRATCH_DIR]");
        const auto src=absolute(argv[1]),out=absolute(argv[2]);
        const auto scratch=argc==4?absolute(argv[3]):std::string("/tmp");
        struct stat st{},after{};
        Require(lstat(src.c_str(),&st)==0&&S_ISREG(st.st_mode),"input is not a regular file");
        Require(lstat(out.c_str(),&after)<0&&errno==ENOENT,"destination exists or is inaccessible");
        Descriptor lock(open((parent(src)+"/controller.lock").c_str(),O_RDONLY|O_CLOEXEC|O_NOFOLLOW));
        if(lock.fd>=0)Require(!flock(lock.fd,LOCK_SH|LOCK_NB),"controller is active");
        else Require(errno==ENOENT,"cannot inspect controller lock");
        const auto root=Store::CheckpointRoot(src);
        const size_t budget=256u<<20;
        Store original(root,budget,scratch,budget/4,true);
        const auto metadata=original.Restore(src);
        const auto stats=original.Stats();
        std::cerr<<"Read "<<stats.files<<" files at generation "<<original.Epoch()<<std::endl;
        const std::string pattern=parent(out)+"/.mbs-repack-XXXXXX";
        std::vector<char> buf(pattern.begin(),pattern.end());buf.push_back(0);
        Require(mkdtemp(buf.data()),"cannot create temporary destination");
        folder=buf.data();file=folder+"/candidate";
        const auto cost=original.SnapshotPacked(file,metadata,true);
        std::cerr<<"Encoded "<<cost.encoded<<" bytes, verifying copy"<<std::endl;
        Store copy(root,budget,scratch,budget/4,true);
        Require(copy.Restore(file)==metadata,"configuration differs");
        original.VerifySameState(copy);
        Require(!lstat(src.c_str(),&after)&&st.st_dev==after.st_dev&&st.st_ino==after.st_ino&&
            st.st_size==after.st_size&&st.st_mtim.tv_sec==after.st_mtim.tv_sec&&
            st.st_mtim.tv_nsec==after.st_mtim.tv_nsec,"input changed during conversion");
        struct stat packed{};Require(!lstat(file.c_str(),&packed),"cannot stat copy");
        Require(!link(file.c_str(),out.c_str()),"cannot publish new file exclusively");
        syncdir(parent(out));
        Require(!unlink(file.c_str())&&!rmdir(folder.c_str()),"cannot clean temporary destination");
        file.clear();folder.clear();syncdir(parent(out));
        std::cout<<"{\"verified\":true,\"original_bytes\":"<<st.st_size<<",\"live_bytes\":"<<cost.encoded
                 <<",\"packed_bytes\":"<<packed.st_size<<",\"files\":"<<stats.files<<",\"directories\":"
                 <<stats.directories<<",\"generation\":"<<original.Epoch()<<"}\n";
        return 0;
    }catch(const std::exception& e){
        if(!file.empty())unlink(file.c_str());
        if(!folder.empty())rmdir(folder.c_str());
        std::cerr<<e.what()<<"\n";return 1;
    }
}

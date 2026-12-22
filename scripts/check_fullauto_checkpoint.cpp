// Read-only, bounded-memory validation of a memory-store checkpoint.
#include "../src/FullAutoMemoryStore.h"
#include <cstdio>
#include <cstdint>
#include <string>
#include <stdexcept>
#include <algorithm>
#include <iostream>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
static const uint64_t basis=14695981039346656037ULL,prime=1099511628211ULL;
static void need(bool v,const char* msg){if(!v)throw std::runtime_error(msg);}
struct Reader{
 FILE* f;uint64_t length,position=0,hash=basis;
 Reader(FILE* file,uint64_t size):f(file),length(size){}
 void bytes(char* p,size_t n){need(position<=length&&n<=length-position,"truncated checkpoint");need(fread(p,1,n,f)==n,"read failed");position+=n;for(size_t i=0;i<n;++i)hash=(hash^static_cast<unsigned char>(p[i]))*prime;}
 uint64_t number(){char p[8];bytes(p,8);uint64_t v=0;for(int i=0;i<8;++i)v|=uint64_t(static_cast<unsigned char>(p[i]))<<(8*i);return v;}
 std::string text(size_t limit){auto n=number();need(n<=limit,"string bound exceeded");std::string s(n,'\0');if(n)bytes(&s[0],n);return s;}
};
int main(int argc,char** argv){FILE* f=nullptr;try{
 need(argc==2,"usage: check_fullauto_checkpoint FILE");int fd=open(argv[1],O_RDONLY|O_CLOEXEC|O_NOFOLLOW);need(fd>=0,"cannot open checkpoint");struct stat st{};need(fstat(fd,&st)==0&&S_ISREG(st.st_mode)&&st.st_size>=8,"invalid checkpoint file");f=fdopen(fd,"rb");need(f!=nullptr,"fdopen failed");Reader r{f,uint64_t(st.st_size)};
 const auto head=FullAutoCheckpointIndex::read(fd,r.length);
 if(head.packed){
    using FullAutoMemoryStore::Store;
    const auto root=Store::CheckpointRoot(argv[1]);
    const char* tmp=std::getenv("TMPDIR");
    Store cache(root,128u<<20,tmp&&*tmp?tmp:"/tmp",32u<<20,true);
    cache.Restore(argv[1]);
    const auto stats=cache.Stats();
    char checksum[8];
    FullAutoMemoryStore::ReadAt(fd,head.end-8,checksum,sizeof(checksum));
    struct stat end{};
    need(lstat(argv[1],&end)==0&&st.st_size==end.st_size&&st.st_dev==end.st_dev&&
        st.st_ino==end.st_ino&&st.st_mtim.tv_sec==end.st_mtim.tv_sec&&
        st.st_mtim.tv_nsec==end.st_mtim.tv_nsec,"checkpoint changed while reading");
    fclose(f);f=nullptr;
    std::cout<<"{\"passed\":true,\"bytes\":"<<st.st_size<<",\"files\":"<<stats.files
             <<",\"directories\":"<<stats.directories<<",\"epoch\":"<<cache.Epoch()
             <<",\"format_version\":3,\"live_bytes\":"<<head.live<<",\"generations\":"<<head.serial
             <<",\"manifest_fnv1a64\":\""<<std::hex<<FullAutoCheckpointIndex::decode(checksum)
             <<"\",\"read_only\":true}\n";
    return 0;
 }
 if(head.serial){need(fseeko(f,head.index,SEEK_SET)==0,"cannot seek to manifest");r.position=head.index;r.length=head.end;}
 need(r.text(64)==(head.serial?"MBS_FULLAUTO_INDEX_V2":"MBS_FULLAUTO_MEMORY_STORE_V1"),"unsupported checkpoint schema");const auto root=r.text(4096);r.text(16*1024*1024);auto epoch=r.number(),count=r.number();need(count>=1&&count<=r.length/40,"invalid record count");std::string previous;uint64_t files=0,dirs=0;char buffer[65536];
 for(uint64_t i=0;i<count;++i){const auto path=r.text(4096);need(i==0?path.empty():(!path.empty()&&path[0]=='/'&&path>previous),"invalid path order");need(path.find("/../")==std::string::npos&&path.find("/./")==std::string::npos&&path.find('\0')==std::string::npos,"invalid path");previous=path;auto directory=r.number(),generation=r.number(),size=r.number(),expected=r.number();need(directory<=1&&generation>0&&generation<=epoch,"invalid generation");need(i!=0||directory==1,"root is not directory");uint64_t hash=basis;
  uint64_t payload=0;
  if(head.serial){
   payload=r.number();
   need(directory?payload==0:(payload>=FullAutoCheckpointIndex::start&&payload<=head.index&&size<=head.index-payload),"invalid indexed payload");
  }
  if(directory){need(size==0&&expected==basis,"invalid directory");++dirs;}
  else{++files;need(head.serial||size<=r.length-r.position,"invalid payload size");for(uint64_t done=0;done<size;){size_t n=size_t(std::min<uint64_t>(sizeof(buffer),size-done));if(head.serial){
    size_t read=0;while(read<n){ssize_t got=pread(fd,buffer+read,n-read,payload+done+read);if(got<0&&errno==EINTR)continue;need(got>0,"cannot read payload");read+=size_t(got);}
   }else r.bytes(buffer,n);
   for(size_t j=0;j<n;++j)hash=(hash^static_cast<unsigned char>(buffer[j]))*prime;
   done+=n;}need(hash==expected,"member checksum mismatch");}
 }
 need(r.length-r.position==8,"trailing or missing data");const auto expected=r.hash;need(r.number()==expected,"checkpoint checksum mismatch");struct stat end{};need(fstat(fd,&end)==0&&end.st_size==st.st_size&&end.st_mtime==st.st_mtime,"checkpoint changed while reading");fclose(f);f=nullptr;
 std::cout<<"{\"passed\":true,\"bytes\":"<<st.st_size<<",\"files\":"<<files<<",\"directories\":"<<dirs<<",\"epoch\":"<<epoch<<",\"format_version\":"<<(head.serial?2:1)<<(head.serial?",\"manifest_fnv1a64\":\"":",\"checkpoint_fnv1a64\":\"")<<std::hex<<expected<<"\",\"read_only\":true}\n";return 0;
}catch(const std::exception& e){if(f)fclose(f);std::cerr<<e.what()<<'\n';return 1;}}

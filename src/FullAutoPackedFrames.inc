// Included in FullAutoMemoryStore. Packed V3 stores exact bytes, including
// the worker's spelling of floating point values. Each independently decoded
// frame can contain many small files or part of a single large file.
namespace Packed {
using FullAutoCheckpointIndex::decode;
using FullAutoCheckpointIndex::encode;
constexpr uint64_t start=FullAutoCheckpointIndex::start;
constexpr uint64_t blockSize=256*1024;
constexpr uint64_t framePrefix=24;
constexpr uint64_t basis=UINT64_C(14695981039346656037);

struct Frame {uint64_t logical,physical,digest;uint32_t raw,stored;};
class Frames {
    std::vector<Frame> frames;
    mutable std::vector<char> input,plain;
    mutable size_t cached=size_t(-1);
    // The controller indexes up to four neighbouring jobs concurrently.
    // Keep at most four verified, immutable frames to avoid decoding the
    // same bytes again whenever another reader crosses a frame boundary.
    // A view belongs to just one backing file. Join() only appends frames.
    struct Saved {size_t tag=size_t(-1);std::vector<char> bytes;};
    mutable Saved recent[3];
    mutable unsigned victim=0;
    bool keepRecent=false;
    void Fetch(int fd,size_t i,char* nextHeader=nullptr)const{
        if(i==cached&&!nextHeader)return;
        if(keepRecent&&!nextHeader){
            for(auto& slot:recent)if(slot.tag==i){
                std::swap(slot.tag,cached);slot.bytes.swap(plain);return;
            }
            if(cached!=size_t(-1)){
                auto& slot=recent[victim];
                victim=(victim+1)%3;
                slot.tag=cached;slot.bytes.swap(plain);
            }
        }
        cached=size_t(-1);
        const Frame& f=frames.at(i);
        plain.resize(f.raw);
        if(f.raw==f.stored&&!nextHeader)ReadAt(fd,f.physical,plain.data(),f.raw);
        else{
            // The first pass is sequential. Read the next header with this
            // payload so restoring on a HDD never needs a second file scan.
            input.resize(f.stored+(nextHeader?framePrefix:0));
            ReadAt(fd,f.physical,input.data(),input.size());
            if(nextHeader)std::memcpy(nextHeader,input.data()+f.stored,framePrefix);
            if(f.stored==f.raw)std::memcpy(plain.data(),input.data(),f.raw);
            else FullAutoCheckpointCodec::Library().Unpack(plain.data(),f.raw,input.data(),f.stored);
        }
        Require(HashBytes(plain.data(),plain.size())==f.digest,"packed frame checksum mismatch");
        cached=i;
    }
    friend struct Cursor;
public:
    void EnableRecent(size_t storeLimit){keepRecent=storeLimit>=(64u<<20);}
    uint64_t End()const{return frames.empty()?start:frames.back().logical+frames.back().raw;}
    size_t Count()const{return frames.size();}
    void Add(uint64_t physical,uint64_t raw,uint64_t stored,uint64_t digest){
        Require(raw&&raw<=blockSize&&stored&&stored<=raw&&End()<=uint64_t(INT64_MAX)-raw,
                "invalid packed frame size");
        frames.push_back(Frame{End(),physical,digest,uint32_t(raw),uint32_t(stored)});
    }
    void Join(const Frames& tail){
        Require(End()<=uint64_t(INT64_MAX)-(tail.End()-start),"packed working offset overflow");
        if(frames.capacity()-frames.size()<tail.frames.size())
            frames.reserve(std::max(frames.size()+tail.frames.size(),frames.size()+frames.size()/2));
        for(const auto& f:tail.frames)Add(f.physical,f.raw,f.stored,f.digest);
    }
    void Read(int fd,uint64_t offset,char* data,size_t n)const{
        Require(offset>=start&&offset<=End()&&n<=End()-offset,"invalid packed working range");
        while(n){
            size_t i=cached;
            if(i==size_t(-1)||offset<frames[i].logical||offset>=frames[i].logical+frames[i].raw){
                if(i!=size_t(-1)&&i+1<frames.size()&&frames[i+1].logical==offset)++i;
                else{
                    auto found=std::upper_bound(frames.begin(),frames.end(),offset,
                        [](uint64_t key,const Frame& f){return key<f.logical;});
                    Require(found!=frames.begin(),"missing packed frame");
                    i=size_t(found-frames.begin()-1);
                }
            }
            Fetch(fd,i);const size_t within=size_t(offset-frames[i].logical);
            const size_t count=std::min(n,plain.size()-within);
            std::memcpy(data,plain.data()+within,count);data+=count;offset+=count;n-=count;
        }
    }
};

// Apply the host reserve to bytes actually written, not the uncompressed
// virtual catalogue. Charge our writes as well as external free-space changes.
class Space {
    std::string host;
    uint64_t budget=UINT64_MAX,untilRefresh=0;
    static uint64_t Available(const std::string& path){
        struct statvfs f{};
        Require(path[0]=='/'&&statvfs(path.c_str(),&f)==0&&f.f_frsize,"cannot inspect MBS_FULLAUTO_BACKING_VOLUME");
        const uint64_t reserve=UINT64_C(2)<<30;
        const uint64_t free=f.f_bavail>UINT64_MAX/f.f_frsize?UINT64_MAX:f.f_bavail*f.f_frsize;
        return free>reserve?free-reserve:0;
    }
public:
    Space(){
        const char* p=std::getenv("MBS_FULLAUTO_BACKING_VOLUME");
        if(p&&*p){host=p;budget=Available(host);}
    }
    uint64_t Budget()const{return budget;}
    void Charge(uint64_t n){
        if(host.empty())return;
        if(n>untilRefresh){budget=std::min(budget,Available(host));untilRefresh=8ULL<<20;}
        Require(n<=budget,"insufficient backing volume space for packed checkpoint on "+host+" (2 GiB reserve)");
        budget-=n;untilRefresh-=std::min(n,untilRefresh);
    }
};

struct Encoder {
    int fd;
    Space& space;
    Frames frames;
    std::vector<char> buffer,compressed;
    size_t used=0;
    uint64_t physical,checksum=basis;
    Encoder(int file,Space& available,uint64_t at):fd(file),space(available),buffer(blockSize),physical(at){}
    uint64_t Length()const{return frames.End()-start+used;}
    void Flush(){
        if(!used)return;
        const auto size=FullAutoCheckpointCodec::Library().Pack(compressed,buffer.data(),used);
        const size_t stored=std::min(size,used);
        const uint64_t digest=HashBytes(buffer.data(),used);
        char head[framePrefix];encode(head,used);encode(head+8,stored);encode(head+16,digest);
        checksum=HashBytes(head,sizeof(head),checksum);
        Require(physical<=uint64_t(INT64_MAX)-stored-framePrefix,"packed checkpoint too large");
        space.Charge(stored+framePrefix);
        WriteAll(fd,head,sizeof(head));WriteAll(fd,stored==used?buffer.data():compressed.data(),stored);
        frames.Add(physical+framePrefix,used,stored,digest);physical+=framePrefix+stored;used=0;
    }
    void Bytes(const char* bytes,size_t size){
        while(size){const auto n=std::min(size,buffer.size()-used);
            std::memcpy(buffer.data()+used,bytes,n);used+=n;bytes+=n;size-=n;
            if(used==buffer.size())Flush();}
    }
    void Number(uint64_t n){char b[8];encode(b,n);Bytes(b,8);}
    void Text(const std::string& text){Number(text.size());Bytes(text.data(),text.size());}
};

struct Cursor {
    int fd;
    Frames& frames;
    uint64_t offset,end,physical,bound,digest=basis,expected;
    char header[framePrefix];
    Cursor(int source,Frames& index,uint64_t from,uint64_t to,uint64_t raw,uint64_t hash):
        fd(source),frames(index),offset(index.End()),end(offset+raw),physical(from),bound(to),expected(hash){
        Require(from>=start&&from<=to&&raw<=uint64_t(INT64_MAX)-offset,
                "invalid packed generation bounds");
        if(raw){
            Require(to-from>=framePrefix,"truncated packed header");
            ReadAt(fd,from,header,sizeof(header));
        }
    }
    void Next(){
        Require(physical<=bound&&bound-physical>=framePrefix&&frames.End()<end,"missing packed frame");
        digest=HashBytes(header,sizeof(header),digest);
        physical+=framePrefix;
        const auto n=decode(header),stored=decode(header+8);
        Require(n==std::min(end-frames.End(),blockSize)&&stored<=bound-physical,
                "invalid packed block dimensions");
        frames.Add(physical,n,stored,decode(header+16));
        physical+=stored;
        const bool more=frames.End()!=end;
        Require(more?bound-physical>=framePrefix:bound==physical,"invalid packed block boundary");
        frames.Fetch(fd,frames.Count()-1,more?header:nullptr);
    }
    void Bytes(char* dst,size_t n){
        Require(n<=end-offset,"invalid packed member length");
        while(n){
            if(offset==frames.End())Next();
            const auto part=size_t(std::min<uint64_t>(n,frames.End()-offset));
            frames.Read(fd,offset,dst,part);
            offset+=part;dst+=part;n-=part;
        }
    }
    void Finish()const{
        Require(offset==end&&offset==frames.End()&&physical==bound&&digest==expected,
                "incomplete packed generation or damaged frame index");
    }
    uint64_t Number(){char b[8];Bytes(b,8);return decode(b);}
    std::string Text(size_t max){
        const auto n=Number();Require(n<=max&&n<=end-offset,"invalid packed path length");
        std::string text(size_t(n),'\0');if(n)Bytes(&text[0],size_t(n));return text;
    }
};
}

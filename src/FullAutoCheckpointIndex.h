#pragma once
#include <cerrno>
#include <cstdint>
#include <stdexcept>
#include <unistd.h>

// Two alternating commit records on separate 4 KiB pages. Payloads and the
// sorted manifest are durable before the inactive record is overwritten.
namespace FullAutoCheckpointIndex {
constexpr uint64_t page=4096, start=2*page;
constexpr uint64_t magic=UINT64_C(0x324b484353424d);
constexpr uint64_t packedMagic=UINT64_C(0x334b484353424d);
struct Head {uint64_t serial=0,index=0,end=0,live=0;bool packed=false;};
inline uint64_t decode(const char* p){
    uint64_t v=0;for(unsigned i=0;i<8;++i)v|=uint64_t(static_cast<unsigned char>(p[i]))<<(8*i);return v;
}
inline void encode(char* p,uint64_t v){for(unsigned i=0;i<8;++i)p[i]=char(v>>(8*i));}
inline uint64_t checksum(const char* p,size_t n){
    uint64_t v=UINT64_C(14695981039346656037);while(n--)v=(v^static_cast<unsigned char>(*p++))*UINT64_C(1099511628211);return v;
}
// A WSL 9P request can fail to obtain a contiguous buffer even with
// plenty of reclaimable file cache. Continue at the exact short I/O offset.
// Never retry ENOSPC, EIO or a zero-length transfer as a transient error.
class Transfer {
    size_t window=SIZE_MAX;
    unsigned failures=0;
public:
    size_t Request(size_t remaining)const{return remaining<window?remaining:window;}
    bool Retry(size_t attempted){
        if(errno==EINTR)return true;
        if(errno!=ENOMEM||failures>=9)return false;
        ++failures;
        if(attempted>4096)window=attempted>32768?16384:4096;
        ::usleep(1000u<<(failures-1));
        return true;
    }
};
inline Head read(int fd,uint64_t length){
    Head latest;
    for(unsigned slot=0;slot<2;++slot){
        char b[48];if(length<slot*page+sizeof(b))continue;
        Transfer io;size_t done=0;
        while(done<sizeof(b)){
            const auto part=io.Request(sizeof(b)-done);
            const ssize_t n=pread(fd,b+done,part,slot*page+done);
            if(n<0&&io.Retry(part))continue;
            if(n<=0)throw std::runtime_error("cannot read checkpoint commit record");
            done+=size_t(n);
        }
        if((decode(b)!=magic&&decode(b)!=packedMagic)||decode(b+40)!=checksum(b,40))continue;
        Head h;h.packed=decode(b)==packedMagic;h.serial=decode(b+8);h.index=decode(b+16);h.end=decode(b+24);h.live=decode(b+32);
        if(h.serial==0||h.serial%2!=slot||h.index<start||h.end<h.index||(!h.packed&&h.live>h.index-start))
            throw std::runtime_error("invalid checkpoint commit record");
        if(h.serial>latest.serial)latest=h;
    }
    if(latest.end>length)throw std::runtime_error("truncated committed checkpoint");
    return latest;
}
inline void publish(int fd,const Head& h){
    char b[48];encode(b,h.packed?packedMagic:magic);encode(b+8,h.serial);encode(b+16,h.index);encode(b+24,h.end);
    encode(b+32,h.live);encode(b+40,checksum(b,40));
    Transfer io;size_t done=0;while(done<sizeof(b)){
        const auto part=io.Request(sizeof(b)-done);
        ssize_t n=pwrite(fd,b+done,part,(h.serial%2)*page+done);
        if(n<0&&io.Retry(part))continue;
        if(n<=0)throw std::runtime_error("cannot publish checkpoint commit record");
        done+=size_t(n);
    }
}
}

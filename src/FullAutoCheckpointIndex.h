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
struct Head {uint64_t serial=0,index=0,end=0,live=0;};
inline uint64_t decode(const char* p){
    uint64_t v=0;for(unsigned i=0;i<8;++i)v|=uint64_t(static_cast<unsigned char>(p[i]))<<(8*i);return v;
}
inline void encode(char* p,uint64_t v){for(unsigned i=0;i<8;++i)p[i]=char(v>>(8*i));}
inline uint64_t checksum(const char* p,size_t n){
    uint64_t v=UINT64_C(14695981039346656037);while(n--)v=(v^static_cast<unsigned char>(*p++))*UINT64_C(1099511628211);return v;
}
inline Head read(int fd,uint64_t length){
    Head latest;
    for(unsigned slot=0;slot<2;++slot){
        char b[48];if(length<slot*page+sizeof(b))continue;
        ssize_t n;do{n=pread(fd,b,sizeof(b),slot*page);}while(n<0&&errno==EINTR);
        if(n!=sizeof(b))throw std::runtime_error("cannot read checkpoint commit record");
        if(decode(b)!=magic||decode(b+40)!=checksum(b,40))continue;
        Head h;h.serial=decode(b+8);h.index=decode(b+16);h.end=decode(b+24);h.live=decode(b+32);
        if(h.serial==0||h.serial%2!=slot||h.index<start||h.end<h.index||h.live>h.index-start)
            throw std::runtime_error("invalid checkpoint commit record");
        if(h.serial>latest.serial)latest=h;
    }
    if(latest.end>length)throw std::runtime_error("truncated committed checkpoint");
    return latest;
}
inline void publish(int fd,const Head& h){
    char b[48];encode(b,magic);encode(b+8,h.serial);encode(b+16,h.index);encode(b+24,h.end);
    encode(b+32,h.live);encode(b+40,checksum(b,40));
    size_t done=0;while(done<sizeof(b)){
        ssize_t n=pwrite(fd,b+done,sizeof(b)-done,(h.serial%2)*page+done);
        if(n<0&&errno==EINTR)continue;
        if(n<=0)throw std::runtime_error("cannot publish checkpoint commit record");
        done+=size_t(n);
    }
}
}

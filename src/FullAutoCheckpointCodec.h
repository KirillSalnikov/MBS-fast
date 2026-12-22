#pragma once
#include <dlfcn.h>
#include <cstddef>
#include <stdexcept>
#include <vector>

// The only dependency of packed checkpoints. As for the memory catalogue,
// the host needs the runtime library, not the development headers or a CLI.
// A missing decoder is a hard error on read, never an empty cache.
namespace FullAutoCheckpointCodec {
class Api {
    void* lib;
    size_t (*bound)(size_t)=nullptr;
    size_t (*compress)(void*,size_t,const void*,size_t,int)=nullptr;
    size_t (*decompress)(void*,size_t,const void*,size_t)=nullptr;
    unsigned (*failed)(size_t)=nullptr;
public:
    Api():lib(::dlopen("libzstd.so.1",RTLD_NOW|RTLD_LOCAL)){
        if(!lib)lib=::dlopen("libzstd.so",RTLD_NOW|RTLD_LOCAL);
        if(!lib)return;
        bound=reinterpret_cast<decltype(bound)>(::dlsym(lib,"ZSTD_compressBound"));
        compress=reinterpret_cast<decltype(compress)>(::dlsym(lib,"ZSTD_compress"));
        decompress=reinterpret_cast<decltype(decompress)>(::dlsym(lib,"ZSTD_decompress"));
        failed=reinterpret_cast<decltype(failed)>(::dlsym(lib,"ZSTD_isError"));
    }
    Api(const Api&)=delete;
    Api& operator=(const Api&)=delete;
    ~Api(){if(lib)::dlclose(lib);}
    bool Available()const{return bound&&compress&&decompress&&failed;}
    void Require()const{
        if(!Available())throw std::runtime_error("fullauto: packed checkpoints require libzstd.so.1");
    }
    size_t Pack(std::vector<char>& out,const char* data,size_t n)const{
        Require();out.resize(bound(n));
        const auto written=compress(out.data(),out.size(),data,n,1);
        if(failed(written))throw std::runtime_error("fullauto: cannot compress checkpoint block");
        return written;
    }
    void Unpack(char* out,size_t n,const char* data,size_t stored)const{
        Require();const auto size=decompress(out,n,data,stored);
        if(failed(size)||size!=n)throw std::runtime_error("fullauto: invalid compressed checkpoint block");
    }
};
inline const Api& Library(){static const Api api;return api;}
}

#include "GpuAnalyticFacet.h"
#include "AnalyticRadialTail.h"
#include <cuda_runtime.h>
#include <map>
#include <memory>
#include <algorithm>

namespace {
// Fewer transfers on large grids. A long tail uses at most 8 MiB per
// worker, with the original 1 MiB tile retained on a constrained device.
constexpr size_t smallTile=65536, largeTile=524288;
struct Workspace {
    int device;
    cudaStream_t stream=nullptr;
    double *factor=nullptr,*radial=nullptr;
    size_t tileSize=0;
    bool keepSmall=false;
    explicit Workspace(int d):device(d) {}
    ~Workspace(){cudaSetDevice(device);if(stream)cudaStreamDestroy(stream);
        if(factor)cudaFree(factor);if(radial)cudaFree(radial);}
    cudaError_t Init(){
        cudaError_t s=cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking);if(s!=cudaSuccess)return s;
        return cudaMalloc(reinterpret_cast<void**>(&factor),161*sizeof(double));
    }
    cudaError_t Reserve(size_t count){
        const size_t wanted=count>smallTile && !keepSmall ? largeTile:smallTile;
        if(tileSize>=wanted)return cudaSuccess;
        double* next=nullptr;
        cudaError_t s=cudaMalloc(reinterpret_cast<void**>(&next),2*wanted*sizeof(double));
        if(s==cudaErrorMemoryAllocation && wanted>smallTile){
            // Preserve a small workspace when other jobs share the GPU.
            cudaGetLastError();
            keepSmall=true;
            if(radial)return cudaSuccess;
            return Reserve(smallTile);
        }
        if(s!=cudaSuccess)return s;
        if(radial)cudaFree(radial);
        radial=next;tileSize=wanted;
        return cudaSuccess;
    }
};
__global__ void radial_tail(int degree,double step,size_t first,size_t count,
    const double*factor,double z0,double offset,double fluxOffset,double*values,double*derivatives){
    const size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=count)return;
    const double z=(first+i)*step;double v,d;
    AnalyticRadialTail::Exact(degree,z,factor,v,d);
    values[i]=v+offset+fluxOffset*log(z/z0);derivatives[i]=d+fluxOffset/z;
}
}

int AnalyticMeanGpuDevice(){int device=-1;return cudaGetDevice(&device)==cudaSuccess?device:-1;}

bool EvaluateAnalyticMeanTailGpu(int device,int degree,double step,size_t first,size_t end,
    const std::vector<double>&factor,double z0,double offset,double fluxOffset,
    double*values,double*derivatives,std::string*error){
    const auto fail=[&](const char*operation,cudaError_t s){if(error)*error=std::string(operation)+": "+cudaGetErrorString(s);return false;};
    if(degree<2||degree>320||degree%2||factor.size()!=size_t(degree/2+1)
        ||!(step>0)||!(z0>0)||first>=end||first*step<=degree+10||!values||!derivatives){
        if(error)*error="invalid radial tail domain";return false;
    }
    cudaError_t s=cudaSetDevice(device);if(s!=cudaSuccess)return fail("cudaSetDevice",s);
    static thread_local std::map<int,std::unique_ptr<Workspace>> workspaces;
    auto& saved=workspaces[device];
    if(!saved){std::unique_ptr<Workspace> candidate(new Workspace(device));s=candidate->Init();
        if(s!=cudaSuccess)return fail("bounded radial workspace",s);saved=std::move(candidate);}
    auto& w=*saved;
    s=w.Reserve(end-first);
    if(s!=cudaSuccess)return fail("bounded radial workspace",s);
    s=cudaMemcpyAsync(w.factor,factor.data(),factor.size()*sizeof(double),cudaMemcpyHostToDevice,w.stream);
    if(s!=cudaSuccess)return fail("radial coefficients upload",s);
    for(size_t begin=first;begin<end;){
        const size_t n=std::min(w.tileSize,end-begin);
        radial_tail<<<(n+127)/128,128,0,w.stream>>>(degree,step,begin,n,w.factor,z0,offset,fluxOffset,w.radial,w.radial+w.tileSize);
        s=cudaGetLastError();if(s!=cudaSuccess){cudaStreamSynchronize(w.stream);return fail("radial kernel",s);}
        s=cudaMemcpyAsync(values+begin,w.radial,n*sizeof(double),cudaMemcpyDeviceToHost,w.stream);
        if(s==cudaSuccess)s=cudaMemcpyAsync(derivatives+begin,w.radial+w.tileSize,n*sizeof(double),cudaMemcpyDeviceToHost,w.stream);
        if(s!=cudaSuccess){cudaStreamSynchronize(w.stream);return fail("radial download",s);}
        s=cudaStreamSynchronize(w.stream);if(s!=cudaSuccess)return fail("radial stream",s);
        begin+=n;
    }
    return true;
}

#include <cuda_runtime.h>
#include "PrismPairs.h"
#include <stdexcept>
#include <string>
#include <type_traits>

namespace PrismPairControl {
namespace {
constexpr int threads=128;
constexpr std::size_t limit=32u<<20;

struct Buffer {
    unsigned char* p=nullptr;
    ~Buffer(){if(p)cudaFree(p);}
    Buffer()=default;
    Buffer(const Buffer&)=delete;
    Buffer& operator=(const Buffer&)=delete;
};

void check(cudaError_t result,const char* operation){
    if(result!=cudaSuccess)
        throw std::runtime_error(std::string("Prism pair ")+operation+": "+cudaGetErrorString(result));
}
template<class T>
std::size_t bytes(const std::vector<T>& src){
    static_assert(std::is_trivially_copyable<T>::value,"prism kernel arguments must be trivial");
    return (src.size()*sizeof(T)+127u)&~std::size_t(127u);
}
template<class T>
T* put(const std::vector<T>& src,unsigned char*& cursor){
    T* p=reinterpret_cast<T*>(cursor);
    cursor+=bytes(src);
    check(cudaMemcpy(p,src.data(),src.size()*sizeof(T),cudaMemcpyHostToDevice),"upload");
    return p;
}

__global__ void sumCells(const Sample* samples,const int* ends,
                         const Detector* detectors,int rows,int phi,
                         const double* cp,const double* sp,Sum* sums){
    const int tid=threadIdx.x,slot=blockIdx.x;
    const int p=slot%phi,row=(slot/phi)%rows,interval=slot/(phi*rows);
    const int first=interval?ends[interval-1]:0,last=ends[interval];
    const double phase=double(p)/phi,c=cp[p],s=sp[p];
    const Detector& detector=detectors[row];
    Sum value{};
    for(int i=first+tid;i<last;i+=threads)value.observe(samples[i],detector,phase,c,s);
    // One deterministic reduction per disjoint prefix segment and cell.
    // No atomics, no copies of full orientation-by-angle matrices.
    __shared__ double shared[8][threads/32];
    const int lane=tid%32,warp=tid/32;
    #pragma unroll
    for(int j=0;j<8;++j){
        double x=value.x[j];
        #pragma unroll
        for(int d=16;d;d/=2)x+=__shfl_down_sync(0xffffffffu,x,d);
        if(!lane)shared[j][warp]=x;
    }
    __syncthreads();
    if(tid<8){
        double total=0.;
        #pragma unroll
        for(int j=0;j<threads/32;++j)total+=shared[tid][j];
        sums[slot].x[tid]=total;
    }
}
} // namespace

bool GpuMoments(const std::vector<Sample>& samples,const std::vector<int>& ends,
                const std::vector<Detector>& rows,const std::vector<eik::Packet>& packets,
                const std::vector<double>& cp,const std::vector<double>& sp,
                std::vector<Sum>& sums){
    const auto cells=cp.size()*rows.size();
    if(!cells||!samples.size()||cells>limit/sizeof(Sum)/ends.size())return false;
    const auto count=cells*ends.size();
    const auto total=bytes(samples)+bytes(ends)+bytes(rows)+bytes(packets)
        +bytes(cp)+bytes(sp)+count*sizeof(Sum);
    if(total>limit)return false;
    int devices=0;
    check(cudaGetDeviceCount(&devices),"device count");
    // Direct multi-device calls have independent device placement. The
    // FullAuto dispatcher gives each worker one visible device.
    if(devices!=1)return false;
    Buffer data;
    const auto err=cudaMalloc(reinterpret_cast<void**>(&data.p),total);
    if(err==cudaErrorMemoryAllocation){cudaGetLastError();return false;}
    check(err,"temporary allocation");
    auto cursor=data.p;
    const auto gpuPackets=put(packets,cursor);
    auto adjusted=rows;
    for(auto& d:adjusted)d.table.packets=gpuPackets+(d.table.packets-packets.data());
    const auto gpuRows=put(adjusted,cursor);
    const auto gpuNodes=put(samples,cursor);
    const auto gpuEnds=put(ends,cursor);
    const auto cosines=put(cp,cursor);
    const auto sines=put(sp,cursor);
    auto result=reinterpret_cast<Sum*>(cursor);
    sumCells<<<int(count),threads>>>(gpuNodes,gpuEnds,gpuRows,int(rows.size()),int(cp.size()),cosines,sines,result);
    check(cudaGetLastError(),"kernel");
    sums.resize(count);
    check(cudaMemcpy(sums.data(),result,count*sizeof(Sum),cudaMemcpyDeviceToHost),"download");
    return true;
}
}

// Included in the FEM namespace after MeridianLaw. Sorting is stable.
// Bin zero is the *original* aperture integral at every parent node.
// Other bins have a proven common radius in the direction of d s/d theta.
struct CarrierSample {float4 x,y;};
struct PhasePacket {
    const Packed* in;
    const int* offsets;
    const arc::Node* nodes;
    const double* table;
    MeridianLaw law;
    int group,first,poses,source;
    unsigned short* order;
    int* ends;
    CarrierSample* samples;
    const float* transfer;
    Jones* out;
    unsigned long long* stats;
};
__device__ __forceinline__ float phaseNorm(float4 a){
    return fabsf(a.x)+fabsf(a.y)+fabsf(a.z);
}
__device__ __forceinline__ int phaseBucket(const Packed& p,const Detector& det,const phasegrid::Band& s){
    // Outward error pad for the two packed projections. Never let a
    // rounding error put a wide aperture inside a narrower chart.
    const float3 u=f32(det.axes.p),v=f32(det.d);
    float x=product(p.u,u),y=product(p.v,u),o=product(p.o,u);
    float a=product(p.u,v),b=product(p.v,v),d=product(p.o,v);
    float lo=0.f,hi=0.f,z=fabsf(d),qmax=1.f;
    if(p.u.w<0.f){
        lo=fminf(0.f,fminf(x,y));hi=fmaxf(0.f,fmaxf(x,y));
        z=fmaxf(z,fmaxf(fabsf(d+a),fabsf(d+b)));
    }else if(p.u.w==0.f){
        hi=fabsf(x)+fabsf(y);lo=-hi;
        z+=fabsf(a)+fabsf(b);
    }else{
        for(int j=0;j<int(p.u.w)-1;++j){
            float2 q=p.xy[j];
            qmax=fmaxf(qmax,fmaxf(fabsf(q.x),fabsf(q.y)));
            float t=x*q.x+y*q.y;
            lo=fminf(lo,t);hi=fmaxf(hi,t);
            z=fmaxf(z,fabsf(d+a*q.x+b*q.y));
        }
    }
    lo+=o;hi+=o;
    float h=float(s.radius);
    float eps=4.e-6f*(h+phaseNorm(p.o)+qmax*(phaseNorm(p.u)+phaseNorm(p.v)));
    if(!(z+eps<h && lo>=-h && hi<=h))return 0;
    int i=min(s.bins-1,max(0,int((.5f+.25f*(lo+hi)/h)*s.bins)));
    float q=h*((2.f*i+1.f)/s.bins-1.f);
    return fmaxf(q-lo,hi-q)+eps<float(s.du)?i+1:0;
}
__global__ void phaseRoute(PhasePacket p,phasegrid::Band s){
    const int k=blockIdx.x,i=k>>5,lane=k&31;
    const int first=p.offsets[p.first+i],count=p.offsets[p.first+i+1]-first;
    auto ids=p.order+32*(first-p.source)+lane*count;
    auto ends=p.ends+(s.bins+2)*k;
    extern __shared__ unsigned char bin[];
    __shared__ int sizes[14];
    __shared__ Detector det;
    const int t=threadIdx.x;
    if(t<s.bins+2)sizes[t]=0;
    if(!t){
        double w;
        det=p.law.make(p.first+i,p.group,lane,s.ct,s.st,w);
    }
    __syncthreads();
    for(int j=t;j<count;j+=blockDim.x){
        int b=phaseBucket(p.in[first+j],det,s);
        bin[j]=static_cast<unsigned char>(b);
        atomicAdd(&sizes[b+1],1);
    }
    __syncthreads();
    if(!t){
        int groups=0;
        for(int j=1;j<=s.bins+1;++j){
            groups+=(j>1 && sizes[j]>0);
            sizes[j]+=sizes[j-1];
        }
        atomicAdd(p.stats,static_cast<unsigned long long>(count-sizes[1])*(s.m-s.r));
        atomicAdd(p.stats+1,static_cast<unsigned long long>(groups));
    }
    __syncthreads();
    if(t<s.bins+2)ends[t]=sizes[t];
    const int warp=t>>5,h=t&31;
    for(int b=warp;b<=s.bins;b+=blockDim.x/32){
        int write=sizes[b];
        if(write==sizes[b+1])continue;
        for(int j=0;j<count;j+=32){
            unsigned bits=__ballot_sync(0xffffffffu,j+h<count && bin[j+h]==b);
            if(bits&(1u<<h))ids[write+__popc(bits&((1u<<h)-1))]=static_cast<unsigned short>(j+h);
            write+=__popc(bits);
        }
    }
}
// Same projected current and <=64-term FP32 partial sums as integrate32.
// The only difference is the index into the already packed aperture array.
__device__ __forceinline__ Jones phaseSum(const Packed* pack,const unsigned short* id,
                                         int first,int last,const Detector& d){
    const float3 v=f32(d.d),u=f32(d.axes.p),w=f32(d.axes.s);
    Jones z{};
    while(first<last){
        const int stop=min(first+64,last);
        float4 x={},y={};
        for(;first<stop;++first){
            const auto& a=pack[id[first]];
            const auto iq=aperture32(a,v);
            float p=product(a.j[1],u)-product(a.j[0],w);
            float q=product(a.j[0],u)+product(a.j[1],w);
            x=accumulate(x,axpy(a.k[0],p,axpy(a.k[1],-q,{})),iq);
            y=accumulate(y,axpy(a.k[0],q,axpy(a.k[1],p,{})),iq);
        }
        z=z+Jones{{x.x,x.y},{x.z,x.w},{y.x,y.y},{y.z,y.w}};
    }
    return z;
}
__global__ void phaseSample(PhasePacket p,phasegrid::Band s){
    const int t=blockIdx.x*blockDim.x+threadIdx.x;
    const int full=(s.m+31)>>5,narrow=(s.r+31)>>5;
    const int width=full+narrow*s.bins;
    const int k=(t>>5)/width;
    if(k>=p.poses*32)return;
    const int node=(t>>5)%width;
    const int b=node<full?0:1+(node-full)/narrow;
    const int j=(t&31)+32*(node<full?node:(node-full)%narrow);
    if(j>=(b?s.r:s.m))return;
    const int i=p.first+(k>>5),lane=k&31;
    const int* ends=p.ends+(s.bins+2)*k;
    const int end=ends[b+1],begin=ends[b],start=p.offsets[i];
    Jones z{};
    if(begin<end){
        const int stride=p.offsets[i+1]-start;
        const double* g=p.table+s.child+2*j;
        double w;
        auto det=p.law.make(i,p.group,lane,b?g[0]:p.nodes[j].ct,b?g[1]:p.nodes[j].st,w);
        auto ids=p.order+32*(start-p.source)+lane*stride;
        z=phaseSum(p.in+start,ids,begin,end,det);
    }
    if(!b)p.out[(i*s.m+j)*32+lane]=z;
    else{
        const int idx=(b-1)*s.r+j;
        const double* a=p.table+s.down+2*idx;
        auto v=z*Z{a[0],a[1]};
        p.samples[k*s.bins*s.r+idx]={make_float4(v.a.r,v.a.i,v.b.r,v.b.i),make_float4(v.c.r,v.c.i,v.d.r,v.d.i)};
    }
}
__global__ void phaseRestore(PhasePacket p,phasegrid::Band s){
    const int t=blockIdx.x*blockDim.x+threadIdx.x;
    const int padded=(s.m+31)&~31,k=t/padded,j=t%padded;
    if(k>=p.poses*32 || j>=s.m)return;
    const int out=((p.first+(k>>5))*s.m+j)*32+(k&31);
    Jones total=p.out[out];
    const int* ends=p.ends+(s.bins+2)*k;
    for(int b=0;b<s.bins;++b){
        if(ends[b+1]==ends[b+2])continue;
        const auto* a=p.samples+(k*s.bins+b)*s.r;
        float4 x={},y={};
#pragma unroll 4
        for(int r=0;r<s.r;++r){
            float w=p.transfer[s.weights+s.m*r+j];
            auto v=a[r];
            x=axpy(v.x,w,x);
            y=axpy(v.y,w,y);
        }
        Jones z{{x.x,x.y},{x.z,x.w},{y.x,y.y},{y.z,y.w}};
        const double* ph=p.table+s.up+2*(b*s.m+j);
        total=total+z*Z{ph[0],ph[1]};
    }
    p.out[out]=total;
}

// Keep the scratch space bounded independently of the size of the
// incidence packet. One band is submitted at a time on the same stream
// as the parent. A band that cannot pay for sorting remains untouched.
struct PhaseExecution {
    Device& d;
    Buffer<unsigned short> order;
    Buffer<int> ends;
    Buffer<CarrierSample> samples;
    Buffer<float> transfer;
    Buffer<double> table;
    Buffer<unsigned long long> stats;
    std::vector<phasegrid::Band> bands;
    std::vector<arc::Range> blocks;
    int step=0,maxSize=0;
    long long base=0;
    explicit PhaseExecution(Device& device):d(device),order(d),ends(d),samples(d),transfer(d),table(d),stats(d){}
    bool prepare(const arc::Work& plan,const std::vector<int>& offsets,double kr){
        const int count=int(offsets.size())-1;
        if(!d.usePhaseGroups || offsets.back()<1024LL*count || count<4 || plan.widest<54)return false;
        for(int i=0;i<count;++i)maxSize=std::max(maxSize,offsets[i+1]-offsets[i]);
        if(maxSize>32768)return false;
        phasegrid::Table host;
        int width=0,keys=0;
        for(int i=0;i<int(plan.representatives.size());++i){
            // The sort and carrier transforms must amortise over the
            // remaining node count. A short arc stays on the direct path.
            const auto mark=host.data.size();
            phasegrid::Band b{};
            if(plan.node0[i+1]-plan.node0[i]>=54){
                b=host.make(plan.nodes,plan.node0[i],plan.node0[i+1],kr);
                if(5*b.r>3*b.m){host.data.resize(mark);b={};}
            }
            bands.push_back(b);
            width=std::max(width,b.r*b.bins);
            keys=std::max(keys,b.bins+2);
        }
        if(!width)return false;
        size_t cap=std::min(d.budget-d.reserved,size_t(128)<<20);
        size_t fixed=(size_t(1)<<20)+host.data.size()*(sizeof(double)+sizeof(float));
        size_t per=32*(maxSize*sizeof(unsigned short)+width*sizeof(CarrierSample)+keys*sizeof(int));
        if(fixed>=cap || per*4>cap-fixed)return false;
        step=std::min(count,int((cap-fixed)/per));
        // All capacity checks precede any kernel. No partial result is
        // handed to the ordinary path when the workspace is too small.
        order.resize(32*step*maxSize);
        ends.resize(32*step*keys);
        samples.resize(32*step*width);
        std::vector<float> h(host.data.begin(),host.data.end());
        transfer.resize(h.size());transfer.set(h.data());
        table.resize(host.data.size());table.set(host.data.data());
        stats.resize(2);stats.clear();
        for(auto g:plan.batches){
            int begin=g.start;
            for(int i=g.start;i<g.stop;++i)if(bands[i].valid()){
                if(begin<i)blocks.push_back({begin,i});
                blocks.push_back({i,i+1});begin=i+1;
            }
            if(begin<g.stop)blocks.push_back({begin,g.stop});
        }
        return true;
    }
    void submit(const FarField& far,const int* offsets,const arc::Node* nodes,
                MeridianLaw law,int group,Jones* field){
        const auto s=bands[group];
        const int n=int(far.begin.size())-1;
        for(int i=0;i<n;i+=step){
            const int count=std::min(n-i,step),rays=32*count;
            PhasePacket p{far.pack.p,offsets,nodes,table.p,law,group,i,count,far.begin[i],
                          order.p,ends.p,samples.p,transfer.p,field,stats.p};
            phaseRoute<<<rays,256,maxSize>>>(p,s);
            CUDA_OK(cudaGetLastError());
            const int warps=(((s.m+31)>>5)+s.bins*((s.r+31)>>5))*rays;
            phaseSample<<<(warps+3)/4,128>>>(p,s);
            CUDA_OK(cudaGetLastError());
            phaseRestore<<<(((s.m+31)>>5)*rays+3)/4,128>>>(p,s);
            CUDA_OK(cudaGetLastError());
        }
        base+=32LL*s.m*far.begin.back();
    }
    void record(){
        if(!base)return;
        unsigned long long v[2];
        stats.get(v,2);
        if(v[0]>static_cast<unsigned long long>(base))throw std::logic_error("phase count overflow");
        d.phaseBase+=base;
        d.phaseEvaluated+=base-static_cast<long long>(v[0]);
        d.phaseGroups+=static_cast<long long>(v[1]);
    }
};

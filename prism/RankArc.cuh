// Inserted by prepare.py into namespace eik after ApertureAverage.
// Each pair (incidence, detector azimuth) owns the same four complex amplitudes
// on all nodes of one meridian. Keep their coherent sum in FP64, as in the
// direct projected path. Conversion to Stokes happens only at requested angles.
struct MeridianLaw {
    const Rotation* rot;
    const Light* lights;
    const double2* phi;
    const BeamLobes* lobes;
    int groups;
    const double3* cached=nullptr;
    __device__ __forceinline__ double3 draw(int pose,int group,int p)const{
        if(cached)return cached[(pose*groups+group)*32+p];
        const auto& a=rot[pose];
        double c=phi[p].x*a.c-phi[p].y*a.s;
        double s=phi[p].y*a.c+phi[p].x*a.s;
        double weight=1.;
        if(lobes){
            const auto& g=lobes[pose*groups+group];
            weight=g.draw(g.offset+double(p)/32.,c,s);
        }
        return make_double3(c,s,weight);
    }
    __device__ __forceinline__ Detector make(int pose,int group,int p,double ct,double st,double& weight)const {
        const double3 chart=draw(pose,group,p);
        weight=chart.z;
        const double c=chart.x,s=chart.y;
        const auto& l=lights[pose];
        Vec x=l.axes.p*c+l.axes.s*s,y=l.axes.s*c-l.axes.p*s;
        return {l.d*ct+x*st,{x*ct-l.d*st,y},c,s};
    }
};
#include "mbs_phase_device.cuh"
struct MeridianCharts {
    MeridianLaw law;
    double3* result;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        result[i]=law.draw((i>>5)/law.groups,(i>>5)%law.groups,i&31);
#else
        (void)i;
#endif
    }
};
struct MeridianDetectors {
    MeridianLaw law;
    const arc::Node* nodes;
    Detector* det;
    int width;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        int j=i>>5,u=j/width;
        const auto& r=nodes[j%width];
        double weight;
        det[i]=law.make(u,r.group,i&31,r.ct,r.st,weight);
#else
        (void)i;
#endif
    }
};
struct MeridianEvaluate {
    MeridianLaw law;
    const arc::Node* nodes;
    const Packed* pack;
    const int* offsets;
    Jones* field;
    int width;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        int j=i>>5,u=j/width;
        const auto& r=nodes[j%width];
        double w;
        Detector det=law.make(u,r.group,i&31,r.ct,r.st,w);
        Jones z{};
        int end=offsets[u+1];
        for(int p=offsets[u];p<end;p+=64)
            z=z+integrate32<true>(pack,p,min(p+64,end),det);
        field[i]=z;
#else
        (void)i;
#endif
    }
};
// Necessary support conditions for a coherent pair control. A whole
// meridian shares (d,x) and q = A(theta)*d + B(theta)*x. Bound all
// candidates independently, even when charts enter or leave a list.
struct AngularStrip {float4 a,b;};
struct PrepareStrips {
    const View* views;
    const arc::Target* rows;
    const int* offsets;
    AngularStrip* strips;
    int count;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        int g=i/count,j=i%count;
        double low=1.e30,high=-1.e30;
        Vec d{},x{};
        bool have=false;
        for(int p=offsets[g];p<offsets[g+1];++p){
            const auto& v=views[rows[p].row];
            const auto& c=v.cv;
            if(j>=c.chartCount || c.gain<=0.)continue;
            const auto& ch=c.charts[j];
            const bool ring=ch.turn || ch.oblique>0.;
            Vec axis=(!ch.turn && ring)?ch.v:ch.n;
            double radius=ring?4.*pi/fabs(ch.turn?ch.sx:ch.sy):0.;
            Vec l=axis*((v.ct-1.)*c.inverseChord),m=axis*(v.st*c.inverseChord);
            if(!have){d=l;x=m;have=true;}
            Vec h=d-l,y=x-m;
            const double pad=2.*(fabs(h.x)+fabs(h.y)+fabs(h.z)+fabs(y.x)+fabs(y.y)+fabs(y.z))+
                      2.e-5+1.e-12*fabs(c.inverseChord);
            low=fmin(low,(ring?-radius:ch.bound-1.e-10)-pad);
            high=fmax(high,(ring?radius:1.e30)+pad);
        }
        strips[i]={vec4(d,low),vec4(x,high)};
#else
        (void)i;
#endif
    }
};
using StripMask=unsigned long long;
struct MarkStrips {
    MeridianLaw law;
    const AngularStrip* strips;
    int count;
    StripMask* masks;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        const int u=(i>>5)/law.groups,g=(i>>5)%law.groups;
        const auto& sun=law.lights[u];
        const auto chart=law.draw(u,g,i&31);
        float3 d=f32(sun.d),x=f32(sun.axes.p*chart.x+sun.axes.s*chart.y);
        StripMask bits=0;
        for(int h=0;h<count;++h){
            const auto& slot=strips[g*count+h];
            float test=product(slot.a,d)+product(slot.b,x);
            if(!(test<slot.a.w || test>slot.b.w))bits|=1ULL<<h;
        }
        masks[i]=bits;
#else
        (void)i;
#endif
    }
};
struct ActiveStrips {
    Buffer<AngularStrip> bands;
    Buffer<int> offsets;
    Buffer<StripMask> masks;
    explicit ActiveStrips(Device& d):bands(d),offsets(d),masks(d){}
    void prepare(Device& dev,const arc::Work& work,int poses,const std::vector<View>& all,
                 const arc::Target* rows,const View* views,MeridianLaw law){
        int count=0;
        for(const auto& v:all){
            const auto& cv=v.cv;
            if(cv.chartCount>64 || cv.chartCount<0)return;
            if(cv.gain>0. && (cv.mean!=0. || cv.echo.bins || cv.echo.turns || cv.echo.polar ||
                    !(cv.inverseChord>0. && std::isfinite(cv.inverseChord))))return;
            count=std::max(count,cv.chartCount);
        }
        if(!count)return;
        const int n=law.groups;
        const size_t k=size_t(n)*poses*32;
        size_t extra=size_t(count)*n*sizeof(AngularStrip)+k*sizeof(StripMask)+sizeof(int)*(n+1);
        if(extra>std::min(dev.budget-dev.reserved,size_t(48)<<20))return;
        bands.resize(count*n);masks.resize(k);offsets.resize(n+1);offsets.set(work.row0.data());
        dev.run(count*n,PrepareStrips{views,rows,offsets.p,bands.p,count});
        dev.run(masks.size,MarkStrips{law,bands.p,count,masks.p});
    }
};
__device__ __forceinline__ void applyStrips(const MirrorControl& cv,Mueller& m,Vec d,Vec s,StripMask bits){
    Vec q=(s-d)*cv.inverseChord,p=d+q*(.5/cv.inverseChord);
    constexpr int col[8]={0,1,4,5,10,11,14,15};
    while(bits){
        int j=__ffsll(bits)-1;
        if(j>=cv.chartCount)break;
        bits&=bits-1;
        Jones z,alt;double w,r=0.;
        if(!cv.charts[j].sample(q,p,cv.onFacets,z,w,alt,r))continue;
        if(r>0.){
            auto second=Mueller::from(alt);
#pragma unroll
            for(int i=0;i<8;i++)m.m[col[i]]-=r*second.m[col[i]];
        }
        auto first=Mueller::from(z);
#pragma unroll
        for(int i=0;i<8;i++)m.m[col[i]]-=w*first.m[col[i]];
    }
}
__device__ __noinline__ void ordinaryStrip(const MirrorControl* cv,Mueller& m,Vec d,Vec s){
    cv->remove(m,d,s);
}


template<bool mirror>
struct MeridianReduce {
    MeridianLaw law;
    const View* all;
    const arc::Target* rows;
    const float* coeff;
    const Jones* field;
    Mueller* out;
    int width,nt,base,nout;
    double scale;
    const StripMask* masks;
    __device__ __forceinline__ void emit(const arc::Target& r,int u,int lane,Jones z)const{
        const auto& g=all[r.row];
        const auto chart=law.draw(u,r.group,lane);
        const double weight=chart.z;
        auto m=stokes32<mirror>(z,chart.x,chart.y);
        if(g.cv.gain>0.){
            const auto& l=law.lights[u];
            const Vec x=l.axes.p*chart.x+l.axes.s*chart.y;
            if(masks){
                StripMask bits=masks[(u*law.groups+r.group)*32+lane];
                if(bits)applyStrips(g.cv,m,l.d,l.d*g.ct+x*g.st,bits);
            }else ordinaryStrip(&g.cv,m,l.d,l.d*g.ct+x*g.st);
        }
        constexpr int col[16]={0,1,4,5,10,11,14,15,2,3,6,7,8,9,12,13};
        constexpr int terms=mirror?8:16;
        double v[terms];
#pragma unroll
        for(int h=0;h<terms;++h)v[h]=m.m[col[h]]*weight;
        finishWarp<mirror>(v,lane,law.rot[u],g,out,nout,32,scale);
    }
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        int j=i>>5,u=j/nt,lane=i&31;
        const auto& r=rows[j%nt];
        const Jones* values=field+(u*width+r.first-base)*32+lane;
        Jones z{};
        for(int q=0;q<r.count;++q){
            Jones a=values[q*32];double w=coeff[r.coeff+q];
            z.a=z.a+a.a*w;z.b=z.b+a.b*w;
            z.c=z.c+a.c*w;z.d=z.d+a.d*w;
        }
        emit(r,u,lane,z);
#else
        (void)i;
#endif
    }
};
// Adjacent outputs use a common set of field samples. Pack only
// completed complex fields. Suffix tiles still add to the FP64 parent.
struct AlignField {
    float4 x,y;
    __device__ static __forceinline__ AlignField cast(Jones v){
        return {make_float4(v.a.r,v.a.i,v.b.r,v.b.i),make_float4(v.c.r,v.c.i,v.d.r,v.d.i)};
    }
    __device__ __forceinline__ void add(AlignField v,float w){
        x=axpy(v.x,w,x);
        y=axpy(v.y,w,y);
    }
    __device__ __forceinline__ Jones full()const{
        return {{x.x,x.y},{x.z,x.w},{y.x,y.y},{y.z,y.w}};
    }
};
struct AlignPack {
    const Jones* field;
    AlignField* small;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        small[i]=AlignField::cast(field[i]);
#else
        (void)i;
#endif
    }
};
template<bool mirror>
struct MeridianShared {
    MeridianReduce<mirror> reduce;
    const arc::Quartet* chunks;
    int total;
    const AlignField* small;
    EHD void operator()(int i)const{
#ifdef __CUDA_ARCH__
        const int j=i>>5,u=j/total,lane=i&31;
        const auto& c=chunks[j%total];
        const auto& r=reduce.rows[c.index];
        const int base=(u*reduce.width+r.first-reduce.base)*32+lane;
        AlignField z[4]{};
        const float* w0=reduce.coeff+r.coeff;
        const float* w1=c.size>1?w0+r.count:w0;
        const float* w2=c.size>2?w1+r.count:w1;
        const float* w3=c.size>3?w2+r.count:w2;
#pragma unroll 2
        for(int q=0;q<r.count;++q){
            const int a=base+q*32;
            const auto v=small?small[a]:AlignField::cast(reduce.field[a]);
            z[0].add(v,w0[q]);
            z[1].add(v,w1[q]);
            z[2].add(v,w2[q]);
            z[3].add(v,w3[q]);
        }
#pragma unroll
        for(int t=0;t<4;++t)
            if(t<c.size)reduce.emit(reduce.rows[c.index+t],u,lane,z[t].full());
#else
        (void)i;
#endif
    }
};
inline bool meridianBatch(Device& dev,FarField& far,const Light* sun,const std::vector<Rotation>& rot,
        const std::vector<View>& views,int nout,double kH,double units,Mueller* out,const double2* phi,
        bool mirror,bool guided,FarField* suffix,Mueller* deeper,std::vector<View>& fallback,arc::Cache& cache){
    const int count=int(rot.size()),nt=int(views.size());
    if(count<=0 || nt<18 || count>INT_MAX/32/nt || dev.arcRadius<=0.)return false;
    if(suffix && (!deeper || !suffix->apertures || !suffix->tiles.size))return false;
    const bool tiled=deeper || far.begin.back()>count*256LL;
    const size_t packBytes=sizeof(Packed)*(size_t(std::max(0,far.src.size-far.pack.size))+
                   (suffix?size_t(std::max(0,suffix->src.size-suffix->pack.size)):0));
    if(dev.reserved>=dev.budget)return false;
    const size_t room=dev.budget-dev.reserved;
    const size_t initial=packBytes+size_t(nt)*(sizeof(View)+sizeof(arc::Target)+sizeof(arc::Node)+
                  sizeof(arc::Quartet)+sizeof(double)*128)+size_t(count)*(sizeof(Rotation)+sizeof(int)+
                  (guided?sizeof(BeamLobes)*(1+nt/18):0))+(size_t(8)<<20);
    if(initial>=room)return false;
    int cap=int(std::min<size_t>((room-initial)/(32*count*(sizeof(Jones)+(tiled?sizeof(Detector):0))),
                      (1<<22)/(32*count)));
    if(tiled){
        int tiles=std::max(far.tiles.size,suffix?suffix->tiles.size:0);
        if(!tiles)return false;
        cap=std::min(cap,INT_MAX/32/tiles);
    }
    const auto& p=cache.get(views,kH*dev.arcRadius,guided,cap);
    if(p.targets.empty())return false;
    for(int j:p.fallback)fallback.push_back(views[j]);
    int groups=int(p.representatives.size()),total=int(p.nodes.size());
    std::vector<View> reps;
    for(int r:p.representatives)reps.push_back(views[r]);
    const auto& row0=p.row0;
    const auto& node0=p.node0;
    far.preparePacked(kH);
    if(suffix)suffix->preparePacked(kH);
    Buffer<Rotation> poses(dev,count); poses.set(rot.data());
    Buffer<View> angles(dev,nt);angles.set(views.data());
    Buffer<int> offsets(dev,count+1);offsets.set(far.begin.data());
    Buffer<arc::Node> nodes(dev,total);nodes.set(p.nodes.data());
    Buffer<arc::Target> rows(dev,p.targets.size());rows.set(p.targets.data());
    const bool share=p.quads.size()*2<=p.targets.size();
    Buffer<arc::Quartet> chunks(dev,share?p.quads.size():0);
    if(share)chunks.set(p.quads.data());
    std::vector<float> narrow(p.coeff.begin(),p.coeff.end());
    Buffer<float> coeff(dev,p.coeff.size());coeff.set(narrow.data());
    Buffer<View> lawViews(dev,guided?groups:0);
    Buffer<BeamLobes> lobes(dev,guided?count*groups:0);
    if(guided){
        lawViews.set(reps.data());
        dev.run(count*groups,BuildBeams{far.pack.p,offsets.p,lawViews.p,poses.p,sun,groups,lobes.p});
    }
    Buffer<Jones> field(dev,size_t(p.widest)*32*count);
    Buffer<Detector> det(dev,tiled?field.size:0);
    MeridianLaw law{poses.p,sun,phi,lobes.p,groups};
    // A guide belongs to an illumination and a meridian. All
    // interpolation and depth levels see the exact same double PDF.
    Buffer<double3> charts(dev);
    if(guided && size_t(count)*groups*32*sizeof(double3)<=
                std::min(dev.budget-dev.reserved,size_t(64)<<20)){
        charts.resize(count*groups*32);
        dev.run(charts.size,MeridianCharts{law,charts.p});
        law.cached=charts.p;
    }
    ActiveStrips strips(dev);
    strips.prepare(dev,p,count,views,rows.p,angles.p,law);
    const double scale=kH*kH/(4.*pi)*units;
    Buffer<AlignField> packed(dev);
    if(share && size_t(field.size)*sizeof(AlignField)<=
                     std::min(dev.budget-dev.reserved,size_t(128)<<20))
        packed.resize(field.size);
    PhaseExecution reduced(dev);
    const bool phase=reduced.prepare(p,far.begin,kH*dev.arcRadius);
    for(auto g:phase?reduced.blocks:p.batches){
        int base=node0[g.start],first=row0[g.start];
        int width=node0[g.stop]-base,n=row0[g.stop]-first;
        const bool grouped=phase && reduced.bands[g.start].valid();
        if(tiled && (!grouped || suffix))
            dev.run(count*width*32,MeridianDetectors{law,nodes.p+base,det.p,width});
        if(grouped){
            reduced.submit(far,offsets.p,nodes.p+base,law,g.start,field.p);
        }else if(tiled){
            if(far.clearResult)field.clear();
            projectedField(dev,far.tiles.size,Mixed<true>{far.pack.p,far.tiles.p,det.p,field.p,width*32,width*32});
        }else{
            dev.run(count*width*32,MeridianEvaluate{law,nodes.p+base,far.pack.p,offsets.p,field.p,width});
        }
        auto submit=[&](auto m, Mueller* destination){
            constexpr bool isMirror=decltype(m)::value;
            MeridianReduce<isMirror> stage{law,angles.p,rows.p,coeff.p,field.p,destination,
                                        width,n,base,nout,scale*scale/32.,strips.masks.p};
            const int begin=p.quad0[g.start],size=p.quad0[g.stop]-begin;
            if(share && size*2<=n){
                if(packed.p)dev.run(count*width*32,AlignPack{field.p,packed.p});
                dev.run(count*size*32,MeridianShared<isMirror>{stage,chunks.p+begin,size,packed.p});
            }else{
                stage.rows+=first;
                dev.run(count*n*32,stage);
            }
        };
        auto reduce=[&](Mueller* target){
            if(mirror)submit(std::true_type{},target);else submit(std::false_type{},target);
        };
        reduce(out);
        if(deeper){
            // Exactly the same azimuth, nodes and prefix for the n:n_ref
            // comparison. Suffix tiles are additive in the complex field.
            if(suffix)projectedField(dev,suffix->tiles.size,Mixed<true>{
                suffix->pack.p,suffix->tiles.p,det.p,field.p,width*32,width*32});
            reduce(deeper);
        }
    }
    dev.sync();
    reduced.record();
    dev.arcTargets+=static_cast<long long>(p.targets.size())*count*32;
    dev.arcNodes+=static_cast<long long>(total)*count*32;
    dev.windowTargets+=static_cast<long long>(p.windowRows)*count*32;
    dev.windowNodes+=static_cast<long long>(p.windowNodes)*count*32;
    dev.pivotTargets+=static_cast<long long>(p.pivotRows)*count*32;
    dev.pivotNodes+=static_cast<long long>(p.pivotNodes)*count*32;
    return true;
}

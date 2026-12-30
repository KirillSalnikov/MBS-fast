// CPU control for a coherent solid prism. The pilot alone comes from the
// pinned FEM headers. No projected model replaces any physical MBS term.
#include "PrismPairControl.h"
#include "cuda/PrismPairs.h"
#include "math/PrismHaar.h"
#include "../third_party/fem_pairs/pair_average.hpp"
#include <exception>
#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <list>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <cmath>

namespace PrismPairControl {
namespace {
using namespace eik;
using Clock=std::chrono::steady_clock;
constexpr int pilotDepth=6;
constexpr double pilotTau=1e-7, pilotFloor=8.e-4;
constexpr std::size_t cacheLimit=96u<<20, tileLimit=12u<<20;
constexpr int active[8]={0,1,4,5,10,11,14,15};

double smooth(double t) {
    t=std::max(0.,std::min(t,1.));
    return t*t*(3.-2.*t);
}
// The band uses kD and theta, so neither the active grid nor the Monte
// Carlo sample determines the strength of the control. At 180 degrees
// the bisector degenerates; do not perturb the incidence-only estimator.
double taper(const Work& w,double theta) {
    const double kD=w.kH*w.aspect, half=std::sin(theta*.5);
    const double width=half*std::min(w.kH,kD*.5);
    if(width<=4.*pi/.3 || theta>=pi)return 0.;
    const double edge=smooth((width-4.*pi/.3)/(pi/.3));
    const double pole=PrismHaar::Band{std::max(kD,20./(6.*pi/180.))}.weight(theta);
    return edge*(1.-pole);
}

// A compact, immutable representation of an angle's reference calculation.
// Only actual echo entries are kept. Decompression copies doubles exactly.
struct Row {
    std::vector<unsigned char> sizes;
    std::vector<Echo> amplitudes;
    Mueller expectation{};
    std::size_t bytes() const {
        return sizeof(Row)+sizes.capacity()+amplitudes.capacity()*sizeof(Echo)+256;
    }
    void expand(Packet *p) const {
        const Echo* next=amplitudes.data();
        for(unsigned char n:sizes) {
            p->n=n;
            if(n){std::copy_n(next,n,p->entries);next+=n;}
            ++p;
        }
    }
};
using RowPtr=std::shared_ptr<const Row>;
// Each persistent worker owns this cache. Clear on any change to the
// physical or sampling constants; seed, phi, n and cutoff never enter the
// auxiliary trace. Its antiderivative must remain identical on both legs.
struct RowCache {
    double kH=0.,aspect=0.,index=0.;
    int bins=0;
    std::size_t bytes=0;
    using Order=std::list<double>;
    Order order;
    std::map<double,std::pair<RowPtr,Order::iterator>> stored;
    void select(const Work& w) {
        if(w.kH==kH && w.aspect==aspect && w.refractiveIndex==index && w.bins==bins)return;
        stored.clear();order.clear();bytes=0;
        kH=w.kH;aspect=w.aspect;index=w.refractiveIndex;bins=w.bins;
    }
    RowPtr get(double key) {
        auto it=stored.find(key);
        if(it==stored.end())return {};
        order.splice(order.begin(),order,it->second.second);
        return it->second.first;
    }
    void put(double key,const RowPtr& r) {
        if(stored.count(key)||r->bytes()>cacheLimit)return;
        while(!order.empty() && bytes+r->bytes()>cacheLimit){
            auto it=stored.find(order.back());bytes-=it->second.first->bytes();
            stored.erase(it);order.pop_back();
        }
        order.push_front(key);stored.emplace(key,std::make_pair(r,order.begin()));bytes+=r->bytes();
    }
};
struct Plan {
    int index;
    double theta, amount, ct,st;
    RingTable tab;
    RowPtr row;
    std::size_t count() const{return tab.bins+tab.caps+tab.turns;}
};
Plan prepare(const Work& w,int index,double theta,double amount) {
    const int bins=w.bins;
    const double kh=w.kH,h=std::sin(theta*.5),cw=kh*w.aspect*.5,cs=std::cos(theta*.5);
    RingTable tab{bins,cw*h,kh*h,.5/h,nullptr,std::max(bins/3,8)};
    if(theta>=2.*pi/3.){
        tab.turns=bins;tab.kW=cw;tab.ic=.5/cs;tab.limitY=std::min(4.*pi,.36*cw*cs);
    }
    return {index,theta,amount,std::cos(theta),std::sin(theta),tab,{}};
}
RowPtr build(const Work& w,const Shape& shape,Plan& p,Packet* packets,Device& host,Buffer<Mode>& modes){
    // The upstream pilot traces in degrees. Restore an exact integer
    // lost in the deg->rad->deg round trip (e.g. 150 becomes 150+1ulp).
    // Only the auxiliary geometry is affected. A grazing auxiliary ray
    // can otherwise select a different clipping branch at that boundary.
    const double input=p.theta*180./pi;
    const double integer=std::round(input);
    const double degree=std::abs(integer-input)<=4.*std::numeric_limits<double>::epsilon()*input
                        ?integer:input;
    auto trace=[&](int offset,pairs::Family family,int n){
        if(n)pairs::trace(packets+offset,family,degree,n,shape,w.aspect*.5,
                         w.kH,pilotDepth,pilotTau,pilotFloor,pilotFloor,host,modes);
    };
    auto& t=p.tab;
    trace(0,pairs::Family::Wall,t.bins);
    trace(t.bins,pairs::Family::Cap,t.caps);
    trace(t.bins+t.caps,pairs::Family::Turn,t.turns);
    auto row=std::make_shared<Row>();
    row->expectation=pairs::PairMean::ring(t);
    for(double value:row->expectation.m)if(!std::isfinite(value))
        throw std::runtime_error("nonfinite prism pair integral");
    std::size_t total=0;
    row->sizes.reserve(p.count());
    for(std::size_t j=0;j<p.count();++j){
        row->sizes.push_back(static_cast<unsigned char>(packets[j].n));
        total+=packets[j].n;
    }
    row->amplitudes.reserve(total);
    for(std::size_t j=0;j<p.count();++j)
        row->amplitudes.insert(row->amplitudes.end(),packets[j].entries,packets[j].entries+packets[j].n);
    return row;
}
void cell(const Work& w,const Plan& plan,const std::vector<Sample>& nodes,
          const std::vector<int>& ends,int p,double cp,double sp,double scale2,const Sum* sums,std::size_t stride,const Sink& sink){
    // The azimuth mapping rotates the detector, not the body. Map the
    // sampled direction to the same body frame used to build the pilot.
    const double phase=double(p)/w.phi;
    const double c2=cp*cp-sp*sp,s2=2.*cp*sp;
    int first=0;
    for(std::size_t part=0;part<ends.size();++part){
        const int stop=ends[part];
        Sum sampled{};
        if(sums)sampled=sums[part*stride];
        else{
            const Detector detector{plan.tab,plan.ct,plan.st};
            for(int i=first;i<stop;++i)sampled.observe(nodes[i],detector,phase,cp,sp);
        }
        Mueller value{};
        // Integral of C is added with segment_length/N, independently of
        // the realized sum of importance weights. A prefix is normalized
        // later by the usual N/length multiplier of the native writer.
        const double mass=double(stop-first)/w.population;
        for(int k=0;k<8;++k){
            const int j=active[k];
            value.m[j]=scale2*plan.amount*(mass*plan.row->expectation.m[j]-sampled.x[k]);
        }
        // Undo the subsequent M*L(-phi_grid) in HandlerPOTotal.
        for(int j=0;j<16;j+=4){
            const double a=value.m[j+1],b=value.m[j+2];
            value.m[j+1]=c2*a-s2*b;value.m[j+2]=s2*a+c2*b;
        }
        sink(int(part),p,plan.index,value.m);
        first=stop;
    }
}
} // namespace

Stats Apply(const Work& w,const std::vector<Pose>& poses,const std::vector<int>& ends,
            const std::vector<double>& theta,const Sink& sink){
    if(w.bins<8 || w.bins>512 || w.phi<1 || w.threads<1 || w.population<1 ||
       !(w.kH>0. && w.aspect>0. && w.wavelength>0. && w.refractiveIndex>1.) ||
       poses.size()>std::size_t(w.population) || ends.empty() || ends.back()!=int(poses.size()))
        throw std::invalid_argument("invalid coherent prism pair request");
    int first=0;
    for(int end:ends){
        if(end<=first)throw std::invalid_argument("invalid prism pair prefix interval");
        first=end;
    }
    Stats stats;
    const int threads=std::min(32,w.threads);
    const double scale=w.kH*w.kH/(4.*pi)*w.wavelength/(2.*pi);
    thread_local RowCache cache;
    cache.select(w);
    const Shape shape(w.refractiveIndex,w.aspect,0.,true);
    std::vector<Sample> nodes;
    nodes.reserve(poses.size());
    for(const Pose& o:poses){
        auto f=PrismAzimuth::Frame::make(o.alpha,o.beta,w.kH,w.kH*w.aspect,w.refractiveIndex);
        nodes.push_back({Light(o.beta,o.gamma),f,std::cos(o.alpha),std::sin(o.alpha),o.weight});
    }
    std::vector<double> cp(w.phi),sp(w.phi);
    for(int i=0;i<w.phi;++i){cp[i]=std::cos(2.*pi*i/w.phi);sp[i]=std::sin(2.*pi*i/w.phi);}
    const int stride=2*w.bins+std::max(8,w.bins/3);
    const int tile=std::max(1,int(tileLimit/(sizeof(Packet)*stride)));
    std::size_t start=0;
    while(start<theta.size()) {
        auto begin=Clock::now();
        std::vector<Plan> plans;plans.reserve(tile);
        std::size_t cells=0;
        while(start<theta.size()&&int(plans.size())<tile){
            const int index=int(start++);
            const double strength=taper(w,theta[index]);
            if(!(strength>0.))continue;
            plans.push_back(prepare(w,index,theta[index],strength));
            Plan& plan=plans.back();cells+=plan.count();plan.row=cache.get(plan.theta);
            if(plan.row)++stats.cached;
        }
        if(plans.empty())break;
        stats.active+=plans.size();
        std::vector<Packet> packets(cells);
        std::vector<Packet*> ptrs;
        cells=0;
        for(Plan& plan:plans){
            ptrs.push_back(packets.data()+cells);plan.tab.packets=ptrs.back();cells+=plan.count();
        }
        std::exception_ptr error;
        #pragma omp parallel num_threads(threads)
        {
            Device host(true);Buffer<Mode> data(host);
            #pragma omp for schedule(dynamic)
            for(int j=0;j<int(plans.size());++j)try {
                Plan& plan=plans[j];
                if(plan.row)plan.row->expand(ptrs[j]);
                else plan.row=build(w,shape,plan,ptrs[j],host,data);
            } catch(...){
                #pragma omp critical(prism_pair_error)
                { if(!error)error=std::current_exception(); }
            }
        }
        if(error)std::rethrow_exception(error);
        for(const auto& plan:plans)cache.put(plan.theta,plan.row);
        stats.setup+=std::chrono::duration<double>(Clock::now()-begin).count();
        begin=Clock::now();
        const std::size_t stride=plans.size()*w.phi;
        std::vector<Sum> sums;
#ifdef USE_CUDA
        // Avoid staging a table to service a handful of samples. A failed
        // capacity check returns to the host before touching the destination.
        if(w.cuda && double(stride)*nodes.size()>=131072.){
            std::vector<Detector> rows;
            rows.reserve(plans.size());
            for(const auto& plan:plans)rows.push_back({plan.tab,plan.ct,plan.st});
            if(GpuMoments(nodes,ends,rows,packets,cp,sp,sums))
                stats.gpuRows+=plans.size();
        }
#endif
        #pragma omp parallel for num_threads(threads) schedule(static) if(sums.empty()||stride>8192)
        for(long long i=0;i<(long long)stride;++i){
            const int p=int(i%w.phi);
            cell(w,plans[i/w.phi],nodes,ends,p,cp[p],sp[p],scale*scale,
                 sums.empty()?nullptr:&sums[i],stride,sink);
        }
        stats.evaluate+=std::chrono::duration<double>(Clock::now()-begin).count();
    }
    stats.residentBytes=cache.bytes;
    return stats;
}
}

#include "Transport.h"
#include "multilevel.hpp"

// Reuse the same quadrature, trace, panel diffraction and pair tables as the
// pinned FEM CLI. The fourth term is a paired depth audit and is not added
// to the published estimate. There is no independent subtraction of two means.
namespace eik {
struct MbsAccess {
    static const std::vector<Record>& rows(const Integrator& a) { return a.rows; }
    static std::vector<Record>& rows(Integrator& a) { return a.rows; }
    static void fill(Integrator& a, int level, const std::vector<Counts>& target) {
        a.fill(level,target);
    }
    static void join(Integrator& a,const std::vector<Counts>& target){
        a.fill(3,target,true);
    }
    static double variation(const Integrator& a, int i, int level, const Precision& e) {
        return a.variation(a.rows.at(i),level,e);
    }
};
}
namespace mbsprism {
namespace {
std::string number(double v) {
    std::ostringstream s;
    s<<std::setprecision(17)<<v;
    return s.str();
}
eik::Config configure(const Model& m, const std::vector<double>& theta) {
    if (!(m.im>=0. && m.im<=.0005)) throw std::invalid_argument("unsupported extinction index");
    if (m.extra!=m.depth+2 || m.middle>m.depth || m.low>m.middle || m.low<1 ||
        theta.empty() || theta.size()>2048) throw std::invalid_argument("invalid depth ladder or tile");
    std::vector<std::string> flags{
        "mbs_prism_fem","--backend",m.cpu?"cpu":"cuda","--caps","whole",
        "--particle","1",number(m.H),number(m.D),"--ri",number(m.re),"0",
        "--wavelength-um",number(m.lambda),"--trace-cutoff-jones",number(m.tau),
        "--depth",number(m.depth),"--precision",m.mixed?"mixed":"double",
        "--sampling",theta.back()>=175.?"cone":"prism","--phi-points",number(m.phi),"--seed",number(m.seed),
        "--fullauto","--allocation","individual","--lattice","extended",
        "--rtol",number(m.target),"--max-orientations",number(m.cap),"--fast",
        "--low-depth",number(m.low),"--mid-depth",number(m.middle),
        "--min-flux","0","--min-aperture","0"};
    if (m.bins) flags.insert(flags.end(), {"--pair-control",number(m.bins),"--pair-depth",number(m.low)});
    std::vector<char*> argv;
    for (auto& f: flags) argv.push_back(f.data());
    eik::Config c(int(flags.size()),argv.data());
    if (!c.prismFocus || c.coneFocus!=(theta.back()>=175.) || !c.three || !c.wholeCaps || !c.projected || c.automatic ||
        c.minFlux || c.minAperture || !c.domain.mirror || c.sizes.size()!=1)
        throw std::runtime_error("unexpected FEM sampling policy");
    // Analytical pair means are computed in a real reference medium.
    // The full sample and every multilevel difference use the complex
    // Fresnel coefficients and geometric loss. All levels share one PDF.
    if(m.im>0.)c.tirCycles=0;
    c.theta=theta;
    c.restore=true;
    c.minRestored=128;
    return c;
}
class Engine final : public Transport {
    eik::Config c;
    eik::Shape shape;
    eik::Device d;
    eik::Buffer<eik::Shape> body;
    eik::Transport stats{};
    eik::Times times{};
    std::unique_ptr<eik::Integrator> integrator;
    bool joint=false;
    long long joined=0;
    void high(const std::vector<eik::Counts>& t,bool audit) {
        if(joint && audit){
            // Pair only equal prefixes. Differences left over from an earlier
            // unequal extension use the saved prefix in the regular path.
            auto target=t;
            const auto& rows=eik::MbsAccess::rows(*integrator);
            long long shared=0;
            for(size_t i=0;i<rows.size();++i){
                auto& n=target[i].restored;
                int first=rows[i].count(3);
                if(first!=rows[i].count(2))n=0;
                else if(n>first)shared+=8ll*(n-first);
            }
            if(shared>0){
                eik::MbsAccess::join(*integrator,target);
                joined+=shared;
            }
        }
        eik::MbsAccess::fill(*integrator,2,t);
        if(audit)eik::MbsAccess::fill(*integrator,3,t);
    }
  public:
    Engine(const Model& m,const std::vector<double>& x):
        c(configure(m,x)),shape(c.n,c.diameter,c.mu,c.wholeCaps),d(c.cpu),body(d,1) {
        // The CPU reference for the analytic pair integral is lossless.
        // Only the transported modes use the physical, absorbing material.
        eik::Shape sample=shape;
        sample.kappa=m.im;
        sample.extinction=m.im*c.sizes.at(0)/sample.req;
        body.set(&sample);
        if (!d.cpu) d.budget=std::min(d.budget,size_t(2800)<<20);
        integrator.reset(new eik::Integrator(c,d,shape,body.p,stats,times,c.cpu?1:128));
        auto& levels=integrator->levels;
        levels[3].depth=m.extra;
        // Beyond order 29, an orbit-reduced walk can visit several orders
        // inside one launch. There is no single prefix in that case.
        joint=m.joint && !c.cpu && (m.extra<30 || c.tirCycles==0);
        // Very deep unscreened trajectories have a much wider live front.
        // Reduce the incidence batch, never the number of trajectories.
        if (!c.cpu) {
            for (int i=2;i<4;i++) {
                int n=levels[i].depth;
                // Only the independent probe sets bins to zero. At its
                // explicit 1e-7 power threshold the incidence frontier is
                // much smaller. Leave unscreened fullauto batches alone.
                const bool boundedProbe=m.bins==0 && m.tau==1.e-7 && n<=192;
                const int limit=boundedProbe ? 128 : (n>=28?16:n>=24?32:n>=20?64:n>=16?128:256);
                levels[i].batch=std::min(levels[i].batch,limit);
            }
        }
        if (levels[2].flux || levels[3].flux || levels[2].aperture || levels[3].aperture)
            throw std::runtime_error("the fine transports must be unscreened");
    }
    void fill(const std::vector<Counts>& goals)override {
        if(goals.size()!=c.theta.size())throw std::invalid_argument("missing row targets");
        std::vector<eik::Counts> t;
        size_t k=0;
        for (auto& n: goals) {
            for(int j=0;j<4;++j)
                if(!eik::powerOfTwo(n[j]) || n[j]<128 || n[j]>c.maxSamples ||
                   n[j]<eik::MbsAccess::rows(*integrator)[k].count(j) || (j && n[j]>n[j-1]))
                    throw std::invalid_argument("invalid or decreasing prefix");
            t.push_back({n[0],n[2],n[1],n[3]});
            ++k;
        }
        for(int i=0;i<2;++i)eik::MbsAccess::fill(*integrator,i,t);
        high(t,true);
    }
    // With equal prefix lengths all cheap levels telescope out. No
    // screened fields are needed to measure the two unscreened means.
    void fillPilot(int count,bool audit)override{
        if(!eik::powerOfTwo(count)||count<128||count>c.maxSamples)
            throw std::invalid_argument("invalid depth pilot length");
        const auto& rows=eik::MbsAccess::rows(*integrator);
        for(const auto& row:rows)
            if(row.count(0)||row.count(1)||row.count(2)>count||
               row.count(3)!=(audit?row.count(2):0))
                throw std::invalid_argument("invalid depth pilot prefix");
        high(std::vector<eik::Counts>(rows.size(),{count,count,count,count}),audit);
    }
    Row readPilot(int i,bool audit)const override{
        Row out;
        const auto& r=eik::MbsAccess::rows(*integrator).at(i);
        const int n=r.count(2);
        if(n<=0 || (audit && r.count(3)!=n))throw std::logic_error("incomplete depth pilot");
        const auto& a=r.prefix[2].at(n);
        const auto& b=r.prefix[audit?3:2].at(n);
        for(int k=0;k<8;++k)for(int j=0;j<16;++j){
            out.final[k][j]=a[k].m[j]/n;
            out.deeper[k][j]=b[k].m[j]/n;
        }
        return out;
    }
    Row read(int i)const override {
        const auto& r=eik::MbsAccess::rows(*integrator).at(i);
        Row out;
        eik::Replicas a{};
        for(int l=0;l<4;++l) {
            out.counts[l]=r.count(l);
            const auto term=r.term(l);
            for (int k=0;k<8;++k)
                for(int j=0;j<16;++j) {
                    a[k].m[j]+=term[k].m[j];
                    if(l==2)out.final[k][j]=a[k].m[j];
                    if(l==3)out.deeper[k][j]=a[k].m[j];
                }
        }
        auto e=eik::estimate(a);
        for(int j=0;j<4;++j)out.variation[j]=eik::MbsAccess::variation(*integrator,i,j,e);
        return out;
    }
    Timing timing()const override {
        return {integrator->priorTraced+integrator->traced,times.transport,
                times.prepare,times.diffraction,d.peak,joined};
    }
    void save(const std::string& p,double elapsed)override {
        c.state=p;
        eik::saveState(c,eik::MbsAccess::rows(*integrator),
             std::vector<bool>(c.theta.size(),true),timing().traced,stats.remaining,elapsed);
    }
    void load(const std::string& p)override {
        c.state=p;
        std::vector<bool> a(c.theta.size(),true);
        std::vector<eik::Counts> target(c.theta.size());
        eik::readState(c,eik::MbsAccess::rows(*integrator),a,target,
                       integrator->priorTraced,integrator->priorLimit,integrator->priorMs);
    }
};
}
std::unique_ptr<Transport> make(const Model& m,const std::vector<double>& x) {
    return std::unique_ptr<Transport>(new Engine(m,x));
}
}

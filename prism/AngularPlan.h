#pragma once
#include "Control.h"
#include <limits>
#include <numeric>
namespace mbsprism {
namespace angular {
// Controls are formed for Q0 and for Q1-Q0. The complete estimate is
// monitored as well. Squared half-widths have the same variance ratios
// as sample variances at fixed pilot length and number of shifts.
struct Width {
    double matrix=0.,ratio=0.;
    double worst()const{return std::max(matrix,ratio);}
};
using Scatter=std::array<Width,3>;
// Sixteen entries followed by the fifteen nonconstant ratios to M11.
using Components=std::array<double,31>;

struct Detector {
    AngularPilot centered;
    Cell mean{};
    Scatter direct{};
    Components channel{};
    bool good=false;

    // First center the *physical* entries. Linearize the ratios at the
    // target mean, after combining the two neighboring raw matrices.
    // Interpolating ratios or dividing by a shift's own M11 would be a
    // different (nonlinear) control.
    Scatter measure(const Detector* a=nullptr,const Detector* b=nullptr,double w=0.,
                    Components* perComponent=nullptr)const{
        Scatter v{};
        const double inv=1./mean[0];
        for(int j=0;j<16;++j){
            double x[3]{},r[3]{};
            const double p=mean[j]*inv;
            for(int k=0;k<8;++k){
                auto delta=[&](Samples AngularPilot::*field,int h){
                    const double f=(centered.*field)[k][h];
                    return inv*(a ? f-(1.-w)*(a->centered.*field)[k][h]
                                      -w*(b->centered.*field)[k][h] : f);
                };
                const double u=delta(&AngularPilot::low,j),t=delta(&AngularPilot::middle,j);
                const double du=u-p*delta(&AngularPilot::low,0),dt=t-p*delta(&AngularPilot::middle,0);
                const double high=delta(&AngularPilot::fine,j);
                const double total=u+t+high,dr=du+dt+high-p*delta(&AngularPilot::fine,0);
                x[0]+=u*u; x[1]+=t*t; x[2]+=total*total;
                r[0]+=du*du; r[1]+=dt*dt; r[2]+=dr*dr;
            }
            if(perComponent){
                (*perComponent)[j]=x[2];
                if(j)(*perComponent)[15+j]=r[2];
            }
            for(int l=0;l<3;++l){
                const auto square=[](double z){return z*z;};
                if(!std::isfinite(x[l]+r[l])){
                    v[l].matrix=std::numeric_limits<double>::infinity();
                    continue;
                }
                v[l].matrix=std::max(v[l].matrix,square(margin(x[l])));
                v[l].ratio=std::max(v[l].ratio,square(margin(r[l])));
            }
        }
        return v;
    }
    void set(const AngularPilot& samples){
        centered=samples;
        mean={};good=false;
        for(auto* a:{&centered.low,&centered.middle,&centered.fine}){
            const auto avg=meanOf(*a);
            for(int j=0;j<16;++j){
                mean[j]+=avg[j];
                for(auto& draw:*a)draw[j]-=avg[j];
            }
        }
        if(!(mean[0]>0.)||!std::isfinite(1./mean[0]))return;
        direct=measure(nullptr,nullptr,0.,&channel);
        good=direct[2].worst()>0. && std::isfinite(
            direct[0].worst()+direct[1].worst()+direct[2].worst());
    }
};
struct Group {
    int l,r;
    int factor[2]={1,1};
    int domain=0;
    double risk[3]{};
    double local[3]{};
    double rawRisk=0.,ratioRisk=0.,direct=0.,forecast=0.;
    double gross[2]{},extra[2]{},pilot=0.;
    struct Offer {int divisor; double credit,replay;};
    std::array<std::vector<Offer>,2> options{};
    Components channel{};
    bool measured=false;
    bool paired()const{return factor[0]>1 || factor[1]>1;}
};
constexpr int scoutStart=128,scoutEnd=1024;
constexpr int middleFloor=512;

// Margins are estimated across random shifts, not across directions.
// The variance of a shifted lattice often decays faster than 1/N.
// Extrapolate that improvement only to make *direct* work cheaper in
// the cost comparison. This can only veto an expensive control, never
// replace the convergence test on the production shifts.
inline double decay(double first,double last){
    if(!(last>0.) || !std::isfinite(first+last) || first<=last)return 1.;
    return std::max(1.,(std::log(first)-std::log(last))/
                       std::log(double(scoutEnd)/scoutStart));
}
inline double demand(double relativeVariance,int samples,double power){
    return samples*(relativeVariance>1. && power>1. ?
                    std::pow(relativeVariance,1./power):relativeVariance);
}
inline int cardinality(const std::vector<uint8_t>& mask){
    return std::accumulate(mask.begin(),mask.end(),0);
}
inline void combine(ScoutClock& total,const ScoutClock& extra){
    for(size_t j=0;j<total.level.size();++j){
        auto& dst=total.level[j];
        const auto& src=extra.level[j];
        dst.trace+=src.trace;
        dst.field+=src.field;
        dst.incidents+=src.incidents;
    }
}

// Work is measured in low-level evaluations of *one* detector and
// *one* incident direction per shift. The field is paid per detector.
// The transport is paid once per shared incidence. A scout that crosses
// multiple proposal domains has more than 8*n incidences, so use the
// real number of traced incidences on each level.
struct Prices {
    std::array<double,2> field{1.,1.},ray{};
    double shortField=0.,longField=0.,fixed=0.,start=0.;
    double pilot(int shortRows,int longRows)const{
        return (longRows?fixed:start)+shortField*shortRows+longField*longRows;
    }
    double unit(int rows)const{return pilot(rows,rows)/std::max(1,rows);}
    static Prices estimate(const Model& m,const ScoutClock& first,int count,
                           const ScoutClock* full=nullptr,int actual=0){
        Prices z;
        const auto& measured=full?*full:first;
        const int rows=full?actual:count;
        const int n=full?scoutEnd:scoutStart;
        check(count>0 && rows>0 && rows<=count,"invalid angular scout counts");
        const double unit=measured.level[0].field/(n*double(rows));
        if(!(unit>0.) || !std::isfinite(unit)){
            z.start=z.fixed=std::numeric_limits<double>::max()/64.;
            return z;
        }
        for(int k=0;k<2;++k){
            const auto& t=measured.level[k];
            if(!(t.field>0. && t.trace>=0. && t.incidents>=8LL*n) ||
               !std::isfinite(t.field+t.trace)){
                z.start=z.fixed=std::numeric_limits<double>::max()/64.;
                return z;
            }
            z.field[k]=t.field/(unit*rows*n);
            z.ray[k]=8.*t.trace/(unit*t.incidents);
        }
        // The confirmation is charged at the observed time after it
        // ran. Before purchase, model its unscreened difference using
        // the adjacent level and the actual ratio of path orders.
        for(const auto& t:first.level){
            z.shortField+=t.field/(count*unit);
            z.fixed+=t.trace/unit;
        }
        z.start=z.fixed;
        if(full){
            for(const auto& t:full->level){
                z.longField+=t.field/(actual*unit);
                z.fixed+=t.trace/unit;
            }
        }else{
            for(int k=0;k<2;++k){
                const double pulses=scoutEnd+(k?double(scoutStart)*m.depth/std::max(1,m.middle):0.);
                z.longField+=pulses*z.field[k];
                z.fixed+=pulses*first.level[k].trace/(unit*scoutStart);
            }
        }
        return z;
    }
};

struct Plan {
    std::vector<Group> blocks;
    std::vector<Group> chosen;
    int rows=0;
    double savings=0.,retrace=0.;
    int pruned=0;
    int common[2]{};
    double totalCredit()const {
        double result=-retrace;
        for(const auto& g:chosen)result+=g.gross[0]+g.gross[1];
        return result;
    }
    std::vector<uint8_t> qualify(size_t n)const{
        std::vector<uint8_t> mask(n);
        for(const auto& g:chosen)std::fill(mask.begin()+g.l,mask.begin()+g.r+1,1);
        return mask;
    }
    // At most three representatives per interval, never more than
    // the original shortlist. No row in this mask may qualify an
    // unmeasured row for angular control. It can only reject work.
    std::vector<uint8_t> sample(size_t n)const{
        std::vector<uint8_t> mask(n);
        for(const auto& g:chosen)mask[g.l]=mask[g.r]=mask[(g.l+g.r)/2]=1;
        return mask;
    }
    void revert(){
        chosen.clear();rows=0;savings=0.;
        for(auto& g:blocks)if(g.paired()){
            g.factor[0]=g.factor[1]=1;
            g.forecast=g.direct;
        }
    }
    // At doubling step N -> 2N a direct row traces [N,2N). A residual
    // with divisor f traces [N/f,2N/f). This is separate work even if
    // just ONE detector uses f. Rows at the same f share the replay.
    // Over all rounds, the predicted length of the extra trace is the
    // largest short prefix minus the first, already common prefix.
    // For each f, sort by that length. At any proposed length all groups
    // inside it can participate without another trace. Keep the prefix
    // giving the largest saving; remove groups with no net benefit.
    void priceTraces(std::array<double,2> detectorEquivalents){
        bool removed;
        do {
            removed=false;retrace=0.;
            for(int k=0;k<2;++k){
                std::map<std::pair<int,int>,std::vector<Group*>> buckets;
                for(auto& g:blocks)if(g.factor[k]>1)buckets[{g.domain,g.factor[k]}].push_back(&g);
                for(auto& b:buckets){
                    auto& use=b.second;
                    std::sort(use.begin(),use.end(),[&](const Group* a,const Group* other){
                        return a->extra[k]<other->extra[k];
                    });
                    double sum=0.,best=0.,charge=0.;
                    size_t keep=0;
                    for(size_t i=0;i<use.size();++i){
                        auto& g=*use[i];
                        sum+=g.gross[k];
                        const double cost=detectorEquivalents[k]*g.extra[k];
                        if(sum-cost>best){
                            best=sum-cost;charge=cost;keep=i+1;
                        }
                    }
                    retrace+=charge;
                    for(size_t i=keep;i<use.size();++i){
                        use[i]->gross[k]=0.;
                        use[i]->factor[k]=1;
                        ++pruned;removed=true;
                    }
                }
            }
            savings=0.;
            for(auto& g:blocks){
                if(!g.paired()){g.forecast=g.direct;continue;}
                const double benefit=g.gross[0]+g.gross[1]-g.pilot;
                if(benefit<=0.){
                    g.factor[0]=g.factor[1]=1;
                    g.forecast=g.direct;
                    removed=true;
                }else{
                    g.forecast=g.direct-benefit;
                    savings+=benefit;
                }
            }
        }while(removed);
        savings-=retrace;
        for(auto& g:blocks)if(g.paired()){
            if(savings>0.){
                chosen.push_back(g);
                rows+=g.r-g.l-1;
            }else{
                g.factor[0]=g.factor[1]=1;
                g.forecast=g.direct;
                ++pruned;
            }
        }
    }
    // The local optimum may request many slightly different prefix
    // lengths. Test pooling every compatible interval at each candidate
    // divisor, separately on each level. Never impose a divisor that the
    // local variance and work bounds did not permit. Same f means one
    // trace per extension instead of separate replays of the same rays.
    void poolTraces(const std::array<double,2>& rate){
        if(blocks.empty())return;
        const auto original=blocks;
        priceTraces(rate);
        double best=savings;
        for(int k=0;k<2;++k){
            int upto=0;
            for(const auto& g:original)upto=std::max(upto,int(g.options[k].size()));
            for(int col=0;col<upto;++col){
                Plan p;
                p.blocks=original;
                p.common[0]=common[0];p.common[1]=common[1];
                p.common[k]=2<<col;
                for(auto& g:p.blocks)for(int j=0;j<=k;++j)if(p.common[j]){
                    g.factor[j]=1;
                    g.gross[j]=g.extra[j]=0.;
                    for(auto offer:g.options[j])if(offer.divisor==p.common[j] && offer.credit>0.){
                        g.factor[j]=offer.divisor;
                        g.gross[j]=offer.credit;
                        g.extra[j]=offer.replay;
                        break;
                    }
                }
                p.priceTraces(rate);
                if(p.savings>best){best=p.savings;*this=std::move(p);}
            }
        }
    }
};
struct Regions {
    std::vector<std::pair<int,int>> span;
    std::vector<uint8_t> active;
    int count=0;
    static int domain(const Model& m,double theta){
        return int(theta>=m.sideStart())+2*int(!m.mesh() && theta>=175.);
    }
    Regions(const Model& m,const std::vector<double>& x):active(x.size(),0){
        // The breakpoints come from the quadrature. No geometric or
        // spectral classification enters the variance or cost decision.
        auto regime=[&](double t){
            return int(m.beamAzimuth() && m.guides(t))
                 + 2*domain(m,t)
                 + 8*int(m.apertureGuide() && t<=m.apertureLast);
        };
        auto connected=[&](int i){
            if(x[i]==0. || x[i+1]==180. || regime(x[i])!=regime(x[i+1]))return false;
            // Do not cross a missing angular interval in a supplied grid.
            const double h=x[i+1]-x[i];
            const double a=i>0?x[i]-x[i-1]:0.;
            const double b=i+2<int(x.size())?x[i+2]-x[i+1]:0.;
            return h>0. && h<=2.*std::max(a,b)+16.*std::numeric_limits<double>::epsilon()*x[i+1];
        };
        for(int l=0,r;l<int(x.size());l=r+1){
            r=l;
            while(r+1<int(x.size()) && connected(r))++r;
            if(r-l>=2){
                span.emplace_back(l,r);
                std::fill(active.begin()+l,active.begin()+r+1,1);
                count+=r-l+1;
            }
        }
    }
};

// Model the work at two sample lengths, on private pilot shifts. R is
// dimensionless. For iid samples with nested prefixes N and N/f,
// Var(control)= [Var(direct)+(f-1)*Var(residual)]/N, including covariance.
// For shifted lattice rules this is only a cost predictor. No pass/fail
// decision about the answer uses this approximation.
class Planner {
    struct Probe {
        std::vector<Detector> d;
        std::vector<std::array<double,2>> n;
    };
    const Model& model;
    const std::vector<double>& theta;
    const std::vector<Counts>& initial;
    Prices prices;
    Probe pilot[2];
    bool second=false;
    int coverage=0;
    std::vector<Group> selected;
    struct Noise {
        double base[3]{},residual[3]{},raw=0.,ratio=0.;
        double local[3]{};
        double peak[2]{},sum[2]{};
        Components x{},z{};
        double ratioOf(int k)const{
            return base[k]>0.?residual[k]/base[k]:1.;
        }
    };
    bool observe(const Probe& p,int samples,int l,int r,Noise& out)const{
        if(!p.d[l].good || !p.d[r].good)return false;
        const double range=theta[r]-theta[l];
        for(int i=l+1;i<r;++i){
            const auto& d=p.d[i];
            if(!d.good)return false;
            Components q;
            const auto z=d.measure(&p.d[l],&p.d[r],(theta[i]-theta[l])/range,&q);
            for(size_t j=0;j<q.size();++j){
                out.x[j]+=d.channel[j];
                out.z[j]+=q[j];
            }
            for(int k=0;k<3;++k){
                if(!std::isfinite(z[k].worst()))return false;
                out.base[k]+=d.direct[k].worst();
                out.residual[k]+=z[k].worst();
                // A large local residual must not disappear in a mean over
                // a long span. A nearly deterministic row has a well-defined
                // absolute noise budget at the shortest allowed prefix.
                const double floor=k==1?middleFloor:std::max(initial[i][0],Options::angularMinimum);
                const double norm=std::max(d.direct[k].worst(),floor*model.target*model.target/samples);
                out.local[k]=std::max(out.local[k],z[k].worst()/norm);
                if(k<2){
                    const double n=p.n[i][k];
                    out.peak[k]=std::max(out.peak[k],n);
                    out.sum[k]+=n;
                }
            }
            out.raw+=z[2].matrix;
            out.ratio+=z[2].ratio;
        }
        return std::isfinite(out.base[2]) && out.base[2]>0.;
    }
    Group evaluate(int l,int r)const{
        Group g{l,r};
        g.domain=Regions::domain(model,theta[l]);
        Noise first,last;
        if(!observe(pilot[0],scoutStart,l,r,first))return g;
        if(second){
            if(!observe(pilot[1],scoutEnd,l,r,last))return g;
        }else last=first;
        for(int k=0;k<3;++k){
            g.risk[k]=std::max(first.ratioOf(k),last.ratioOf(k));
            g.local[k]=std::max(first.local[k],last.local[k]);
            if(!std::isfinite(g.risk[k]+g.local[k]))return Group{l,r};
        }
        g.rawRisk=last.raw/last.base[2];
        g.ratioRisk=last.ratio/last.base[2];
        g.measured=true;
        for(size_t j=0;j<g.channel.size();++j)
            g.channel[j]=last.x[j]>0.?last.z[j]/last.x[j]:-1.;
        const auto& p=pilot[second?1:0];
        const auto& a=p.n[l];
        const auto& b=p.n[r];
        const double inside=r-l-1;
        // A shared endpoint is charged half to each interval. Charge
        // any extension beyond its own predicted target in full. An
        // inflated maximum requires extra shared traces as well.
        double benefit=0.;
        for(int k=0;k<2;++k){
            const double peak=last.peak[k],cost=last.sum[k];
            const double floor=std::max(k?middleFloor:Options::angularMinimum,initial[l+1][k]);
            const double risk=k?std::max(g.risk[1],g.local[1]):
                                std::max({g.risk[0],g.risk[2],g.local[0],g.local[2]});
            const double anchors=(a[k]+b[k])*.5;
            g.direct+=prices.field[k]*(cost+anchors);
            double best=0.;
            for(int f=2;f<=model.cap/floor && risk<1.;f*=2){
                const double factor=1.+(f-1.)*risk;
                const double high=peak*factor;
                if(high>=model.cap)break;
                const double tax=std::max(0.,high-a[k])+std::max(0.,high-b[k]);
                const double trace=prices.ray[k]/std::max(1,coverage)*(factor-1.)*cost;
                const double local=std::max(floor*inside,cost*factor/f);
                const double gain=prices.field[k]*(cost-local-tax)-trace;
                g.options[k].push_back({f,gain,std::max(0.,high/f-floor)});
                if(gain>best){
                    best=gain;
                    g.factor[k]=f;
                    g.extra[k]=std::max(0.,high/f-floor);
                }
                if(local==floor*inside)break;
            }
            benefit+=best;
            g.gross[k]=best;
        }
        // Pay for both terms of the two pilots, including their traces.
        // Only buy a longer probe if a shorter one predicts room for it.
        // Include one short unscreened difference at the target depth.
        // Approximate its per-incidence cost by the ratio of order counts.
        const double overhead=prices.unit(coverage)*(r-l);
        g.pilot=overhead;
        if(benefit<=overhead){
            g.factor[0]=g.factor[1]=1;
            g.forecast=g.direct;
        }else g.forecast=g.direct-benefit+overhead;
        return g;
    }
    // Disjoint interiors; siblings can share their endpoint. Searching
    // the binary partition tree costs O(number of angles * log(angles)).
    double split(int l,int r){
        if(r-l<2)return 0.;
        const auto g=evaluate(l,r);
        const size_t start=selected.size();
        const int c=l+(r-l)/2;
        double gain=split(l,c);
        gain+=split(c,r);
        if(gain<=0. || g.direct-g.forecast>gain){
            selected.resize(start);
            selected.push_back(g);
            return g.direct-g.forecast;
        }
        return gain;
    }
  public:
    Planner(const Model& m,const std::vector<double>& x,const std::vector<Counts>& first):
            model(m),theta(x),initial(first){
        check(theta.size()==first.size() && m.target>0.,"invalid angular pilot inputs");
    }
    using Intervals=std::vector<std::pair<int,int>>;
    // For each shortlisted interval measure the decay at its ends and
    // midpoint. Predict how much detector work could be saved even by a
    // perfect linear predictor. If this would not cover the measurement,
    // stop probing the interval. Keep only complete intervals. Any true
    // narrow peak is then evaluated directly by the ordinary controller.
    Intervals screen(const Plan& plan,const std::vector<AngularPilot>& values,
                     const Prices& price,bool sparse)const{
        check(values.size()==theta.size() && !pilot[0].d.empty(),"missing screening rows");
        Intervals out;
        for(const auto& g:plan.chosen){
            if(sparse && g.r-g.l>2){
                double start[2]{},end[2]{};
                bool ok=true;
                for(int i:{g.l,(g.l+g.r)/2,g.r}){
                    Detector d;
                    d.set(values[i]);
                    ok=ok && d.good;
                    for(int k=0;k<2;++k){
                        start[k]+=pilot[0].d[i].direct[k].worst();
                        end[k]+=d.direct[k].worst();
                    }
                }
                if(!ok)continue;
                const double power[]={decay(start[0],end[0]),decay(start[1],end[1])};
                double opportunity=0.;
                for(int i=g.l+1;i<g.r;++i){
                    double floor=0.;
                    for(int k=1;k>=0;--k){
                        const double variance=pilot[0].d[i].direct[k].worst();
                        const double want=demand(variance/(model.target*model.target),scoutStart,power[k]);
                        const double minimum=std::max(floor,double(initial[i][k]));
                        const double cost=std::clamp(want,minimum,double(model.cap));
                        const int limit=k?middleFloor:Options::angularMinimum;
                        opportunity+=price.field[k]*std::max(0.,cost-std::max(minimum,double(limit)));
                        floor=std::min(cost,std::max(minimum,double(limit)));
                    }
                }
                if(opportunity<=price.unit(coverage)*(g.r-g.l))continue;
            }
            if(!out.empty() && out.back().second==g.l)out.back().second=g.r;
            else out.emplace_back(g.l,g.r);
        }
        return out;
    }
    Plan choose(const std::vector<std::pair<int,int>>& spans,
                const std::vector<AngularPilot>& values,bool validate,const Prices& price){
        check(values.size()==theta.size() && (!validate||!pilot[0].d.empty()),"missing angular pilot");
        second=validate;
        auto& p=pilot[second?1:0];
        const double scale=1./(model.target*model.target);
        p.d.resize(values.size());
        p.n.resize(values.size());
        for(size_t i=0;i<values.size();++i){
            auto& d=p.d[i];d.set(values[i]);
            for(int k=1;k>=0;--k){
                const double floor=k?initial[i][1]:std::max<double>(initial[i][0],p.n[i][1]);
                const double noise=d.direct[k].worst();
                const double power=second?decay(pilot[0].d[i].direct[k].worst(),noise):1.;
                const double want=demand(scale*noise,second?scoutEnd:scoutStart,power);
                p.n[i][k]=std::clamp(want,floor,double(model.cap));
            }
        }
        selected.clear();
        Plan out;
        prices=price;
        if(!second)coverage=0;
        int previous=-1;
        for(auto bounds:spans){
            const auto l=bounds.first,r=bounds.second;
            check(l>=0 && l>=previous && r<int(theta.size()) && l<r,"invalid angular pilot region");
            if(!second)coverage+=r-l+(previous!=l);
            previous=r;
        }
        for(auto bounds:spans)split(bounds.first,bounds.second);
        out.blocks=std::move(selected);
        out.poolTraces(prices.ray);
        return out;
    }
};
} // namespace angular
} // namespace mbsprism

#pragma once
#include "AngularPlan.h"
#include "RankArc.h"
namespace mbsprism::angular {
// The detector angle never changes. We can, however, use a common
// importance density for nearby azimuth integrals. The basic trial spans
// one phase turn over the diameter. With coherent field blocks, grow it
// only until the predicted node count is small enough to test a joint
// evaluation. Neither a rank estimate nor a timing can accept a detector.
struct ProposalSurvey {
    using Span=std::pair<int,int>;
    struct Zone {
        int l,r;
        std::vector<Span> tests;
        int samples=0;
    };
    std::vector<double> center;
    std::vector<uint8_t> measured;
    std::vector<Zone> zones;
    int count=0;
    // Estimate a viable shared law from the available angular bandwidth.
    // The true field planner uses the maximum vertex radius and the actual
    // incident batch capacity later. This estimate only selects a pilot.
    static int phaseTurns(const Model& m,double diameter,double spacingDeg){
        if(!m.fieldBlocks || !(spacingDeg>0. && diameter>0. && m.lambda>0.))return 1;
        const double turn=180./pi*m.lambda/diameter;
        const double kr=pi*diameter/m.lambda;
        for(int p=1;p*pi<=48.;p*=2){
            const double n=std::min(192.,1.+std::floor(p*turn/spacingDeg+.000001));
            const int rank=arc::bound(kr,p*m.lambda/(2.*diameter),1.e-10).count;
            if(n>=18. && 2.*rank<=n)return p;
        }
        return 1;
    }
    ProposalSurvey(const Model& m,const std::vector<double>& x,const Regions& regions,double diameter):
        center(x.size(),-1.),measured(x.size(),0){
        if(!m.canPreview() || m.cap<=scoutEnd || !(diameter>0.) || !std::isfinite(diameter))return;
        check(regions.active.size()==x.size(),"azimuth survey grid mismatch");
        const double turn=180./pi*m.lambda/diameter;
        for(const auto& z:regions.span){
            const double spacing=(x[z.second]-x[z.first])/(z.second-z.first);
            const int turns=phaseTurns(m,diameter,spacing);
            std::vector<Span> cells;
            for(int j=z.first,last;j<=z.second;j=last+1){
                last=j;
                while(last<z.second && x[last+1]-x[j]<=turn*turns)++last;
                if(last-j<2)continue;
                cells.emplace_back(j,last);
                std::fill(center.begin()+j,center.begin()+last+1,.5*(x[j]+x[last]));
            }
            if(cells.empty())continue;
            // Systematic strata fixed before reading either realization.
            // Quadrature nodes in a narrow halo must not be recruited
            // preferentially because of a noisy shift in the first pilot.
            const int n=int(cells.size());
            // Increasing the candidate width must not increase the survey
            // budget by the same factor. Sample complete, separated cells.
            const int spots=std::min(n,std::max(std::min(2,turns),
                int(std::ceil(std::sqrt(double(n)/turns)))));
            Zone band{z.first,z.second,{},0};
            for(int k=0;k<spots;++k){
                const auto cell=cells.at((2LL*k+1)*n/(2*spots));
                band.tests.push_back(cell);
                band.samples+=cell.second-cell.first+1;
                std::fill(measured.begin()+cell.first,measured.begin()+cell.second+1,1);
            }
            count+=band.samples;
            zones.push_back(std::move(band));
        }
    }
    struct Cost {
        double base=0.,shortened=0.;
        bool valid=false;
    };
    struct Pair {
        Cost first,confirmed;
        double pilot=0.;
    };
    struct Decision {
        Pair ordinary,alternate;
        bool select=false,fit=false,compare=false,screened=false;
    };
    static Pair predict(const Zone& zone,const Model& m,const std::vector<double>& theta,
                        const std::vector<Counts>& initial,const std::vector<AngularPilot>& a,
                        const std::vector<AngularPilot>& b,const Prices& rates,double unit){
        const int n=zone.r-zone.l+1;
        Prices price=rates;
        const double scale=double(n)/zone.samples;
        for(auto& c:price.ray)c/=scale;
        price.start/=scale;
        price.fixed/=scale;
        // Only the representative neighborhoods enter the small optimizer.
        // Smoothness cannot be inferred by interpolating across the gaps.
        std::vector<double> x;
        std::vector<Counts> first;
        std::vector<AngularPilot> y[2];
        std::vector<Span> spans;
        for(const auto& t:zone.tests){
            const int j=int(x.size());
            for(int i=t.first;i<=t.second;++i){
                x.push_back(theta[i]);first.push_back(initial[i]);
                y[0].push_back(a.at(i));
                if(!b.empty())y[1].push_back(b.at(i));
            }
            spans.emplace_back(j,int(x.size())-1);
        }
        Planner planner(m,x,first);
        auto estimate=[&](int k){
            const auto plan=planner.choose(spans,y[k],k>0,price);
            double field=0.,peak[2]{};
            for(int t=0;t<int(x.size());++t){
                Detector d;
                d.set(y[k][t]);
                if(!d.good)return Cost{};
                double minimum=0.;
                for(int j=1;j>=0;--j){
                    const double v=d.direct[j].worst()/(m.target*m.target);
                    const double floor=std::max(minimum,double(first[t][j]));
                    const double count=std::clamp((k?scoutEnd:scoutStart)*v,floor,double(m.cap));
                    field+=count*rates.field[j];
                    peak[j]=std::max(peak[j],count);
                    minimum=count;
                }
            }
            const double work=scale*field+peak[0]*rates.ray[0]+peak[1]*rates.ray[1];
            const double gain=std::max(0.,plan.savings)*scale;
            return Cost{unit*work,unit*std::max(0.,work-gain),true};
        };
        const auto early=estimate(0);
        const auto late=b.empty()?Cost{}:estimate(1);
        return {early,late,rates.pilot(zone.samples,zone.samples)*unit};
    }
    static bool approve(const Pair& a,const Pair& b,double price){
        // A favorable R by itself does not justify changing the distribution.
        // Require a saving with either pilot length and no regression of
        // the direct estimate if the control is later abandoned.
        return a.first.valid && a.confirmed.valid && b.first.valid && b.confirmed.valid &&
               std::isfinite(a.first.base+a.confirmed.base+b.first.base+b.confirmed.base+price) &&
               b.first.shortened+price<a.first.shortened &&
               b.confirmed.shortened+price<a.confirmed.shortened &&
               b.confirmed.base<=a.confirmed.base;
    }
    // Sparse measurements can veto a fit, never certify an estimate.
    // The usual per-detector checks are made on fresh shifts.
    struct Outcome {
        int witness=0,confirmed=0,tested=0,changed=0,skipped=0;
        std::vector<double> centers;
        double elapsed=0.;
        std::vector<Decision> scores;
    };
    template<class Engine>
    Outcome screen(Engine& engine,const Model& m,const std::vector<double>& x,
                   const std::vector<Counts>& initial,Regions& regions)const{
        Outcome out;
        if(!count || !regions.count)return out;
        const double at=monotonic();
        ScoutClock ca,cb,cc,cd;
        check(initial.size()==x.size() && center.size()==x.size(),"inconsistent survey input");
        const auto first=engine.scout(scoutStart,measured,0,&ca);
        const auto probe=Prices::estimate(m,ca,count);
        const double unit=ca.level[0].field/(count*double(scoutStart));
        // A cheap first pass may rule out both the extra distribution
        // and the angular fit. The lower bound omits the entire fine
        // correction, which neither of these strategies can remove.
        auto floorPrice=[&](const Zone& z,const Prices& p){
            double field=0.,rays[2]{};
            for(int i=z.l;i<=z.r;++i)for(int j=0;j<2;++j){
                field+=initial[i][j]*p.field[j];
                rays[j]=std::max(rays[j],initial[i][j]*p.ray[j]);
            }
            return field+rays[0]+rays[1];
        };
        std::vector<uint8_t> confirm(x.size());
        for(const auto& z:zones){
            Decision s;
            s.ordinary=predict(z,m,x,initial,first,{},probe,unit);
            const auto& d=s.ordinary;
            const double lower=unit*floorPrice(z,probe)+d.pilot;
            s.screened=d.first.valid && unit>0. && d.first.base>lower;
            if(s.screened)for(const auto& cell:z.tests)
                std::fill(confirm.begin()+cell.first,confirm.begin()+cell.second+1,1);
            out.scores.push_back(s);
        }
        out.confirmed=cardinality(confirm);
        std::vector<AngularPilot> second;
        if(out.confirmed)second=engine.scout(scoutEnd,confirm,0,&cb);
        const auto left=out.confirmed?Prices::estimate(m,ca,count,&cb,out.confirmed):probe;
        const double pa=out.confirmed?cb.level[0].field/(out.confirmed*double(scoutEnd)):0.;
        auto chosen=center;
        std::vector<uint8_t> compete(x.size());
        for(size_t j=0;j<zones.size();++j){
            const auto& z=zones[j];
            auto& s=out.scores[j];
            if(!s.screened){
                std::fill(chosen.begin()+z.l,chosen.begin()+z.r+1,-1.);
                continue;
            }
            s.ordinary=predict(z,m,x,initial,first,second,left,pa);
            const auto& d=s.ordinary;
            const double lower=pa*floorPrice(z,left)+d.pilot;
            const bool tryBoth=m.canPreview() && pa>0. && d.first.valid && d.confirmed.valid &&
                std::min(d.first.shortened,d.confirmed.shortened)>lower;
            for(int i=z.l;i<=z.r;++i){
                if(tryBoth)compete[i]=measured[i];
                else chosen[i]=-1.;
            }
            s.compare=tryBoth;
        }
        out.witness=count;
        out.tested=cardinality(compete);
        if(out.tested){
            engine.proposals(chosen);
            const auto small=engine.scout(scoutStart,compete,0,&cc);
            const auto large=engine.scout(scoutEnd,compete,0,&cd);
            const auto right=Prices::estimate(m,cc,out.tested,&cd,out.tested);
            const double pb=cd.level[0].field/(out.tested*double(scoutEnd));
            for(size_t j=0;j<zones.size();++j){
                const auto& z=zones[j];
                if(!compete[z.tests.front().first])continue;
                auto& s=out.scores[j];
                s.alternate=predict(z,m,x,initial,small,large,right,pb);
                s.select=pb>0. && approve(s.ordinary,s.alternate,s.ordinary.pilot+s.alternate.pilot);
            }
        }
        for(size_t j=0;j<zones.size();++j){
            const auto& z=zones[j];
            auto& s=out.scores[j];
            const auto& w=s.select?s.alternate:s.ordinary;
            // Do not launch a full two-stage fit when even the expected
            // savings over the whole interval would not pay for it.
            const double benefit=w.confirmed.base-w.confirmed.shortened;
            s.fit=w.confirmed.valid && w.first.valid && benefit>0. &&
                  benefit>w.pilot && w.first.shortened<w.first.base;
            // Do not pay for a different importance density purely
            // because of a forecast gain from an abandoned fit.
            if(s.select && !s.fit){
                const double price=s.ordinary.pilot+s.alternate.pilot;
                s.select=w.confirmed.base+price<s.ordinary.confirmed.shortened &&
                         w.first.base+price<s.ordinary.first.shortened;
            }
            if(s.select){
                for(int i=z.l;i<=z.r;++i)out.changed+=chosen[i]>=0.;
            }else std::fill(chosen.begin()+z.l,chosen.begin()+z.r+1,-1.);
            if(!s.fit){
                std::fill(regions.active.begin()+z.l,regions.active.begin()+z.r+1,0);
                out.skipped+=z.r-z.l+1;
            }
        }
        regions.count=cardinality(regions.active);
        for(auto i=regions.span.begin();i!=regions.span.end();){
            if(!regions.active[i->first])i=regions.span.erase(i);
            else ++i;
        }
        if(out.tested)engine.proposals(out.changed?chosen:std::vector<double>{});
        out.centers=std::move(chosen);
        out.elapsed=monotonic()-at;
        return out;
    }
};
}

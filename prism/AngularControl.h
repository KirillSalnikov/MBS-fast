#pragma once
#include "AngularPlan.h"
namespace mbsprism {
// The low-order mean at i uses X_i(n) + (1-w)[X_l(N)-X_l(n)] +
// w[X_r(N)-X_r(n)]. Each difference has zero expectation at fixed
// counts. It must be formed within the same shift before the statistical
// tests. Optionally repeat it on the middle-minus-low increment. Higher
// orders, the depth test, and all ratios remain local to i.
class AngularControl {
    static constexpr int minimum=Options::angularMinimum;
    const int cap, stride, divisor;
    const bool groups;
    const bool paired;
    std::vector<AngularPrefix> point;
    std::vector<uint8_t> interior, rearStep;
    std::vector<std::array<int,2>> factors;
    std::vector<std::pair<int,int>> adaptive;
    int directFallback=0;
    struct StepLedger {
        // A launch for [n,2n) is shared by every row using the same
        // incidence law and order, even if a different f led to it.
        // The dyadic intervals are disjoint, so their union is exact.
        unsigned paid[2]{};
        double work=0.;
        void add(const Counts& from,const Counts& to,const angular::Prices& cost){
            for(int k=0;k<2;++k)if(to[k]>from[k]){
                work+=cost.field[k]*(to[k]-from[k]);
                int begin=from[k];
                for(int slot=0;begin<to[k];++slot){
                    const int end=begin?2*begin:128;
                    check(end<=to[k] && slot<32,"invalid angular trace interval");
                    // Set a bit by its endpoint, even for an extension
                    // that starts after the initial interval.
                    const unsigned bit=static_cast<unsigned>(end);
                    if(!(paid[k]&bit)){work+=cost.ray[k]*(end-begin);paid[k]|=bit;}
                    begin=end;
                }
            }
        }
    };
    angular::Prices rates;
    std::vector<int> sectors;
    double costDirect=0.,costPaired=0.,costScheduled=0.;
    int directSectors=0;
    void priceStep(const std::vector<Counts>& before,const std::vector<Counts>& direct){
        std::array<StepLedger,4> simple{},mixed{};
        std::array<bool,4> revert{};
        for(size_t i=0;i<point.size();++i)if(sectors[i]>=0){
            const auto group=sectors[i];
            simple[group].add(before[i],direct[i],rates);
            mixed[group].add(before[i],physical[i],rates);
        }
        for(size_t j=0;j<simple.size();++j){
            const auto a=simple[j].work,b=mixed[j].work;
            costDirect+=a;costPaired+=b;costScheduled+=std::min(a,b);
            revert[j]=b>a;
            directSectors+=revert[j];
        }
        if(!directSectors)return;
        // Remove anchor-only extensions as well. A previous evaluated
        // prefix is immutable; only the schedule for this step changes.
        for(size_t i=0;i<point.size();++i)if(sectors[i]>=0 && revert[sectors[i]]){
            auto& p=point[i];
            directFallback+=p.shared() || p.sharedMiddle();
            p.direct=p.logical;
            p.directMiddle=p.logicalMiddle;
            for(int k=0;k<2;++k)physical[i][k]=std::max(before[i][k],direct[i][k]);
        }
    }
    std::vector<Counts> physical;
    std::vector<int> directFloor;
    int lowDiv(size_t i)const{
        if(!factors.empty())return factors[i][0];
        if(rearStep[i])return 2*rearStep[i];
        if(!groups)return stride;
        return divisor;
    }
    int midDiv(size_t i)const{
        if(!factors.empty())return factors[i][1];
        if(rearStep[i])return rearStep[i]/2;
        return groups ? std::max(4,divisor/4):4;
    }
    // At a sparse frontier a single detector can force *both* anchors
    // to double. Reprice the largest requested prefix before launching
    // that work. A direct prefix is never discarded on later rounds.
    // The test only reads counts, never a production Mueller entry.
    void price(int l,int r,int k){
        const auto length=[&](int i){return k?point[i].logicalMiddle:point[i].logical;};
        for(;;){
            int peak=0;
            for(int i=l+1;i<r;++i)
                if(length(i)>physical[i][k])peak=std::max(peak,length(i));
            const int a=physical[l][k],b=physical[r][k];
            if(peak<=std::min(a,b))return;
            const int tax=std::max(0,peak-a)+std::max(0,peak-b);
            long long room=0;
            for(int i=l+1;i<r;++i)if(length(i)>std::min(a,b))
                room+=std::max(0,length(i)-physical[i][k]);
            if(room>tax){
                for(int h:{l,r}){
                    physical[h][k]=std::max(physical[h][k],peak);
                    physical[h][0]=std::max(physical[h][0],physical[h][k]);
                }
                return;
            }
            for(int i=l+1;i<r;++i)if(length(i)==peak && physical[i][k]<peak){
                auto& p=point[i];
                if(k)p.directMiddle=peak;
                p.direct=std::max(p.direct,peak);
                physical[i][k]=peak;
                physical[i][0]=p.direct;
                ++directFallback;
            }
        }
    }
  public:
    AngularControl(const Model& m,const std::vector<double>& theta,
                   const std::vector<angular::Group>& plan,const angular::Prices& cost={}):
        cap(m.cap),stride(1),divisor(1),groups(false),paired(true){
        if(plan.empty())return;
        const int n=int(theta.size());
        int last=-1;
        point.resize(n);
        rates=cost;
        sectors.resize(n);
        for(int i=0;i<n;++i)
            sectors[i]=theta[i]==180. && !m.mesh()?-1:angular::Regions::domain(m,theta[i]);
        factors.assign(n,{1,1});
        interior.assign(n,0);
        physical.resize(n);
        directFloor.resize(n);
        for(int i=0;i<n;++i)point[i].left=point[i].right=i;
        for(const auto& g:plan){
            check(g.l>=0 && g.l>=last && g.r<n && g.r-g.l>=2 &&
                  dyadic(g.factor[0]) && dyadic(g.factor[1]) && g.paired(),
                  "invalid adaptive angular interval");
            last=g.r;
            adaptive.emplace_back(g.l,g.r);
            for(int i=g.l+1;i<g.r;++i){
                auto& p=point[i];
                p.left=g.l;
                p.right=g.r;
                p.weight=(theta[i]-theta[g.l])/(theta[g.r]-theta[g.l]);
                check(p.weight>0. && p.weight<1.,"unordered angular interval");
                factors[i]={g.factor[0],g.factor[1]};
                interior[i]=1;
            }
        }
    }
    AngularControl(bool requested,const Model& m,const std::vector<double>& theta,
                   bool middle=false,bool uniformRear=false):
        cap(m.cap),stride(middle && m.angleGroups?m.groupStep():(middle?16:8)),
        divisor(m.groupDivisor()),groups(middle && m.angleGroups),paired(middle){
        const int n=int(theta.size());
        if(!requested || !m.meshControl || n<2*std::min(stride,16)+1)return;
        // The size-based grid gives k D dtheta <= pi/8. Never bridge a
        // gap in a supplied grid or a change in the incidence distribution.
        const double maxStep=.41*180.*m.lambda/(2.*pi*pi*m.azimuthScale());
        point.resize(n);
        interior.resize(n,0);
        rearStep.resize(n,0);
        bool active=false;
        for(int i=0;i<n;++i)point[i].left=point[i].right=i;
        for(int first=0;first<n;){
            // After beamLast the mixture switches to the uniform azimuth
            // law. Never bridge the transition or include the pole.
            const bool back=uniformRear && paired && theta[first]>m.beamLast() && theta[first]<180.;
            if(!back && !m.guides(theta[first])){++first;continue;}
            int end=first;
            while(end+1<n && theta[end+1]>theta[end] &&
                  theta[end+1]-theta[end]<=maxStep &&
                  (back?theta[end+1]<180.:m.guides(theta[end+1])))++end;
            if(end-first>=(back?32:2*stride)){
                std::fill(interior.begin()+first+1,interior.begin()+end,1);
                for(int l=first;l<end;){
                    int step=back?16:stride;
                    if(back){
                        // The residual varies faster near opposition. Use
                        // the distance to the pole in phase units, never
                        // the observed matrix, to choose the support grid.
                        const double edge=theta[std::min(l+step,end)];
                        const double phase=(180.-edge)*pi/180.*2.*pi*m.azimuthScale()/m.lambda;
                        if(phase<48.)step=4;
                        else if(phase<96.)step=8;
                    }else if(groups){
                        // Bins are indexed in physical units. Never connect
                        // detectors with a different proposal, even on a
                        // custom sub-grid or across a tile split.
                        const double group=m.groupIndex(theta[l]);
                        const int stop=std::min(l+step,end);
                        int last=l;
                        while(last<stop && m.groupIndex(theta[last+1])==group)++last;
                        step=std::max(1,last-l);
                    }
                    const int r=std::min(l+step,end);
                    const int center=(l+r)/2;
                    const double h=(theta[center]-theta[l])/(theta[r]-theta[l]);
                    for(int i=l+1;i<r;++i){
                        auto& p=point[i];
                        if(back)rearStep[i]=uint8_t(step);
                        p.left=l;p.right=r;p.weight=(theta[i]-theta[l])/(theta[r]-theta[l]);
                        if(groups && !back && r-l>=4 && h>=.325 && h<=.675){
                            p.pivot=center;
                            p.pivotWeight=h;
                        }
                        active=true;
                    }
                    l=r;
                }
            }
            first=end+1;
        }
        if(active){
            physical.resize(n);
            if(paired)directFloor.resize(n);
        }
        else point.clear();
    }
    bool enabled() const {return !point.empty();}
    int fallbacks()const{return directFallback;}
    int sectorFallbacks()const{return directSectors;}
    double directWork()const{return costDirect;}
    double proposedWork()const{return costPaired;}
    double scheduledWork()const{return costScheduled;}
    const AngularPrefix* spec(size_t i)const{return enabled()?&point.at(i):nullptr;}
    int evaluated(size_t i,int fallback,int level=0)const{
        return enabled()?physical.at(i).at(level):fallback;
    }
    // Called after fill, before looking at any Mueller value. An anchor
    // may already have 32 times as many samples as it asked for. Use its
    // own full prefix and, inside the interval, only the part that exists
    // at BOTH ends. Do not extend the physical work or reduce the minimum
    // direct counts. All revised estimates go through decide() as usual.
    int reuseAvailable(){
        if(!enabled() || !paired)return 0;
        int changed=0;
        for(size_t i=0;i<point.size();++i){
            auto& p=point[i];
            const int low=p.logical,mid=p.logicalMiddle;
            if(p.left==p.right){
                p.logical=p.direct=physical[i][0];
                p.logicalMiddle=p.directMiddle=physical[i][1];
            }else if(low<cap){
                const auto& a=physical[p.left];
                const auto& b=physical[p.right];
                // At the cap the estimate must be fully direct. A longer
                // support prefix may not bypass that fallback.
                if(p.direct>=minimum)
                    p.logical=std::max(low,int(std::min({1LL*a[0],1LL*b[0],cap/2LL,
                                                       1LL*p.direct*lowDiv(i)})));
                if(p.directMiddle>=512)
                    p.logicalMiddle=std::max(mid,int(std::min({1LL*a[1],1LL*b[1],1LL*p.logical,
                                                             1LL*p.directMiddle*midDiv(i)})));
            }
            if(p.pivot==int(i)){
                p.directMiddle=std::max(p.directMiddle,std::min(p.logicalMiddle,physical[i][1]));
                p.direct=std::max({p.direct,p.directMiddle,std::min(p.logical,physical[i][0])});
            }
            if(p.logical!=low || p.logicalMiddle!=mid)++changed;
        }
        return changed;
    }
    // Consecutive detectors can pass together on an unusually quiet prefix
    // when they share an azimuth proposal. Reuse an incident interval that an
    // actual direct neighbour is about to launch. Limit a short gap to
    // one diffraction width from the nearer endpoint. This is a guard
    // against early stopping, never a substitute for a direct measurement.
    // Decisions use the unchanged schedule to prevent cascades.
    static double bridgeWidth(double wavelength,double diameter){
        if(!(diameter>0. && wavelength>0.) ||
           !std::isfinite(diameter) || !std::isfinite(wavelength))return 0.;
        // The narrowest physical period lambda/D subtends 180 lambda/(pi D)
        // degrees. Each interior detector is within this span of one endpoint.
        return (360./pi)*(wavelength/diameter);
    }
    template<class RowType>
    int includeDirect(const angular::Regions& regions,const std::vector<RowType>& rows,
                      const std::vector<Counts>& requested,std::vector<Counts>& goals,int limit,
                      const std::vector<double>& theta={},double gapDeg=0.)const{
        const auto n=rows.size();
        check(requested.size()==n && goals.size()==n && regions.active.size()==n &&
              (!enabled() || n==point.size()) && (gapDeg<=0. || theta.size()==n),
              "inconsistent direct prefix plans");
        auto direct=[&](size_t i){return !enabled() || point[i].left==point[i].right;};
        const auto scheduled=goals;
        int joined=0;
        for(const auto& z:regions.span)for(int i=z.first+1;i<z.second;++i){
            const auto& have=rows[i].counts;
            if(!direct(i) || have!=requested[i] || have!=scheduled[i] || have[0]>=limit/2)continue;
            const int next=2*have[0];
            if(scheduled[i-1][0]<next)continue;
            int r=i;
            while(gapDeg>0. && r+1<z.second && direct(r+1) &&
                  rows[r+1].counts[0]==have[0] && rows[r+1].counts==requested[r+1] &&
                  rows[r+1].counts==scheduled[r+1] &&
                  theta[r+2]-theta[i-1]<=gapDeg)++r;
            if(scheduled[r+1][0]<next)continue;
            const auto shared=[&](size_t j){
                return direct(j) && rows[j].counts[0]==have[0] &&
                       requested[j][0]==next && scheduled[j][0]==next;
            };
            if(!shared(i-1) && !shared(r+1))continue;
            for(int j=i;j<=r;++j)goals[j][0]=next;
            joined+=r-i+1;
            i=r;
        }
        return joined;
    }
    // A single row can pass on a much shorter prefix than both neighbors.
    // Include it in their next *scheduled* interval if the two intervals
    // coincide. Never start a new round for this, bridge a change of angular
    // law, promote a deferred row, or borrow a neighbor's Mueller matrix.
    template<class RowType>
    int includeIsolated(const std::vector<RowType>& rows,const std::vector<Counts>& requested,
                        std::vector<Counts>& goals)const{
        if(!enabled())return 0;
        check(rows.size()==point.size() && requested.size()==point.size() &&
              goals.size()==point.size(),"inconsistent neighboring prefix plans");
        int joined=0;
        for(size_t i=1;i+1<point.size();++i){
            const auto& n=rows[i].counts;
            if(!interior[i] || n[0]<4096 || n[0]>=cap ||
               requested[i]!=n || goals[i]!=n ||
               requested[i-1]==rows[i-1].counts || requested[i+1]==rows[i+1].counts)continue;
            // Only these two levels can change. In particular the independent
            // high-order and depth-check counts always stay detector-local.
            for(int l=0;l<=1;++l){
                if(rows[i-1].counts[l]!=n[l] || rows[i+1].counts[l]!=n[l])continue;
                const int next=goals[i-1][l];
                if(next!=goals[i+1][l] || next<=n[l] || next>=cap ||
                   (l && next>goals[i][0]))continue;
                goals[i][l]=next;
            }
            if(goals[i]!=n)++joined;
        }
        return joined;
    }
    // A single outstanding detector can force an additional long trace
    // just for its two anchors. Double the short direct prefix first. On
    // a long, isolated row a second trial can add at most N/8 directions.
    // Every trial goes through the regular decision again.
    template<class RowType>
    int refineLocal(const std::vector<RowType>& rows,std::vector<Counts>& goals,
                    bool* repeated=nullptr){
        if(repeated)*repeated=false;
        if(!enabled() || !paired)return 0;
        check(rows.size()==point.size() && goals.size()==point.size(),"invalid local refinement plan");
        size_t advances=0;
        int nextMax=0;
        for(size_t i=0;i<goals.size();++i)if(goals[i][0]>rows[i].counts[0]){
            ++advances;
            nextMax=std::max(nextMax,goals[i][0]);
        }
        if(!advances || advances>std::max<size_t>(1,point.size()/64))return 0;
        std::vector<size_t> subset;
        bool again=false;
        for(size_t i=0;i<goals.size();++i){
            if(goals[i][0]!=nextMax || goals[i][0]<=rows[i].counts[0])continue;
            const auto& p=point[i];
            // If either a detector or an anchor already needs this long
            // prefix directly, keep the shared trace instead.
            const int nominal=p.logical/lowDiv(i);
            // Only a previous local trial at this N authorizes another.
            // Do not indefinitely postpone a full increase, a cap fallback,
            // or any change to levels 1, 2 and 3.
            const bool second=advances==1 && p.logical>=131072 && nextMax<cap &&
                              p.direct==2*nominal && directFloor[i]==p.direct &&
                              p.direct<=p.logical/8;
            if(!p.shared() || p.logical!=rows[i].counts[0] || (p.direct!=nominal && !second) ||
               goals[i][1]>p.logical || directFloor[i]>=2*p.direct ||
               nextMax<=std::min(physical[p.left][0],physical[p.right][0]))return 0;
            again|=second;
            subset.push_back(i);
        }
        for(size_t i:subset){
            directFloor[i]=2*point[i].direct;
            goals[i][0]=point[i].logical;
        }
        if(repeated)*repeated=again;
        return int(subset.size());
    }
    const std::vector<Counts>& targets(const std::vector<Counts>& expected){
        directFallback=0;
        directSectors=0;
        costDirect=costPaired=costScheduled=0.;
        if(!enabled())return expected;
        const auto before=adaptive.empty()?std::vector<Counts>{}:physical;
        check(expected.size()==point.size(),"wrong angular tile size");
        for(size_t i=0;i<point.size();++i){
            auto& p=point[i];
            const auto& goal=expected[i];
            check(goal[0]>=p.logical && goal[0]<=cap && dyadic(goal[0]) &&
                  goal[1]<=goal[0] && goal[1]>=128 && goal[1]>=p.logicalMiddle && dyadic(goal[1]) &&
                  goal[2]>=128 && goal[2]<=goal[1] && dyadic(goal[2]) &&
                  goal[3]>=128 && goal[3]<=goal[2] && dyadic(goal[3]),
                  "invalid angular control counts");
            p.logical=goal[0];
            p.logicalMiddle=goal[1];
            // Fall back to the full direct estimate at the sample cap.
            // A direct difference always needs its matching lower prefix.
            const bool local=p.left==p.right || p.logical==cap ||
                             (!factors.empty() && !physical[i][0]);
            // With a uniform azimuth rule adjacent rows use exactly the
            // same rotation on each incidence, even when lobes cross.
            p.directMiddle=!paired || local ? goal[1] :
                std::min(goal[1],std::max({angular::middleFloor,goal[2],goal[1]/midDiv(i)}));
            p.direct=local ? p.logical :
                     std::min(p.logical,std::max({minimum,p.directMiddle,p.logical/lowDiv(i),
                                                  paired?directFloor[i]:0}));
            if(p.pivot==int(i)){
                p.directMiddle=std::max(p.directMiddle,p.logicalMiddle/2);
                p.direct=std::max({p.direct,p.logical/2,p.directMiddle});
            }
            // Never discard a traced anchor prefix. Only reuseAvailable()
            // can use the extra rows beyond the planned logical targets.
            const auto prior=physical[i];
            if(!factors.empty() && p.left!=p.right){
                p.directMiddle=std::max(p.directMiddle,prior[1]);
                p.direct=std::max({p.direct,p.directMiddle,prior[0]});
            }
            physical[i]=goal;
            physical[i][0]=std::max(prior[0],p.direct);
            physical[i][1]=std::max(prior[1],p.directMiddle);
        }
        if(!adaptive.empty()){
            for(auto bounds:adaptive){
                price(bounds.first,bounds.second,1);
                price(bounds.first,bounds.second,0);
            }
            priceStep(before,expected);
            return physical;
        }
        for(const auto& p:point)if(p.shared() || p.sharedMiddle()){
            if(p.pivot>=0){
                auto& n=physical[p.pivot];
                if(p.sharedMiddle())n[1]=std::max(n[1],p.logicalMiddle/2);
                n[0]=std::max({n[0],n[1],p.shared()?p.logical/2:0});
            }
            for(int j:{p.left,p.right}){
                if(p.sharedMiddle())physical[j][1]=std::max(physical[j][1],p.logicalMiddle);
                physical[j][0]=std::max({physical[j][0],physical[j][1],p.shared()?p.logical:0});
            }
        }
        return physical;
    }
};
}

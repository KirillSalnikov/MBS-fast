// Pack only rows already requested by the current estimator.  The old
// backfill is deliberately conservative for an indivisible interpolation
// stencil.  On a trace-bound device another *whole* stencil can use the
// same Sobol interval without paying for another ray tree.
struct TracePackDecision {
    size_t added=0,cohorts=0,trials=0,retainedCohorts=0;
    bool requiredOnly=false,leading=false;
    double priorPartition=0,proposedPartition=0;
    double wait=0,aggregate=0,recent=-1,base=0,separate=0,combined=0;
};
template<class Forecast>
TracePackDecision PackWaitingTraceRows(
        const Engine& e,const Budgets& current,const Budgets& wanted,
        const std::vector<size_t>& ids,const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const Budgets* residual,Budgets& selected,WorkForecast& price,
        const WorkForecast& original,double budget,const Forecast& estimate,
        const std::vector<int>* depths=nullptr,bool shortened=false,
        const Budgets* required=nullptr,bool leadingIntervalsOnly=false){
    TracePackDecision decision;
    // A missing profile for a different future interval need not serialize
    // the priced subset. Require complete forecasts for the selected packet,
    // the candidate in isolation and the joint packet in every case.
    const bool subset=!original.profiled&&e.pricedSubround&&e.unknownRoundFeedback&&e.executionRound>=0;
    // The wider policy is restricted to *already failed* prefix checks.
    // Other work and unknown-price subrounds keep the narrow policy below.
    if(required&&(!original.profiled||!price.packetRates||shortened||price.seconds>budget))return decision;
    if(!e.config.useGpu||!e.coherent||e.go||!e.nonconvexGeometry||!e.local||
       !e.productivePadding||!e.angularCache||(e.controls&&!e.sharedMeans)||
       !e.incremental||!e.QueueEnabled()||RoundPhysicalGpus(e)!=1||
       e.nativeProfiledBlocks<4||!(e.nativeProcessingSeconds>0.)||
       (!original.profiled&&!subset)||!price.profiled||!price.jobs||!(price.seconds>0.)||
       (!subset&&!(original.seconds>price.seconds))||current.empty()||rank.empty())return decision;
    decision.aggregate=e.nativePreparedWaitSeconds/e.nativeProcessingSeconds;
    if(!std::isfinite(decision.aggregate)||decision.aggregate<0||decision.aggregate>1.0001)return decision;
    // Do not infer demand from nearby angles. Check the exact phi rule,
    // level, prefix bounds and any fixed residual assigned at this round.
    using Interval=std::tuple<int,size_t,int,int,int>;
    auto recipe=[&](size_t l,size_t id,int end){
        return Interval(e.PhiForTheta(id),l,current[l][id],end,residual?residual->at(l)[id]:0);
    };
    std::map<Interval,size_t> scheduled;
    std::set<size_t> seen;
    for(size_t id:ids)for(size_t l=0;l<current.size();++l){
        if(selected[l][id]<=current[l][id])continue;
        seen.insert(id);
        if(seen.size()>=256)return decision;
        ++scheduled[recipe(l,id,selected[l][id])];
    }
    if(seen.empty())return decision;
    // A direct row can outrank an interpolated output already admitted to
    // this round. Keep that output but reserve new slots for the leading
    // trace. Otherwise cheap intervals from its stencil can crowd it out.
    std::set<Interval> leadingIntervals;
    if(leadingIntervalsOnly){
        for(size_t id:rank.front().second)for(size_t l=0;l<current.size();++l)
            if(selected[l][id]>current[l][id])leadingIntervals.insert(recipe(l,id,selected[l][id]));
    }
    // A region may contain several unrelated prefix intervals. A measured
    // stall can only widen a matching interval, never open a new trace.
    const auto widthLimit=[](double fraction)->size_t{
        return fraction>=.75?256: fraction>=.65?128: fraction>=.50?64: fraction>=.35?24:0;
    };
    std::map<Interval,size_t> spare;
    for(const auto& item:scheduled){
        if(leadingIntervalsOnly&&!leadingIntervals.count(item.first))continue;
        const auto level=std::get<1>(item.first);
        const double recent=(depths&&level<depths->size())?
            e.MatchingTraceWait((*depths)[level],std::get<0>(item.first),item.second):-1.;
        decision.recent=std::max(decision.recent,recent);
        const double wait=std::max(decision.aggregate,recent);
        const size_t limit=required?(wait>=.50?128:0):widthLimit(wait);
        if(item.second<limit)spare[item.first]=limit-item.second;
    }
    decision.wait=std::max(decision.aggregate,decision.recent);
    if(spare.empty())return decision;
    const auto occupied=seen;
    std::vector<size_t> extras,ends;
    for(const auto& item:rank){
        std::set<size_t> candidate;
        std::map<Interval,size_t> used;
        bool eligible=true;
        for(size_t id:item.second){
            if(seen.count(id)&&!occupied.count(id))continue;
            if(candidate.count(id))continue;
            for(size_t l=0;l<current.size();++l){
                const int next=wanted[l][id];
                if(next<=selected[l][id])continue;
                // Do not extend an existing partial allocation or open a
                // different interval merely to get a wider diffraction grid.
                if(occupied.count(id)||selected[l][id]!=current[l][id]||
                   (required&&next>required->at(l).at(id))){
                    eligible=false;break;
                }
                const auto key=recipe(l,id,next);
                const auto room=spare.find(key);
                if(room==spare.end()||++used[key]>room->second){eligible=false;break;}
                candidate.insert(id);
            }
            if(!eligible)break;
        }
        // Charge overlapping stencils only for their new rows, on each
        // affected interval. Retain the global memory/work bound as well.
        if(!eligible||candidate.empty()||seen.size()+candidate.size()>256)continue;
        for(const auto& part:used)spare.at(part.first)-=part.second;
        seen.insert(candidate.begin(),candidate.end());
        extras.insert(extras.end(),candidate.begin(),candidate.end());
        ends.push_back(extras.size());
        if(seen.size()==256)break;
    }
    if(ends.empty())return decision;
    // Only the original price sets the latency bound; repeated admissions
    // must not compound that allowance. Account for all 8 scrambles,
    // correction legs and interpolation via the normal round forecaster.
    decision.base=price.seconds;
    // When the previous pass had to shorten a 4x (or larger) request, never
    // undo the reduction or increase a forecast that already exceeds budget.
    const double limit=required?budget:
        std::max(budget,price.seconds)+((shortened||subset)?0.:std::min(.12*price.seconds,budget/10.));
    const auto admit=[&](size_t groups,WorkForecast& accepted){
        ++decision.trials;
        const size_t width=ends[groups-1];
        Budgets joint=selected,separate=current;
        for(size_t n=0;n<width;++n){
            const auto id=extras[n];
            for(size_t l=0;l<current.size();++l)joint[l][id]=separate[l][id]=wanted[l][id];
        }
        const auto together=estimate(joint);
        if(!together.profiled||together.jobs!=price.jobs||!(together.seconds>0.)||
            (required&&!together.packetRateJobs)||
            together.seconds>limit||(!subset&&together.seconds>=original.seconds&&
                !(required&&joint==wanted&&together.seconds==original.seconds)))return false;
        const auto apart=estimate(separate);
        if(!apart.profiled||!apart.jobs||!std::isfinite(apart.seconds)||!(apart.seconds>0.)||
           together.seconds>price.seconds+(required?.80:.25)*apart.seconds||
           together.seconds>.85*(price.seconds+apart.seconds))return false;
        decision.requiredOnly=required!=nullptr;
        decision.added=width;decision.cohorts=groups;
        decision.separate=apart.seconds;decision.combined=together.seconds;
        accepted=together;return true;
    };
    // First try all eligible rows. If that fails, refine the first feasible
    // width instead of stopping at a half-empty packet. Only actual, fully
    // priced successes can be committed, even with non-monotone cache costs.
    size_t low=0,high=ends.size();WorkForecast accepted;
    if(!admit(high,accepted)){
        while(high>low+1&&decision.trials<9){
            const auto mid=low+(high-low)/2;
            if(admit(mid,accepted))low=mid;
            else high=mid;
        }
    }
    if(decision.added){
        for(size_t n=0;n<decision.added;++n)
            for(size_t l=0;l<current.size();++l)selected[l][extras[n]]=wanted[l][extras[n]];
        price=accepted;
    }
    return decision;
}

// Price the first complete error cohort *before* unrelated intervals consume
// the round. In particular a cheap 512->1024 can crowd out many directions
// which need exactly the 4096->8192 trace of the highest priority output.
// Compare the cost of doing the same union of work in both orders. Never
// displace a coupled output, split a prefix, or credit shared residual work
// twice in this comparison.
template<class Forecast>
TracePackDecision PackRequiredTraceRows(
        const Engine& e,const Budgets& current,const Budgets& step,
        const std::vector<size_t>& ids,const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const Budgets* residual,Budgets& selected,WorkForecast& price,
        const WorkForecast& original,double budget,const Forecast& estimate,
        const std::vector<int>& depths,const Budgets& required,const std::set<size_t>& coupled){
    if(rank.empty()||!original.profiled||!(original.seconds>0.))return {};
    const auto fixed=estimate(current);
    if(!fixed.profiled||fixed.jobs||fixed.seconds!=0.)return {};
    Budgets lead=current;
    for(size_t id:rank.front().second)for(size_t l=0;l<current.size();++l)
        lead[l][id]=step[l][id];
    size_t retained=0;
    if(!coupled.empty()&&rank.front().second.size()==1&&!coupled.count(rank.front().second.front())){
        for(const auto& group:rank){
            bool kept=false;
            for(size_t id:group.second)if(coupled.count(id)){
                for(size_t l=0;l<current.size();++l)if(selected[l][id]>lead[l][id]){
                    lead[l][id]=selected[l][id];kept=true;
                }
            }
            retained+=kept;
        }
    }
    auto leadPrice=estimate(lead);
    auto pack=PackWaitingTraceRows(e,current,step,ids,rank,residual,lead,leadPrice,
        original,budget,estimate,&depths,false,&required,retained>0);
    if(!pack.added)return {};
    Budgets deferred=current,added=current;
    size_t take=0,leave=0;
    for(size_t id:ids)for(size_t l=0;l<current.size();++l){
        if(selected[l][id]==lead[l][id])continue;
        if(lead[l][id]==current[l][id]){
            if(coupled.count(id))return {};
            deferred[l][id]=selected[l][id];++leave;
        }else if(selected[l][id]==current[l][id]){
            added[l][id]=lead[l][id];++take;
        }else return {};
    }
    if(!take||take<=leave)return {};
    const auto baseline=estimate(selected),next=estimate(added),later=estimate(deferred);
    if(!baseline.profiled||!next.profiled||!later.profiled||!next.jobs||
       leadPrice.jobs+later.jobs>baseline.jobs+next.jobs)return {};
    pack.priorPartition=baseline.seconds+next.seconds;
    pack.proposedPartition=leadPrice.seconds+later.seconds;
    if(!(pack.proposedPartition<(leave?.95:1.)*pack.priorPartition))return {};
    pack.leading=true;pack.retainedCohorts=retained;
    selected=std::move(lead);price=leadPrice;
    return pack;
}

// Pack only rows already requested by the current estimator.  The old
// backfill is deliberately conservative for an indivisible interpolation
// stencil.  On a trace-bound device another *whole* stencil can use the
// same Sobol interval without paying for another ray tree.
struct TracePackDecision {
    size_t added=0,cohorts=0,trials=0;
    double wait=0,base=0,separate=0,combined=0;
};
template<class Forecast>
TracePackDecision PackWaitingTraceRows(
        const Engine& e,const Budgets& current,const Budgets& wanted,
        const std::vector<size_t>& ids,const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const Budgets* residual,Budgets& selected,WorkForecast& price,
        const WorkForecast& original,double budget,const Forecast& estimate){
    TracePackDecision decision;
    if(!e.config.useGpu||!e.coherent||e.go||!e.nonconvexGeometry||!e.local||
       !e.productivePadding||!e.angularCache||(e.controls&&!e.sharedMeans)||
       !e.incremental||!e.QueueEnabled()||RoundPhysicalGpus(e)!=1||
       e.nativeProfiledBlocks<4||!(e.nativeProcessingSeconds>0.)||
       !original.profiled||!price.profiled||!price.jobs||!(price.seconds>0.)||
       !(original.seconds>price.seconds)||current.empty()||rank.empty())return decision;
    decision.wait=e.nativePreparedWaitSeconds/e.nativeProcessingSeconds;
    if(!std::isfinite(decision.wait)||decision.wait<.35||decision.wait>1.0001)return decision;
    // Do not infer demand from nearby angles. Check the exact phi rule,
    // level, prefix bounds and any fixed residual assigned at this round.
    using Interval=std::tuple<int,size_t,int,int,int>;
    auto recipe=[&](size_t l,size_t id,int end){
        return Interval(e.PhiForTheta(id),l,current[l][id],end,residual?residual->at(l)[id]:0);
    };
    std::set<Interval> scheduled;
    std::set<size_t> seen;
    // Upper bounds only. Size will be cut back again by the cost gate.
    // Wide packets matter on consumer GPUs with long CPU trace stages.
    const size_t cap=decision.wait>=.75?256:decision.wait>=.65?128:decision.wait>=.5?64:24;
    for(size_t id:ids)for(size_t l=0;l<current.size();++l){
        if(selected[l][id]<=current[l][id])continue;
        seen.insert(id);
        if(seen.size()>=cap)return decision;
        scheduled.insert(recipe(l,id,selected[l][id]));
    }
    if(seen.empty())return decision;
    const auto occupied=seen;
    std::vector<size_t> extras,ends;
    for(const auto& item:rank){
        std::set<size_t> candidate;
        bool eligible=true;
        for(size_t id:item.second){
            for(size_t l=0;l<current.size();++l){
                const int next=wanted[l][id];
                if(next<=selected[l][id])continue;
                // Do not extend an existing partial allocation or open a
                // different interval merely to get a wider diffraction grid.
                if(occupied.count(id)){eligible=false;break;}
                if(selected[l][id]!=current[l][id]||
                   !scheduled.count(recipe(l,id,next))){eligible=false;break;}
                if(!seen.count(id))candidate.insert(id);
            }
            if(!eligible)break;
        }
        if(!eligible||candidate.empty()||seen.size()+candidate.size()>cap)continue;
        seen.insert(candidate.begin(),candidate.end());
        extras.insert(extras.end(),candidate.begin(),candidate.end());
        ends.push_back(extras.size());
        if(seen.size()==cap)break;
    }
    if(ends.empty())return decision;
    // Only the original price sets the latency bound; repeated admissions
    // must not compound that allowance. Account for all 8 scrambles,
    // correction legs and interpolation via the normal round forecaster.
    decision.base=price.seconds;
    const double limit=std::max(budget,price.seconds)+std::min(.12*price.seconds,budget/10.);
    for(size_t groups=ends.size();groups&&decision.trials<9;groups/=2){
        ++decision.trials;
        const size_t width=ends[groups-1];
        Budgets joint=selected,separate=current;
        for(size_t n=0;n<width;++n){
            const auto id=extras[n];
            for(size_t l=0;l<current.size();++l)joint[l][id]=separate[l][id]=wanted[l][id];
        }
        const auto together=estimate(joint);
        if(!together.profiled||together.jobs!=price.jobs||!(together.seconds>0.)||
            together.seconds>limit||together.seconds>=original.seconds)continue;
        const auto apart=estimate(separate);
        if(!apart.profiled||!apart.jobs||!(apart.seconds>0.)||
           together.seconds>price.seconds+.25*apart.seconds||
           together.seconds>.85*(price.seconds+apart.seconds))continue;
        decision.added=width;decision.cohorts=groups;
        decision.separate=apart.seconds;decision.combined=together.seconds;
        selected.swap(joint);price=together;break;
    }
    return decision;
}

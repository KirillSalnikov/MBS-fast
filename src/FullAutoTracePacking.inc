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
// The latency limiter can leave an expensive, indivisible stencil alone in
// a round. A different target elsewhere can also lack a timing profile.
// Neither prevents using spare diffraction capacity on an *existing* base
// trace. Only failed prefix tests request these extra rows. A 4x stencil
// 2048 -> 8192 can carry 4096 -> 8192, since both workers request [0,8192).
// Do not subdivide a stencil, extend an unrequested count or add a new leaf.
struct BaseTraceFill {
    size_t rows=0,groups=0,unchangedUnpricedJobs=0;
    double before=0,after=0;
    std::string windows="[]";
};
// At the same depth a fresh N -> 4N refinement and an outstanding
// N -> 2N prefix check request the identical fast [N, 2N) window.
// Keep every admitted 4N target intact. Only open the smaller grid when
// the entire distinct estimator fits, even if the worker refuses to merge.
struct IntermediateTraceFill {
    size_t rows=0,anchors=0;
    int start=0;
    double before=0,after=0;
};
template<class Quote>
IntermediateTraceFill FillIntermediateTrace(Engine& e,AdditionalWork& work,
        const Budgets& current,const Budgets& wanted,const Budgets& required,
        const Budgets& residual,const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const std::set<size_t>& coupled,Budgets& selected,WorkForecast& price,
        const Quote& quote,double budget,int n=512){
    IntermediateTraceFill out;
    if(e.seeds.size()!=8||!price.profiled||!price.childQuote||!price.jobs||!(price.seconds>0.&&price.seconds<budget)||
       !e.ShareCutoffSlices()||!e.extendCutoffChild||!e.nonconvexGeometry||!e.incremental||
       !e.local||!e.angularCache||!e.config.useGpu||!e.QueueEnabled()||
       !e.kernel.pipeline||!e.balancedCorrection||RoundPhysicalGpus(e)!=1||
       depths.empty()||depths.front()<6||!e.pricedSubround)return out;
    // At 512 the off correction stays at 64. At 2048 a 2x request
    // needs just the fast [2048,4096) and balanced [256,512) windows
    // already inside the 4x request, provided all three other terms are
    // cached. Leave the 4x off [64,128) suffix on its original directions.
    if(n!=512&&n!=2048)return out;
    const int depth=depths.front();
    if(e.orientationBlock<4*n||e.maxTheta<10)return out;
    std::vector<size_t> anchors;
    size_t active=0;
    for(size_t id:ids){
        const int end=selected[0][id];
        if(end<=current[0][id])continue;
        if(++active>=128||end==2*n)return out;
        if(end==4*n){
            if(current[0][id]!=n||!coupled.count(id))return out;
            anchors.push_back(id);
        }
    }
    if(anchors.size()<2||anchors.size()>8)return out;
    const auto limit=std::min(size_t(std::min(64,e.maxTheta)),work.SpareTraceWidth(depth,2*n,anchors.size()));
    if(limit<anchors.size()+8)return out;
    auto ready=[&](size_t id){
        const int r=residual[0][id];const double t=e.theta[id];
        return r>0&&r<=n&&(n==512||work.HasStagedSuffixInputs(depth,2*n,{t}))&&
            work.FreshTraceRow(depth,2*n,t)&&
            work.HasBasePrefix(depth,n,t,true)&&work.HasBasePrefix(depth,r,t,false)&&
            !work.HasStartedTrace(depth,2*n,t);
    };
    for(size_t id:anchors){
        const double t=e.theta[id];
        if(!ready(id)||!work.FreshTraceRow(depth,4*n,t)||work.HasStartedTrace(depth,4*n,t))return out;
    }
    std::vector<size_t> extra;
    size_t tested=0;
    for(const auto& item:rank){
        if(item.second.size()!=1)continue;
        const auto id=item.second.front();
        if(coupled.count(id)||current[0][id]!=n||required[0][id]!=2*n||wanted[0][id]<2*n)continue;
        bool untouched=true;
        for(size_t i=0;i<current.size();++i)untouched&=selected[i][id]==current[i][id];
        if(!untouched||std::find(extra.begin(),extra.end(),id)!=extra.end())continue;
        if(++tested>128)break;
        if(!ready(id))continue;
        extra.push_back(id);
        if(extra.size()+anchors.size()>=limit)break;
    }
    // Keep the entire extra estimator within the round budget even if the
    // workers cannot merge. For two common intervals, require at least twice
    // as much relative row growth as the price increase. Bound the search
    // and keep the original ranking when the full width does not fit.
    if(extra.size()<8||extra.size()*3<active)return out;
    const size_t stride=n==512?extra.size():4;
    for(size_t take=extra.size();take>=8&&take*3>=active;take-=stride){
        auto together=selected;
        for(size_t i=0;i<take;++i)together[0][extra[i]]=2*n;
        const auto next=quote(together);
        const double factor=n==512?1.30:1.+std::min(.50,.5*double(take)/active);
        if(!next.profiled||next.jobs<price.jobs||next.jobs>price.jobs+5*e.seeds.size()||
           !(next.seconds>0.&&next.seconds<=std::min(budget,factor*price.seconds)))continue;
        out.rows=take;out.anchors=anchors.size();out.start=n;
        out.before=price.seconds;out.after=next.seconds;
        selected.swap(together);price=next;
        break;
    }
    return out;
}

// A correction compares two depths on the same orientations. A short packet
// at the upper depth can carry other failed interpolation supports only when
// the lower side already exists, including its residual and prior estimates.
// The lower samples and the interpolation counts stay frozen.
struct CorrectionTraceFill {
    std::vector<size_t> rows;
    size_t anchors=0,cohorts=0,capacity=0;
    double before=0,after=0,apart=0;
};
template<class Quote>
CorrectionTraceFill FillCorrectionTraces(Engine& e,AdditionalWork& work,
        const Budgets& current,const Budgets& wanted,const Budgets& residual,
        const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<RoundOutputPriority>& supports,const std::set<size_t>& coupled,
        Budgets& selected,WorkForecast& price,const Quote& quote,double ceiling){
    if(supports.empty()||depths.size()<2||depths[0]<6||depths[1]!=depths[0]+2||
       !e.ShareCutoffSlices()||!e.extendCutoffChild||!e.pricedSubround||!e.nonconvexGeometry||
       !e.config.useGpu||!e.kernel.pipeline||!e.balancedCorrection||!e.local||
       !e.QueueEnabled()||!e.incremental||!e.angularCache||RoundPhysicalGpus(e)!=1||
       e.orientationBlock<512||e.maxTheta<4||!price.profiled||!price.childQuote||!price.jobs||
       !(price.seconds>0.&&price.seconds<ceiling)||!std::isfinite(ceiling))return {};
    const int lower=depths[0],upper=depths[1];
    std::vector<size_t> anchors;
    for(size_t id:ids)if(selected[1][id]==512&&current[1][id]<512){
        if(current[1][id]!=256||anchors.size()>=8)return {};
        anchors.push_back(id);
    }
    const size_t limit=std::min(size_t(e.maxTheta),work.CorrectionTraceWidth(upper,anchors.size()));
    if(limit<anchors.size()+2)return {};
    auto ready=[&](size_t id){
        const double t=e.theta[id];
        const int guard=residual[1][id];
        return guard>0&&guard<=256&&work.FreshTraceRow(upper,512,t)&&
               !work.HasStartedTrace(upper,512,t)&&!work.HasStartedTrace(upper,64,t)&&
               work.HasBasePrefix(lower,512,t,false)&&work.HasBasePrefix(upper,256,t,false)&&
               work.HasBasePrefix(lower,256,t,false)&&
               (guard==256||(work.HasBasePrefix(upper,guard,t,false)&&
                             work.HasBasePrefix(lower,guard,t,false)));
    };
    for(size_t id:anchors)if(!ready(id))return {};
    std::vector<const RoundOutputPriority*> order;
    for(const auto& item:supports)if(std::isfinite(item.error)&&item.error>0.&&
       !item.nodes.empty()&&item.nodes.size()<=5)order.push_back(&item);
    std::stable_sort(order.begin(),order.end(),[](const RoundOutputPriority* a,const RoundOutputPriority* b){
        return a->error>b->error;
    });
    std::vector<size_t> extras,ends;
    std::map<size_t,bool> checked;
    for(const auto* item:order){
        if(anchors.size()+extras.size()>=limit||checked.size()>=128)break;
        std::set<size_t> group;
        bool ok=true;
        for(size_t id:item->nodes){
            if(!std::binary_search(ids.begin(),ids.end(),id)){ok=false;break;}
            if(selected[1][id]>=Doubled(e,current[1][id])||
               std::find(extras.begin(),extras.end(),id)!=extras.end())continue;
            if(current[1][id]!=256||wanted[1][id]!=512||coupled.count(id)||
               anchors.size()+extras.size()+group.size()>=limit){ok=false;break;}
            for(size_t l=0;l<current.size();++l)if(selected[l][id]!=current[l][id])ok=false;
            if(!ok)break;
            if(!checked.count(id))checked[id]=ready(id);
            if(!checked[id]){ok=false;break;}
            group.insert(id);
        }
        if(!ok||group.empty())continue;
        extras.insert(extras.end(),group.begin(),group.end());
        ends.push_back(extras.size());
    }
    // Keep an entire support group or defer it. Charge the proposed work
    // even if the native worker embeds F_64 in F_512. No new native leaf,
    // no lost seeds and no discount for outstanding residual work.
    for(size_t k=ends.size();k;k/=2){
        const size_t add=ends[k-1];
        if(add<2)break;
        auto candidate=selected;
        std::vector<double> extra;
        for(size_t j=0;j<add;++j){
            candidate[1][extras[j]]=512;
            extra.push_back(e.theta[extras[j]]);
        }
        const auto both=quote(candidate);
        if(!both.profiled||both.jobs!=price.jobs||both.coveredScrambles!=price.coveredScrambles||
           both.childJobs<price.childJobs||!(both.seconds>0.&&both.seconds<=ceiling))continue;
        std::sort(extra.begin(),extra.end());
        const auto apart=work.Forecast({{512,0,upper,0,extra}},price.packetRates,true);
        if(!apart.profiled||!apart.jobs||!(apart.seconds>0.)||!std::isfinite(apart.seconds)||
           !(both.seconds-price.seconds<.60*apart.seconds))continue;
        CorrectionTraceFill result;
        result.rows.assign(extras.begin(),extras.begin()+add);
        result.anchors=anchors.size();result.cohorts=k;result.capacity=limit;
        result.before=price.seconds;result.after=both.seconds;result.apart=apart.seconds;
        selected.swap(candidate);price=both;
        return result;
    }
    return {};
}

// Refinement of a failing interpolated output can request several neighbouring
// rows at once. These rows need not have failed the separate prefix test.
// Retain the requested sets so that filling a spare interval will not split
// a set merely because a different tolerance happened to fail first.
struct OutputTraceFill {
    std::vector<size_t> ids;
    size_t cohorts=0,measuredRows=0;
    std::vector<size_t> cached;
    double cachedTogether=0,cachedApart=0;
    double before=0,after=0,apart=0;
    static std::string FormatIds(const std::vector<size_t>& ids){
        std::ostringstream s;s<<'[';
        for(size_t i=0;i<ids.size();++i){if(i)s<<',';s<<ids[i];}
        s<<']';return s.str();
    }
    std::string Ids()const{return FormatIds(ids);}
    std::string CacheIds()const{return FormatIds(cached);}
};
template<class Quote>
OutputTraceFill FillFailedOutputTraces(
        Engine& e,AdditionalWork& work,const Budgets& current,const Budgets& wanted,
        const Budgets* residual,const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<RoundOutputPriority>& failed,const std::set<size_t>& coupled,
        Budgets& selected,WorkForecast& price,const Quote& quote,double budget,
        const BaseTraceFill& prior,const TracePackDecision& pack){
    if(failed.empty()||!e.ShareCutoffSlices()||!e.extendCutoffChild||!e.nonconvexGeometry||
       !e.config.useGpu||!e.local||!e.incremental||!e.angularCache||!e.QueueEnabled()||
       !e.balancedCorrection||!e.kernel.pipeline||RoundPhysicalGpus(e)!=1||!residual||
       depths.empty()||depths.front()<6||!price.profiled||!price.jobs||
       !(price.seconds>budget)||!std::isfinite(price.seconds))return {};
    // Share the latency allowance with earlier passes. Never spend the same
    // allowance twice, even if the primary estimate was already over budget.
    double origin=prior.rows?prior.before:price.seconds;
    if(pack.added&&pack.base>0.)origin=std::min(origin,pack.base);
    const double limit=1.20*origin;
    if(!(price.seconds<limit))return {};
    const int depth=depths.front();
    struct Bin {size_t width=0,limit=0;bool doubles=true,anchor=false,measured=false;};
    std::map<int,Bin> bins;
    size_t occupied=0;
    for(size_t id:ids){
        const int end=selected[0][id];
        if(end<=current[0][id])continue;
        if(++occupied>=128)return {};
        auto& b=bins[end];++b.width;
        b.doubles=b.doubles&&2LL*current[0][id]==end;
        b.anchor=b.anchor||work.FreshTraceRow(depth,end,e.theta[id]);
    }
    bool room=false;
    for(auto& p:bins){
        const int n=p.first;auto& b=p.second;
        if(n<1024||n>e.orientationBlock||!b.anchor||!b.doubles||b.width>=48)continue;
        b.limit=std::min(size_t(48),work.SpareTraceWidth(depth,n,b.width));
        // A new CPU allocation can have replicated timings for *other*
        // lengths before the first narrow run at this length. Use the same
        // checks as for mandatory rows. Reserve all previously measured bins
        // and never reshape a window with even one saved child on any seed.
        if(!b.limit&&b.width<24){
            const auto measured=std::min(size_t(24),std::max(work.ObservedSuffixWidth(depth,n,b.width),
                std::max(work.NearbyTraceWidth(depth,n,b.width),work.PairedTraceWidth(depth,n,b.width))));
            if(measured>b.width){
                bool fresh=true;
                for(size_t id:ids)if(selected[0][id]==n&&current[0][id]<n&&
                    (!work.FreshTraceRow(depth,n,e.theta[id])||work.HasStartedTrace(depth,n,e.theta[id]))){
                    fresh=false;break;
                }
                if(fresh){b.limit=measured;b.measured=true;}
            }
        }
        room=room||b.limit>b.width;
    }
    if(!room)return {};
    std::vector<const RoundOutputPriority*> order;
    for(const auto& item:failed)if(std::isfinite(item.error)&&item.error>0.
       &&!item.nodes.empty()&&item.nodes.size()<=5)order.push_back(&item);
    std::stable_sort(order.begin(),order.end(),[](const RoundOutputPriority* a,const RoundOutputPriority* b){
        return a->error>b->error;
    });
    std::map<size_t,bool> checked;
    std::set<size_t> assigned;
    std::vector<size_t> extras,ends;
    for(const auto* item:order){
        if(checked.size()>=512||occupied+extras.size()>=128)break;
        std::set<size_t> group;
        std::map<int,size_t> added;
        bool eligible=true;
        for(size_t id:item->nodes){
            if(!std::binary_search(ids.begin(),ids.end(),id)){eligible=false;break;}
            const int end=wanted[0][id];
            if(end<=current[0][id]){eligible=false;break;}
            if(selected[0][id]>=end||assigned.count(id)||group.count(id))continue;
            auto it=bins.find(end);
            if(it==bins.end()||coupled.count(id)||2LL*current[0][id]!=end||
               it->second.width+added[end]>=it->second.limit){eligible=false;break;}
            ++added[end];
            for(size_t l=0;l<current.size();++l)
                if(selected[l][id]!=current[l][id]||(l&&wanted[l][id]!=current[l][id]))eligible=false;
            if(!eligible)break;
            const double angle=e.theta[id];
            const int guard=residual->front()[id];
            if(!checked.count(id))checked[id]=guard>0&&guard<=current[0][id]&&
                work.FreshTraceRow(depth,end,angle)&&!work.HasStartedTrace(depth,end,angle)&&
                work.HasBasePrefix(depth,end/2,angle,true)&&
                work.HasBasePrefix(depth,guard,angle,false);
            if(!checked[id]){eligible=false;break;}
            group.insert(id);
        }
        if(!eligible||group.empty()||occupied+extras.size()+group.size()>128)continue;
        for(const auto& a:added)bins.at(a.first).width+=a.second;
        assigned.insert(group.begin(),group.end());
        extras.insert(extras.end(),group.begin(),group.end());
        ends.push_back(extras.size());
    }
    OutputTraceFill out;
    auto consider=[&](size_t k){
        auto together=selected,apart=current;
        for(size_t j=0;j<ends[k-1];++j){
            const size_t id=extras[j];
            together[0][id]=apart[0][id]=wanted[0][id];
        }
        const auto both=quote(together);
        if(!both.profiled||both.jobs!=price.jobs||!(both.seconds>0.)||!(both.seconds<=limit))return false;
        const auto extra=quote(apart);
        if(!extra.profiled||!extra.jobs||!(extra.seconds>0.)||!std::isfinite(extra.seconds)||
           both.seconds>price.seconds+.70*extra.seconds||
           both.seconds>.85*(price.seconds+extra.seconds))return false;
        out.ids.assign(extras.begin(),extras.begin()+ends[k-1]);
        for(size_t id:out.ids)out.measuredRows+=bins.at(wanted[0][id]).measured;
        out.cohorts=k;out.before=price.seconds;out.after=both.seconds;out.apart=extra.seconds;
        price=both;selected.swap(together);return true;
    };
    // A smaller complete group can still fit if the union was too expensive.
    for(size_t k=ends.size();k;k/=2)if(consider(k))return out;
    // No whole stencil was accepted. Remove provisional reservations
    // before sizing a cache-only pass on the original production rows.
    for(size_t id:extras)--bins.at(wanted[0][id]).width;
    // A mixed stencil can need, e.g., two rows at 32768 and three at
    // 16384. If there is no 16384 window in this round we must not publish
    // a partial stencil. We can still evaluate the 32768 rows on a pending
    // trace and leave their eight verified native prefixes in the cache.
    // Any later admission still has to go through the ordinary estimator.
    if(e.executionRound>=0 && e.executionRound<e.roundLimit-2 &&
       e.traceLookahead.round<0 && e.executionPhase=="active" && e.thetaPhi.empty()){
        for(auto it=bins.rbegin();it!=bins.rend();++it){
            const int end=it->first;const auto& bin=it->second;
            if(end<4096||bin.width<2||bin.width>8||bin.limit<bin.width+2||bin.measured)continue;
            Engine::TraceLookahead plan;
            plan.round=e.executionRound+1;plan.depth=depth;plan.count=end;plan.phi=e.phi;
            for(size_t id:ids)if(selected[0][id]==end&&current[0][id]<end){
                const double angle=e.theta[id];
                if(!work.FreshTraceRow(depth,end,angle)||work.HasStartedTrace(depth,end,angle)||
                   !work.HasBasePrefix(depth,end/2,angle,true))break;
                plan.anchors.push_back(angle);
            }
            if(plan.anchors.size()!=bin.width)continue;
            const size_t cap=std::min({size_t(8),bin.limit-bin.width,128-occupied});
            std::vector<size_t> rows;
            std::set<size_t> seen;
            for(const auto* item:order){
                if(rows.size()>=cap||seen.size()>=512)break;
                if(item->nodes.size()<2)continue;
                for(size_t id:item->nodes){
                    if(!std::binary_search(ids.begin(),ids.end(),id)||!seen.insert(id).second||
                       coupled.count(id)||wanted[0][id]!=end||2LL*current[0][id]!=end||
                       selected[0][id]!=current[0][id])continue;
                    bool single=true;
                    for(size_t l=1;l<current.size();++l)
                        if(selected[l][id]!=current[l][id]||wanted[l][id]!=current[l][id])single=false;
                    const int guard=residual->front()[id];const double x=e.theta[id];
                    if(!single||guard<=0||guard>current[0][id]||
                       !work.FreshTraceRow(depth,end,x)||work.HasStartedTrace(depth,end,x)||
                       !work.HasBasePrefix(depth,end/2,x,true)||!work.HasBasePrefix(depth,guard,x,false))continue;
                    rows.push_back(id);
                    if(rows.size()==cap)break;
                }
            }
            if(rows.size()<2)continue;
            auto joint=selected,separate=current;
            for(size_t id:rows)joint[0][id]=separate[0][id]=end;
            const auto both=quote(joint);
            if(!both.profiled||both.jobs!=price.jobs||!(both.seconds>0.)||
               !(both.seconds<=std::min(limit,1.08*price.seconds)))continue;
            const auto apart=quote(separate);
            if(!apart.profiled||!apart.jobs||!(apart.seconds>0.)||!std::isfinite(apart.seconds)
               ||both.seconds>price.seconds+.20*apart.seconds||
               both.seconds>.85*(price.seconds+apart.seconds))continue;
            for(size_t id:rows)plan.extra.push_back(e.theta[id]);
            std::sort(plan.extra.begin(),plan.extra.end());
            e.traceLookahead=std::move(plan);
            out.cached=rows;out.cachedTogether=both.seconds;out.cachedApart=apart.seconds;
            price=both;
            break;
        }
    }
    return out;
}
template<class Quote>
BaseTraceFill FillRequiredBaseTraces(
        Engine& e,AdditionalWork& work,const Budgets& current,const Budgets& wanted,
        const Budgets& required,const Budgets* residual,const std::vector<int>& depths,
        const std::vector<size_t>& ids,const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const std::set<size_t>& coupled,Budgets& selected,WorkForecast& price,const Quote& quote,double budget,
        bool restoring=false,double maxSeconds=std::numeric_limits<double>::infinity()){
    BaseTraceFill result;
    if(!e.productivePadding||!e.automaticJoinedRosette||!e.coherent||!e.nonconvexGeometry||
       !e.config.useGpu||e.go||!e.local||!e.incremental||!e.angularCache||!e.QueueEnabled()||
       !e.balancedCorrection||e.cutoffPolicy!="staged-trace"||e.depthSharing||
       !e.thetaPhi.empty()||e.dispatchThreads<=0||RoundPhysicalGpus(e)!=1||
       (e.controls&&(!e.sharedMeans||!AnalyticFacetAverage::IndependentRefinementRows()))||
       depths.empty()||depths.front()<6||!e.kernel.pipeline||!price.jobs||!price.CoversBase(depths.front()))return result;
    // Frozen interpolation counts stay fixed. All growth of higher levels,
    // including the paired lower leg, is left to the original scheduler.
    const int depth=depths.front();
    struct Group {
        size_t width=0,limit=0,attempts=0,pending=0;
        bool fresh=true,anchor=false,keepHalf=false,keepQuarter=false,checkResiduals=false;
        bool doublingOnly=true,observedSuffix=false,pairedWidth=false,allowPartial=false;
        unsigned partialMask=0;
        std::vector<const Job*> sharedTails;
        std::set<int> residuals;
        std::vector<size_t> initial,extra;
        size_t nearby=0,partial=0,freshRows=0,missingSeeds=0;
    };
    std::map<int,Group> groups;
    size_t total=0;
    std::vector<std::pair<int,size_t>> rankedExtras;
    for(size_t id:ids){
        const int end=selected[0][id];
        if(end<=current[0][id])continue;
        if(++total>=256)return result;
        if(end<512||end>e.orientationBlock)continue;
        auto& g=groups[end];++g.width;
        // One entirely new row already needs every scramble. Another
        // requested row may have partial coverage without creating a hole
        // in that set. Never widen a started request during recovery.
        const bool fresh=work.FreshTraceRow(depth,end,e.theta[id]);
        g.freshRows+=fresh;
        g.anchor=g.anchor||fresh;
        g.fresh=g.fresh&&fresh&&(!restoring||!work.HasStartedTrace(depth,end,e.theta[id]));
        g.keepHalf=g.keepHalf||(e.extendCutoffChild&&end>=1024&&2LL*current[0][id]==end);
        g.doublingOnly=g.doublingOnly&&2LL*current[0][id]==end;
        g.keepQuarter=g.keepQuarter||(e.extendCutoffChild&&end>=2048&&4LL*current[0][id]==end);
        g.residuals.insert(residual?residual->front()[id]:0);
        if(residual)g.initial.push_back(id);
    }
    if(groups.empty())return result;
    // The union limit belongs to a single native Sobol window. In particular,
    // 64 + 57 rows on short prefixes must not disqualify a 4-row and a 3-row
    // packet on two longer prefixes. For a large round, only fill untouched,
    // measured narrow windows. Bound both the added work and the final total.
    const bool largeRound=total>=128;
    if(largeRound&&(!price.profiled||groups.size()<2))return result;
    const size_t rowLimit=largeRound?std::min(size_t(256),total+96):128;
    for(auto& group:groups){
        auto& g=group.second;
        if(largeRound&&(!g.fresh||g.width>16))continue;
        // A narrow window can be fully populated on some scrambles, and
        // entirely missing on the others. Never reopen a finished scramble
        // or alter a child that is already in progress.
        if(!g.anchor&&!largeRound&&!restoring&&price.profiled&&g.keepHalf&&g.doublingOnly&&
           g.width>=2&&g.width<24&&g.initial.size()==g.width&&
           e.CanUseSeedGrids(group.first,0,depth,0,e.seeds.data())){
            const int end=group.first;
            const auto mask=work.MissingTraceMask(depth,end,e.theta[g.initial.front()]);
            if(mask&&mask!=255&&std::all_of(g.initial.begin(),g.initial.end(),[&](size_t id){
                const double angle=e.theta[id];
                std::vector<const Job*> tails;
                if(work.MissingTraceMask(depth,end,angle)!=mask||!work.HasBasePrefix(depth,end/2,angle,true)||
                   work.HasStartedTrace(depth,end,angle,mask,&tails))return false;
                if(id==g.initial.front())g.sharedTails=tails;
                return g.sharedTails==tails;
            })){
                g.partialMask=mask;g.anchor=true;
            }
        }
        if(!g.anchor||(restoring&&!g.fresh))continue;
        g.limit=work.SpareTraceWidth(depth,group.first,g.width);
        if(largeRound)g.limit=std::min(size_t(48),g.limit);
        // Even a worst-case cover of one prior source per angle fits
        // the bounded rosette union used in CutoffWindowSource.
        if(g.keepHalf)g.limit=std::min(g.limit,size_t(128));
    }
    // Keep the original ranking first. A different residual count is
    // harmless only when both sides already hold their own exact samples
    // for all scrambles. The angular stencil and its counts stay frozen.
    auto storedResidual=[&](size_t id){
        const int n=residual->front()[id];
        return n>0&&n<=current[0][id]&&work.HasBasePrefix(depth,n,e.theta[id],false);
    };
    std::set<size_t> reserved;
    auto admit=[&](bool mixed,bool fresh,bool partial){
        for(const auto& item:rank){
            if(total>=rowLimit)break;
            if(item.second.size()!=1)continue;
            const auto id=item.second.front();
            if(coupled.count(id)||reserved.count(id))continue;
            const int end=required[0][id];
            auto at=groups.find(end);
            if(at==groups.end()||end!=2LL*current[0][id]||wanted[0][id]<end)continue;
            auto& g=at->second;
            if(g.fresh!=fresh||g.width+g.pending>=g.limit)continue;
            if(g.partialMask&&!partial)continue;
            if(partial&&!g.allowPartial)continue;
            const bool different=residual&&!g.residuals.count(residual->front()[id]);
            if(different!=mixed){
                if(different)g.checkResiduals=true;
                continue;
            }
            if(mixed&&!g.checkResiduals)continue;
            bool untouched=true;
            for(size_t l=0;l<current.size();++l)untouched=untouched&&selected[l][id]==current[l][id];
            // Avoid an exhaustive child-window search on a very fragmented
            // restored cache. This is optional work, in descending error order.
            if(!untouched||g.attempts>=512)continue;
            ++g.attempts;
            if(mixed&&!storedResidual(id))continue;
            if(partial){
                const auto mask=work.MissingTraceMask(depth,end,e.theta[id]);
                if(!mask||mask==255)continue;
                if(g.partialMask){
                    std::vector<const Job*> tails;
                    if(mask!=g.partialMask||work.HasStartedTrace(depth,end,e.theta[id],mask,&tails)||
                       tails!=g.sharedTails)continue;
                }
            }else if(!work.FreshTraceRow(depth,end,e.theta[id]))continue;
            if((restoring&&work.HasStartedTrace(depth,end,e.theta[id]))||
               !work.HasBasePrefix(depth,end/2,e.theta[id],g.keepHalf))continue;
            if(!price.profiled&&g.keepQuarter&&!work.HasBasePrefix(depth,end/4,e.theta[id],true))continue;
            ++g.pending;rankedExtras.emplace_back(end,id);++total;
        }
    };
    // Keep previously eligible rows ahead of partly covered groups, also
    // when several Sobol windows have to share the same latency allowance.
    auto collect=[&](bool partial){
        for(bool fresh:{true,false}){
            if(!fresh&&(restoring||total>=rowLimit))break;
            admit(false,fresh,partial);
            bool additional=false;
            for(auto& entry:groups){
                auto& g=entry.second;
                if(g.fresh!=fresh)continue;
                if(!g.checkResiduals||total>=rowLimit||g.width+g.pending>=g.limit||g.attempts>=512)continue;
                g.checkResiduals=std::all_of(g.initial.begin(),g.initial.end(),storedResidual);
                additional=additional||g.checkResiduals;
            }
            if(additional)admit(true,fresh,partial);
        }
    };
    collect(false);
    size_t direct=rankedExtras.size();
    // Reserve all original rows, even those in a different window. A wider
    // early window must never crowd out a later group at the latency cap.
    if(!restoring&&price.profiled&&total<rowLimit){
        bool room=false;
        for(auto& entry:groups){
            auto& g=entry.second;
            if(largeRound&&(!g.fresh||g.width>16))continue;
            if(!g.anchor||g.limit>=48||g.width>=48||g.attempts>=512)continue;
            auto estimated=work.NearbyTraceWidth(depth,entry.first,g.width);
            // A previously measured larger second half can be the only
            // observation left on this producer count. Reuse its capacity
            // only for a fresh doubling. All extras still need the exact
            // prior prefixes, unchanged job count and a separate cost win.
            if(!estimated&&!g.limit&&g.fresh&&g.keepHalf&&g.doublingOnly){
                estimated=work.ObservedSuffixWidth(depth,entry.first,g.width);
                g.observedSuffix=estimated>g.width;
            }
            if(!largeRound&&!g.limit&&g.fresh&&g.keepHalf&&g.doublingOnly&&
               price.seconds>budget&&estimated<16){
                const auto paired=work.PairedTraceWidth(depth,entry.first,g.width);
                if(paired>std::max(g.width,estimated)){
                    estimated=paired;g.pairedWidth=true;
                }
            }
            if(estimated<=std::max(g.width,g.limit))continue;
            g.limit=estimated;g.checkResiduals=false;room=true;
        }
        if(room){
            for(const auto& row:rankedExtras)reserved.insert(row.second);
            collect(false);
        }
    }
    // An earlier attempt may already have evaluated some scrambles for
    // another requested row. Leave pending recovery jobs unmodified. On a
    // new round append such rows last, never displacing a full-seed row.
    size_t regular=rankedExtras.size();
    if(!largeRound&&!restoring&&price.profiled&&total<rowLimit){
        bool room=false;
        for(auto& step:groups){
            auto& g=step.second;
            // One fresh anchor still guarantees a launch on each scramble.
            // Only extend an existing multi-row doubling with the same half
            // for every original row. SeedGrids retains the required mate.
            const bool single=g.freshRows==1&&g.width>=2&&g.width<24&&g.doublingOnly;
            if((g.freshRows<2&&!single&&!g.partialMask)||!g.keepHalf||g.width+g.pending>=g.limit||g.attempts>=512||
               !e.CanUseSeedGrids(step.first,0,depth,0,e.seeds.data()))continue;
            if(single||g.partialMask)g.limit=std::max(g.width+g.pending,std::min(g.limit,size_t(48)));
            g.allowPartial=true;
            g.checkResiduals=false;room=true;
        }
        if(room){
            for(const auto& row:rankedExtras)reserved.insert(row.second);
            collect(true);
        }
    }
    // The stability check only requests one doubling. Independently, the
    // statistical allocator can request two. A trace starting at N/4 can
    // then carry other N/4 -> N requests in both of its native windows.
    // Only try this after the single-step candidates have been exhausted.
    // Do not turn a single mandatory doubling into a speculative second one.
    const bool quarter=rankedExtras.empty()&&!largeRound&&!restoring&&residual&&
        price.profiled&&e.ShareCutoffSlices()&&e.extendCutoffChild;
    if(quarter){
        for(auto& step:groups){
            const int end=step.first;
            auto& g=step.second;
            if(!g.keepQuarter||!g.fresh||g.width<2||g.width>=24||g.width>=g.limit||
               g.initial.size()!=g.width||g.partialMask)continue;
            const auto quarterReady=[&](size_t id){
                const double angle=e.theta[id];
                return 4LL*current[0][id]==end&&storedResidual(id)&&
                    work.HasBasePrefix(depth,end/4,angle,true)&&
                    work.FreshTraceRow(depth,end/2,angle)&&!work.HasStartedTrace(depth,end/2,angle)&&
                    !work.HasStartedTrace(depth,end,angle);
            };
            const auto initial=std::find_if(g.initial.begin(),g.initial.end(),quarterReady);
            if(initial==g.initial.end())continue;
            const size_t room=std::min(rowLimit-total,std::min(g.limit,size_t(24))-g.width);
            if(room<2)continue;
            size_t attempts=0;
            for(const auto& item:rank){
                if(item.second.size()!=1)continue;
                const size_t id=item.second.front();
                if(coupled.count(id)||4LL*current[0][id]!=end||wanted[0][id]<end||
                   required[0][id]!=end/2||residual->front()[id]!=residual->front()[*initial])continue;
                bool untouched=true;
                for(size_t l=0;l<current.size();++l)untouched=untouched&&selected[l][id]==current[l][id];
                if(!untouched)continue;
                if(++attempts>128)break;
                if(!work.FreshTraceRow(depth,end,e.theta[id])||!quarterReady(id))continue;
                rankedExtras.emplace_back(end,id);
                if(rankedExtras.size()==room)break;
            }
            if(rankedExtras.size()>=2)break;
            rankedExtras.clear();
        }
        direct=regular=rankedExtras.size();
    }
    if(rankedExtras.empty())return result;
    // The full proposal can lack a price because of another depth. Both
    // versions of the actual selected work must have a complete quote.
    // Keep an affordable round within budget. For an indivisible round
    // allow at most 20% additional forecast time. Find a priced prefix of
    // the error ranking. Blindly halving all windows can throw away nearly
    // half of the admissible work when a proposal just exceeds the limit.
    const auto before=quote(selected);
    if(!before.CoversBase(depth)||!before.jobs||!(before.seconds>0.)||!std::isfinite(before.seconds))return {};
    // Only the base counts can change here. With shared depths and mixed
    // phi excluded, the higher requests (including their lower legs) and
    // the frozen interpolation requests are identical in both forecasts.
    // When only a higher level is unpriced, bound marginal work to 5% of
    // known seconds, at most one tenth of the round budget. Never report
    // these partial sums as the price of the complete round.
    if(price.profiled!=before.profiled)return {};
    const double limit=std::min(maxSeconds,!before.profiled?before.seconds+std::min(.05*before.seconds,budget/10.):
                               before.seconds<=budget?budget:1.20*before.seconds);
    Budgets candidate=selected;
    WorkForecast after=before;
    size_t lo=0;
    auto fit=[&](size_t end){
        size_t hi=end+1,trial=end;
        while(lo+1<hi){
            for(size_t i=0;i<end;++i){
                const auto& row=rankedExtras[i];
                candidate[0][row.second]=i<trial?row.first:selected[0][row.second];
            }
            const auto cost=quote(candidate);
            if(cost.CoversBase(depth)&&before.profiled==cost.profiled&&before.unknownJobs==cost.unknownJobs&&
               before.firstUnknown==cost.firstUnknown&&before.jobs==cost.jobs&&cost.seconds>0.&&cost.seconds<=limit){
                after=cost;lo=trial;
            }else hi=trial;
            trial=lo+(hi-lo)/2;
        }
    };
    fit(direct);
    if(lo==direct&&direct<regular){
        const auto primary=after;
        fit(regular);
        if(lo>direct){
            // Compare against the same union of rows performed separately.
            // Do not count savings from a trace already shared by prior rows.
            auto separate=[&](size_t start,size_t end){
                auto extras=current;
                for(size_t i=start;i<end;++i)extras[0][rankedExtras[i].second]=rankedExtras[i].first;
                return quote(extras);
            };
            const auto old=direct?separate(0,direct):WorkForecast{};
            const auto all=separate(0,lo);
            const double marginal=all.seconds-old.seconds;
            bool worth=old.profiled&&all.profiled&&std::isfinite(marginal)&&marginal>0.&&
                       after.seconds-primary.seconds<.80*marginal;
            // Subtracting two quotes on the same Sobol interval cancels
            // the trace common to both. The first rows have already been
            // admitted. Deferring the additional rows would incur that
            // trace again. Price the deferred rows on their own AND require
            // the complete extension to beat a single separate union.
            if(!worth&&direct&&old.profiled&&all.profiled&&old.jobs&&all.jobs&&
               std::isfinite(marginal)&&all.seconds>0.&&old.seconds>0.&&
               after.seconds-before.seconds<.80*all.seconds){
                const auto deferred=separate(direct,lo);
                worth=deferred.profiled&&deferred.jobs&&std::isfinite(deferred.seconds)&&
                      deferred.seconds>0.&&after.seconds-primary.seconds<.80*deferred.seconds;
            }
            if(!worth){
                lo=direct;after=primary;
            }
        }
    }
    if(lo==regular&&regular<rankedExtras.size()){
        const auto primary=after;
        fit(rankedExtras.size());
        if(lo>regular){
            // Price the union at full width, but discount the separate
            // alternative for seeds already computed. Never count the
            // old rays themselves as savings from the new schedule.
            auto extras=current;
            size_t fewest=8;
            for(size_t i=regular;i<lo;++i){
                const auto& row=rankedExtras[i];
                extras[0][row.second]=row.first;
                fewest=std::min(fewest,work.MissingTraceSeeds(depth,row.first,e.theta[row.second]));
            }
            const auto alone=quote(extras);
            // A single, uniformly covered leaf is already charged only
            // for its pending scrambles. Do not discount those seeds twice.
            const auto& first=rankedExtras[regular];
            const auto mask=work.MissingTraceMask(depth,first.first,e.theta[first.second]);
            const bool priced=lo-regular>=2&&
                alone.coveredScrambles==8-fewest&&std::all_of(rankedExtras.begin()+regular,
                    rankedExtras.begin()+lo,[&](const std::pair<int,size_t>& row){
                        return row.first==first.first&&work.MissingTraceMask(depth,row.first,e.theta[row.second])==mask;
                    });
            const double standalone=alone.seconds*(priced?1.:double(fewest)/8.);
            if(!alone.profiled||!alone.jobs||!std::isfinite(standalone)||!(standalone>0.)||
               !(after.seconds-primary.seconds<.8*standalone)){
                lo=regular;after=primary;
            }
        }
    }
    if(!lo)return {};
    if(quarter&&lo<2)return {};
    if(largeRound||quarter){
        // A wide, expensive GPU job in a different window must not subsidise
        // an uneconomic extension through the round-wide latency allowance.
        auto extra=current;
        for(size_t i=0;i<lo;++i)extra[0][rankedExtras[i].second]=rankedExtras[i].first;
        const auto alone=quote(extra);
        if(!alone.profiled||!alone.jobs||!(alone.seconds>0.)||!std::isfinite(alone.seconds)||
           !(after.seconds-before.seconds<(quarter?.50:.80)*alone.seconds))return {};
    }
    candidate=selected;
    for(size_t i=0;i<lo;++i){
        const auto& row=rankedExtras[i];
        candidate[0][row.second]=row.first;
        auto& g=groups.at(row.first);
        g.extra.push_back(row.second);
        if(i>=regular){
            ++g.partial;
            g.missingSeeds+=work.MissingTraceSeeds(depth,row.first,e.theta[row.second]);
        }else if(i>=direct)++g.nearby;
    }
    result.rows=lo;
    result.unchangedUnpricedJobs=before.unknownJobs;
    result.before=before.seconds;result.after=after.seconds;
    std::ostringstream log;log<<'[';
    for(const auto& entry:groups){
        const auto& g=entry.second;if(g.extra.empty())continue;
        if(result.groups++)log<<',';
        size_t mixed=0;
        if(residual)for(auto id:g.extra)mixed+=!g.residuals.count(residual->front()[id]);
        log<<"{\"depth\":"<<depth<<",\"phi\":"<<e.phi<<",\"count\":"<<entry.first
           <<",\"selected_before\":"<<g.width<<",\"capacity\":"<<g.limit
           <<",\"large_round\":"<<(largeRound?"true":"false")
           <<",\"quarter_prefix_rows\":"<<(quarter?g.extra.size():0)
           <<",\"nearby_count_rows\":"<<g.nearby
           <<",\"measured_suffix_width\":"<<(g.observedSuffix?"true":"false")
           <<",\"paired_trace_width\":"<<(g.pairedWidth?"true":"false")
           <<",\"partial_rows_added\":"<<g.partial<<",\"missing_row_seeds\":"<<g.missingSeeds
           <<",\"single_anchor_partial_rows\":"<<(g.freshRows==1?g.partial:0)
           <<",\"shared_missing_seed_mask\":"<<g.partialMask
           <<",\"shared_suffix_sources\":"<<g.sharedTails.size()
           <<",\"partial_coverage\":"<<(g.fresh?"false":"true")
           <<",\"different_cached_residual_rows\":"<<mixed
           <<",\"added_theta_ids\":[";
        for(size_t i=0;i<g.extra.size();++i){
            if(i)log<<',';
            log<<g.extra[i];
        }
        log<<"]}";
    }
    log<<']';result.windows=log.str();
    selected.swap(candidate);price=after;
    return result;
}
// A partition can be expensive because of one depth, even though its
// remaining base windows have replicated packet timings. The linear quote
// can spend the entire allowance on the first window. Try the SAME initial
// partition with the measured model. Retain the old result unless the new
// one is a strict superset, with every additional suffix ready on all seeds.
struct MeasuredTraceFill {
    size_t rows=0;
    double before=0,after=0,apart=0;
};
template<class Quote>
MeasuredTraceFill RefitBaseTraces(Engine& e,AdditionalWork& work,
        const Budgets& current,const Budgets& wanted,const Budgets& required,
        const Budgets& residual,const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const std::set<size_t>& coupled,const Budgets& initial,Budgets& selected,
        BaseTraceFill& fill,WorkForecast& price,const Quote& measured,double budget){
    if(!price.profiled||!price.childQuote||!price.jobs||price.packetRates||
       !e.ShareCutoffSlices()||!e.extendCutoffChild||!e.pricedSubround||
       !e.nonconvexGeometry||!e.kernel.pipeline||!work.HasPacketRates()||
       depths.empty()||!(price.seconds>0.)||!std::isfinite(price.seconds))return {};
    // Restrict the second quote to narrow, costly windows. Keep the
    // original latency allowance, including rows admitted by the first fit.
    std::map<int,size_t> windows;
    for(size_t id:ids)if(selected[0][id]>current[0][id])++windows[selected[0][id]];
    bool narrow=false;
    for(const auto& item:windows)
        if(item.first>=4096&&item.second>=2&&item.second<=8)narrow=true;
    if(!narrow)return {};
    auto candidate=initial;
    auto cost=measured(initial);
    if(!cost.profiled||!cost.packetRates||!cost.childQuote||cost.jobs!=price.jobs||
       !cost.packetRateJobs||!(cost.seconds>0.))return {};
    const double limit=std::min(price.seconds,std::max(budget,1.20*cost.seconds));
    auto next=FillRequiredBaseTraces(e,work,current,wanted,required,&residual,
        depths,ids,rank,coupled,candidate,cost,measured,budget,false,limit);
    if(next.rows<=fill.rows||cost.jobs!=price.jobs||!cost.packetRateJobs||
       cost.coveredScrambles!=price.coveredScrambles||cost.childJobs<price.childJobs)return {};
    std::map<int,std::vector<double>> extra;
    auto deferred=current;
    size_t added=0;
    for(size_t id:ids){
        const int n=candidate[0][id];
        if(n==selected[0][id])continue;
        if(n<4096||n!=2LL*current[0][id]||n!=required[0][id]||
           selected[0][id]!=current[0][id]||windows[n]<2||coupled.count(id)||
           !work.FreshTraceRow(depths.front(),n,e.theta[id])||
           work.HasStartedTrace(depths.front(),n,e.theta[id]))return {};
        ++added;extra[n].push_back(e.theta[id]);deferred[0][id]=n;
    }
    bool useful=false;
    for(const auto& item:extra){
        if(!work.HasStagedSuffixInputs(depths.front(),item.first,item.second))return {};
        if(windows[item.first]<=8&&item.second.size()>=4)useful=true;
    }
    if(!useful)return {};
    const auto prior=measured(selected),apart=measured(deferred);
    if(!prior.profiled||!apart.profiled||!apart.jobs||!(apart.seconds>0.)||
       !std::isfinite(apart.seconds)||!(cost.seconds-prior.seconds<.50*apart.seconds))return {};
    MeasuredTraceFill result;
    result.rows=added;result.before=prior.seconds;result.after=cost.seconds;result.apart=apart.seconds;
    selected.swap(candidate);price=cost;fill=std::move(next);
    return result;
}

// Last admission pass. Reuse an already paid-for, measured suffix for
// independent, required prefix failures. Do not give the resulting headroom
// to any other window, change a stencil or reopen a partial seed.
struct SuffixFill {
    std::vector<size_t> rows;
    int count=0;
    size_t anchors=0,unchangedUpperAnchors=0,attemptedRows=0;
    double reserved=0.,envelope=0.,ordinary=0.;
};
// Try the entire ranked prefix first. Every accepted size has been
// measured and priced explicitly, even if the estimates are not monotone.
template<class Fits>
size_t FittingSuffixRows(size_t capacity,const Fits& fits){
    if(capacity<4)return 0;
    if(fits(capacity))return capacity;
    size_t accepted=3,upper=capacity;
    while(accepted+1<upper){
        const size_t take=accepted+(upper-accepted)/2;
        if(fits(take))accepted=take;
        else upper=take;
    }
    return accepted>3?accepted:0;
}
template<class Quote>
SuffixFill FillMeasuredSuffix(Engine& e,AdditionalWork& work,
        const Budgets& current,const Budgets& wanted,const Budgets& required,
        const Budgets& residual,const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const std::set<size_t>& coupled,Budgets& selected,const WorkForecast& price,const Quote& quote){
    if(!price.profiled||!price.childQuote||!price.jobs||!price.childJobs||
       !e.ShareCutoffSlices()||!e.extendCutoffChild||!e.pricedSubround||
       !e.balancedCorrection||!e.nonconvexGeometry||!e.kernel.pipeline||
       depths.empty()||depths.front()<6||e.maxTheta<6||!(price.seconds>0.)||!std::isfinite(price.seconds))return {};
    const int depth=depths.front();
    std::map<int,std::vector<size_t>,std::greater<int>> windows;
    size_t total=0;
    for(size_t id:ids)if(selected[0][id]>current[0][id]){
        if(++total>124)return {};
        windows[selected[0][id]].push_back(id);
    }
    // Prefer the longest trace. Only one window can receive extra rows.
    for(const auto& item:windows){
        const int n=item.first;
        const size_t width=item.second.size();
        if(n<4096||n>e.orientationBlock||(n&(n-1))||width<2||width>32)continue;
        size_t cap=std::min({size_t(std::min(64,e.maxTheta)),128-total+width,
            std::max({work.SpareTraceWidth(depth,n,width),work.NearbyTraceWidth(depth,n,width),
                      work.ObservedSuffixWidth(depth,n,width),work.PairedTraceWidth(depth,n,width)})});
        while(cap>=width+4&&!work.SuffixEnvelope(depth,n,width,cap))--cap;
        if(cap<width+4)continue;
        size_t unchangedUpper=0;
        auto ready=[&](size_t id,bool anchor){
            const double x=e.theta[id];
            // A previously admitted correction at depth+2 uses *its own*
            // lower request. The anchor stays in both groups. Only let it
            // authorize a wider base trace when that lower request is
            // already complete on every seed. New rows must still be
            // independent. ShareCutoffSlices excludes paired depths.
            for(size_t l=1;l<current.size();++l)if(selected[l][id]!=current[l][id]){
                const int upper=selected[l][id];
                if(!anchor||l!=1||upper<=current[l][id]||upper>current[0][id]||
                   !work.HasBasePrefix(depth,upper,x,false))return false;
                ++unchangedUpper;
            }
            const int r=residual[0][id];
            return 2LL*current[0][id]==n&&r>0&&r<=current[0][id]&&
                work.FreshTraceRow(depth,n,x)&&!work.HasStartedTrace(depth,n,x)&&
                work.HasBasePrefix(depth,n/2,x,true)&&work.HasBasePrefix(depth,r,x,false)&&
                work.HasStagedSuffixInputs(depth,n,{x});
        };
        if(!std::all_of(item.second.begin(),item.second.end(),[&](size_t id){return ready(id,true);}))continue;
        std::vector<double> angles;
        for(size_t id:item.second)angles.push_back(e.theta[id]);
        auto isolated=[&](){
            std::sort(angles.begin(),angles.end());
            return work.Forecast({Engine::WorkRequest{n,0,depth,0,angles}},price.packetRates,true);
        };
        auto complete=[](const WorkForecast& q){
            return q.profiled&&q.childQuote&&q.jobs==40&&q.childJobs==40&&q.seconds>0.&&std::isfinite(q.seconds);
        };
        const auto narrow=isolated();
        if(!complete(narrow)||narrow.seconds>price.seconds)continue;
        std::vector<size_t> extra;
        std::set<size_t> visited;
        for(const auto& entry:rank){
            if(entry.second.size()!=1)continue;
            const size_t id=entry.second.front();
            if(required[0][id]!=n||wanted[0][id]<n||selected[0][id]!=current[0][id]||
               coupled.count(id)||!visited.insert(id).second)continue;
            if(visited.size()>128)break;
            if(ready(id,false))extra.push_back(id);
            if(extra.size()+width>=cap)break;
        }
        if(extra.size()<4)continue;
        // The widest observed grid may exceed the ordinary price cap by
        // a single direction. Search only prefixes of the error ranking.
        // Each candidate still needs its own complete three-leg estimate.
        // Only the final candidate is quoted against the rest of the round.
        const size_t attempted=extra.size();
        WorkForecast wide;
        double estimate=0.;
        const size_t accepted=FittingSuffixRows(attempted,[&](size_t take){
            const double cost=work.SuffixEnvelope(depth,n,width,width+take);
            if(!(cost>0.&&cost<=narrow.seconds))return false;
            angles.clear();
            for(size_t id:item.second)angles.push_back(e.theta[id]);
            for(size_t k=0;k<take;++k)angles.push_back(e.theta[extra[k]]);
            const auto forecast=isolated();
            if(!complete(forecast)||forecast.seconds>1.6*narrow.seconds)return false;
            estimate=cost;wide=forecast;
            return true;
        });
        if(!accepted)continue;
        extra.resize(accepted);
        auto trial=selected;
        for(size_t id:extra)trial[0][id]=n;
        const auto combined=quote(trial);
        // The entire delta must come from the single isolated leaf. All
        // remaining jobs retain their existing price and reuse receipts.
        if(!combined.profiled||!combined.childQuote||!std::isfinite(combined.seconds)||
           combined.jobs!=price.jobs||combined.childJobs!=price.childJobs||
           combined.coveredScrambles!=price.coveredScrambles||
           combined.reusedDepthPairs!=price.reusedDepthPairs||
           std::abs((combined.seconds-price.seconds)-(wide.seconds-narrow.seconds))>1.e-6)continue;
        selected.swap(trial);
        SuffixFill out;
        out.rows=std::move(extra);out.count=n;out.anchors=width;
        out.unchangedUpperAnchors=unchangedUpper;out.attemptedRows=attempted;
        out.reserved=narrow.seconds;out.envelope=estimate;out.ordinary=wide.seconds;
        return out;
    }
    return {};
}
// A mixed 4x stencil often misses a large group of pending 2x prefix checks.
// Try the first dyadic step for the whole base stencil first. Preserve
// all other admitted work, including any independently packed rows. Price
// the whole candidate with the same audit requests as the original.
template<class Quote>
size_t RepriceBaseStencil(Engine& e,AdditionalWork& work,const Budgets& current,
        const Budgets& wanted,const Budgets& required,const Budgets* residual,
        const std::vector<int>& depths,const std::vector<size_t>& ids,
        const std::vector<std::pair<double,std::vector<size_t>>>& rank,
        const std::set<size_t>& coupled,Budgets& selected,WorkForecast& price,
        const Quote& quote,double budget,BaseTraceFill& fill,size_t& probes,
        size_t* preservedMixedRows=nullptr){
    if(!price.profiled||!price.jobs||!(price.seconds>0.)||!std::isfinite(price.seconds)||
       depths.empty()||!e.ShareCutoffSlices()||!e.extendCutoffChild||!e.pricedSubround||
       !e.nonconvexGeometry||!e.local||!e.incremental||!e.angularCache||!e.config.useGpu||
       !e.QueueEnabled()||!e.balancedCorrection||!e.kernel.pipeline||RoundPhysicalGpus(e)!=1||
       fill.rows>2||rank.empty()||rank.front().second.size()<2)return 0;
    const int depth=depths.front();
    size_t cnt=0,changed=0,held=0;
    std::set<int> doubled;
    int lo=INT_MAX,hi=0;
    auto shorter=selected;
    for(size_t id:ids){
        const int n=current[0][id],end=selected[0][id];
        if(end<=n)continue;
        if(++cnt>16)return 0;
        if(end==2LL*n){doubled.insert(end);continue;}
        if(n<512||end!=4LL*n||end>e.orientationBlock||!coupled.count(id)||
           required[0][id]>end/2||!work.HasBasePrefix(depth,n,e.theta[id],true)||
           work.HasStartedTrace(depth,end,e.theta[id])||
           work.HasStartedTrace(depth,end/2,e.theta[id]))return 0;
        lo=std::min(lo,end);hi=std::max(hi,end);
        shorter[0][id]=end/2;
        ++changed;
    }
    if(changed<2)return 0;
    const double limit=.80*(fill.rows?std::min(fill.before,price.seconds):price.seconds);
    auto next=quote(shorter);++probes;
    auto better=[&](){return next.profiled&&next.jobs&&next.jobs<=price.jobs&&
                           next.seconds>0.&&next.seconds<=limit;};
    // At N, 2N and 4N, a single 4N endpoint can already cover both low
    // prefixes. Halving its 4x request splits that packet into two. If the
    // full proposal would add launches, keep this mixed packet intact and
    // shorten *all* rows at the longer endpoint together. This decreases
    // the spread of counts. Never defer a row, a seed or a required check.
    if(next.profiled&&next.jobs>price.jobs&&lo<hi&&doubled.count(lo)&&
       !doubled.count(hi)&&hi/2>lo){
        for(size_t id:ids)if(selected[0][id]!=shorter[0][id]){
            const int end=selected[0][id];
            if(end==lo){shorter[0][id]=end;++held;}
            else if(end!=hi)return 0;
        }
        changed-=held;
        if(changed<2)return 0;
        next=quote(shorter);++probes;
    }
    if(!better())return 0;
    auto extra=FillRequiredBaseTraces(e,work,current,wanted,required,residual,depths,ids,
                                     rank,coupled,shorter,next,quote,budget,false,limit);
    if(!better()||extra.rows<changed)return 0;
    if(held){
        // A cheap row in the short window is not a benefit of changing the
        // long window. Require enough newly covered requests at hi/2 itself.
        size_t shared=0;
        for(size_t id:ids)if(shorter[0][id]==hi/2&&selected[0][id]==current[0][id]&&
                              shorter[0][id]>current[0][id])++shared;
        if(shared<changed)return 0;
    }
    if(fill.rows){
        extra.windows=fill.windows.substr(0,fill.windows.size()-1)+","+extra.windows.substr(1);
        extra.rows+=fill.rows;extra.groups+=fill.groups;
    }
    selected.swap(shorter);price=next;fill=std::move(extra);
    if(preservedMixedRows)*preservedMixedRows=held;
    return changed;
}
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

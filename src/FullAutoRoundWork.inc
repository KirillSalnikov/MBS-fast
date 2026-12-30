// Forecast production AND matched-prefix interpolation. Only scheduling changes:
// every matrix/ratio/interpolation gate still runs on the full grid.
std::vector<Engine::WorkRequest> AuditRequests(const Engine&,const std::vector<int>&,
    const Budgets&,const std::vector<size_t>&,const std::vector<size_t>&);
size_t RoundPhysicalGpus(const Engine& e){
    const auto slots=e.WorkerGpus();return std::max(size_t(1),std::set<std::string>(slots.begin(),slots.end()).size());
}
struct RoundOutputPriority {double error;std::vector<size_t> nodes;};
long long PrefixMinimumCount(const Engine&,size_t,size_t);
#include "FullAutoMandatoryPacket.inc"
#include "FullAutoTracePacking.inc"
#include "FullAutoColumnTrace.inc"
void BoundRoundWork(Engine& e,AdditionalWork& work,const Budgets& current,Budgets& proposed,
        const std::vector<int>& depths,const std::vector<size_t>& ids,const Statistics& stats,
        const std::vector<size_t>& knots={},const std::vector<std::vector<size_t>>& cohorts={},const Budgets* residualCounts=nullptr,
        const std::vector<RoundOutputPriority>& outputPriorities={},const Budgets* requiredPrefixes=nullptr,
        const std::vector<RoundOutputPriority>& failedBaseSupports={},
        const std::vector<RoundOutputPriority>& failedCorrectionSupports={}){
    e.paddingDemand.clear();
    if(e.productivePadding&&(!e.controls||e.sharedMeans)&&requiredPrefixes){
        for(size_t l=0;l<depths.size();++l){
            const auto floor=PrefixMinimumCount(e,l,depths.size());
            if(floor>e.maxCount)continue;
            for(size_t id:ids){
                const int count=current[l][id];
                if(count>=floor||(*requiredPrefixes)[l][id]<=count)continue;
                auto& group=e.paddingDemand[{depths[l],e.PhiForTheta(id)}];
                if(group.counts.emplace(e.theta[id],count).second)group.angles[count].push_back(e.theta[id]);
            }
        }
        for(auto& group:e.paddingDemand)for(auto& bucket:group.second.angles)
            std::sort(bucket.second.begin(),bucket.second.end());
    }
    const bool separatePhi=residualCounts&&!knots.empty()&&MixedResidualPhi(e);
    // Restrict team-specific rates to the partition of NEW production work.
    // Keep allocation, depth choice, recovery and accuracy gates independent.
    const bool matchTeam=requiredPrefixes&&residualCounts&&!separatePhi&&e.ShareCutoffSlices();
    WorkForecast residualForecast;
    if(separatePhi){ResidualPhiScope scope(e,true);AdditionalWork residualWork(e,e.seeds.data());
        residualForecast=residualWork.Forecast(AuditRequests(e,depths,*residualCounts,ids,knots));}
    auto computePrice=[&](const Budgets& counts,bool packets){
        // When every requested angle is a knot, AuditRequests is exactly
        // BudgetRequests (there are no interpolation stencils). Apply the same
        // eight-seed paired-depth cache checks as the production dispatcher.
        // Otherwise a previously shared D1 can require a fictitious unprofiled
        // D1-D0 job and collapse a complete D0 batch to a single angle.
        const bool direct=!e.go && FullAutoAuditPlan::AllRowsAreKnots(knots,e.theta.size());
        if(!knots.empty()&&!residualCounts&&!direct)
            return work.Forecast(AuditRequests(e,depths,counts,ids,knots),packets);
        auto requests=BudgetRequests(e,depths,counts,ids);
        const auto reused=work.RemoveCachedProductionPairs(requests);
        if(separatePhi){auto result=work.Forecast(requests);
            result.reusedDepthPairs=reused;
            result.seconds+=residualForecast.seconds;result.jobs+=residualForecast.jobs;result.measuredWidthJobs+=residualForecast.measuredWidthJobs;
            result.coveredScrambles+=residualForecast.coveredScrambles;
            result.profiled=result.profiled&&residualForecast.profiled;return result;}
        if(residualCounts&&!knots.empty()){
            const auto residual=AuditRequests(e,depths,*residualCounts,ids,knots);
            requests.insert(requests.end(),residual.begin(),residual.end());}
        auto result=work.Forecast(requests,packets,!knots.empty()&&matchTeam);
        result.reusedDepthPairs=reused;
        return result;};
    auto estimate=[&](const Budgets& counts){return computePrice(counts,false);};
    const bool observe=e.unknownRoundFeedback&&!e.go&&e.executionRound>=0&&RoundPhysicalGpus(e)==1;
    if(observe)e.FinishTimedCohort(Seconds());
    else{e.unknownRound={};e.recentCohortTimes.clear();}
    const auto original=estimate(proposed);const double budget=1800.*RoundPhysicalGpus(e);
    // Only one evaluation remains after this decision. If the proposal is
    // exactly the mandatory prefix floor at every deficient row, deferring
    // any of its work makes the last level-stability check fail by design.
    bool finalMinimumOnly=!e.go&&e.executionRound>=0&&e.executionRound==e.roundLimit-2;
    if(finalMinimumOnly){
        bool needsGrowth=false;
        for(size_t l=0;l<current.size()&&finalMinimumOnly;++l){
            const long long floor=PrefixMinimumCount(e,l,depths.size());
            for(size_t id:ids){
                if(proposed[l][id]!=std::max<long long>(current[l][id],floor)){finalMinimumOnly=false;break;}
                needsGrowth=needsGrowth||proposed[l][id]>current[l][id];
            }
        }
        finalMinimumOnly=finalMinimumOnly&&needsGrowth;
    }
    if(finalMinimumOnly||(original.profiled&&original.seconds<=budget)){
        size_t growing=0;
        for(size_t id:ids){
            for(size_t l=0;l<current.size();++l)if(proposed[l][id]>current[l][id]){++growing;break;}
        }
        e.Record(e.root+"/round_work_limit.json","{\"policy\":\"complete eight-seed prefix and output/residual cohort scheduling v24\",\"applied\":false,\"decision_after_round\":"+Number(e.executionRound)
            +",\"reason\":"+Quoted(finalMinimumOnly?"last_evaluation_requires_all_planned_prefixes":"within_forecast_budget")
            +",\"producer_team_jobs\":"+Number(original.teamJobs)
            +",\"production_depth_pairs_cached\":"+Number(original.reusedDepthPairs)
            +",\"producer_team_discount_seconds\":"+Number(original.teamSaving)
            +",\"native_prefix_discount_jobs\":"+Number(original.childJobs)
            +",\"native_prefix_discount_seconds\":"+Number(original.childSaving)
            +",\"physical_gpus\":"+Number(RoundPhysicalGpus(e))+",\"selected_growing_rows\":"+Number(growing)
            +",\"covered_base_scrambles\":"+Number(original.coveredScrambles)
            +",\"selected_worker_seconds\":"+(original.profiled?Number(original.seconds):"null")+",\"advisory_worker_seconds\":"+Number(budget)
            +",\"within_forecast_budget\":"+(original.profiled&&original.seconds<=budget?"true":"false")+",\"accuracy_gates_unchanged\":true}");
        e.unknownRound={};return;
    }
    const Budgets wanted=proposed;Budgets step=current;
    std::set<size_t> coupled;for(const auto& group:cohorts)coupled.insert(group.begin(),group.end());
    for(const auto& group:outputPriorities)coupled.insert(group.nodes.begin(),group.nodes.end());
    std::vector<std::pair<double,std::vector<size_t>>> rank;
    auto score=[&](const std::vector<size_t>& group,double outputError){double error=outputError;bool grows=false;
        for(size_t id:group){const auto at=std::lower_bound(ids.begin(),ids.end(),id);Require(at!=ids.end()&&*at==id,"round cohort outside evaluated grid");
            error=std::max(error,WorstMetric(stats,at-ids.begin(),e.ratios).error);
            for(size_t l=0;l<current.size();++l)grows=grows||step[l][id]>current[l][id];}
        if(grows)rank.push_back({error,group});};
    for(size_t id:ids)for(size_t l=0;l<current.size();++l){
        Require(wanted[l][id]>=current[l][id],"round work limiter cannot shrink completed prefixes");
        // Preserve the full signed-phi/stencil growth prescription.
        step[l][id]=coupled.count(id)?wanted[l][id]:std::min(wanted[l][id],Doubled(e,current[l][id]));}
    for(const auto& group:cohorts)score(group,0);
    // Rank the error of the actual interpolated output, not just the smaller
    // errors at its individual support nodes. Keep its whole stencil together
    // so latency limiting cannot undo RefineError's coupled growth proposal.
    for(const auto& group:outputPriorities)score(group.nodes,group.error);
    for(size_t id:ids)if(!coupled.count(id))score({id},0);
    std::sort(rank.rbegin(),rank.rend());
    auto selected=step;size_t active=rank.size();
    double measuredSecondsPerRow=0;
    size_t empiricalLimit=1,backfilled=0;
    std::string timedRecipe;
    std::set<size_t> timedRows;
    if(!original.profiled&&e.local&&!rank.empty()){
        // Start with one complete cohort. Repeated short rounds on the same
        // optical recipe provide a bounded way out of an incomplete cost model.
        selected=current;active=1;
        if(observe&&rank.front().second.size()==1){
            auto rowKey=[&](size_t id){
                std::ostringstream key;
                key<<e.PhiForTheta(id)<<' '<<(e.theta[id]<=1?-1:e.theta[id]>=179?1:0);
                for(size_t l=0;l<current.size();++l){
                    key<<' '<<depths[l]<<' '<<current[l][id]<<' '<<step[l][id];
                    if(residualCounts)key<<' '<<residualCounts->at(l).at(id);
                }
                return key.str();
            };
            const auto first=rowKey(rank.front().second.front());
            std::ostringstream signature;signature<<e.ExecutionHash()<<' '<<e.target<<' '<<separatePhi<<' '<<first;
            for(size_t id:ids)signature<<' '<<id;
            signature<<" /";for(size_t id:knots)signature<<' '<<id;
            signature<<" resources "<<e.kernel.block<<' '<<e.kernel.pipeline<<' '<<e.kernel.warp<<' '<<e.controls
                     <<' '<<e.sharedMeans<<' '<<e.mirror<<' '<<e.dispatchThreads<<' '<<e.orientationBlock;
            if(residualCounts)for(const auto& level:*residualCounts){
                signature<<" residual";for(size_t id:ids)signature<<' '<<level.at(id);
            }
            timedRecipe=Hash(signature.str());
            const auto measured=e.recentCohortTimes.find(timedRecipe);
            if(measured!=e.recentCohortTimes.end()){
                const auto& t=measured->second;measuredSecondsPerRow=t.latest;
                if(t.previous>0){
                    const double unit=std::max(t.previous,t.latest);
                    empiricalLimit=size_t(std::max(1.,std::min(double(std::min(size_t(32),2*t.rows)),budget/(8*unit))));
                }
            }
            if(empiricalLimit==1){
                timedRows.insert(rank.front().second.front());
            }else{
                decltype(rank) admitted,deferred;
                admitted.reserve(empiricalLimit);deferred.reserve(rank.size());
                for(auto& item:rank){
                    const auto& group=item.second;
                    if(admitted.size()<empiricalLimit&&group.size()==1&&rowKey(group.front())==first
                            &&timedRows.insert(group.front()).second){
                        if(!deferred.empty())++backfilled;
                        admitted.push_back(std::move(item));
                    }else deferred.push_back(std::move(item));
                }
                active=admitted.size();
                admitted.insert(admitted.end(),std::make_move_iterator(deferred.begin()),std::make_move_iterator(deferred.end()));
                rank.swap(admitted);
            }
        }
        for(size_t k=0;k<active;++k)for(size_t id:rank[k].second)
            for(size_t l=0;l<current.size();++l)selected[l][id]=step[l][id];
    }else e.unknownRound={};
    // An expensive unpriced future upgrade need not serialize already priced
    // dyadic steps. Try the full nearest step first, then complete cohorts in
    // priority order. Admit only fully priced work, with time headroom.
    size_t pricedProbes=0,pricedAdmissions=0;
    if(observe&&e.pricedSubround&&!original.profiled&&active<rank.size()&&!rank.empty()){
        const double limit=budget*.5;
        auto test=[&](const Budgets& proposal){
            ++pricedProbes;
            const auto value=estimate(proposal);
            return value.profiled&&value.seconds<=limit;
        };
        if(test(step)){
            selected=step;pricedAdmissions=rank.size()-active;active=rank.size();
        }else{
            // Non-monotonic costs are possible when two sets share traces.
            // Failure only stops speculation; it never changes a known estimate.
            const size_t ceiling=std::min(rank.size(),size_t(32));
            size_t upper=ceiling;
            bool failed=false;
            while(active<upper){
                const size_t next=failed?active+(upper-active+1)/2:std::min(upper,2*active);
                auto trial=selected;
                for(size_t k=active;k<next;++k)for(size_t id:rank[k].second)
                    for(size_t l=0;l<current.size();++l)trial[l][id]=step[l][id];
                if(!test(trial)){failed=true;upper=next-1;continue;}
                selected=std::move(trial);pricedAdmissions+=next-active;active=next;
            }
        }
        // These rounds have measured component profiles. They must not be
        // recorded as observations of the empirically timed singleton recipe.
        if(pricedAdmissions)timedRows.clear();
    }
    auto forecast=estimate(selected);
    const double fullSeconds=forecast.seconds;bool preservedSharing=false;double partitionOverhead=0;
    // Several hours without feedback do not justify a small tracing saving.
    // Still reject partitions which duplicate most of the tracing work.
    const double overheadLimit=fullSeconds>4*budget?.35:.10;
    for(int attempt=0;e.local&&forecast.profiled&&forecast.seconds>budget&&active>1&&attempt<8;++attempt){
        const size_t nextActive=std::max(size_t(1),size_t(std::ceil(active*std::max(.05,std::min(.5,budget/forecast.seconds)))));Budgets candidate=current;
        std::set<size_t> selectedIds;
        for(size_t k=0;k<nextActive;++k)for(size_t id:rank[k].second){selectedIds.insert(id);
            for(size_t l=0;l<current.size();++l)candidate[l][id]=step[l][id];}
        const auto next=estimate(candidate);
        // Compare the cost of the entire partition, not seconds per selected
        // angle-orientation. Difficult rows can be more expensive and less
        // covered by cached blocks; their cost per unit is not repeated work.
        // The complementary request measures the actual lost trace sharing.
        Budgets remainder=step;
        for(size_t id:selectedIds)for(size_t l=0;l<current.size();++l)remainder[l][id]=current[l][id];
        const auto rest=estimate(remainder);
        const double splitSeconds=next.seconds+rest.seconds;
        partitionOverhead=fullSeconds>0?std::max(0.,splitSeconds/fullSeconds-1):0;
        const bool latencyPriority=fullSeconds>4*budget&&next.profiled&&next.seconds<.9*forecast.seconds;
        if(!next.profiled||!rest.profiled||(splitSeconds>(1+overheadLimit)*fullSeconds&&!latencyPriority)){preservedSharing=true;break;}
        selected=candidate;active=nextActive;forecast=next;
    }
    Budgets packingStep=step;
    bool boundedPrefixStep=false;size_t prefixStepForecasts=0,sharingForecasts=0,sharingCohorts=0;
    size_t batchForecasts=0,batchCohorts=0;
    std::ostringstream sharingDecisions;sharingDecisions<<'[';
    // A whole output/stencil cohort can prescribe 4x (or more) samples. Merely
    // reducing the number of cohorts leaves even a single angle above the
    // latency budget. First shorten its growth to one complete dyadic prefix
    // step, then spend any remaining budget on other complete ranked cohorts.
    // All eight replicas and every accuracy test are unchanged. Do not touch
    // the unknown-cost fallback or split a 2x step into non-dyadic samples.
    if(e.local&&original.profiled&&forecast.profiled&&forecast.seconds>budget&&!rank.empty()){
        Budgets shorter=step;
        for(size_t id:ids)for(size_t l=0;l<current.size();++l)
            shorter[l][id]=std::min(step[l][id],Doubled(e,current[l][id]));
        if(shorter!=step){
            auto prefix=[&](size_t count){Budgets candidate=current;
                for(size_t k=0;k<count;++k)for(size_t id:rank[k].second)
                    for(size_t l=0;l<current.size();++l)candidate[l][id]=shorter[l][id];
                return candidate;};
            auto candidate=prefix(active);auto next=estimate(candidate);++prefixStepForecasts;
            if(next.profiled&&next.seconds<forecast.seconds){
                selected=candidate;forecast=next;boundedPrefixStep=true;
                // Bounded binary search only changes scheduling. Recheck each
                // proposed width with the real cache/corrected-native forecast;
                // never infer GPU seconds from angle-orientation counts.
                size_t low=active,high=rank.size()+1;
                while(forecast.seconds<=budget&&low+1<high&&prefixStepForecasts<8){
                    const size_t width=low+(high-low)/2;
                    candidate=prefix(width);next=estimate(candidate);++prefixStepForecasts;
                    if(next.profiled&&next.seconds<=budget){
                        low=width;selected=candidate;forecast=next;
                    }else high=width;
                }
                active=low;
                packingStep=shorter;
            }
        }
    }
    // Fill spare capacity for ordinary 2x steps too, not only shortened 4x steps.
    if(e.local&&original.profiled&&forecast.profiled&&!rank.empty()&&(forecast.seconds<=budget||active==1)){
        // A costly next-ranked cohort must not hide a compatible
        // later one. Prefer replacing singleton endpoint padding by
        // useful rows, then sharing already scheduled Sobol offsets.
        // The cheap event sweep ranks candidates only; the exact
        // native/cached-work forecast must still admit every cohort.
        using Events=std::map<int,std::pair<int,int>>;
        using SamplingGroup=std::pair<size_t,int>; // level and phi
        std::set<size_t> tried;
        for(;sharingForecasts<8;){
            const bool paddingOnly=forecast.seconds>budget;
            std::map<SamplingGroup,Events> baseEvents;
            for(size_t l=0;l<current.size();++l)for(size_t id:ids)if(selected[l][id]>current[l][id]){
                auto& events=baseEvents[{l,e.PhiForTheta(id)}];
                ++events[current[l][id]].first;--events[selected[l][id]].first;}
            size_t best=rank.size();double bestCost=0,bestShared=0,bestTotal=0,bestFraction=0;
            for(size_t k=0;k<rank.size();++k){if(tried.count(k))continue;
                std::map<SamplingGroup,Events> candidateEvents;
                for(size_t id:rank[k].second)for(size_t l=0;l<current.size();++l){
                    const int begin=selected[l][id],end=packingStep[l][id];if(end<=begin)continue;
                    const SamplingGroup key{l,e.PhiForTheta(id)};auto at=candidateEvents.find(key);
                    if(at==candidateEvents.end())at=candidateEvents.emplace(key,baseEvents[key]).first;
                    ++at->second[begin].second;--at->second[end].second;
                }
                double total=0,shared=0,extra=0;
                for(const auto& group:candidateEvents){int present=0,added=0,last=0;
                    for(const auto& point:group.second){const double span=double(point.first)-last;
                        if(added){total+=span*added;if(present)shared+=span*added;
                            extra+=span*(std::max(2,present+added)-(present?std::max(2,present):0));}
                        present+=point.second.first;added+=point.second.second;last=point.first;}
                }
                if(!total||!shared)continue;
                const double cost=extra/total,fraction=shared/total;
                // Iteration is in decreasing error order: equal
                // sharing retains the original statistical priority.
                if(best==rank.size()||cost<bestCost||(cost==bestCost&&fraction>bestFraction)){
                    best=k;bestCost=cost;bestShared=shared;bestTotal=total;bestFraction=fraction;}
            }
            // An indivisible over-budget prefix already pays for two native rows.
            // Replace padding only when every added orientation shares that trace.
            if(best==rank.size()||(paddingOnly&&(bestCost!=0||bestShared!=bestTotal)))break;
            tried.insert(best);auto candidate=selected;
            for(size_t id:rank[best].second)for(size_t l=0;l<current.size();++l)
                candidate[l][id]=std::max(candidate[l][id],packingStep[l][id]);
            const auto next=estimate(candidate);const bool admit=next.profiled&&(paddingOnly
                ?next.seconds<=forecast.seconds&&next.jobs<=forecast.jobs:next.seconds<=budget);
            if(sharingForecasts++)sharingDecisions<<',';
            sharingDecisions<<"{\"cohort_rank\":"<<best<<",\"error_priority\":"<<Number(rank[best].first)
                <<",\"over_budget_padding_only\":"<<(paddingOnly?"true":"false")
                <<",\"previous_forecast_worker_seconds\":"<<Number(forecast.seconds)
                <<",\"previous_forecast_jobs\":"<<Number(forecast.jobs)<<",\"candidate_forecast_jobs\":"<<Number(next.jobs)
                <<",\"shared_orientation_fraction\":"<<Number(bestFraction)
                <<",\"shared_orientations\":"<<Number(bestShared)<<",\"additional_orientations\":"<<Number(bestTotal)
                <<",\"added_padded_row_work_ratio\":"<<Number(bestCost)
                <<",\"forecast_worker_seconds\":"<<(next.profiled?Number(next.seconds):"null")
                <<",\"accepted\":"<<(admit?"true":"false")<<'}';
            if(admit){
                selected=candidate;forecast=next;++active;++sharingCohorts;
                // A trace-bound nonconvex round can have hundreds of singleton
                // rows requesting the same next prefix. After eight successful
                // admissions, price a group against the complete native schedule.
                // Stop at the first incompatible row so error priority is retained.
                if(e.go||!e.nonconvexGeometry||paddingOnly||sharingCohorts!=8||rank[best].second.size()!=1
                        ||bestShared!=bestTotal||forecast.seconds>=budget)continue;
                const size_t sample=rank[best].second.front();
                std::vector<size_t> batch;
                for(size_t k=0;k<rank.size()&&batch.size()<32;++k){
                    const auto& group=rank[k].second;
                    bool grows=false;
                    for(size_t id:group)for(size_t l=0;l<current.size();++l)
                        grows=grows||packingStep[l][id]>selected[l][id];
                    if(!grows)continue;
                    if(group.size()!=1)break;
                    const size_t id=group.front();
                    bool same=e.PhiForTheta(id)==e.PhiForTheta(sample);
                    for(size_t l=0;l<current.size();++l)
                        same=same&&current[l][id]==current[l][sample]&&selected[l][id]==current[l][id]
                            &&packingStep[l][id]==packingStep[l][sample];
                    if(!same)break;
                    if(std::find(batch.begin(),batch.end(),id)==batch.end())batch.push_back(id);
                }
                for(size_t width=batch.size();width>=2&&batchForecasts<4;width/=2){
                    auto widened=selected;
                    for(size_t i=0;i<width;++i)for(size_t l=0;l<current.size();++l)
                        widened[l][batch[i]]=packingStep[l][batch[i]];
                    const auto cost=estimate(widened);++batchForecasts;
                    if(!cost.profiled||cost.seconds>budget||cost.jobs>forecast.jobs)continue;
                    selected=std::move(widened);forecast=cost;active+=width;batchCohorts=width;break;
                }
            }
        }
    }
    // An irreducible prefix may already exceed the feedback target at one
    // direction. Reuse it on other failing singleton rows of the same recipe
    // only when separate launches would repeat substantial work. Anchor the
    // latency allowance to the original indivisible request, never compound it.
    size_t indivisibleExtraRows=0,indivisibleTrials=0;
    const double indivisibleBase=forecast.seconds;
    double indivisibleSeparate=0,partitionBeforePacking=0,partitionAfterPacking=0;
    size_t partitionPackingRows=0,mandatoryPackingRows=0;
    if(e.local&&e.config.useGpu&&e.coherent&&!e.go&&e.nonconvexGeometry&&RoundPhysicalGpus(e)==1
        &&original.profiled&&forecast.profiled&&forecast.seconds>budget&&active<=2
        &&!rank.empty()&&rank.front().second.size()==1){
        const size_t anchor=rank.front().second.front();
        auto sameRecipe=[&](size_t id){
            if(e.PhiForTheta(id)!=e.PhiForTheta(anchor))return false;
            for(size_t l=0;l<current.size();++l){
                if(current[l][id]!=current[l][anchor]||packingStep[l][id]!=selected[l][anchor])return false;
                if(residualCounts&&residualCounts->at(l)[id]!=residualCounts->at(l)[anchor])return false;
            }
            return true;
        };
        const auto fixed=estimate(current);
        if(fixed.profiled&&fixed.jobs==0&&fixed.seconds==0&&sameRecipe(anchor)){
            std::set<size_t> occupied;
            for(size_t id:ids)for(size_t l=0;l<current.size();++l)
                if(selected[l][id]>current[l][id])occupied.insert(id);
            // Multi-row stencils stay on the existing path, including overlapping
            // singleton priorities which also belong to such a stencil.
            std::set<size_t> stencil;
            for(const auto& item:rank)if(item.second.size()>1)
                stencil.insert(item.second.begin(),item.second.end());
            const bool compatible=!occupied.empty()&&occupied.size()<=2
                &&std::all_of(occupied.begin(),occupied.end(),[&](size_t id){return sameRecipe(id)&&!stencil.count(id);});
            std::vector<size_t> extra;
            auto seen=occupied;
            if(compatible)for(const auto& item:rank){
                if(item.second.size()!=1)continue;
                const auto id=item.second.front();
                if(!stencil.count(id)&&sameRecipe(id)&&seen.insert(id).second)extra.push_back(id);
                if(seen.size()>=64)break;
            }
            const double limit=indivisibleBase+std::min(45.,.02*indivisibleBase);
            // Try wider batches first. If their measured-cost forecast fails,
            // still try every width from the original 16-direction search.
            const size_t narrowWidth=compatible?std::min(extra.size(),size_t(16)-occupied.size()):0;
            for(size_t width=extra.size();width; width=width>narrowWidth?std::max(narrowWidth,width/2):width/2){
                auto joint=selected,independent=current;
                for(size_t i=0;i<width;++i)for(size_t l=0;l<current.size();++l)
                    joint[l][extra[i]]=independent[l][extra[i]]=packingStep[l][extra[i]];
                ++indivisibleTrials;
                const auto joined=estimate(joint);
                if(!joined.profiled||joined.jobs!=forecast.jobs||joined.seconds>limit||joined.seconds>=original.seconds)continue;
                const auto apart=estimate(independent);
                if(!apart.profiled||!apart.jobs||joined.seconds>.7*(indivisibleBase+apart.seconds))continue;
                selected=std::move(joint);forecast=joined;active+=width;indivisibleExtraRows=width;
                indivisibleSeparate=apart.seconds;break;
            }
            // Large multilevel cutoff rounds can spend almost all their time
            // retracing the same prefix for the next few unresolved angles.
            // Compare both halves of the pending allocation before allowing a
            // modest increase in time to the next published matrix.
            if(compatible&&e.balancedCorrection&&depths.size()>1&&original.seconds>4*budget){
                auto remainder=[&](const Budgets& part){
                    auto rest=packingStep;
                    for(size_t l=0;l<rest.size();++l)for(size_t id:ids)
                        if(part[l][id]==packingStep[l][id])rest[l][id]=current[l][id];
                    return estimate(rest);
                };
                const size_t initialWidth=occupied.size()+indivisibleExtraRows;
                const double latencyCeiling=indivisibleBase+std::min(.05*indivisibleBase,budget/8);
                if(initialWidth&&(occupied.size()+extra.size())/2>=initialWidth){
                    const auto baselineRest=remainder(selected);
                    if(baselineRest.profiled&&baselineRest.jobs){
                        partitionBeforePacking=forecast.seconds+baselineRest.seconds;
                        partitionAfterPacking=partitionBeforePacking;
                        for(size_t width=2*initialWidth;width<=occupied.size()+extra.size();width*=2){
                            auto trial=selected;
                            for(size_t i=0;i<width-occupied.size();++i)for(size_t l=0;l<current.size();++l)
                                trial[l][extra[i]]=packingStep[l][extra[i]];
                            const auto joint=estimate(trial);
                            if(!joint.profiled||joint.jobs!=forecast.jobs||joint.seconds>latencyCeiling)break;
                            const auto rest=remainder(trial);
                            const double total=joint.seconds+rest.seconds;
                            if(!rest.profiled||rest.jobs>baselineRest.jobs||total>=partitionAfterPacking)break;
                            const size_t previousWidth=occupied.size()+indivisibleExtraRows+partitionPackingRows;
                            const size_t added=width-previousWidth;
                            const double marginal=std::max(0.,joint.seconds-forecast.seconds);
                            if(partitionAfterPacking-total<2*marginal){
                                // These prefixes must eventually be sampled even if the
                                // statistical error already passes. Compare against the
                                // next independent packet of exactly those same rows.
                                auto independent=current;
                                bool mandatory=true;
                                for(size_t i=previousWidth-occupied.size();i<width-occupied.size();++i){
                                    const size_t id=extra[i];
                                    for(size_t l=0;l<current.size();++l){
                                        const auto next=trial[l][id];
                                        if(next==current[l][id])continue;
                                        const auto floor=PrefixMinimumCount(e,l,depths.size());
                                        mandatory=mandatory&&next<=floor&&floor<=e.maxCount;
                                        independent[l][id]=next;
                                    }
                                }
                                if(!mandatory)break;
                                const auto apart=estimate(independent);
                                if(!apart.profiled||apart.jobs!=forecast.jobs||apart.seconds<=0||
                                    marginal>.25*apart.seconds)break;
                                mandatoryPackingRows+=added;
                            }
                            active+=added;partitionPackingRows+=added;partitionAfterPacking=total;
                            forecast=joint;selected=std::move(trial);
                        }
                    }
                }
            }
        }
    }
    sharingDecisions<<']';
    bool accepted=selected!=current&&(original.profiled
        ?forecast.profiled&&forecast.seconds<original.seconds:selected!=wanted);
    if(accepted&&partitionPackingRows&&!boundedPrefixStep&&fullSeconds>0)
        partitionOverhead=std::max(0.,partitionAfterPacking/fullSeconds-1);
    if(accepted&&requiredPrefixes&&original.profiled&&e.coherent&&!e.go&&e.nonconvexGeometry&&e.local
        &&e.config.useGpu&&RoundPhysicalGpus(e)==1&&e.executionRound<e.roundLimit-2
        &&cohorts.empty()&&outputPriorities.empty()&&!separatePhi&&(knots.empty()||residualCounts)
        &&SelectMandatoryPacket(e,work,current,wanted,*requiredPrefixes,depths,ids,stats,knots,residualCounts,selected,budget)){
        proposed=std::move(selected);e.unknownRound={};return;
    }
    TracePackDecision tracePack;
    if(accepted&&!separatePhi&&e.executionRound<e.roundLimit-2){
        // First offer the spare space to prefix checks which have explicitly
        // requested more samples. Never change the leading error cohort or
        // spend a second allowance on top of a shortened or unknown plan.
        if(requiredPrefixes&&original.profiled&&!boundedPrefixStep&&e.productivePadding&&
           e.dispatchThreads>0&&e.nativeProfiledBlocks>=4&&e.coherent&&e.nonconvexGeometry&&
           e.local&&e.config.useGpu&&!e.go&&RoundPhysicalGpus(e)==1&&work.HasPacketRates()){
            auto measured=[&](const Budgets& counts){return computePrice(counts,true);};
            const auto all=measured(wanted);
            tracePack=PackRequiredTraceRows(e,current,packingStep,ids,rank,residualCounts,
                selected,forecast,all,budget,measured,depths,*requiredPrefixes,coupled);
            if(tracePack.leading)active=1+tracePack.retainedCohorts;
            else{
                auto base=measured(selected);
                tracePack=PackWaitingTraceRows(e,current,packingStep,ids,rank,residualCounts,
                    selected,base,all,budget,measured,&depths,false,requiredPrefixes);
                if(tracePack.added)forecast=base;
            }
        }
        if(!tracePack.added)tracePack=PackWaitingTraceRows(e,current,packingStep,ids,rank,residualCounts,
            selected,forecast,original,budget,estimate,&depths,boundedPrefixStep);
        active+=tracePack.cohorts;
    }
    BaseTraceFill fill;OutputTraceFill outputFill;IntermediateTraceFill middle;
    MeasuredTraceFill refit;CorrectionTraceFill correction;SuffixFill suffix;
    ColumnPacket column;
    bool pricedStencilShortened=false;
    size_t repackedBaseRows=0,preservedMixedRows=0;double previousBaseSeconds=0.;
    if(accepted&&requiredPrefixes&&!separatePhi&&cohorts.empty()&&
       (knots.empty()||residualCounts)&&e.executionRound<e.roundLimit-2){
        bool rates=forecast.packetRates;
        const double beforeFill=forecast.seconds;
        auto quote=[&](const Budgets& counts){return computePrice(counts,rates);};
        const bool tryMeasured=!rates&&!boundedPrefixStep&&!tracePack.added&&
            residualCounts&&matchTeam&&forecast.profiled&&forecast.childQuote;
        const auto initial=tryMeasured?selected:Budgets{};
        fill=FillRequiredBaseTraces(e,work,current,wanted,*requiredPrefixes,residualCounts,
                                    depths,ids,rank,coupled,selected,forecast,quote,budget);
        if(tryMeasured){
            auto measured=[&](const Budgets& counts){return computePrice(counts,true);};
            refit=RefitBaseTraces(e,work,current,wanted,*requiredPrefixes,*residualCounts,
                depths,ids,rank,coupled,initial,selected,fill,forecast,measured,budget);
            rates=forecast.packetRates;
        }
        // A missing price on a later level can leave one fully priced
        // fourfold stencil on its own. Only if the original packet could
        // not be filled, try one dyadic step for that entire stencil.
        // This is a new round only. Recovery has no requiredPrefixes.
        if(!original.profiled&&observe&&e.pricedSubround&&e.productivePadding&&
           e.automaticJoinedRosette&&e.coherent&&e.config.useGpu&&e.extendCutoffChild&&
           e.cutoffPolicy=="staged-trace"&&active==1&&!rank.empty()&&rank.front().second.size()>1&&
           !tracePack.added&&!fill.rows&&forecast.profiled&&forecast.jobs&&
           forecast.seconds>budget&&std::isfinite(forecast.seconds)){
            auto shorter=selected;
            for(size_t id:rank.front().second)for(size_t l=0;l<current.size();++l)
                shorter[l][id]=std::min(selected[l][id],Doubled(e,current[l][id]));
            if(shorter!=selected){
                auto next=quote(shorter);++prefixStepForecasts;
                const auto better=[&](){
                    return next.profiled&&next.jobs&&next.jobs<=forecast.jobs&&
                           next.seconds>0.&&next.seconds<=.80*forecast.seconds;
                };
                if(better()){
                    auto packed=FillRequiredBaseTraces(e,work,current,wanted,*requiredPrefixes,residualCounts,
                                                       depths,ids,rank,coupled,shorter,next,quote,budget);
                    // An earlier evaluation alone is insufficient. Require
                    // more requested rows, fewer seconds including all
                    // additional rows, and no increase in launch count.
                    if(packed.rows&&better()){
                        selected.swap(shorter);forecast=next;fill=std::move(packed);
                        pricedStencilShortened=boundedPrefixStep=true;
                    }
                }
            }
        }
        if(!boundedPrefixStep&&!original.profiled&&observe&&active<=4&&!tracePack.added){
            const double previous=forecast.seconds;
            repackedBaseRows=RepriceBaseStencil(e,work,current,wanted,*requiredPrefixes,residualCounts,
                                                 depths,ids,rank,coupled,selected,forecast,quote,budget,
                                                 fill,prefixStepForecasts,&preservedMixedRows);
            if(repackedBaseRows){
                previousBaseSeconds=previous;
                pricedStencilShortened=boundedPrefixStep=true;
            }
        }
        if(!boundedPrefixStep&&original.profiled&&!failedBaseSupports.empty())
            outputFill=FillFailedOutputTraces(e,work,current,wanted,residualCounts,depths,ids,
                failedBaseSupports,coupled,selected,forecast,quote,budget,fill,tracePack);
        if(!boundedPrefixStep&&residualCounts&&!knots.empty()&&outputFill.cached.empty()){
            middle=FillIntermediateTrace(e,work,current,wanted,*requiredPrefixes,*residualCounts,
                                         depths,ids,rank,coupled,selected,forecast,quote,budget);
            if(!middle.rows)
                middle=FillIntermediateTrace(e,work,current,wanted,*requiredPrefixes,*residualCounts,
                                             depths,ids,rank,coupled,selected,forecast,quote,budget,2048);
        }
        if(!boundedPrefixStep&&residualCounts&&!knots.empty()&&outputFill.cached.empty()&&
           !tracePack.added&&!failedCorrectionSupports.empty()){
            // Share the original latency allowance across all fill passes.
            const double origin=refit.rows?std::min(refit.before,beforeFill):beforeFill;
            const double limit=origin<=budget?budget:std::min(1.20*origin,origin+budget/10.);
            correction=FillCorrectionTraces(e,work,current,wanted,*residualCounts,depths,ids,
                failedCorrectionSupports,coupled,selected,forecast,quote,limit);
        }
        // The measured bound fits *inside* the existing isolated quote.
        // It grants no additional budget, never undoes a shortened step
        // and cannot change any interval already chosen by tracePack.
        if(residualCounts&&!knots.empty()&&outputFill.cached.empty()&&
           !middle.rows&&matchTeam)
            suffix=FillMeasuredSuffix(e,work,current,wanted,*requiredPrefixes,*residualCounts,
                depths,ids,rank,coupled,selected,forecast,quote);
        if(residualCounts&&!knots.empty()&&e.packColumnSuffix)
            column=PackColumnTrace(e,work,current,wanted,*requiredPrefixes,*residualCounts,
                depths,ids,rank,selected,forecast,quote,budget);
        if(column.shortened)boundedPrefixStep=true;
        active+=fill.rows+outputFill.cohorts+middle.rows+correction.cohorts+suffix.rows.size()+column.rows.size();
    }
    // Enforce the forecast cap *after* trace packing for convex coherent
    // PO. A complete first dyadic step can itself exceed it. In that case
    // only add rows which cost no more than that indivisible step.
    bool latencySplit=false;
    double minimumStepSeconds=-1.;
    const auto scheduled=accepted?forecast:original;
    if(e.local&&e.coherent&&!e.nonconvexGeometry&&!e.go&&e.config.useGpu&&
            !separatePhi&&RoundPhysicalGpus(e)==1&&original.profiled&&scheduled.profiled&&
            scheduled.seconds>budget&&!rank.empty()&&e.executionRound<e.roundLimit-2){
        auto prefix=[&](size_t n){
            Budgets result=current;
            for(size_t k=0;k<n;++k)for(size_t id:rank[k].second)
                for(size_t l=0;l<current.size();++l)
                    result[l][id]=std::min(step[l][id],Doubled(e,current[l][id]));
            return result;
        };
        auto best=prefix(1);
        auto price=estimate(best);
        if(price.profiled&&best!=current&&std::isfinite(price.seconds)){
            minimumStepSeconds=price.seconds;
            const double cap=std::max(budget,minimumStepSeconds);
            size_t lo=1,hi=rank.size()+1;
            while(lo+1<hi){
                const size_t mid=lo+(hi-lo)/2;
                auto trial=prefix(mid);
                const auto cost=estimate(trial);
                if(cost.profiled&&cost.seconds<=cap){
                    lo=mid;best.swap(trial);price=cost;
                }else hi=mid;
            }
            if(price.seconds<scheduled.seconds){
                selected.swap(best);forecast=price;active=lo;
                accepted=latencySplit=boundedPrefixStep=true;
                preservedSharing=false;
            }
        }
    }
    if(accepted)proposed=selected;
    size_t growing=0;for(size_t id:ids){bool grows=false;for(size_t l=0;l<current.size();++l)grows=grows||proposed[l][id]>current[l][id];growing+=grows;}
    if(!timedRows.empty()&&growing==timedRows.size()){
        bool same=true;
        for(size_t id:timedRows)for(size_t l=0;l<current.size();++l)same=same&&proposed[l][id]==step[l][id];
        if(same){
            e.unknownRound.recipe=timedRecipe;e.unknownRound.round=e.executionRound;
            e.unknownRound.rows=growing;e.unknownRound.started=Seconds();
            e.unknownRound.workerSeconds=e.nativeWorkerSeconds;e.unknownRound.nativeBlocks=e.nativeCommitted;
        }
    }
    e.Record(e.root+"/round_work_limit.json","{\"policy\":\"complete eight-seed prefix and output/residual cohort scheduling v24\",\"applied\":"+std::string(accepted?"true":"false")
        +",\"decision_after_round\":"+Number(e.executionRound)+",\"observed_previous_seconds_per_row\":"+Number(measuredSecondsPerRow)+",\"priced_subround_probes\":"+Number(pricedProbes)+",\"priced_cohort_admissions\":"+Number(pricedAdmissions)+",\"empirical_cohort_limit\":"+Number(empiricalLimit)+",\"timed_cohorts_backfilled\":"+Number(backfilled)
        +",\"minimum_step_worker_seconds\":"+(minimumStepSeconds<0?"null":Number(minimumStepSeconds))
        +",\"minimum_step_exceeds_budget\":"+(minimumStepSeconds>budget?"true":"false")
        +",\"leading_cohort_split\":"+((accepted&&latencySplit)?"true":"false")
        +",\"within_forecast_budget\":"+((accepted?forecast.profiled:original.profiled)?((accepted?forecast.seconds:original.seconds)<=budget?"true":"false"):"null")
        +",\"unknown_cost_fallback\":"+(original.profiled?"false":"true")
        +",\"unpriced_native_jobs\":"+Number(original.unknownJobs)
        +",\"unpriced_min_depth\":"+(original.firstUnknown==INT_MAX?"null":Number(original.firstUnknown))
        +",\"priced_stencil_shortened\":"+(pricedStencilShortened?"true":"false")
        +",\"repacked_base_stencil_rows\":"+Number(repackedBaseRows)
        +",\"preserved_mixed_stencil_rows\":"+Number(preservedMixedRows)
        +",\"repacked_base_prior_worker_seconds\":"+Number(previousBaseSeconds)
        +",\"original_forecast_profiled\":"+(original.profiled?"true":"false")
        +",\"native_jobs_priced_from_measured_widths\":"+Number(accepted?forecast.measuredWidthJobs:original.measuredWidthJobs)
        +",\"native_jobs_priced_from_packet_rates\":"+Number(accepted?forecast.packetRateJobs:0)
        +",\"producer_team_jobs\":"+Number(accepted?forecast.teamJobs:original.teamJobs)
        +",\"production_depth_pairs_cached\":"+Number(accepted?forecast.reusedDepthPairs:original.reusedDepthPairs)
        +",\"producer_team_discount_seconds\":"+Number(accepted?forecast.teamSaving:original.teamSaving)
        +",\"native_prefix_discount_jobs\":"+Number(accepted?forecast.childJobs:original.childJobs)
        +",\"native_prefix_discount_seconds\":"+Number(accepted?forecast.childSaving:original.childSaving)
        +",\"covered_base_scrambles\":"+Number(accepted?forecast.coveredScrambles:original.coveredScrambles)
        +",\"trace_pack_required_only\":"+(tracePack.requiredOnly?"true":"false")
        +",\"trace_pack_from_leading_cohort\":"+(tracePack.leading?"true":"false")
        +",\"trace_pack_retained_cohorts\":"+Number(tracePack.retainedCohorts)
        +",\"trace_pack_prior_partition_seconds\":"+Number(tracePack.priorPartition)
        +",\"trace_pack_proposed_partition_seconds\":"+Number(tracePack.proposedPartition)
        +",\"partition_packing_extra_rows\":"+Number(partitionPackingRows)
        +",\"partition_mandatory_extra_rows\":"+Number(mandatoryPackingRows)
        +",\"partition_worker_seconds_before_packing\":"+Number(partitionBeforePacking)
        +",\"partition_worker_seconds_after_packing\":"+Number(partitionAfterPacking)
        +",\"selected_forecast_profiled\":"+((accepted?forecast.profiled:original.profiled)?"true":"false")
        +",\"no_growing_cohorts\":"+(rank.empty()?"true":"false")
        +",\"cost_model\":\"native physical or balanced children; conservative three-leg correction (five legacy paired legs); no assembly views\""
        +",\"output_priority_cohorts\":"+Number(outputPriorities.size())
        +",\"forecast_includes_common_prefix_interpolation\":"+(knots.empty()?"false":"true")+",\"physical_gpus\":"+Number(RoundPhysicalGpus(e))
        +",\"original_worker_seconds\":"+(original.profiled?Number(original.seconds):"null")+",\"selected_worker_seconds\":"+((accepted?forecast.profiled:original.profiled)?Number(accepted?forecast.seconds:original.seconds):"null")
        +",\"advisory_worker_seconds\":"+Number(budget)+",\"selected_growing_rows\":"+Number(growing)+",\"selected_cohorts\":"+Number(active)
        +",\"bounded_prefix_step_applied\":"+(boundedPrefixStep?"true":"false")+",\"prefix_step_forecasts\":"+Number(prefixStepForecasts)
        +",\"sharing_backfill_forecasts\":"+Number(sharingForecasts)+",\"sharing_backfill_cohorts\":"+Number(sharingCohorts)
        +",\"indivisible_batch_trials\":"+Number(indivisibleTrials)+",\"indivisible_extra_rows\":"+Number(indivisibleExtraRows)
        +",\"indivisible_base_worker_seconds\":"+(indivisibleTrials?Number(indivisibleBase):"null")
        +",\"indivisible_extra_separate_worker_seconds\":"+(indivisibleExtraRows?Number(indivisibleSeparate):"null")
        +",\"trace_pack_trials\":"+Number(tracePack.trials)+",\"trace_pack_extra_rows\":"+Number(tracePack.added)
        +",\"trace_pack_cohorts\":"+Number(tracePack.cohorts)+",\"trace_pack_wait_fraction\":"+Number(tracePack.wait)
        +",\"trace_pack_aggregate_wait_fraction\":"+Number(tracePack.aggregate)
        +",\"trace_pack_recent_wait_fraction\":"+(tracePack.recent>=0?Number(tracePack.recent):"null")
        +",\"trace_pack_base_seconds\":"+Number(tracePack.base)+",\"trace_pack_apart_seconds\":"+Number(tracePack.separate)
        +",\"trace_pack_combined_seconds\":"+Number(tracePack.combined)
        +",\"required_base_trace_rows\":"+Number(fill.rows)+",\"required_base_trace_windows\":"+fill.windows
        +",\"measured_suffix_extra_rows\":"+Number(refit.rows)
        +",\"measured_suffix_before_seconds\":"+Number(refit.before)
        +",\"measured_suffix_after_seconds\":"+Number(refit.after)
        +",\"measured_suffix_apart_seconds\":"+Number(refit.apart)
        +",\"column_packet_start\":"+Number(column.start)
        +",\"column_packet_anchors\":"+Number(column.anchors)
        +",\"column_packet_shortened_rows\":"+Number(column.shortened)
        +",\"column_packet_unpriced_upper_jobs\":"+Number(column.unpriced)
        +",\"column_packet_added_rows\":"+Number(column.rows.size())
        +",\"column_packet_added_theta_ids\":"+OutputTraceFill::FormatIds(column.rows)
        +",\"column_packet_measured_width\":"+Number(column.measured)
        +",\"column_packet_limit\":"+Number(column.limit)
        +",\"column_packet_prior_seconds\":"+Number(column.before)
        +",\"column_packet_linear_seconds\":"+Number(column.linear)
        +",\"column_packet_estimated_seconds\":"+Number(column.predicted)
        +",\"suffix_envelope_count\":"+Number(suffix.count)
        +",\"suffix_envelope_anchors\":"+Number(suffix.anchors)
        +",\"suffix_envelope_anchors_with_correction\":"+Number(suffix.unchangedUpperAnchors)
        +",\"suffix_envelope_candidate_rows\":"+Number(suffix.attemptedRows)
        +",\"suffix_envelope_added_theta_ids\":"+OutputTraceFill::FormatIds(suffix.rows)
        +",\"suffix_envelope_reserved_seconds\":"+Number(suffix.reserved)
        +",\"suffix_envelope_upper_seconds\":"+Number(suffix.envelope)
        +",\"suffix_envelope_ordinary_seconds\":"+Number(suffix.ordinary)
        +",\"coverage_index_bytes\":"+Number(work.CoverageIndexBytes())
        +",\"correction_trace_anchors\":"+Number(correction.anchors)
        +",\"correction_trace_capacity\":"+Number(correction.capacity)
        +",\"correction_trace_cohorts\":"+Number(correction.cohorts)
        +",\"correction_trace_added_theta_ids\":"+OutputTraceFill::FormatIds(correction.rows)
        +",\"correction_trace_before_seconds\":"+Number(correction.before)
        +",\"correction_trace_after_seconds\":"+Number(correction.after)
        +",\"correction_trace_apart_seconds\":"+Number(correction.apart)
        +",\"shared_quarter_rows\":"+Number(middle.rows)+",\"shared_quarter_anchors\":"+Number(middle.anchors)
        +",\"shared_quarter_offset\":"+Number(middle.start)
        +",\"shared_quarter_before_seconds\":"+Number(middle.before)
        +",\"shared_quarter_after_seconds\":"+Number(middle.after)
        +",\"lookahead_cache_rows\":"+Number(outputFill.cached.size())
        +",\"lookahead_cache_ids\":"+outputFill.CacheIds()
        +",\"lookahead_cache_count\":"+Number(outputFill.cached.empty()?0:e.traceLookahead.count)
        +",\"lookahead_cache_apart_seconds\":"+Number(outputFill.cachedApart)
        +",\"lookahead_cache_together_seconds\":"+Number(outputFill.cachedTogether)
        +",\"required_base_before_seconds\":"+Number(fill.before)+",\"required_base_after_seconds\":"+Number(fill.after)
        +",\"failed_output_trace_rows\":"+Number(outputFill.ids.size())+",\"failed_output_trace_cohorts\":"+Number(outputFill.cohorts)
        +",\"failed_output_measured_rows\":"+Number(outputFill.measuredRows)
        +",\"failed_output_trace_ids\":"+outputFill.Ids()+",\"failed_output_trace_before_seconds\":"+Number(outputFill.before)
        +",\"failed_output_trace_apart_seconds\":"+Number(outputFill.apart)+",\"failed_output_trace_after_seconds\":"+Number(outputFill.after)
        +",\"unchanged_unpriced_upper_jobs\":"+Number(fill.unchangedUnpricedJobs)
        +",\"matching_batch_forecasts\":"+Number(batchForecasts)+",\"matching_batch_cohorts\":"+Number(batchCohorts)
        +",\"sharing_backfill_admissions\":"+sharingDecisions.str()
        +",\"shared_trace_efficiency_preserved\":"+(boundedPrefixStep?"null":(preservedSharing?"true":"false"))
        +",\"partition_overhead_scope\":"+Quoted(boundedPrefixStep?"before_prefix_step":fill.rows?"before_base_trace_fill":outputFill.cohorts?"before_output_trace_fill":"selected_partition")
        +",\"final_partition_overhead_fraction\":"+((boundedPrefixStep||fill.rows||outputFill.cohorts)?"null":Number(partitionOverhead))
        +",\"partition_cost_model\":\"selected plus complementary cached-work forecast\",\"partition_overhead_fraction\":"+Number(partitionOverhead)
        +",\"allowed_partition_overhead_fraction\":"+Number(overheadLimit)
        +",\"within_forecast_budget\":"+((accepted?forecast.profiled:original.profiled)&&(accepted?forecast.seconds:original.seconds)<=budget?"true":"false")
        +",\"forecast_is_elapsed_time_guarantee\":false,\"accuracy_gates_unchanged\":true}");
}

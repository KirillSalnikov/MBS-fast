// Every depth component must be stable in the complete physical estimator.
// These are pointwise empirical prefix checks, not rigorous error bounds.
const char* OutputCachePolicy(){return "complete-compatible-prefixes-v1";}
const char* PrefixStabilityPolicy(const Engine& e){
    if(!e.config.hollowFocus.empty())return "hollow-paired-growth-v1";
    return e.automaticJoinedRosette?"joined-rosette-measured-growth-v5":"all-level-measured-growth-v4";
}
double LevelPrefixChange(const Mueller& total,const Mueller& current,const Mueller& alternate,bool ratios){
    Mueller other{};for(int j=0;j<16;++j){
        if(!std::isfinite(total[j])||!std::isfinite(current[j])||!std::isfinite(alternate[j]))return 1e100;
        other[j]=total[j]-current[j]+alternate[j];if(!std::isfinite(other[j]))return 1e100;
    }
    if(!(total[0]>0&&other[0]>0))return 1e100;
    double change=0;for(int j=0;j<16;++j){
        change=std::max(change,std::fabs(other[j]-total[j])/total[0]);
        if(ratios&&j)change=std::max(change,std::fabs(other[j]/other[0]-total[j]/total[0]));
    }return change;
}
long long PrefixMinimumCount(const Engine& e,size_t level,size_t levels){
    if(!level)return 2LL*e.initial;
    if(level+1==levels && e.automaticJoinedRosette)return 2LL*e.minimum;
    // Do not accept a cheap correction at its first apparently quiet pilot.
    // Four doublings of the correction pilot are capped by the base startup
    // check; this avoids imposing a huge base count on every correction.
    return std::max(2LL*e.minimum,std::min(2LL*e.initial,16LL*e.minimum));
}
struct CachedWorkOnly {
    Engine& engine;bool previous;
    CachedWorkOnly(Engine& e,bool enable):engine(e),previous(e.forbidNativeWork){if(enable)e.forbidNativeWork=true;}
    ~CachedWorkOnly(){engine.forbidNativeWork=previous;}
};
// Select by sampling metadata alone. An early check may use only complete
// half-prefixes, including the lower-depth leg of every paired correction.
std::vector<size_t> CachedWindowRows(Engine& e,int count,int depth,int offset,std::vector<size_t> rows){
    if(!e.angularCache||(e.controls&&!e.sharedMeans))return {};
    for(unsigned seed:e.seeds){
        if(rows.empty())return {};
        const auto angles=Angles(e.theta,rows);
        std::vector<bool> covered(rows.size(),false);
        size_t missing=rows.size();
        for(const auto& entry:e.SamplingCandidates(count,seed,depth,offset)){
            const Job& job=*entry.second;
            if(!e.SameSampling(job,count,seed,depth,offset))continue;
            Engine::MatchingAngularRows(job.inputAngles,angles,[&](size_t index){
                const size_t pos=std::lower_bound(angles.begin(),angles.end(),job.inputAngles[index])-angles.begin();
                if(!covered[pos]){covered[pos]=true;--missing;}
            });
            if(!missing)break;
        }
        size_t kept=0;
        for(size_t i=0;i<rows.size();++i)if(covered[i])rows[kept++]=rows[i];
        rows.resize(kept);
    }
    return rows;
}
std::vector<size_t> CachedHalfRows(Engine& e,int half,const std::vector<int>& legs,std::vector<size_t> rows){
    CachedWorkOnly guard(e,true);
    for(int depth:legs){
        auto ready=CachedWindowRows(e,half,depth,0,rows);
        if(ready.size()<rows.size()&&e.incremental&&half>e.orientationBlock){
            std::vector<size_t> blocks;
            std::set_difference(rows.begin(),rows.end(),ready.begin(),ready.end(),std::back_inserter(blocks));
            for(int offset=0;offset<half&&!blocks.empty();offset+=e.orientationBlock)
                blocks=CachedWindowRows(e,std::min(e.orientationBlock,half-offset),depth,offset,std::move(blocks));
            // The native grid requires two angles. A singleton can share the
            // exact same block windows at a second requested angle.
            auto grid=blocks;
            if(grid.size()==1){
                const size_t pad=grid.front()==0?e.theta.size()-1:0;
                std::vector<size_t> padding{pad};
                for(int offset=0;offset<half&&!padding.empty();offset+=e.orientationBlock)
                    padding=CachedWindowRows(e,std::min(e.orientationBlock,half-offset),depth,offset,std::move(padding));
                if(!padding.empty()&&pad!=grid.front()){grid.push_back(pad);std::sort(grid.begin(),grid.end());}
            }
            if(grid.size()>=2){
                try{
                    e.PrefixStage(half,e.seeds.data(),8,depth,Angles(e.theta,grid));
                    ready.insert(ready.end(),blocks.begin(),blocks.end());
                    std::sort(ready.begin(),ready.end());
                }catch(const UnavailableCachedWork&){/* keep only previously assembled rows */}
            }
        }
        rows=std::move(ready);
        if(rows.empty())break;
    }
    if(rows.size()==1){
        double padding;
        if(!CachedPrefixPadding(e,half,legs.back(),legs.size()>1?legs.front():0,e.theta[rows.front()],e.seeds.data(),padding))return {};
    }
    return rows;
}
struct LevelPrefixDecision {
    Budgets required;std::vector<std::vector<double>> errors;bool passed=true;
    size_t failed=0,failedJoint=0;std::string sources,table,jointTable;
};
double PairedLevelPrefixChange(const Engine& e,const Samples& total,const Samples& current,const Samples& alternate,size_t row){
    Require(total.size()==8&&current.size()==8&&alternate.size()==8,"prefix check needs eight complete replicas");
    Samples reference(8,Matrix(1)),candidate(8,Matrix(1));
    for(size_t s=0;s<8;++s){Require(row<total[s].size()&&row<current[s].size()&&row<alternate[s].size(),"prefix check row missing");
        reference[s][0]=total[s][row];for(int j=0;j<16;++j){
            const double a=current[s][row][j],b=alternate[s][row][j],t=reference[s][0][j];
            if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(t))return 1e100;
            candidate[s][0][j]=t-a+b;if(!std::isfinite(candidate[s][0][j]))return 1e100;}}
    const Mueller mean=Mean(reference)[0];
    const double shift=LevelPrefixChange(mean,mean,Mean(candidate)[0],e.ratios);
    if(shift>=1e99)return shift;
    return std::max(shift,e.PairedBias(candidate,reference));
}
LevelPrefixDecision CheckLevelPrefixes(Engine& e,const std::vector<int>& depths,AdaptiveState& state,
        const AdaptiveData& stage,const std::vector<size_t>& ids,bool otherChecksPassed){
    LevelPrefixDecision result;result.required=state.counts;
    result.errors.assign(depths.size(),std::vector<double>(ids.size(),1e100));
    const Samples total=Combine(stage.levels);Samples joint=total;const double tolerance=NumericalBudget(e);
    // Keep the signed, per-replica increments, not just individual maxima:
    // a large change on one level can cancel on the limiting Mueller entry.
    const bool pairedGrowth=!e.config.hollowFocus.empty() && depths.size()==2 && ids.size()<=1024
        && stage.costs.size()==2 && stage.costs[0].size()==ids.size() && stage.costs[1].size()==ids.size();
    Samples baseChange,reference,candidate;
    if(pairedGrowth){
        baseChange.assign(8,Matrix(ids.size()));
        reference.assign(8,Matrix(1));
        candidate.assign(8,Matrix(1));
    }
    std::fill(state.coarse.begin(),state.coarse.end(),false);
    size_t missingHalvesChecked=0,deferredRows=0;
    std::vector<bool> passed(ids.size(),true),jointAvailable(ids.size(),true);std::ostringstream table;
    table<<"theta_deg,level,depth,count_per_seed,reference_count_per_seed,minimum_stable_count,paired_change95,budget,passed,required_count,phi_points,comparison_source\n";
    for(size_t level=0;level<depths.size();++level){
        const auto floor=PrefixMinimumCount(e,level,depths.size());
        const std::vector<int> checkDepths=level?std::vector<int>{depths[level-1],depths[level]}:std::vector<int>{depths[0]};
        std::vector<size_t> early,missing;
        std::map<std::pair<int,int>,std::vector<size_t>> candidates;
        for(size_t id:ids){
            const int n=state.counts[level][id];
            if(n>=2)candidates[{e.PhiForTheta(id),n/2}].push_back(id);
        }
        for(const auto& group:candidates){
            PhiScope scope(e,group.first.first);
            const auto cached=CachedHalfRows(e,group.first.second,checkDepths,group.second);
            early.insert(early.end(),cached.begin(),cached.end());
            // Only buy a missing half when the production matrix already passes
            // its other checks. A failed measured comparison still requests 2N.
            if(otherChecksPassed){
                const auto start=missing.size();
                std::set_difference(group.second.begin(),group.second.end(),cached.begin(),cached.end(),
                                    std::back_inserter(missing));
                if(missing.size()>start &&
                   (group.first.second==128 || group.first.second==256 || e.DeepHollow())){
                    const auto x=Angles(e.theta,std::vector<size_t>(missing.begin()+start,missing.end()));
                    for(int depth:checkDepths)e.UseLevelHalves(group.first.second,depth,x);
                }
            }
        }
        std::sort(early.begin(),early.end());
        std::vector<bool> measured(ids.size(),false);
        for(const auto* batch:{&early,&missing}){
            if(batch==&missing)std::sort(missing.begin(),missing.end());
            const auto& checked=*batch;
            if(checked.empty())continue;
            const bool cachedOnly=batch==&early;
            CachedWorkOnly guard(e,cachedOnly);
            Budgets half(checkDepths.size(),std::vector<int>(e.theta.size(),1));
            for(auto& counts:half)for(size_t id:checked)counts[id]=state.counts[level][id]/2;
            // Persist complete replicas, never acceptance. The key includes
            // counts, phi, coefficients, execution and seed identities; restore
            // also validates every source graph before any value is reused.
            const auto key=InterpolationGroupKey(e,checkDepths,half,checked,e.seeds.data());AdaptiveData previous;
            if(!RestoreInterpolationGroup(e,key,checkDepths.size(),checked.size(),previous)){
                try{previous=EvaluateBudget(e,checkDepths,half,checked,e.seeds.data(),!cachedOnly);}
                catch(const UnavailableCachedWork&){
                    if(!cachedOnly)throw;
                    if(otherChecksPassed)missing.insert(missing.end(),checked.begin(),checked.end());
                    e.Log("early_half_unavailable","{\"level\":"+Number(level)+",\"rows\":"+Number(checked.size())+"}");
                    continue;
                }
                SaveInterpolationGroup(e,key,previous);
            }
            result.sources+=previous.sources;Samples alternate=stage.levels[level];
            const auto& old=previous.levels.back();
            for(size_t k=0;k<checked.size();++k){const size_t row=std::lower_bound(ids.begin(),ids.end(),checked[k])-ids.begin();
                measured[row]=true;
                for(size_t s=0;s<8;++s){alternate[s][row]=old[s][k];
                    for(int j=0;j<16;++j){
                        const double delta=old[s][k][j]-stage.levels[level][s][row][j];
                        joint[s][row][j]+=delta;
                        if(pairedGrowth && !level)baseChange[s][row][j]=delta;
                    }}
                result.errors[level][row]=PairedLevelPrefixChange(e,total,stage.levels[level],alternate,row);
            }
        }
        missingHalvesChecked+=missing.size();
        for(size_t row=0;row<ids.size();++row){const size_t id=ids[row];const int n=state.counts[level][id];
            jointAvailable[row]=jointAvailable[row]&&measured[row];
            const bool ok=measured[row]&&result.errors[level][row]<=tolerance;
            passed[row]=passed[row]&&ok;
            if(!ok){
                ++result.failed;
                if(measured[row]||(n==1&&otherChecksPassed))result.required[level][id]=Doubled(e,n);
                else ++deferredRows;
            }
            const bool requested=std::binary_search(missing.begin(),missing.end(),id);
            const char* comparison=measured[row]?(requested?"requested_half_before_growth":
                    (n<floor?"cached_half_below_floor":"cached_half")):
                    (n==1&&otherChecksPassed?"first_pair_required":"half_deferred");
            table<<Number(e.theta[id])<<','<<level<<','<<depths[level]<<','<<n<<','<<(measured[row]?n/2:0)
                <<','<<PrefixMinimumCount(e,level,depths.size())<<','<<Number(result.errors[level][row])<<','<<Number(tolerance)<<','<<ok
                <<','<<result.required[level][id]<<','<<e.PhiForTheta(id)<<','<<comparison<<'\n';
        }
    }
    std::ostringstream jointRows;jointRows<<"theta_deg,all_half_prefixes_available,paired_change95,budget,passed,growth_level\n";
    for(size_t row=0;row<ids.size();++row){
        const double error=jointAvailable[row]?PairedLevelPrefixChange(e,total,total,joint,row):1e100;
        const bool ok=jointAvailable[row]&&error<=tolerance;int growth=-1;
        if(!ok){++result.failedJoint;
            // Individual failures already schedule their own levels. If only
            // their sum fails, grow the largest measured contribution first.
            if(jointAvailable[row]&&passed[row])for(size_t l=0;l<depths.size();++l)if(state.counts[l][ids[row]]<e.maxCount
                    &&(growth<0||result.errors[l][row]>result.errors[size_t(growth)][row]))growth=int(l);
            if(pairedGrowth && growth>=0 && state.counts[0][ids[row]]<e.maxCount
               && state.counts[1][ids[row]]<e.maxCount){
                // Forecast one doubling on each level with a halved shift.
                // Only choose where to spend the next batch. Both the
                // new sample and all original tests remain mandatory.
                double predicted[2],cost[2];
                for(int l=0;l<2;++l) {
                    for(size_t s=0;s<8;++s)for(int j=0;j<16;++j) {
                        const double t=total[s][row][j],a=joint[s][row][j];
                        const double d=baseChange[s][row][j];
                        reference[s][0][j]=t;
                        candidate[s][0][j]=a-.5*(l?a-t-d:d);
                    }
                    predicted[l]=PairedLevelPrefixChange(e,reference,reference,candidate,0);
                    cost[l]=state.counts[l][ids[row]]*stage.costs[l][row];
                }
                if(predicted[0]<tolerance && predicted[1]<tolerance && cost[0]>0 && cost[1]>0)
                    growth=cost[0]<cost[1]?0:1;
                else if(predicted[0]!=predicted[1])
                    growth=predicted[0]<predicted[1]?0:1;
            }
            if(growth>=0)result.required[size_t(growth)][ids[row]]=Doubled(e,state.counts[size_t(growth)][ids[row]]);
        }
        passed[row]=passed[row]&&ok;
        jointRows<<Number(e.theta[ids[row]])<<','<<jointAvailable[row]<<','<<Number(error)<<','<<Number(tolerance)<<','<<ok<<','<<growth<<'\n';
    }
    for(size_t row=0;row<ids.size();++row){state.coarse[ids[row]]=passed[row];result.passed=result.passed&&passed[row];}
    result.table=table.str();Atomic(e.root+"/level_prefix_stability.csv",result.table);
    result.jointTable=jointRows.str();Atomic(e.root+"/joint_prefix_stability.csv",result.jointTable);
    Atomic(e.root+"/level_prefix_sources.tsv",result.sources);
    e.Log("level_prefix_stability","{\"policy\":"+Quoted(PrefixStabilityPolicy(e))+",\"round\":"+Number(state.round)
        +",\"passed\":"+(result.passed?"true":"false")+",\"failed_level_rows\":"+Number(result.failed)
        +",\"failed_joint_rows\":"+Number(result.failedJoint)
        +",\"requested_half_level_rows\":"+Number(missingHalvesChecked)+",\"deferred_level_rows\":"+Number(deferredRows)+",\"all16_and_full_matrix_ratios\":true,\"paired_eight_seed_noise\":true,\"recomputed_for_current_estimator\":true,\"tolerance\":"+Number(tolerance)+"}");
    return result;
}
void PreparePrefixStabilityPolicy(Engine& e,AdaptiveState& state,bool resumed){
    const auto path=e.root+"/prefix_stability_policy.json";
    const bool changed=!Exists(path)||Read(path).find(PrefixStabilityPolicy(e))==std::string::npos;
    if(changed&&resumed){state.streak=0;std::fill(state.coarse.begin(),state.coarse.end(),false);e.independentPassed=false;
        SaveAdaptive(e,state);e.Log("prefix_stability_policy_migration","{\"production_blocks_retained\":true,\"old_stability_acceptance_invalidated\":true}");}
    e.Record(path,"{\"policy\":"+Quoted(PrefixStabilityPolicy(e))+",\"early_half_requires_eight_seeds\":true,\"missing_half_triggers_growth\":false,\"request_missing_half_after_other_checks_pass\":true,\"all_depth_levels\":true,\"joint_level_sum\":true,\"recompute_each_round\":true,\"comparison\":\"full estimator with each level and then all levels replaced by half prefixes; paired eight-seed mean shift plus noise95\",\"correction_minimum\":\"max(2*minimum,min(2*initial,16*minimum))\",\"last_correction_minimum\":"+Quoted(e.automaticJoinedRosette?"2*minimum":"same as other corrections")+",\"statistical_not_rigorous_bound\":true}");
}
void RequirePrefixGrowth(const LevelPrefixDecision& check,const std::vector<size_t>& ids,Budgets& proposed){
    for(size_t level=0;level<proposed.size();++level)for(size_t id:ids)proposed[level][id]=std::max(proposed[level][id],check.required[level][id]);
}
bool CheckCachedLevelPrefixes(Engine& e,const std::vector<int>& depths,AdaptiveState& state,
        AdaptiveData& stage,const std::vector<size_t>& ids,bool adoptComplete){
    // Select candidate counts solely from compatible complete coverage, before
    // inspecting any matrix. Production adopts complete larger prefixes in
    // this round; the legacy diagnostic mode grows only inconsistent levels.
    if(adoptComplete)e.Record(e.root+"/output_cache_policy.json",
        "{\"policy\":"+Quoted(OutputCachePolicy())+",\"round\":"+Number(state.round)
        +",\"selection\":\"complete compatible metadata before values\",\"replicas\":8,"
        "\"same_phi_and_paired_depths\":true,\"native_work_forbidden_during_promotion\":true,"
        "\"output_statistics_recomputed\":true,\"geometry_counts_frozen_before_output_promotion\":true}");
    const auto counts=CachedCompletedBudgets(e,depths,state.counts,ids);
    const std::string header="theta_deg,level,current_count,cached_count,paired_change95,joint_change95,budget,promoted,reason,phi_points\n";
    if(counts==state.counts){
        Atomic(e.root+"/cached_prefix_consistency.csv",header);Atomic(e.root+"/cached_prefix_consistency_sources.tsv","");
        e.Log("cached_prefix_consistency","{\"round\":"+Number(state.round)+",\"larger_complete_candidates\":false,\"promoted_level_rows\":0}");return false;}
    const auto key=InterpolationGroupKey(e,depths,counts,ids,e.seeds.data());AdaptiveData cached;
    if(!RestoreInterpolationGroup(e,key,depths.size(),ids.size(),cached)){
        CachedWorkOnly guard(e,true);
        cached=EvaluateBudget(e,depths,counts,ids,e.seeds.data(),false);SaveInterpolationGroup(e,key,cached);
    }
    const Samples total=Combine(stage.levels),joint=Combine(cached.levels);Budgets promoted=state.counts;size_t changed=0;
    std::ostringstream rows;rows<<header;
    for(size_t row=0;row<ids.size();++row){const size_t id=ids[row];
        const double jointError=PairedLevelPrefixChange(e,total,total,joint,row);
        std::vector<double> errors(depths.size(),0);std::vector<std::string> reasons(depths.size());bool any=false;int largest=-1;
        for(size_t level=0;level<depths.size();++level){if(counts[level][id]<=state.counts[level][id])continue;
            errors[level]=PairedLevelPrefixChange(e,total,stage.levels[level],cached.levels[level],row);
            if(adoptComplete)reasons[level]="complete_cached_output";
            else if(state.counts[level][id]<PrefixMinimumCount(e,level,depths.size()))reasons[level]="minimum_prefix";
            if(errors[level]>NumericalBudget(e))reasons[level]="individual_discrepancy";
            any=any||!reasons[level].empty();
            if(largest<0||errors[level]>errors[size_t(largest)])largest=int(level);
        }
        if(!any&&jointError>NumericalBudget(e)&&largest>=0)reasons[size_t(largest)]="joint_discrepancy";
        for(size_t level=0;level<depths.size();++level){if(counts[level][id]<=state.counts[level][id])continue;
            const bool grow=!reasons[level].empty();if(grow){promoted[level][id]=counts[level][id];state.coarse[id]=false;++changed;}
            rows<<Number(e.theta[id])<<','<<level<<','<<state.counts[level][id]<<','<<counts[level][id]<<','<<Number(errors[level])
                <<','<<Number(jointError)<<','<<Number(NumericalBudget(e))<<','<<grow<<','<<(grow?reasons[level]:"consistent")<<','<<e.PhiForTheta(id)<<'\n';
        }
    }
    Atomic(e.root+"/cached_prefix_consistency.csv",rows.str());Atomic(e.root+"/cached_prefix_consistency_sources.tsv",cached.sources);
    // A promotion reassembles this round before its ordinary snapshot. Keep
    // the triggering evidence even when the next consistency check is quiet.
    std::string decisionFile,sourcesFile;
    if(changed){const auto stem="cached_prefix_consistency_round"+Number(state.round)+"_"+Hash(rows.str()+cached.sources);
        decisionFile=stem+".csv";sourcesFile=stem+"_sources.tsv";
        Atomic(e.root+"/"+decisionFile,rows.str());Atomic(e.root+"/"+sourcesFile,cached.sources);}
    e.Log("cached_prefix_consistency","{\"round\":"+Number(state.round)+",\"promoted_level_rows\":"+Number(changed)
        +",\"details_file\":"+Quoted(decisionFile)+",\"sources_file\":"+Quoted(sourcesFile)
        +",\"candidate_counts_selected_before_values\":true,\"native_work_forbidden\":true,\"joint_level_sum_checked\":true,\"adopt_all_complete_prefixes\":"+(adoptComplete?"true":"false")
        +",\"growth_reasons\":\"complete cached output, individual or joint discrepancy, or minimum prefix\"}");
    if(!changed)return false;
    state.counts=promoted;
    if(adoptComplete){
        // Adopt once in this round, in place. Restarting interpolation here
        // recursively spreads the largest stencil count into its neighbours.
        // The caller recomputes all output statistics and half-prefix checks,
        // retaining the frozen common-prefix geometry check for this round.
        stage=std::move(cached);
    }else state.streak=0;
    SaveAdaptive(e,state);return true;
}

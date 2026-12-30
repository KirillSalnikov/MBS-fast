// Included only by FullAuto.cpp: native adaptive scheduling and durable state.
namespace {
const char* AngularSamplingPolicy();
std::string OutputDecisionPolicyIdentity(const Engine& e){
    return std::string(AngularSamplingPolicy())+"\n"+POOutputInterpolationPolicy(e.go,e.coherent);
}
using Budgets=std::vector<std::vector<int>>;
using SlopeSamples=std::array<Mueller,8>;
struct AdaptiveData {
    std::vector<Samples> levels;std::vector<std::vector<double>> costs;std::vector<double> analytic;std::string sources;
    std::map<double,SlopeSamples> slopeDelta;
    // Paired curvature can act on more than one depth difference.
    std::vector<std::map<double,SlopeSamples>> slopeLevels;
    std::string slopeReceipt,probeReceipt;
};
#include "FullAutoMatchedSlopes.inc"
#include "FullAutoUniformSlopes.inc"
std::vector<int> AdaptiveDepths(const Engine& e){
    return e.EstimatorDepths();
}
#include "FullAutoInterpolationCheckpoint.inc"
std::vector<int> PeakBudgets(const Budgets& n){std::vector<int> result;for(const auto& level:n)result.push_back(*std::max_element(level.begin(),level.end()));return result;}
double StatisticalError(const Engine& e,const Statistics& stats){return e.ratios?std::max(stats.maxInterval,stats.maxRatioInterval):stats.maxInterval;}
bool VaryingBudgets(const Budgets& ns,const std::vector<size_t>& ids){for(const auto& level:ns)for(size_t id:ids)if(level[id]!=level[ids.front()])return true;return false;}
struct PhiScope {Engine& e;int saved;PhiScope(Engine& engine,int phi):e(engine),saved(engine.phi){e.phi=phi;}~PhiScope(){e.phi=saved;}};
int ResidualPhi(const Engine& e){int phi=e.phi;for(const auto& p:e.thetaPhi)phi=std::max(phi,p.second);return phi;}
bool MixedResidualPhi(const Engine& e){const int phi=ResidualPhi(e);if(phi!=e.phi)return true;for(const auto& p:e.thetaPhi)if(p.second!=phi)return true;return false;}
// Haar alpha makes a uniform observation-azimuth rule unbiased for the same
// orientation average. Use one rule on both sides of the LINEAR residual so
// its fluctuations cancel. Production estimators keep their own phi rules.
struct ResidualPhiScope {
    Engine& e;int saved;bool enabled;std::map<size_t,int> rules;
    ResidualPhiScope(Engine& engine,bool active):e(engine),saved(engine.phi),enabled(active){
        if(enabled){e.phi=ResidualPhi(e);rules.swap(e.thetaPhi);}}
    ~ResidualPhiScope(){if(enabled){e.phi=saved;rules.swap(e.thetaPhi);}}
};
#include "FullAutoCachedPromotion.inc"
void ExtendPhiBudgets(const Engine& e,Budgets& counts,const std::vector<size_t>& production,const std::vector<size_t>& requested){
    if(e.thetaPhi.empty()){FullAutoAuditPlan::Extend(counts,production,requested);return;}
    const Budgets before=counts;
    for(size_t id:requested)if(!std::binary_search(production.begin(),production.end(),id)){
        size_t left=e.theta.size(),right=e.theta.size();for(size_t p:production)if(e.PhiForTheta(p)==e.PhiForTheta(id)){
            if(p<id)left=p;else if(right==e.theta.size())right=p;}
        for(size_t l=0;l<counts.size();++l){int n=l?e.minimum:e.initial;if(left<e.theta.size())n=std::max(n,before[l][left]);if(right<e.theta.size())n=std::max(n,before[l][right]);counts[l][id]=n;}
    }
}
// New production guards start with the requested size-dependent pilot, not
// a neighbour's expensive final allocation. Every acceptance gate still runs.
void ExtendProductionGuards(const Engine& e,Budgets& counts,const std::vector<size_t>& production,const std::vector<size_t>& requested){
    ExtendPhiBudgets(e,counts,production,requested);
    if(e.local)for(size_t id:requested)if(!std::binary_search(production.begin(),production.end(),id))
        for(size_t l=0;l<counts.size();++l)counts[l][id]=std::min(counts[l][id],l?e.minimum:e.initial);
}
Budgets StencilBudgets(const Engine& e,const Budgets& counts,const std::pair<const std::vector<int>,FullAutoAuditPlan::StencilGroup>& group){
    Budgets result;for(int n:group.first)result.push_back(std::vector<int>(e.theta.size(),n));
    if(e.thetaPhi.empty())return result;
    // A large old-phi prefix must not force the new-phi neighbours to use
    // the same count. Common prefixes are taken within each phi rule; eight
    // complete replicas still retain the cross-rule covariance.
    std::map<int,std::vector<int>> peaks;
    for(size_t id:group.second.rows){auto& peak=peaks[e.PhiForTheta(id)];peak.resize(counts.size());for(size_t l=0;l<counts.size();++l)peak[l]=std::max(peak[l],counts[l][id]);}
    for(size_t id:group.second.rows)for(size_t l=0;l<counts.size();++l)result[l][id]=peaks[e.PhiForTheta(id)][l];
    return result;
}
std::map<int,std::vector<Engine::WorkRequest>> PhiRequests(const Engine& e,const std::vector<Engine::WorkRequest>& requests){
    std::map<int,std::vector<Engine::WorkRequest>> result;
    for(const auto& request:requests){std::map<int,std::vector<double>> groups;
        for(double angle:request.angles){auto at=std::lower_bound(e.theta.begin(),e.theta.end(),angle);
            Require(at!=e.theta.end()&&*at==angle,"phi routing requires a requested theta");groups[e.PhiForTheta(at-e.theta.begin())].push_back(angle);}
        for(auto& group:groups){auto r=request;r.angles=group.second;
            // Native workers require at least two rows. The extra row is only
            // padding at this phi, never substituted for its own estimator.
            if(r.angles.size()==1){r.angles.push_back(e.theta.front()==r.angles[0]?e.theta.back():e.theta.front());std::sort(r.angles.begin(),r.angles.end());}
            result[group.first].push_back(r);}
    }return result;
}
void PrefetchBudget(Engine& e,const std::vector<Engine::WorkRequest>& requests,const unsigned* seeds,size_t angleCap=0){
    if(e.thetaPhi.empty()){e.Prefetch(requests,seeds,angleCap);return;}
    const auto groups=PhiRequests(e,requests);for(const auto& group:groups){PhiScope scope(e,group.first);e.Prefetch(group.second,seeds,angleCap);}
}
#include "FullAutoWork.inc"
void GateLocalCost(Engine& e,AdditionalWork& work,Budgets& proposed,const std::vector<int>& depths,const std::vector<size_t>& ids){
    if(e.localPolicy!="auto"||!e.local)return;
    std::ostringstream report;report<<"{\"policy\":\"additional native work\",\"scope\":\"sum of worker seconds; excludes controller assembly; not wall time\",\"levels\":[";
    for(size_t l=0;l<proposed.size();++l){Budgets uniform=proposed;std::map<int,int> maximum;for(size_t id:ids)maximum[e.PhiForTheta(id)]=std::max(maximum[e.PhiForTheta(id)],proposed[l][id]);for(size_t id:ids)uniform[l][id]=maximum[e.PhiForTheta(id)];
        const auto local=work.Forecast(BudgetRequests(e,depths,proposed,ids)),global=work.Forecast(BudgetRequests(e,depths,uniform,ids));
        const bool unified=local.profiled&&global.profiled&&local.seconds>global.seconds*1.10;
        if(unified)proposed=uniform;
        report<<(l?",":"")<<"{\"level\":"<<l<<",\"profiled\":"<<(local.profiled&&global.profiled?"true":"false")
            <<",\"additional_local_worker_seconds\":"<<Number(local.seconds)<<",\"additional_global_worker_seconds\":"<<Number(global.seconds)
            <<",\"local_native_jobs\":"<<local.jobs<<",\"global_native_jobs\":"<<global.jobs<<",\"unified\":"<<(unified?"true":"false")<<"}";
    }report<<"]}";e.Record(e.root+"/local_cost_gate.json",report.str());
}
std::vector<size_t> AdaptiveGuards(const std::vector<size_t>& knots,size_t size,bool final=false){
    if(final)return Guards(knots,size);
    std::set<size_t> all(knots.begin(),knots.end());
    for(size_t i=1;i<knots.size();++i){size_t q=(knots[i-1]+knots[i])/2;if(q>knots[i-1]&&q<knots[i])all.insert(q);}return {all.begin(),all.end()};
}
AdaptiveData EvaluateUniformBudget(Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids,const unsigned* seeds,bool prefetch=true){
    const auto x=Angles(e.theta,ids);AdaptiveData result;result.analytic.assign(ids.size(),0);std::vector<std::ostringstream> sources(depths.size());
    // A verified paired run publishes its lower depth with the same orientations,
    // fitted controls and cutoff correction. Use that exact population for the
    // base level when both levels request identical windows on this angular grid.
    const bool canReuseBase=e.reuseCutoffDepth&&e.depthVerified&&e.depthSharing&&e.angularCache
        &&(!e.controls||e.sharedMeans)&&!e.go&&e.coherent&&depths.size()>1;
    std::set<int> matchingCounts;
    if(canReuseBase){
        std::set<int> mismatched;
        for(size_t id:ids){
            const int count=counts[0][id];
            const int pairedCount=counts[1][id];
            const bool suppliesPrefix=pairedCount>=512&&count%2==0&&count/2==pairedCount&&e.StagedCutoff();
            if(pairedCount==count||suppliesPrefix)matchingCounts.insert(count);
            else mismatched.insert(count);
        }
        for(int count:mismatched)matchingCounts.erase(count);
    }
    const bool pairedBase=!matchingCounts.empty();
    // For (D0,D1,D2) with the same upper two sample populations, the D1
    // matrix in (D2-D1) is exactly the one needed in (D1-D0).
    const bool sharedMiddle=ShareMiddleWindow(e,depths,counts,ids);

    result.levels.resize(depths.size());result.costs.resize(depths.size());
    auto subsetFor=[&](size_t level,int count,const std::vector<size_t>& rows){
        std::vector<double> subset;for(size_t r:rows)subset.push_back(x[r]);
        if(subset.size()==1){double padding;
            if(!CachedPrefixPadding(e,count,depths[level],level?depths[level-1]:0,subset[0],seeds,padding)){
                padding=x.size()>1?(x[0]==subset[0]?x.back():x[0]):(e.theta.front()==subset[0]?e.theta.back():e.theta.front());
                if(prefetch&&depths.size()==1){
                    const double prior=padding;
                    padding=StagedPrefixCompanion(e,count,depths[level],subset[0],prior,seeds);
                    if(padding!=prior)e.Log("staged_prefix_companion","{\"target\":"+Number(subset[0])
                        +",\"previous_padding\":"+Number(prior)+",\"theta\":"+Number(padding)
                        +",\"orientations\":"+Number(count)+",\"depth\":"+Number(depths[level])
                        +",\"phi\":"+Number(e.phi)+"}");
                }
            }
            subset.push_back(padding);std::sort(subset.begin(),subset.end());}
        return subset;
    };
    if(prefetch){std::vector<Engine::WorkRequest> requests;
        for(size_t level=0;level<depths.size();++level){std::map<int,std::vector<size_t>> groups;
            for(size_t r=0;r<ids.size();++r)groups[counts[level][ids[r]]].push_back(r);
            for(const auto& group:groups){
                if(level==0&&matchingCounts.count(group.first))continue;
                const auto subset=subsetFor(level,group.first,group.second);
                if(sharedMiddle&&level==1){
                    if(!CompleteCachedPrefix(e,group.first,depths[0],subset,seeds))
                        requests.push_back({group.first,0,depths[0],0,subset});
                    continue;
                }
                if(CompleteCachedPrefix(e,group.first,depths[level],subset,seeds)
                        &&(!level||CompleteCachedPrefix(e,group.first,depths[level-1],subset,seeds)))continue;
                requests.push_back({group.first,0,depths[level],level&&e.depthSharing?depths[level-1]:0,subset});
                if(level&&!e.depthSharing)requests.push_back({group.first,0,depths[level-1],0,subset});}}
        if(!requests.empty()){
            e.AttachLookahead(requests,seeds);
            // The first coarse pass can supply both legs at different
            // counts. Defer the smaller request only when its parent is
            // scheduled on the very same grid. A legacy/recovered parent
            // without a usable prefix falls back to the ordinary request.
            std::vector<Engine::WorkRequest> deferred;
            if(seeds==e.seeds.data() && e.executionRound==0 && e.HollowHalfEnabled(4)) {
                for(auto it=requests.begin();it!=requests.end();) {
                    if(it->depth==4 && !it->offset && it->count==256 && !it->pairedDepth
                       && it->angles.size()>=64 && std::any_of(requests.begin(),requests.end(),
                            [&](const Engine::WorkRequest& parent){
                                return parent.depth==4 && !parent.offset && parent.count==512
                                    && !parent.pairedDepth && parent.angles==it->angles;
                            })) {
                        deferred.push_back(std::move(*it));
                        it=requests.erase(it);
                    } else ++it;
                }
            }
            e.Prefetch(requests,seeds,0,e.TraceRowPlans(depths,counts,seeds,ids));
            for(const auto& req:deferred) {
                e.UseLevelHalves(req.count,req.depth,req.angles);
                if(!CompleteCachedPrefix(e,req.count,req.depth,req.angles,seeds))
                    e.Prefetch({req},seeds);
            }
        }
    }
    for(size_t pass=0;pass<depths.size();++pass){
        const size_t level=sharedMiddle?2-pass:(pairedBase&&pass<2?1-pass:pass);
        Samples data(8,Matrix(ids.size()));std::vector<double> cost(ids.size());std::map<int,std::vector<size_t>> groups;
        for(size_t r=0;r<ids.size();++r)groups[counts[level][ids[r]]].push_back(r);
        for(const auto& group:groups){const auto subset=subsetFor(level,group.first,group.second);
            const bool complete=CompleteCachedPrefix(e,group.first,depths[level],subset,seeds)
                &&(!level||CompleteCachedPrefix(e,group.first,depths[level-1],subset,seeds));
            std::vector<Job> upper,lower;if(level&&e.depthSharing&&!complete&&!(sharedMiddle&&level==1)){auto pair=e.SharedStage(group.first,seeds,8,depths[level],depths[level-1],subset);upper=pair.first;lower=pair.second;}else upper=e.Stage(group.first,seeds,8,depths[level],subset);
            Samples value=e.Data(upper);double seconds=e.Cost(upper,group.first);
            for(size_t s=0;s<8;++s)sources[level]<<level<<" 1 "<<group.first<<' '<<seeds[s]<<' '<<upper[s].folder<<'\n';
            if(level){if(lower.empty())lower=e.Stage(group.first,seeds,8,depths[level-1],subset);value=Subtract(value,e.Data(lower));seconds+=e.Cost(lower,group.first);
                for(size_t s=0;s<8;++s)sources[level]<<level<<" -1 "<<group.first<<' '<<seeds[s]<<' '<<lower[s].folder<<'\n';}
            for(size_t r:group.second){const size_t row=std::lower_bound(subset.begin(),subset.end(),x[r])-subset.begin();cost[r]=seconds;for(int s=0;s<8;++s)data[s][r]=value[s][row];
                if(!level&&e.controls){const auto polar=e.Polar(x[r]);const auto scalar=e.ScalarWeights(x[r]);for(const auto& job:upper)result.analytic[r]=std::max(result.analytic[r],WeightedControlRefinement(job,row,scalar,polar,e.PrismRowControls()));}
            }
        }
        result.levels[level]=std::move(data);result.costs[level]=std::move(cost);
    }
    for(const auto& level:sources)result.sources+=level.str();
    if(sharedMiddle)e.Log("shared_middle_depth","{\"depth\":"+Number(depths[1])+",\"theta_rows\":"+Number(ids.size())+"}");
    if(pairedBase)e.Log("paired_base_schedule","{\"theta_rows\":"+Number(ids.size())+",\"base_depth\":"+Number(depths.front())+"}");
    return result;
}
AdaptiveData EvaluateBudgetImpl(Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids,const unsigned* seeds,bool prefetch=true){
    if(e.thetaPhi.empty())return EvaluateUniformBudget(e,depths,counts,ids,seeds,prefetch);
    std::map<int,std::vector<size_t>> groups;for(size_t id:ids)groups[e.PhiForTheta(id)].push_back(id);
    AdaptiveData result;result.levels.assign(depths.size(),Samples(8,Matrix(ids.size())));result.costs.assign(depths.size(),std::vector<double>(ids.size()));result.analytic.resize(ids.size());
    for(const auto& group:groups){PhiScope scope(e,group.first);const auto part=EvaluateUniformBudget(e,depths,counts,group.second,seeds,prefetch);result.sources+=part.sources;
        for(size_t r=0;r<group.second.size();++r){const size_t row=std::lower_bound(ids.begin(),ids.end(),group.second[r])-ids.begin();result.analytic[row]=part.analytic[r];
            for(size_t l=0;l<depths.size();++l){result.costs[l][row]=part.costs[l][r];for(size_t s=0;s<8;++s)result.levels[l][s][row]=part.levels[l][s][r];}}
    }return result;
}
AdaptiveData EvaluateBudget(Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids,const unsigned* seeds,bool prefetch=true){
    ValidationBatch validation;auto& shared=*activeValidationBatch;const double started=Seconds();
    const size_t checked=shared.checked,reused=shared.reused;
    auto result=EvaluateBudgetImpl(e,depths,counts,ids,seeds,prefetch);
    e.Log("assembly_source_validation","{\"checked_nodes\":"+Number(shared.checked-checked)
        +",\"reused_compound_graphs\":"+Number(shared.reused-reused)+",\"graph_cache_bytes\":"+Number(shared.compounds.Bytes())
        +",\"graph_cache_limit_bytes\":"+Number(shared.compounds.Limit())+",\"assembly_and_work_seconds\":"+Number(Seconds()-started)
        +",\"graph_cache_evictions\":"+Number(shared.compounds.Evictions())
        +",\"scope\":"+Quoted(shared.scope)+",\"direct_files_and_markers_checked_each_call\":true}");
    return result;
}
std::vector<int> AllocateRow(const Engine& e,const AdaptiveData& data,const Budgets& counts,const std::vector<size_t>& ids,size_t row,const Matrix& mean,double tolerance){
    std::vector<Samples> values;std::vector<double> costs;std::vector<int> ns;
    for(size_t l=0;l<data.levels.size();++l){Samples v(8,Matrix(1));for(int s=0;s<8;++s)v[s][0]=data.levels[l][s][row];values.push_back(v);costs.push_back(data.costs[l][row]);ns.push_back(counts[l][ids[row]]);}
    return AllocateCovariant(values,costs,ns,{mean[row]},tolerance*.85,e.ratios,e.maxCount,tolerance);
}
#include "FullAutoRefinement.inc"
#include "FullAutoRoundWork.inc"
struct AdaptiveState {int round=0,streak=0,interpolationPhi=0;unsigned auditSerial=0;std::vector<size_t> knots;Budgets counts,interpolationCounts;Matrix previous;std::vector<bool> valid,coarse;};
#include "FullAutoResidualBudget.inc"
// The same production sources can feed a spline and a direct output. A
// passing interpolated snapshot must never certify the latter on resume.
std::string ProductionOutputIdentity(const Engine& e,const AdaptiveState& state){
    if(e.go)return OutputDecisionPolicyIdentity(e);
    std::ostringstream support;
    for(size_t id:state.knots)support<<id<<' ';
    return OutputDecisionPolicyIdentity(e)+"\npo-support-v1 "+Hash(support.str());
}
std::string SlopeSourceIdentity(const AdaptiveData& data){
    std::string key;
    if(!data.slopeReceipt.empty())
        key+=(data.slopeLevels.empty()?"\npaired-base-slopes-v1 ":"\npaired-curvature-v1 ")+Hash(data.slopeReceipt);
    if(!data.probeReceipt.empty())key+="\npaired-output-checks-v1 "+Hash(data.probeReceipt);
    return key;
}
void PromoteCoveredPOIntervals(Engine& e,AdaptiveState& state,const std::vector<size_t>& ids){
    // A gap of two grid indices has exactly one interior output. It is
    // already scheduled by AdaptiveGuards with its own eight scrambles.
    // Making it a support adds no new midpoint to either child interval.
    if(e.go||state.knots.size()==ids.size())return;
    const size_t previous=state.knots.size();
    auto support=FullAutoAuditPlan::WithCoveredMidpoints(state.knots);
    if(support.size()==previous)return;
    Require(AdaptiveGuards(support,e.theta.size())==ids,"direct support changed the production grid");
    state.knots.swap(support);
    state.streak=0;
    e.independentPassed=false;
    e.Log("direct_theta_grid","{\"round\":"+Number(state.round)+",\"previous_support\":"+Number(previous)
        +",\"direct_rows\":"+Number(state.knots.size())+",\"evaluated_rows\":"+Number(ids.size())
        +",\"production_counts_preserved\":true,\"accuracy_accepted\":false}");
}
std::string SaveRoundDiagnostics(Engine& e,const AdaptiveState& state,const AdaptiveData& stage,const Statistics& stats,const std::vector<size_t>& ids,const std::vector<double>& errors,const std::vector<double>& x){
    const std::string folder=e.root+"/round_snapshots/round"+Number(state.round)+"_"+Hash(stage.sources+"\n"+ProductionOutputIdentity(e,state)+SlopeSourceIdentity(stage));
    Directory(folder);ResidualBudgetFile(e,state,ids,folder);WriteMatrix(folder+"/mueller_evaluated.dat",x,stats.mean);WriteGrid(folder+"/theta_support.csv",Angles(e.theta,state.knots));
    Atomic(folder+"/stage_sources.tsv",stage.sources);
    if(!stage.slopeReceipt.empty())Atomic(folder+"/matched_slope_sources.tsv",stage.slopeReceipt);
    if(!stage.probeReceipt.empty())Atomic(folder+"/paired_output_checks.tsv",stage.probeReceipt);
    std::ostringstream table;table<<"theta_deg,is_support,interpolation_residual95,previous_available,half_prefix_stable";
    for(size_t l=0;l<state.counts.size();++l)table<<",N_level"<<l;
    for(int j=0;j<16;++j)table<<",estimated95_M"<<j/4+1<<j%4+1<<"_scaled_M11";
    for(int j=1;j<16;++j)table<<",estimated95_M"<<j/4+1<<j%4+1<<"_over_M11";
    table<<",phi_points\n";
    for(size_t r=0;r<ids.size();++r){const size_t id=ids[r];table<<Number(x[r])<<','<<std::binary_search(state.knots.begin(),state.knots.end(),id)<<','<<Number(errors[r])<<','<<state.valid[id]<<','<<state.coarse[id];
        for(const auto& level:state.counts)table<<','<<level[id];
        for(double v:stats.interval[r])table<<','<<Number(v);
        for(int j=1;j<16;++j)table<<','<<Number(stats.ratioInterval[r][j]);
        table<<','<<e.PhiForTheta(id)<<'\n';
        }
    Atomic(folder+"/parameters_accuracy.csv",table.str());
    e.Log("round_diagnostics","{\"round\":"+Number(state.round)+",\"folder\":"+Quoted(folder)+",\"sources_fnv1a64\":"+Quoted(Hash(stage.sources))+"}");
    return folder;
}
const char* BudgetPolicy();
const char* PrefixStabilityPolicy(const Engine&);
void UpdatePassStreak(Engine& e,AdaptiveState& state,bool passed,const AdaptiveData& data,const std::string& snapshot){
    const std::string key=Hash(e.ExecutionHash()+data.sources+Number(e.statistical)+" "+Number(e.interpolation)+" "+BudgetPolicy()+" "+ProductionOutputIdentity(e,state)+SlopeSourceIdentity(data)+" "+PrefixStabilityPolicy(e)+" "+Number(passed));
    const std::string path=e.root+"/production_validation_receipt.tsv";bool reused=false;int result=std::min(state.streak,e.stablePasses);
    if(Exists(path)){const auto text=Read(path);const auto end=text.find('\n');Require(end!=std::string::npos&&Hash(text.substr(end+1))==text.substr(0,end),"production validation receipt changed");
        std::istringstream in(text.substr(end+1));std::string signature,savedKey,extra;int count;bool savedPass;
        Require(bool(in>>signature>>savedKey>>count>>savedPass)&&!(in>>extra)&&signature==e.signature&&count>=0,"invalid production validation receipt");
        if(savedKey==key&&savedPass==passed){result=std::min(count,e.stablePasses);reused=true;}
    }else if(passed&&data.slopeReceipt.empty()&&data.probeReceipt.empty()&&state.streak>0&&Exists(e.root+"/intermediate_current.json")){
        // Legacy checkpoints can already contain this decision's streak. A
        // matching saved estimator must not count again after an upgrade.
        const auto old=CompactJson(Read(e.root+"/intermediate_current.json"));
        reused=old.find("\"snapshot_folder\":"+Quoted(snapshot))!=std::string::npos
            &&old.find("\"numerical_round_passed\":true")!=std::string::npos
            &&(!UseLinearPOInterpolation(e.go,e.coherent)||
                (old.find("\"interpolation_policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent)))!=std::string::npos
                 &&old.find("\"angular_sampling_policy\":"+Quoted(AngularSamplingPolicy()))!=std::string::npos));
    }
    if(!passed)result=0;else if(!reused)result=std::min(e.stablePasses,result+1);
    state.streak=result;std::ostringstream payload;payload<<e.signature<<' '<<key<<' '<<result<<' '<<passed<<'\n';Atomic(path,Hash(payload.str())+"\n"+payload.str());
    e.Log("production_validation_decision","{\"round\":"+Number(state.round)+",\"reused_saved_estimator\":"+(reused?"true":"false")+",\"passed\":"+(passed?"true":"false")+",\"distinct_passes\":"+Number(result)+",\"required_passes\":"+Number(e.stablePasses)+"}");
}
void SaveAdaptive(Engine& e,const AdaptiveState& state,const std::string& phase="active"){
    std::ostringstream payload;payload<<std::setprecision(17)<<e.signature<<' '<<phase<<' '<<state.round<<' '<<state.streak<<' '<<e.phi<<' '<<e.controls<<' '<<e.sharedMeans<<' '<<e.mirror<<' '<<e.mirrorError<<' '<<e.kernel.block<<' '<<e.kernel.pipeline<<' '<<e.kernel.warp<<'\n';
    payload<<state.auditSerial<<'\n';payload<<e.depthSharing<<' '<<e.depthVerified<<' '<<e.local<<'\n';payload<<e.weightTheta.size()<<'\n';for(size_t r=0;r<e.weightTheta.size();++r){payload<<e.weightTheta[r];
        const auto b=e.Polar(e.weightTheta[r]);for(int j=0;j<16;++j)for(int c=0;c<2;++c)payload<<' '<<(j?b[c][j]:(e.weights.empty()?1:e.weights[r][c]));payload<<'\n';}
    payload<<state.knots.size();for(size_t k:state.knots)payload<<' '<<k;payload<<'\n';
    const auto evaluated=AdaptiveGuards(state.knots,e.theta.size());std::set<size_t> saved(evaluated.begin(),evaluated.end());
    for(size_t i=0;i<e.theta.size();++i)if(state.valid[i])saved.insert(i);
    for(const auto& row:e.thetaPhi)saved.insert(row.first);
    payload<<state.counts.size()<<' '<<saved.size()<<'\n';for(size_t i:saved){payload<<i<<' '<<state.valid[i]<<' '<<state.coarse[i];for(const auto& level:state.counts)payload<<' '<<level[i];for(double v:state.previous[i])payload<<' '<<v;payload<<'\n';}
    if(!e.thetaPhi.empty()){payload<<"theta_phi "<<e.thetaPhi.size()<<'\n';for(const auto& row:e.thetaPhi)payload<<row.first<<' '<<row.second<<'\n';}
    if(!state.interpolationCounts.empty()){
        if(e.thetaPhi.empty())payload<<"theta_phi 0\n";
        Require(state.interpolationCounts.size()==state.counts.size(),"residual checkpoint level mismatch");
        payload<<"interpolation_counts "<<state.interpolationCounts.size()<<' '<<saved.size()<<'\n';
        for(size_t id:saved){payload<<id;for(const auto& level:state.interpolationCounts)payload<<' '<<level.at(id);payload<<'\n';}
        if(state.interpolationPhi)payload<<"interpolation_phi "<<state.interpolationPhi<<'\n';
    }
    Atomic(e.root+"/adaptive_checkpoint.tsv",std::string(!state.interpolationCounts.empty()?(state.interpolationPhi?"6 ":"5 "):e.thetaPhi.empty()?"3 ":"4 ")+Hash(payload.str())+"\n"+payload.str());
    std::ostringstream history;history<<"{\"phase\":"<<Quoted(phase)<<",\"round\":"<<state.round<<",\"pass_streak\":"<<state.streak<<",\"phi\":"<<e.phi<<",\"theta_support_indices\":[";
    for(size_t i=0;i<state.knots.size();++i)history<<(i?",":"")<<state.knots[i];
    history<<"],\"counts_by_level\":[";
    for(size_t level=0;level<state.counts.size();++level){if(level)history<<',';std::map<int,std::vector<size_t>> groups;for(size_t id:saved)groups[state.counts[level][id]].push_back(id);
        history<<'[';bool first=true;for(const auto& group:groups){history<<(first?"":",")<<"{\"count_per_seed\":"<<group.first<<",\"theta_indices\":[";
            for(size_t i=0;i<group.second.size();++i)history<<(i?",":"")<<group.second[i];
            history<<"]}";
            first=false;
            }history<<']';
            }
    history<<"],\"phi_by_theta\":[";bool firstPhi=true;for(const auto& row:e.thetaPhi){history<<(firstPhi?"":",")<<"["<<row.first<<","<<row.second<<"]";firstPhi=false;}history<<"]}";e.Log("allocation_checkpoint",history.str());
    e.MaybeMemoryCheckpoint();
}
// An already committed refinement can reconstruct its frozen parent metadata
// without walking unrelated parent native graphs. Published file hashes remain
// mandatory; ordinary restores retain full dependency validation by default.
enum class CompletedRestoreValidation { FullDependencies, PublishedFilesOnly };
bool RestoreAdaptive(Engine& e,AdaptiveState& state,bool warmCache=true,
        CompletedRestoreValidation completedValidation=CompletedRestoreValidation::FullDependencies){
    const std::string path=e.root+"/adaptive_checkpoint.tsv";if(!Exists(path))return false;
    const std::string text=Read(path);const size_t newline=text.find('\n');std::istringstream header(text.substr(0,newline));int version;std::string hash;Require(bool(header>>version>>hash)&&(version>=2&&version<=6),"unsupported checkpoint schema");
    const std::string payload=text.substr(newline+1);Require(Hash(payload)==hash,"controller checkpoint changed");std::istringstream file(payload);std::string signature,phase;
    Require(bool(file>>signature>>phase>>state.round>>state.streak>>e.phi>>e.controls>>e.sharedMeans>>e.mirror>>e.mirrorError>>e.kernel.block>>e.kernel.pipeline>>e.kernel.warp)&&signature==e.signature,"checkpoint inputs changed");
    if(version>=3)file>>state.auditSerial;else state.auditSerial=unsigned(state.round)*8u+8u;
    file>>e.depthSharing>>e.depthVerified>>e.local;size_t rows;file>>rows;e.weightTheta.resize(rows);e.weights.resize(rows);e.polarWeights.resize(rows);
    for(size_t r=0;r<rows;++r){file>>e.weightTheta[r];for(int j=0;j<16;++j)for(int c=0;c<2;++c){double v;Require(bool(file>>v)&&std::isfinite(v),"invalid checkpoint coefficient");if(j)e.polarWeights[r][c][j]=v;else e.weights[r][c]=v;}}
    if(!e.controls){e.weights.clear();e.polarWeights.clear();}const double savedMirror=e.mirrorError;e.SetMirror(e.mirror);e.mirrorError=savedMirror;size_t knots;file>>knots;state.knots.resize(knots);for(auto& k:state.knots)file>>k;
    Require(knots>=2&&std::is_sorted(state.knots.begin(),state.knots.end())&&state.knots.back()<e.theta.size(),"invalid checkpoint support");
    size_t levels,saved;file>>levels>>saved;Require(levels==state.counts.size()&&saved<=e.theta.size(),"checkpoint budget dimensions changed");
    for(size_t r=0;r<saved;++r){size_t i;bool valid,coarse;Require(bool(file>>i>>valid>>coarse)&&i<e.theta.size(),"invalid checkpoint row");state.valid[i]=valid;state.coarse[i]=coarse;
        for(auto& level:state.counts){int n;Require(bool(file>>n)&&n>0&&n<=e.maxCount&&(n&(n-1))==0,"invalid checkpoint count");level[i]=n;}
        for(double& v:state.previous[i])Require(bool(file>>v)&&std::isfinite(v),"invalid checkpoint matrix");}
    e.thetaPhi.clear();std::string extra;
    if(version>=4){size_t size;Require(bool(file>>extra>>size)&&extra=="theta_phi"&&size<=e.theta.size(),"invalid theta phi map");
        for(size_t r=0;r<size;++r){size_t id;int phi;Require(bool(file>>id>>phi)&&id<e.theta.size()&&phi>=e.minPhi&&phi<=e.maxPhi
            &&(!e.fixedPhi||phi==e.fixedPhi)&&e.thetaPhi.emplace(id,phi).second,"invalid or duplicate theta phi rule");}}
    state.interpolationCounts.clear();state.interpolationPhi=0;
    if(version>=5){size_t levels,rows;
        Require(bool(file>>extra>>levels>>rows)&&extra=="interpolation_counts"&&levels==state.counts.size()&&rows==saved,"invalid residual checkpoint dimensions");
        state.interpolationCounts=Budgets(levels,std::vector<int>(e.theta.size(),e.minimum));std::set<size_t> seen;
        for(size_t r=0;r<rows;++r){size_t id;Require(bool(file>>id)&&id<e.theta.size()&&seen.insert(id).second,"invalid residual checkpoint row");
            for(auto& level:state.interpolationCounts){int n;Require(bool(file>>n)&&n>0&&n<=e.maxCount&&!(n&(n-1)),"invalid residual checkpoint count");level[id]=n;}}
        for(size_t id:AdaptiveGuards(state.knots,e.theta.size()))Require(seen.count(id),"missing evaluated residual checkpoint row");
        if(version>=6)Require(bool(file>>extra>>state.interpolationPhi)&&extra=="interpolation_phi"
            &&state.interpolationPhi>=e.minPhi&&state.interpolationPhi<=e.maxPhi,"invalid residual phi checkpoint");
    }
    Require(!(file>>extra),"extra checkpoint fields");
    if(phase=="converged"&&Exists(e.root+"/final_outputs.fnv")){std::istringstream hashes(Read(e.root+"/final_outputs.fnv"));std::string path,digest;
        while(hashes>>path>>digest)Require(Hash(Read(e.root+"/"+path))==digest,"completed output changed");
        if(completedValidation==CompletedRestoreValidation::FullDependencies){
            ValidateIntegralSources(e.root);
            std::set<std::string> visited;std::istringstream sources(Read(e.root+"/final_stage_sources.tsv"));size_t level;int sign,n;unsigned seed;
            while(sources>>level>>sign>>n>>seed>>path)ValidateStoredJob(path,visited);
        }
        e.completedCheckpoint=true;
    }else if(warmCache)e.WarmCache();return true;
}
void BudgetFile(Engine& e,const AdaptiveState& state,const std::vector<size_t>& evaluated){std::ostringstream file;file<<"theta_deg";for(size_t l=0;l<state.counts.size();++l)file<<",N_level"<<l;file<<",phi_points\n";
    for(size_t i:evaluated){file<<Number(e.theta[i]);for(const auto& level:state.counts)file<<','<<level[i];file<<','<<e.PhiForTheta(i)<<'\n';}Atomic(e.root+"/orientation_budget.csv",file.str());}
void HistoryRecord(Engine& e,int round,const std::string& record){
    std::ostringstream history;if(Exists(e.root+"/refinements.tsv")){std::istringstream old(Read(e.root+"/refinements.tsv"));std::string line;while(std::getline(old,line)){std::istringstream row(line);int id=-1;row>>id;if(id!=round)history<<line<<'\n';}}
    history<<record<<'\n';Atomic(e.root+"/refinements.tsv",history.str());
}
std::vector<double> WorkingGrid(const Engine& e,const std::vector<size_t>& evaluated){std::vector<double> grid;const size_t n=std::min(size_t(257),evaluated.size());
    for(size_t i=0;i<n;++i)grid.push_back(e.theta[evaluated[i*(evaluated.size()-1)/(n-1)]]);
    return grid;}
struct InterpolationGrowth {
    bool biasDominated=false,ratio=false,costedKnot=false;
    int element=0,level=-1,phi=0;
    double upper=0,mean=0,noise=0,seconds=0,reduction=0;
    std::vector<std::pair<size_t,int>> counts;
    std::vector<int> observedCounts;
};
struct BudgetResidual {Mueller matrix{},ratio{};bool measured=false,outputOnly=false;};
struct InterpolationResult {
    Samples output;Matrix matrixErrors,ratioErrors,matrixMeans,matrixNoise,ratioMeans,ratioNoise;
    std::vector<double> errors;std::vector<size_t> bad;double maximum=0;
    std::vector<InterpolationGrowth> growth;
    std::map<size_t,BudgetResidual> outputChecks;
};
#include "FullAutoInterpolationNoise.inc"
#include "FullAutoCorrectionProbe.inc"
// The same eight paired estimates, including the influence of both M11
// denominators, are used for production guards and sparse output checks.
InterpolationResult PairedInterpolationErrors(const Engine& e,const std::vector<size_t>& knots,
        const std::vector<size_t>& evaluated,const Samples& samples,const Samples& predicted,
        const AdaptiveData* stage=nullptr,const Budgets* counts=nullptr){
    InterpolationResult result;result.errors.resize(evaluated.size());result.matrixErrors.resize(evaluated.size());result.ratioErrors.resize(evaluated.size());
    InitInterpolationNoise(result,evaluated.size());
    const auto delta=Subtract(predicted,samples);const auto mean=Mean(delta),variance=Variance(delta),reference=Mean(samples),prediction=Mean(predicted);
    for(size_t r=0;r<evaluated.size();++r){Require(reference[r][0]>0,"nonpositive interpolation reference");for(int j=0;j<16;++j){result.matrixErrors[r][j]=(std::fabs(mean[r][j])+t95*std::sqrt(variance[r][j]/8))/reference[r][0];result.errors[r]=std::max(result.errors[r],result.matrixErrors[r][j]);
            ObserveInterpolationNoise(e,result,r,j,false,result.matrixErrors[r][j],std::fabs(mean[r][j])/reference[r][0],t95*std::sqrt(variance[r][j]/8)/reference[r][0]);}
        if(e.ratios&&prediction[r][0]>0)for(int j=1;j<16;++j){const double a=prediction[r][j]/prediction[r][0],b=reference[r][j]/reference[r][0];double variance=0;
            for(int s=0;s<8;++s){const double influence=(predicted[s][r][j]-a*predicted[s][r][0])/prediction[r][0]-(samples[s][r][j]-b*samples[s][r][0])/reference[r][0];variance+=influence*influence/7;}
            result.ratioErrors[r][j]=std::fabs(a-b)+t95*std::sqrt(variance/8);result.errors[r]=std::max(result.errors[r],result.ratioErrors[r][j]);
            ObserveInterpolationNoise(e,result,r,j,true,result.ratioErrors[r][j],std::fabs(a-b),t95*std::sqrt(variance/8));}
        if(stage&&counts&&result.errors[r]>e.interpolation){
            PlanInterpolationNoise(e,result.growth[r],*stage,*counts,evaluated,QueryWeights(e,knots,e.theta[evaluated[r]]),evaluated[r],prediction[r],reference[r]);}
        result.maximum=std::max(result.maximum,result.errors[r]);if(result.errors[r]>e.interpolation)result.bad.push_back(evaluated[r]);}
    return result;
}
InterpolationResult InterpolateBudget(const Engine& e,const std::vector<size_t>& knots,const std::vector<size_t>& evaluated,const Samples& samples,
        const AdaptiveData* stage=nullptr,const Budgets* counts=nullptr){
    Samples predicted(8),output(8);const auto x=Angles(e.theta,evaluated),sx=Angles(e.theta,knots);const auto support=Support(samples,evaluated,knots);
    for(int s=0;s<8;++s){predicted[s]=POOutputInterpolate(e.go,e.coherent,sx,support[s],x);output[s]=POOutputInterpolate(e.go,e.coherent,sx,support[s],e.theta);}
    auto result=PairedInterpolationErrors(e,knots,evaluated,samples,predicted,stage,counts);
    result.output.swap(output);
    return result;
}
#include "FullAutoAngleBatch.inc"
InterpolationResult CommonPrefixInterpolationImpl(Engine& e,const AdaptiveState& state,const std::vector<int>& depths,const std::vector<size_t>& evaluated,const unsigned* seeds,bool mergeWork=false,size_t angleCap=0,UniformSlopePrefix* prefix=nullptr){
    InterpolationResult result;result.errors.assign(evaluated.size(),0);result.matrixErrors.resize(evaluated.size());result.ratioErrors.resize(evaluated.size());const size_t width=std::min(size_t(4),state.knots.size());
    InitInterpolationNoise(result,evaluated.size());
    const auto groups=FullAutoAuditPlan::Stencils(state.knots,state.counts,evaluated);
    // Plan every stencil before reading its sampled values. Merge only native
    // requests with identical seed, offset, depth and phi; retain each stencil's
    // original prefix counts when assembling its error estimate. Saved rows are
    // reused by Prefetch, and its existing bounded queue controls memory.
    const bool prefetched=mergeWork&&e.QueueEnabled();
    if(prefetched){
        std::vector<Engine::WorkRequest> requests;
        for(const auto& group:groups){
            // Existing wide groups already amortize tracing. Splitting them
            // to the FP32 fusion cap can add work, so keep their legacy path.
            if(angleCap&&group.second.rows.size()>angleCap)continue;
            const std::vector<size_t> ids(group.second.rows.begin(),group.second.rows.end());
            const auto ns=StencilBudgets(e,state.counts,group);
            const auto key=InterpolationGroupKey(e,depths,ns,ids,seeds);
            if(Exists(InterpolationGroupPath(e,key)))continue; // validated below, before consuming any value
            const auto part=BudgetRequests(e,depths,ns,ids);
            requests.insert(requests.end(),part.begin(),part.end());
        }
        const double started=Seconds();PrefetchBudget(e,requests,seeds,angleCap);
        e.Log("interpolation_work_prefetch","{\"stencil_groups\":"+Number(groups.size())
            +",\"requests\":"+Number(requests.size())+",\"seconds\":"+Number(Seconds()-started)
            +",\"stencil_budgets_unchanged\":true,\"angle_batch_cap\":"+Number(angleCap)+",\"max_pending_jobs\":128}");
    }
    std::vector<Engine::WorkRequest> prefixRequests;
    for(const auto& group:groups){const std::vector<size_t> ids(group.second.rows.begin(),group.second.rows.end());
        const auto part=BudgetRequests(e,depths,StencilBudgets(e,state.counts,group),ids);prefixRequests.insert(prefixRequests.end(),part.begin(),part.end());}
    e.ClearPrefixAssemblyPlan();
    if(e.thetaPhi.empty())e.AddPrefixAssemblyPlan(prefixRequests,seeds);
    else for(const auto& group:PhiRequests(e,prefixRequests)){
        PhiScope scope(e,group.first);e.AddPrefixAssemblyPlan(group.second,seeds);
    }
    struct ClearPrefixPlan {Engine& engine;~ClearPrefixPlan(){engine.ClearPrefixAssemblyPlan();}} clearPrefixPlan{e};
    std::ostringstream sources,budgets;budgets<<"group,theta_deg";for(size_t l=0;l<depths.size();++l)budgets<<",N_level"<<l;budgets<<'\n';size_t groupNumber=0;
    for(const auto& group:groups){const std::vector<size_t> ids(group.second.rows.begin(),group.second.rows.end());const auto ns=StencilBudgets(e,state.counts,group);
        const bool groupPrefetched=prefetched&&(!angleCap||group.second.rows.size()<=angleCap);
        const auto key=InterpolationGroupKey(e,depths,ns,ids,seeds);AdaptiveData stage;
        if(!RestoreInterpolationGroup(e,key,depths.size(),ids.size(),stage)){
            stage=EvaluateBudget(e,depths,ns,ids,seeds,!groupPrefetched);SaveInterpolationGroup(e,key,stage);}
        const Samples data=Combine(stage.levels);const Matrix reference=Mean(data);const auto x=Angles(e.theta,ids);
        for(size_t interval:group.second.intervals){const size_t left=std::min(interval?interval-1:0,state.knots.size()-width),right=std::min(interval,state.knots.size()-width);
            std::vector<double> knots;std::vector<size_t> supportIds;Samples supports(8);for(size_t k=left;k<right+width;++k){const size_t row=std::lower_bound(ids.begin(),ids.end(),state.knots[k])-ids.begin();knots.push_back(e.theta[state.knots[k]]);supportIds.push_back(state.knots[k]);for(int s=0;s<8;++s)supports[s].push_back(data[s][row]);}
            // The coherent endpoint derivative windows are entirely inside
            // this stencil. Incoherent PO uses the same two endpoint weights
            // as the global piecewise-linear output, independently of values.
            // Stencils validates sorted, unique evaluated indices. Include
            // both endpoints as before: shared knots belong to both adjacent
            // intervals, in the same order, without rescanning all angles.
            const auto first=std::lower_bound(evaluated.begin(),evaluated.end(),state.knots[interval]);
            const auto last=std::upper_bound(first,evaluated.end(),state.knots[interval+1]);
            std::vector<double> query;std::vector<size_t> rows,positions;for(auto at=first;at!=last;++at){query.push_back(e.theta[*at]);rows.push_back(std::lower_bound(ids.begin(),ids.end(),*at)-ids.begin());positions.push_back(at-evaluated.begin());}
            Samples predicted(8);for(int s=0;s<8;++s)predicted[s]=POOutputInterpolate(e.go,e.coherent,knots,supports[s],query);const Matrix pm=Mean(predicted);
            for(size_t r=0;r<rows.size();++r){double error=0;const auto& ref=reference[rows[r]];
                if(!(ref[0]>0)&&!state.interpolationCounts.empty()){
                    // A short control-variate prefix can have a nonpositive
                    // reference. This is a failed check, never a fatal worker
                    // error or a silently zero residual. Grow the base cohort.
                    const size_t pos=positions[r];auto& plan=result.growth[pos];
                    result.errors[pos]=1e100;result.matrixErrors[pos].fill(1e100);result.ratioErrors[pos].fill(1e100);
                    plan.upper=plan.noise=1e100;plan.mean=0;plan.biasDominated=false;plan.level=0;plan.phi=0;
                    plan.counts.clear();plan.observedCounts.clear();
                    for(size_t id:ids){const int n=ns[0][id];if(n<e.maxCount){plan.counts.push_back({id,std::min(e.maxCount,n*2)});plan.observedCounts.push_back(n);}}
                    if(plan.counts.empty())plan.level=-1;
                    continue;
                }
                Require(ref[0]>0,"nonpositive common-prefix interpolation reference");
                const double previousWorst=result.growth[positions[r]].upper;
                for(int j=0;j<16;++j){double mean=0,var=0;for(int s=0;s<8;++s)mean+=(predicted[s][r][j]-data[s][rows[r]][j])/8;for(int s=0;s<8;++s)var+=std::pow(predicted[s][r][j]-data[s][rows[r]][j]-mean,2)/7;const double raw=(std::fabs(mean)+t95*std::sqrt(var/8))/ref[0];result.matrixErrors[positions[r]][j]=std::max(result.matrixErrors[positions[r]][j],raw);error=std::max(error,raw);
                    ObserveInterpolationNoise(e,result,positions[r],j,false,raw,std::fabs(mean)/ref[0],t95*std::sqrt(var/8)/ref[0],!state.interpolationCounts.empty());
                    if(e.ratios&&j&&pm[r][0]>0){const double a=pm[r][j]/pm[r][0],b=ref[j]/ref[0];double v=0;for(int s=0;s<8;++s){const double influence=(predicted[s][r][j]-a*predicted[s][r][0])/pm[r][0]-(data[s][rows[r]][j]-b*data[s][rows[r]][0])/ref[0];v+=influence*influence/7;}const double ratio=std::fabs(a-b)+t95*std::sqrt(v/8);result.ratioErrors[positions[r]][j]=std::max(result.ratioErrors[positions[r]][j],ratio);error=std::max(error,ratio);
                        ObserveInterpolationNoise(e,result,positions[r],j,true,ratio,std::fabs(a-b),t95*std::sqrt(v/8),!state.interpolationCounts.empty());}}
                if(result.growth[positions[r]].upper>std::max(previousWorst,e.interpolation)){
                    auto weights=POOutputWeights(e.go,e.coherent,knots,query[r]);for(auto& w:weights)w.first=supportIds[w.first];
                    PlanInterpolationNoise(e,result.growth[positions[r]],stage,ns,ids,weights,evaluated[positions[r]],pm[r],ref);}
                result.errors[positions[r]]=std::max(result.errors[positions[r]],error);}
        }
        std::istringstream records(stage.sources);std::string line;while(std::getline(records,line))sources<<groupNumber<<' '<<line<<'\n';
        if(prefix&&groups.size()==1&&ids==evaluated){
            prefix->sources=Hash(stage.sources);
            prefix->levels=std::move(stage.levels);
        }
        for(size_t id:ids){budgets<<groupNumber<<','<<Number(e.theta[id]);for(const auto& level:ns)budgets<<','<<level[id];budgets<<'\n';}++groupNumber;
    }
    for(size_t r=0;r<evaluated.size();++r){result.maximum=std::max(result.maximum,result.errors[r]);if(result.errors[r]>e.interpolation)result.bad.push_back(evaluated[r]);}
    const std::string label=seeds[0]==e.seeds[0]?"production":"validation";
    // The sample counts used to check the interpolant can be smaller
    // than those of the final output, even before cached promotion.
    // Save the inputs to Stencils(), not just the resulting group maxima.
    std::ostringstream inputs;
    inputs<<"theta_deg";
    for(size_t l=0;l<depths.size();++l)inputs<<",N_level"<<l;
    inputs<<",phi_points\n";
    for(size_t id:evaluated){
        inputs<<Number(e.theta[id]);
        for(const auto& level:state.counts)inputs<<','<<level[id];
        inputs<<','<<e.PhiForTheta(id)<<'\n';
    }
    Atomic(e.root+"/interpolation_"+label+"_inputs.csv",inputs.str());
    Atomic(e.root+"/interpolation_"+label+"_sources.tsv",sources.str());Atomic(e.root+"/interpolation_"+label+"_budgets.csv",budgets.str());return result;
}

InterpolationResult CommonPrefixInterpolation(Engine& e,const AdaptiveState& state,const std::vector<int>& depths,const std::vector<size_t>& evaluated,const unsigned* seeds,UniformSlopePrefix* prefix=nullptr){
    const bool ownResidual=!state.interpolationCounts.empty();
    const size_t productionRules=e.thetaPhi.size();ResidualPhiScope phiScope(e,ownResidual);
    if(ownResidual){
        const auto policy="{\"policy\":\"separate matched residual prefixes with common phi v2\",\"replicas\":8,\"phi\":"+Number(e.phi)
            +",\"initial_base_fraction\":0.125,\"sampling_choices_frozen_before_residual\":true,\"production_counts_preserved\":true"
            ",\"production_phi_preserved\":true,\"all16_and_normalized_ratios\":true,\"tolerance\":"+Number(e.interpolation)+",\"accuracy_gates_unchanged\":true}";
        const auto path=e.root+"/interpolation_sampling_policy.json";
        if(!Exists(path)||Read(path)!=policy)e.Record(path,policy);
        e.Log("interpolation_common_phi","{\"phi\":"+Number(e.phi)+",\"production_phi_exceptions\":"+Number(productionRules)
            +",\"production_sampling_preserved\":true,\"choice_before_residual_values\":true}");
    }
    // All completed source graphs are immutable under the controller lock.
    // Adjacent guard stencils share these graphs; changing the stencil does
    // not require rereading their unchanged descendants. Direct checks remain.
    ValidationBatch validation("one common-prefix interpolation verification");
    auto& shared=*activeValidationBatch;const size_t checked=shared.checked,reused=shared.reused;const double start=Seconds();
    bool merge=e.MergeInterpolationWork();size_t angleCap=0;
#ifdef MBS_GPU_FP32
    if(!merge&&VerifyInterpolationAngleBatches(e,state,depths,evaluated)){merge=true;angleCap=64;}
#endif
    e.Log("interpolation_batch_plan","{\"merge_native_stencils\":"+std::string(merge?"true":"false")
        +",\"angle_batch_cap\":"+Number(angleCap)+",\"evaluated_theta\":"+Number(evaluated.size())
        +",\"stencil_prefixes_unchanged\":true,\"production_counts_unchanged\":true}");
    auto result=CommonPrefixInterpolationImpl(e,state,depths,evaluated,seeds,merge,angleCap,prefix);
    e.Log("interpolation_source_validation","{\"checked_nodes\":"+Number(shared.checked-checked)
        +",\"reused_compound_graphs\":"+Number(shared.reused-reused)+",\"graph_cache_bytes\":"+Number(shared.compounds.Bytes())
        +",\"graph_cache_limit_bytes\":"+Number(shared.compounds.Limit())+",\"verification_seconds\":"+Number(Seconds()-start)
        +",\"graph_cache_evictions\":"+Number(shared.compounds.Evictions())
        +",\"merge_native_stencils\":"+(merge?"true":"false")
        +",\"angle_batch_cap\":"+Number(angleCap)
        +",\"native_grouping_policy\":"+Quoted(angleCap?"validated bounded FP32 batches":merge?"coalesced compatible requests":"preserve FP32 reduction grouping")
        +",\"scope\":"+Quoted(shared.scope)+",\"direct_files_and_markers_checked_each_call\":true}");
    return result;
}

#include "FullAutoBudget.inc"
#include "FullAutoOutputChecks.inc"
#include "FullAutoStatisticsPriority.inc"
#include "FullAutoAngularSampling.inc"
#include "FullAutoWorkingPhi.inc"
#include "FullAutoOutput.inc"
void SaveReplicaMatrices(Engine& e,const std::string& label,const Samples& data,const std::vector<double>& x,const unsigned* seeds){Directory(e.root+"/replicas");for(int s=0;s<8;++s)WriteMatrix(e.root+"/replicas/"+label+"_seed"+Number(seeds[s])+".dat",x,data[s]);}
void RefineFailedAudit(Engine& e,AdaptiveState& state,const std::vector<int>& depths,
        const AdaptiveData& productionData,const std::vector<size_t>& productionIds,const AdaptiveData& audit,
        const std::vector<size_t>& ids,const Budgets& observedCounts,const Statistics& stats,
        const Statistics& output,const InterpolationResult& interp){
    const Budgets before=state.counts;Budgets proposed=before;AdditionalWork work(e,e.seeds.data());
    std::set<size_t> knots(state.knots.begin(),state.knots.end());knots.insert(interp.bad.begin(),interp.bad.end());
    std::ostringstream log;log<<RefinementHeader();
    for(size_t r=0;r<ids.size();++r){const auto residual=ResidualAt(e,interp,ids,ids[r]);const auto metric=BudgetMetric(e,stats,r,residual);if(MetricWithinBudget(e,metric,residual))continue;
        RefineError(e,work,depths,before,proposed,ids,audit,{{ids[r],1}},metric,stats.mean[r],e.theta[ids[r]],"audit_sampled",log,{},observedCounts);knots.insert(ids[r]);}
    for(size_t q=0;q<e.theta.size();++q){const auto residual=ResidualAt(e,interp,ids,q);const auto metric=BudgetMetric(e,output,q,residual);if(MetricWithinBudget(e,metric,residual))continue;
        RefineError(e,work,depths,before,proposed,ids,audit,QueryWeights(e,state.knots,e.theta[q]),metric,output.mean[q],e.theta[q],"audit_interpolated",log,{},observedCounts);}
    const auto production=Mean(Combine(productionData.levels));std::vector<Matrix> pm,am;
    for(const auto& level:productionData.levels)pm.push_back(Mean(level));
    for(const auto& level:audit.levels)am.push_back(Mean(level));
    for(size_t r=0;r<productionIds.size();++r){const size_t id=productionIds[r],row=std::lower_bound(ids.begin(),ids.end(),id)-ids.begin();ErrorMetric metric;
        for(int j=0;j<16;++j){const double delta=std::fabs(production[r][j]-stats.mean[row][j])/production[r][0];if(delta>metric.error)metric=ErrorMetric(j,false,delta);}
        if(metric.error<=e.eps)continue;
        std::vector<double> discrepancy(depths.size());for(size_t l=0;l<depths.size();++l)discrepancy[l]=pm[l][r][metric.element]-am[l][row][metric.element];
        RefineError(e,work,depths,before,proposed,ids,audit,{{id,1}},metric,stats.mean[row],e.theta[id],"audit_mean_difference",log,discrepancy,observedCounts);knots.insert(id);
    }
    state.knots.assign(knots.begin(),knots.end());
    // New midpoint guards inherit the surrounding requested budget. Explicit
    // refinements at failed audit nodes must not be overwritten by inheritance.
    const auto nextIds=AdaptiveGuards(state.knots,e.theta.size());
    for(size_t id:nextIds)if(!std::binary_search(ids.begin(),ids.end(),id)){
        const auto upper=std::upper_bound(ids.begin(),ids.end(),id);const size_t right=upper==ids.end()?ids.back():*upper,left=upper==ids.begin()?ids.front():*(upper-1);
        for(auto& level:proposed)level[id]=std::max(level[id],std::max(level[left],level[right]));}
    if(!e.local)for(auto& level:proposed){int maximum=0;for(size_t id:nextIds)maximum=std::max(maximum,level[id]);for(size_t id:nextIds)level[id]=maximum;}
    GateLocalCost(e,work,proposed,depths,nextIds);
    std::ostringstream budgets;budgets<<"theta_deg,level,previous_count,next_count\n";
    for(size_t id:nextIds)for(size_t l=0;l<depths.size();++l)budgets<<Number(e.theta[id])<<','<<l<<','<<before[l][id]<<','<<proposed[l][id]<<'\n';
    const auto filename="audit_refinement_budget_"+Number(state.auditSerial)+".csv";Atomic(e.root+"/"+filename,budgets.str());
    RefinementLog(e,state.round,"audit_error_growth",log);e.Log("audit_refinement","{\"counts\":"+Quoted(filename)+",\"next_audit_requires_fresh_seeds\":true}");state.counts=proposed;
}
std::array<unsigned,8> ReserveAuditSeeds(Engine& e,AdaptiveState& state){
    Require(state.auditSerial<976562u,"independent audit seed namespace exhausted");
    const unsigned serial=state.auditSerial++;std::array<unsigned,8> seeds;
    for(int s=0;s<8;++s){seeds[s]=1000000000u+serial*512u+unsigned(s)*17u;Require(std::find(e.seeds.begin(),e.seeds.end(),seeds[s])==e.seeds.end(),"final/production seed overlap");}
    // Reserve before reading any audit result. A crash can skip an unused
    // holdout, but cannot reuse one whose data influenced an allocation.
    SaveAdaptive(e,state);return seeds;
}
std::string AuditInputFingerprint(const Engine& e,const AdaptiveState& state,const AdaptiveData& production,const std::vector<size_t>& ids){
    std::ostringstream out;out<<e.signature<<'\n'<<e.ExecutionHash()<<'\n'<<state.round<<' '<<e.local<<' '<<e.initial<<' '<<e.minimum<<' '<<e.orientationBlock
        <<' '<<Number(e.statistical)<<' '<<Number(e.interpolation)<<' '<<BudgetPolicy()<<'\n'<<OutputDecisionPolicyIdentity(e)<<'\n'<<production.sources;
    for(size_t k:state.knots)out<<k<<' ';
    out<<'\n';
    for(size_t id:ids){out<<id;for(const auto& level:state.counts)out<<' '<<level[id];out<<'\n';}
    if(!e.thetaPhi.empty()){out<<"theta_phi\n";for(const auto& row:e.thetaPhi)out<<row.first<<' '<<row.second<<'\n';}
    return Hash(out.str());
}
struct AuditReservation {std::array<unsigned,8> seeds;unsigned serial=0;int legacyFloor=0;bool resumed=false;};
AuditReservation ReserveOrResumeAudit(Engine& e,AdaptiveState& state,const AdaptiveData& production,const std::vector<size_t>& ids,int& attempt,double& fraction,const std::string& allocation=""){
    const std::string fingerprint=Hash(AuditInputFingerprint(e,state,production,ids)+allocation),path=e.root+"/independent_audit_reservation.tsv";
    AuditReservation result;bool restored=false;
    if(Exists(path)){
        const auto text=Read(path);const auto end=text.find('\n');Require(end!=std::string::npos,"invalid audit reservation");
        const auto payload=text.substr(end+1);Require(Hash(payload)==text.substr(0,end),"audit reservation changed");
        std::istringstream input(payload);std::string signature,identity,extra;unsigned serial;int savedAttempt,floor;double savedFraction;
        Require(bool(input>>signature>>identity>>serial>>savedAttempt>>savedFraction>>floor)&&!(input>>extra),"invalid audit reservation fields");
        Require(signature==e.signature&&savedAttempt>=0&&savedAttempt<2&&savedFraction>0&&savedFraction<=1&&floor>=0,"invalid frozen audit reservation");
        if(identity==fingerprint&&serial+1==state.auditSerial&&!Exists(e.root+"/independent_final_validation_serial"+Number(serial)+".json")){
            result.serial=serial;result.legacyFloor=floor;attempt=savedAttempt;fraction=savedFraction;restored=true;
        }
    }
    if(!restored&&attempt==0&&e.pendingLegacyAuditSerial>=0&&state.round==e.pendingLegacyAuditRound
        &&unsigned(e.pendingLegacyAuditSerial)+1==state.auditSerial&&Hash(production.sources)==e.pendingLegacyAuditSources
        &&!Exists(e.root+"/independent_final_validation_serial"+Number(e.pendingLegacyAuditSerial)+".json")){
        result.serial=unsigned(e.pendingLegacyAuditSerial);result.legacyFloor=e.orientationBlock;restored=true;
        // A deterministic one-block floor retains a legacy correction block
        // without choosing its budget from any holdout values or timings.
        e.Log("legacy_pending_audit_import","{\"audit_serial\":"+Number(result.serial)+",\"native_block_floor\":"+Number(result.legacyFloor)+",\"unexposed_holdout_only\":true}");
    }
    e.pendingLegacyAuditSerial=-1;
    if(restored){for(int s=0;s<8;++s)result.seeds[s]=1000000000u+result.serial*512u+unsigned(s)*17u;
        result.resumed=true;e.Log("pending_audit_resumed","{\"audit_serial\":"+Number(result.serial)+",\"attempt\":"+Number(attempt)+",\"allocation_frozen_from_production\":true}");
    }else{result.seeds=ReserveAuditSeeds(e,state);result.serial=state.auditSerial-1;}
    std::ostringstream payload;payload<<e.signature<<' '<<fingerprint<<' '<<result.serial<<' '<<attempt<<' '<<Number(fraction)<<' '<<result.legacyFloor<<'\n';
    Atomic(path,Hash(payload.str())+"\n"+payload.str());return result;
}
void PublishAuditLowerViews(Engine& e,const std::array<unsigned,8>& seeds){
    // Completed legacy paired blocks contain both physical matrices. Make the
    // lower one visible before planning base work, without another ray trace.
    std::vector<Job> paired;for(const auto& entry:e.cache){const auto& job=entry.second;
        if(job.pairedDepth&&!job.assembled&&std::find(seeds.begin(),seeds.end(),job.seed)!=seeds.end()
            &&e.SameSampling(job,job.count,job.seed,job.depth,job.offset))paired.push_back(job);
    }
    for(const auto& job:paired)e.LowerView(job,job.pairedDepth);
    if(!paired.empty())e.Log("audit_paired_cache_reuse","{\"paired_blocks\":"+Number(paired.size())+",\"lower_matrices_reused_without_tracing\":true}");
}
std::vector<Engine::WorkRequest> AuditRequests(const Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids,const std::vector<size_t>& knots){
    auto requests=BudgetRequests(e,depths,counts,ids);
    if((e.go||!FullAutoAuditPlan::AllRowsAreKnots(knots,e.theta.size()))&&VaryingBudgets(counts,ids))for(const auto& group:FullAutoAuditPlan::Stencils(knots,counts,ids)){
        const std::vector<size_t> nodes(group.second.rows.begin(),group.second.rows.end());const auto prefix=StencilBudgets(e,counts,group);
        auto extra=BudgetRequests(e,depths,prefix,nodes);requests.insert(requests.end(),extra.begin(),extra.end());
    }return requests;
}
bool UseLocalAudit(Engine& e,const AdaptiveState& state,const std::vector<int>& depths,const std::vector<size_t>& ids,double fraction){
    if(!e.local||e.localPolicy!="auto"||!e.angularCache)return e.local;
    // Freeze this scheduling choice using production profiles only. Neither
    // partial holdout values, their timing, nor cache coverage can select it.
    const std::string saved=e.workQueuePolicy;if(saved=="auto")e.workQueuePolicy="on";
    WorkForecast local,uniform;double extraAliases=0;
    auto aliases=[&](const std::vector<Engine::WorkRequest>& requests){double n=0;for(const auto& r:requests)n+=8.*(r.pairedDepth?2:1)*(1+(e.incremental?(r.count+e.orientationBlock-1)/e.orientationBlock:1));return n;};
    try{AdditionalWork work(e,e.seeds.data(),true,true);
        const auto a=FullAutoAuditPlan::Scale(state.counts,ids,fraction,e.initial,e.minimum,true);
        const auto b=FullAutoAuditPlan::Scale(state.counts,ids,fraction,e.initial,e.minimum,false);
        const auto ar=AuditRequests(e,depths,a,ids,state.knots),br=AuditRequests(e,depths,b,ids,state.knots);
        local=work.Forecast(ar);uniform=work.Forecast(br);extraAliases=std::max(0.,aliases(ar)-aliases(br));
    }catch(...){e.workQueuePolicy=saved;throw;}e.workQueuePolicy=saved;
    // Account for serial assembly, measured on production-derived matrices.
    // The alias count is a conservative upper bound; shared views can reduce
    // it. No accuracy budget depends on this execution-cost heuristic.
    double assembly=0;size_t observations=0;
    for(const auto& item:e.cache){const auto& j=item.second;if(j.assembled&&j.assemblySeconds>0
        &&std::find(e.seeds.begin(),e.seeds.end(),j.seed)!=e.seeds.end()){assembly+=j.assemblySeconds;++observations;}}
    if(observations)assembly/=observations;
    const double extraAssembly=extraAliases*assembly,concurrency=std::max(size_t(1),std::min(size_t(8),e.WorkerGpus().size()));
    const bool selected=!(local.profiled&&uniform.profiled&&local.seconds/concurrency+extraAssembly>=uniform.seconds/concurrency*.90);
    e.Record(e.root+"/independent_audit_cost_gate.json","{\"policy\":\"production profiles only; ignore holdout coverage\",\"profiled\":"+std::string(local.profiled&&uniform.profiled?"true":"false")
        +",\"predicted_local_worker_seconds\":"+Number(local.seconds)+",\"predicted_uniform_worker_seconds\":"+Number(uniform.seconds)
        +",\"production_assembly_seconds_per_alias\":"+Number(assembly)+",\"extra_alias_upper_bound\":"+Number(extraAliases)+",\"predicted_extra_assembly_seconds\":"+Number(extraAssembly)+",\"minimum_saving_fraction\":0.1,\"selected_local\":"+(selected?"true":"false")+",\"scope\":\"scheduling forecast, not measured speed or accuracy criterion\"}");
    return selected;
}
#include "FullAutoAngularAudit.inc"
bool IndependentAudit(Engine& e,AdaptiveState& state,const std::vector<int>& depths,const AdaptiveData& productionData,const std::vector<size_t>& productionIds,const InterpolationResult* productionInterpolation=nullptr){
    if(!e.finalAudit){
        e.independentPassed=false;
        e.Record(e.root+"/independent_final_validation.json","{\"enabled\":false,\"passed\":false,\"reason\":\"disabled by requested final audit policy\"}");
        e.Record(e.root+"/independent_audit_progress.json","{\"phase\":\"skipped\",\"reason\":\"disabled by requested final audit policy\"}");return true;
    }
    auto ids=AdaptiveGuards(state.knots,e.theta.size(),true);
    if(e.theta.size()<=size_t(std::min(4097,e.maxTheta))){ids.resize(e.theta.size());for(size_t i=0;i<ids.size();++i)ids[i]=i;}
    ExtendPhiBudgets(e,state.counts,productionIds,ids);
    // Freeze local budgets from production observations, before any holdout
    // is read. New guard nodes inherit only neighbouring production budgets.
    const Samples productionSamples=Combine(productionData.levels);const auto productionStats=Estimate(productionSamples);
    double relative=StatisticalError(e,productionStats)/e.statistical;
    if(productionInterpolation){relative=0;for(size_t r=0;r<productionIds.size();++r){
        const auto residual=ResidualAt(e,*productionInterpolation,productionIds,productionIds[r]);
        for(int j=0;j<16;++j){relative=std::max(relative,productionStats.interval[r][j]/std::max(e.statistical,NumericalBudget(e)-residual.matrix[j]));
            if(e.ratios&&j)relative=std::max(relative,productionStats.ratioInterval[r][j]/std::max(e.statistical,NumericalBudget(e)-residual.ratio[j]));}}}
    const double projected=std::pow(relative/.5,2);
    double fraction=std::min(1.,std::max(1./16.,projected));
    if(e.angularAuditPolicy=="on")fraction=1; // explicit forced-control validation/benchmark
    const bool auditLocal=UseLocalAudit(e,state,depths,ids,fraction);
    const auto angularPlan=PlanAngularAudit(e,state,depths,productionData,productionIds,ids,fraction,auditLocal);
    const std::string allocationIdentity=(auditLocal?"local":"uniform")+(angularPlan.enabled?std::string("\nangular-residual-v1 ")+angularPlan.identity:std::string());
    const auto production=Mean(productionSamples);bool pass=false;
    for(int attempt=0;attempt<2;++attempt){
        const auto reservation=ReserveOrResumeAudit(e,state,productionData,ids,attempt,fraction,allocationIdentity);const auto& seeds=reservation.seeds;
        PublishAuditLowerViews(e,seeds);
        Budgets validationCounts=FullAutoAuditPlan::Scale(state.counts,ids,fraction,e.initial,e.minimum,auditLocal);
        if(reservation.legacyFloor)for(size_t l=0;l<validationCounts.size();++l)for(size_t id:ids)
            validationCounts[l][id]=std::max(validationCounts[l][id],std::min(reservation.legacyFloor,state.counts[l][id]));
        std::vector<int> chosen;for(const auto& level:validationCounts){int n=0;for(size_t id:ids)n=std::max(n,level[id]);chosen.push_back(n);}
        const bool angular=angularPlan.enabled&&attempt==0;
        const bool common=auditLocal&&(e.go||!FullAutoAuditPlan::AllRowsAreKnots(state.knots,e.theta.size()))&&VaryingBudgets(validationCounts,ids);
        std::ostringstream plan;plan<<"{\"schema\":1,\"audit_serial\":"<<state.auditSerial-1<<",\"allocation_from_production\":true,\"local_orientation_budgets\":"<<(auditLocal?"true":"false")
            <<",\"resumed_pending_audit\":"<<(reservation.resumed?"true":"false")<<",\"legacy_block_floor\":"<<reservation.legacyFloor<<",\"common_prefix_interpolation\":"<<(common?"true":"false")<<",\"fraction\":"<<Number(fraction)<<",\"checked_theta\":"<<ids.size()<<",\"levels\":[";
        const auto stencils=(!e.go&&FullAutoAuditPlan::AllRowsAreKnots(state.knots,e.theta.size()))?FullAutoAuditPlan::StencilGroups{}:FullAutoAuditPlan::Stencils(state.knots,validationCounts,ids);
        for(size_t l=0;l<depths.size();++l){uint64_t work=0,stencilWork=0,nativeWork=0;int lo=chosen[l];std::vector<int> envelope=validationCounts[l];
            for(size_t id:ids){work+=validationCounts[l][id];lo=std::min(lo,validationCounts[l][id]);}
            for(const auto& group:stencils){stencilWork+=uint64_t(group.first[l])*group.second.rows.size();
                if(common)for(size_t id:group.second.rows)envelope[id]=std::max(envelope[id],group.first[l]);}
            if(angular){std::fill(envelope.begin(),envelope.end(),0);
                for(size_t id:state.knots)envelope[id]=angularPlan.anchors[l][id];
                for(const auto& group:FullAutoAuditPlan::Stencils(state.knots,angularPlan.residuals,ids)){
                    bool interior=false;for(size_t id:group.second.rows)interior=interior||!std::binary_search(state.knots.begin(),state.knots.end(),id);
                    if(interior)for(size_t id:group.second.rows)envelope[id]=std::max(envelope[id],group.first[l]);}
            }
            for(size_t id:ids)nativeWork+=envelope[id];
            plan<<(l?",":"")<<"{\"depth\":"<<depths[l]<<",\"minimum_per_seed\":"<<lo<<",\"maximum_per_seed\":"<<chosen[l]
                <<",\"orientation_angle_work_per_seed\":"<<work<<",\"stencil_orientation_angle_work_per_seed\":"<<stencilWork
                <<",\"native_envelope_orientation_angle_work_per_seed\":"<<nativeWork<<",\"uniform_orientation_angle_work_per_seed\":"<<uint64_t(chosen[l])*ids.size()<<"}";}
        plan<<"],\"estimator\":"<<Quoted(angular?"angular_residual_v1":"direct")<<",\"angular_allocation_fnv1a64\":"<<Quoted(angular?angularPlan.identity:"")<<"}";e.Record(e.root+"/independent_audit_plan.json",plan.str());
        std::ostringstream frozen;frozen<<"theta_deg";for(size_t l=0;l<depths.size();++l)frozen<<",N_level"<<l;frozen<<'\n';
        for(size_t id:ids){frozen<<Number(e.theta[id]);for(const auto& level:validationCounts)frozen<<','<<level[id];frozen<<'\n';}
        Atomic(e.root+"/independent_orientation_budget.csv",frozen.str());
        std::cout<<"fullauto independent audit: attempt="<<attempt<<" theta="<<ids.size()<<" allocation="<<(auditLocal?"local":"uniform")<<" maximum_counts=";for(int n:chosen)std::cout<<n<<' ';std::cout<<std::endl;
        // Union angular groups within each orientation window even on one GPU.
        // Explicit --fullauto-work-queue off is preserved. This avoids tracing
        // the same orientations separately for every local count group.
        const std::string savedQueue=e.workQueuePolicy;
        const bool queueAuto=auditLocal&&e.workQueuePolicy=="auto"&&e.angularCache;
        if(queueAuto)e.workQueuePolicy="on";
        AdaptiveData data;InterpolationResult interp;Samples combined;Statistics stats;
        try{
            // Plan point estimates and common-prefix interpolation together.
            // One traced orientation window supplies all of their angular
            // subsets, avoiding a second trace for each stencil group.
            if(angular){data=EvaluateAngularAudit(e,depths,angularPlan,ids,state.knots,seeds.data());}
            else if(common&&e.QueueEnabled()){
                PrefetchBudget(e,AuditRequests(e,depths,validationCounts,ids,state.knots),seeds.data());
            }
            if(!angular)data=EvaluateBudget(e,depths,validationCounts,ids,seeds.data());
            combined=Combine(data.levels);
            if(angular){bool positive=true;for(const auto& row:Mean(combined))positive=positive&&row[0]>0;
                if(!positive){e.workQueuePolicy=savedQueue;const std::string report="{\"enabled\":true,\"passed\":false,\"estimator\":\"angular_residual_v1\",\"reason\":\"nonpositive independent M11; fresh direct fallback required\"}";
                    e.Record(e.root+"/independent_final_validation.json",report);e.Record(e.root+"/independent_final_validation_serial"+Number(state.auditSerial-1)+".json",report);
                    e.Log("independent_audit_fallback",report);fraction=1;continue;}}
            stats=Estimate(combined);
            interp=InterpolateBudget(e,state.knots,ids,combined);
            if(common&&!angular){AdaptiveState checked=state;checked.counts=validationCounts;checked.interpolationCounts.clear();
                const auto guards=CommonPrefixInterpolation(e,checked,depths,ids,seeds.data());
                CopyInterpolationCheck(interp,guards);
            }
        }catch(...){e.workQueuePolicy=savedQueue;throw;}
        e.workQueuePolicy=savedQueue;
        e.Record(e.root+"/interpolation_validation_mode.json","{\"angular_residual_estimator\":"+std::string(angular?"true":"false")+",\"common_prefix\":"+std::string(common?"true":"false")+",\"uniform_level_budgets\":"+(auditLocal?"false":"true")+",\"work_queue_auto_for_local_audit\":"+(queueAuto?"true":"false")+"}");
        if(angular){bool positive=true;for(const auto& row:Mean(interp.output))positive=positive&&row[0]>0;
            if(!positive){const std::string report="{\"enabled\":true,\"passed\":false,\"estimator\":\"angular_residual_v1\",\"reason\":\"nonpositive interpolated independent M11; fresh direct fallback required\"}";
                e.Record(e.root+"/independent_final_validation.json",report);e.Record(e.root+"/independent_final_validation_serial"+Number(state.auditSerial-1)+".json",report);
                e.Log("independent_audit_fallback",report);fraction=1;continue;}}
        const auto outputStats=Estimate(interp.output);
        Matrix matched;for(size_t id:productionIds){size_t r=std::lower_bound(ids.begin(),ids.end(),id)-ids.begin();matched.push_back(stats.mean[r]);}
        const double change=Difference(production,matched,production);
        const auto budget=CheckPointwiseBudget(e,stats,outputStats,interp,ids,"independent_serial"+Number(state.auditSerial-1));
        e.independentNeedsSampling=!budget.directPass||!budget.outputPass||change>e.eps;
        pass=!e.independentNeedsSampling&&interp.maximum<=e.interpolation;
        std::ostringstream report;report<<"{\"enabled\":true,\"passed\":"<<(pass?"true":"false")<<",\"fresh_seeds_per_attempt\":true,\"seeds\":[";
        for(int s=0;s<8;++s)report<<(s?",":"")<<seeds[s];
        report<<"],\"counts_per_seed\":[";for(size_t l=0;l<chosen.size();++l)report<<(l?",":"")<<chosen[l];
        report<<"],\"error_budget_policy\":"<<Quoted(BudgetPolicy())<<",\"max_combined_direct95\":"<<Number(budget.direct)<<",\"max_combined_output95\":"<<Number(budget.output)<<",\"fixed_error_reserve\":"<<Number(FixedBudgetReserve(e))<<",\"estimator\":"<<Quoted(angular?"angular_residual_v1":"direct")<<",\"angular_allocation_fnv1a64\":"<<Quoted(angular?angularPlan.identity:"")<<",\"local_orientation_budgets\":"<<(auditLocal?"true":"false")<<",\"allocation_from_production\":true,\"attempt\":"<<attempt<<",\"max_pointwise95_scaled_M11\":"<<Number(std::max(stats.maxInterval,outputStats.maxInterval))<<",\"max_ratio95\":"<<Number(std::max(stats.maxRatioInterval,outputStats.maxRatioInterval))<<",\"max_interpolation_residual95\":"<<Number(interp.maximum)<<",\"difference_to_production_scaled_M11\":"<<Number(change)<<",\"checked_theta\":"<<ids.size()<<",\"scope\":\"fresh-seed frozen-estimator pointwise validation; all requested nodes up to 4097, otherwise quarter interval guards; no simultaneous-confidence claim\"}";
        e.Record(e.root+"/independent_final_validation.json",report.str());e.Record(e.root+"/independent_final_validation_attempt"+Number(attempt)+".json",report.str());
        e.Record(e.root+"/independent_final_validation_serial"+Number(state.auditSerial-1)+".json",report.str());
        Atomic(e.root+"/independent_final_sources.tsv",data.sources);SaveReplicaMatrices(e,"validation_evaluated",combined,Angles(e.theta,ids),seeds.data());
        WriteGrid(e.root+"/independent_theta.csv",Angles(e.theta,ids));
        // A low-cost audit that lacks statistics gets a fresh-seed full
        // allocation fallback. Interpolation-only failure refines theta;
        // it must not blindly double all production orientation counts.
        if(!pass&&attempt==0&&(angular||(e.independentNeedsSampling&&fraction<1))){
            e.Log("independent_audit_fallback","{\"from\":"+Quoted(angular?"angular_residual_v1":"reduced_direct")+",\"fresh_seeds_required\":true,\"next\":\"full direct audit\"}");fraction=1;continue;}
        if(!pass)RefineFailedAudit(e,state,depths,productionData,productionIds,data,ids,validationCounts,stats,outputStats,interp);
        break;
    }
    e.independentPassed=pass;return pass;
}

struct DepthResidual {double upper=0,lower=0,mean=0,interval=0;};
DepthResidual DepthDifference(const Samples& first,const Samples& second,bool go,size_t bins,bool ratios=true,const Matrix* requestedScale=nullptr,std::vector<DepthResidual>* perRow=nullptr,const std::vector<bool>* mask=nullptr);
bool PhysicsAudit(Engine& e,const AdaptiveState& state,const std::vector<size_t>& evaluated,const Matrix& reference){
    if(!e.PhysicalAuditEnabled()){e.Record(e.root+"/physics_validation.json","{\"enabled\":false,\"passed\":false,\"requested_physics_retained\":true}");return true;}
    std::vector<size_t> selected;const size_t size=std::min(size_t(e.autoDepth?4097:65),evaluated.size());for(size_t r=0;r<size;++r)selected.push_back(evaluated[r*(evaluated.size()-1)/(size-1)]);
    auto x=Angles(e.theta,selected);Matrix scale;for(size_t id:selected)scale.push_back(reference[std::lower_bound(evaluated.begin(),evaluated.end(),id)-evaluated.begin()]);
    std::array<unsigned,8> seeds;for(int s=0;s<8;++s){seeds[s]=1500000000u+unsigned(state.round)*1024u+unsigned(s)*17u;Require(std::find(e.seeds.begin(),e.seeds.end(),seeds[s])==e.seeds.end(),"physics/production seed overlap");}
    int count=e.minimum;for(size_t l=1;l<state.counts.size();++l)for(size_t id:selected)count=std::max(count,state.counts[l][id]);
    const auto original=e.base;const auto savedCutoff=e.selectedCutoff;bool pass=false;double depthError=0,cutoffError=0;
    // Keep every check angle in the first paired comparison. On later
    // prefixes, only unresolved rows need another depth comparison. The
    // optional cutoff audit still needs its original, common sampling grid.
    const bool adaptive=e.autoDepth&&!e.physicsAudit&&e.local&&e.coherent&&size>2;
    const auto grid=x;
    std::vector<size_t> rows;
    for(size_t i=0;i<size;++i)rows.push_back(i);
    std::vector<int> used(size);
    std::vector<DepthResidual> bounds(size);
    bool depthLimited=false;
    for(int attempt=0;attempt<5;++attempt){
        std::vector<Job> target,deeper;
        if(e.depthSharing&&e.depthVerified&&e.AuditDepth()>e.target){const auto pair=e.SharedStage(count,seeds.data(),8,e.AuditDepth(),e.target,x);deeper=pair.first;target=pair.second;}
        else{target=e.PrefixStage(count,seeds.data(),8,e.target,x);deeper=e.PrefixStage(count,seeds.data(),8,e.AuditDepth(),x);}
        std::vector<DepthResidual> current;
        depthError=DepthDifference(e.Data(target),e.Data(deeper),false,e.theta.size(),e.ratios,&scale,&current).upper;
        if(adaptive){
            std::vector<size_t> pending;
            for(size_t i=0;i<rows.size();++i){
                const size_t row=rows[i];
                if(used[row] && bounds[row].upper<=e.depthBudget)continue; // padding
                // A repeated, resolved depth bias cannot be certified by
                // dropping the row. Stop with an explicit failed audit.
                if(count>=65536 && used[row]>0 && bounds[row].lower>e.depthBudget &&
                        current[i].lower>e.depthBudget && current[i].interval<.25*e.depthBudget)
                    depthLimited=true;
                bounds[row]=current[i];used[row]=count;
                if(current[i].upper>e.depthBudget)pending.push_back(i);
            }
            depthError=0;
            std::ostringstream report;
            report<<"theta_deg,count_per_seed,lower95,upper95,passed\n";
            for(size_t i=0;i<size;++i){
                depthError=std::max(depthError,bounds[i].upper);
                report<<Number(grid[i])<<','<<used[i]<<','<<Number(bounds[i].lower)<<','
                      <<Number(bounds[i].upper)<<','<<(bounds[i].upper<=e.depthBudget)<<'\n';
            }
            Atomic(e.root+"/physics_depth_rows.csv",report.str());
            e.Record(e.root+"/physics_depth_progress.json","{\"attempt\":"+Number(attempt+1)
                +",\"count_per_seed\":"+Number(count)+",\"total_theta\":"+Number(size)
                +",\"remaining_theta\":"+Number(pending.size())+",\"upper95\":"+Number(depthError)
                +",\"persistent_depth_bias\":"+(depthLimited?"true":"false")+"}");
            if(depthLimited)break;
            if(!pending.empty()&&pending.size()<rows.size()){
                // Native angular grids require at least two distinct rows.
                // Keep one neighbour as padding, without testing it again.
                if(pending.size()==1)pending.push_back(pending.front()==0?1:0);
                std::sort(pending.begin(),pending.end());
                Matrix nextScale;std::vector<size_t> nextRows;std::vector<double> nextGrid;
                for(size_t i:pending){
                    nextScale.push_back(scale[i]);nextGrid.push_back(x[i]);
                    nextRows.push_back(rows[i]);
                }
                rows.swap(nextRows);x.swap(nextGrid);scale.swap(nextScale);
            }
        }
        if(e.physicsAudit){e.SetCutoff("off");
        try{const auto uncut=e.DirectStage(count,seeds.data(),8,e.target,x);e.base=original;e.selectedCutoff=savedCutoff;e.SetMirror(e.mirror);cutoffError=PhysicalDepthBound(e.Data(target),e.Data(uncut),scale,false,e.theta.size(),e.ratios);}
        catch(...){e.base=original;e.selectedCutoff=savedCutoff;e.SetMirror(e.mirror);throw;}}
        pass=depthError<=(e.autoDepth?e.depthBudget:e.eps)&&cutoffError<=e.eps;if(pass||count>=e.maxCount||attempt==4)break;count=std::min(e.maxCount,count>e.maxCount/2?e.maxCount:2*count);
    }
    e.Record(e.root+"/physics_validation.json","{\"enabled\":true,\"passed\":"+std::string(pass?"true":"false")+",\"comparison_depth\":"+Number(e.AuditDepth())+(e.AuditDepth()==e.target+2?",\"depth_plus2_residual95_scaled_M11\":":",\"depth_comparison_residual95_scaled_M11\":")+Number(depthError)+",\"cutoffs_off_residual95_scaled_M11\":"+Number(cutoffError)+",\"depth_pass\":"+std::string(depthError<=(e.autoDepth?e.depthBudget:e.eps)?"true":"false")+",\"cutoff_pass\":"+std::string(cutoffError<=e.eps?"true":"false")+",\"cutoffs_checked\":"+std::string(e.physicsAudit?"true":"false")+",\"depth_budget\":"+Number(e.autoDepth?e.depthBudget:e.eps)+",\"count_per_seed\":"+Number(count)+",\"checked_theta\":"+Number(size)+",\"per_angle_depth_counts\":"+(adaptive?"true":"false")+",\"persistent_depth_bias\":"+(depthLimited?"true":"false")+",\"requested_physics_retained\":true,\"scope\":\"requested evaluated angles (up to 4097 in automatic depth); depth+2 and optional cutoff sensitivity estimates; no ADDA or infinite-depth guarantee\"}");return pass;
}
#include "FullAutoLevelStability.inc"
#include "FullAutoResumeRound.inc"
#include "FullAutoPositiveSampling.inc"
bool PublishedInterpolationCompatible(const Engine& e){
    const auto path=e.root+"/intermediate_current.json";
    if(Exists(path)&&!SameSlopeSampling(e,CompactJson(Read(path))))return false;
    if(!UseLinearPOInterpolation(e.go,e.coherent))return true;
    return Exists(path)&&CompactJson(Read(path)).find("\"interpolation_policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent)))!=std::string::npos;
}
bool PrepareOutputInterpolationPolicy(Engine& e,AdaptiveState& state,bool resumed){
    const auto path=e.root+"/interpolation_output_policy.json";
    const bool exists=Exists(path);
    const std::string prior=exists?CompactJson(Read(path)):"";
    const bool changed=resumed&&(!SameSlopeSampling(e,prior)||
        ((UseLinearPOInterpolation(e.go,e.coherent)||exists)
        &&(!exists||prior.find("\"policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent)))==std::string::npos)));
    if(changed){
        // Commit the reset before publishing the new policy. On another
        // interruption an old snapshot still cannot restore its old pass:
        // PublishedInterpolationCompatible checks the snapshot itself too.
        state.streak=0;e.independentPassed=false;SaveAdaptive(e,state);
        e.Log("interpolation_policy_changed","{\"policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent))
            +",\"pass_streak_reset\":true,\"native_blocks_retained\":true,\"output_gates_require_recheck\":true}");
    }
    e.Record(path,"{\"policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent))+SlopeSamplingField(e)
        +",\"fixed_linear_operator\":true,\"same_weights_all_replicas_and_elements\":true,\"mean_commutes\":true"
        +",\"nonnegative_endpoint_weights\":"+(UseLinearPOInterpolation(e.go,e.coherent)?"true":"false")
        +",\"new_within_interval_extrema\":"+(UseLinearPOInterpolation(e.go,e.coherent)?"false":"null")
        +",\"scope\":\"production output, paired interpolation residuals and independent angular control; direct support means unchanged\"}");
    return changed;
}
int RunAdaptive(Engine& e){
    const auto depths=AdaptiveDepths(e);
    AdaptiveState state;state.counts=Budgets(depths.size(),std::vector<int>(e.theta.size(),e.minimum));state.counts[0].assign(e.theta.size(),e.initial);
    state.previous=Matrix(e.theta.size());state.valid.assign(e.theta.size(),false);state.coarse.assign(e.theta.size(),false);
    std::vector<double> tuningAngles;const size_t tuningRows=std::min(e.theta.size(),size_t(std::min(33,e.maxTheta)));
    for(size_t i=0;i<tuningRows;++i)tuningAngles.push_back(e.theta[i*(e.theta.size()-1)/(tuningRows-1)]);
    std::ostringstream levels;levels<<"{\"depths\":[";for(size_t i=0;i<depths.size();++i)levels<<(i?",":"")<<depths[i];levels<<"],\"seeds\":[";
    for(size_t i=0;i<e.seeds.size();++i)levels<<(i?",":"")<<e.seeds[i];
    levels<<"]}";
    e.Log("multilevel_definition",levels.str());
    e.PrepareTuning(tuningAngles);
    const bool resumed=RestoreAdaptive(e,state);
    if(e.completedCheckpoint){
        // A completed legacy matrix remains immutable. Do not present loading
        // it as evidence that this newer output policy was applied retroactively.
        const bool currentOutputPolicy=Exists(e.root+"/output_cache_policy.json")
            &&Read(e.root+"/output_cache_policy.json").find(OutputCachePolicy())!=std::string::npos;
        const bool angularApplies=!e.go&&!e.coherent&&e.local;
        const bool currentAngularPolicy=!angularApplies||(Exists(e.root+"/angular_sampling_policy.json")
            &&Read(e.root+"/angular_sampling_policy.json").find(AngularSamplingPolicy())!=std::string::npos);
        e.Log("completed_output_policy", "{\"current_output_cache_policy\":"+std::string(currentOutputPolicy?"true":"false")
            +",\"current_angular_sampling_policy\":"+(currentAngularPolicy?"true":"false")
            +",\"legacy_output_preserved\":"+(currentOutputPolicy?"false":"true")+",\"optical_recalculation\":false}");
        if(!currentOutputPolicy)std::cout<<"fullauto: preserved completed legacy output; current output-cache policy was not applied to it"<<std::endl;
        if(!currentAngularPolicy)std::cout<<"fullauto: preserved completed legacy output; current angular component-noise policy was not applied; use a child refinement to reassess it"<<std::endl;
        CompleteSavedPOIntegrals(e);
        const std::string path=e.root+"/fullauto_status.json";if(Exists(path)){std::string text=Read(path);const size_t key=text.find("\"status\":\"");if(key!=std::string::npos){const size_t begin=key+10,end=text.find('"',begin);text.replace(begin,end-begin,"converged");Atomic(path,text);}}
        std::cout<<"fullauto: completed outputs and dependencies verified; no calculation repeated"<<std::endl;return 0;
    }
    if(resumed){RestoreWorkingPhi(e,state);RestoreCorrectionProbe(e,state);}
    PreparePointwisePolicy(e,state,resumed);
    PreparePrefixStabilityPolicy(e,state,resumed);
    PrepareAngularSamplingPolicy(e,state,resumed);
    const bool interpolationChanged=PrepareOutputInterpolationPolicy(e,state,resumed);
    if(resumed){
        if(!interpolationChanged&&PublishedInterpolationCompatible(e))RevisitPublishedPass(e,state);
        BoundResumedRound(e,state,depths);
    }
    e.Record(e.root+"/interpolation_refinement_policy.json",
        "{\"policy\":\"noise before angular refinement\",\"decision_scope\":\"production scheduling only\","
        "\"noise_first_when\":\"separate residual: lower95<=tolerance; legacy: mean<=tolerance or mean<=noise95\","
        "\"growth_per_selected_stencil_level\":2,\"allocation_uses_observed_stencil_prefix\":true,"
        "\"all16_and_normalized_ratios\":true,\"count_cap_falls_back_to_theta\":true,"
        "\"accuracy_gates_unchanged\":true,\"independent_audit_policy_unchanged\":true}");
    e.Record(e.root+"/allocation_policy.json","{\"model\":\"centered joint eight-scramble covariance and Fieller forecast\",\"max_growth_per_round\":4,\"correction_subrounds_per_round\":2,\"correction_subround_max_theta\":128,\"correction_subround_max_base_cost_fraction\":0.1,\"working_phi_recheck\":"+std::string(e.phiRecheck&&!e.fixedPhi&&!e.args.IsCatched("fullauto_pilot")?"true":"false")+",\"forecast_accepts_accuracy\":false,\"pointwise_error_budget_and_independent_audit\":"+std::string(e.finalAudit?"true":"false")+",\"production_error_budget_active\":true}");
    if(!resumed){const size_t initial=std::min(e.theta.size(),size_t(e.startTheta));for(size_t i=0;i<initial;++i)state.knots.push_back(i*(e.theta.size()-1)/(initial-1));
        auto ids=AdaptiveGuards(state.knots,e.theta.size());auto x=Angles(e.theta,ids);e.State("calibrating",0,PeakBudgets(state.counts),ids.size(),0,0,0);
        try{e.CalibrateWithMirror(x,false,true);if(e.thetaAuditCount)state.knots=e.AuditThetaSupport(state.knots);}
        catch(const std::exception& error){if(!e.RecoverUnsupportedControls(error,x))throw;if(e.thetaAuditCount)state.knots=e.AuditThetaSupport(state.knots);}
        ids=AdaptiveGuards(state.knots,e.theta.size());if(e.phiRecheck&&!e.fixedPhi&&ids.size()>2*x.size()){
            Atomic(e.root+"/initial_calibration.json",Read(e.root+"/calibration.json"));
            try{e.Calibrate(WorkingGrid(e,ids),true,false,true);if(!e.VerifyMirror(WorkingGrid(e,ids))){e.SetMirror(false);e.Calibrate(WorkingGrid(e,ids),true,false,true);}}
            catch(const std::exception& error){if(!e.RecoverUnsupportedControls(error,WorkingGrid(e,ids),true))throw;}}
        // On small grids startup, matrix assembly and tracing dominate. The
        // measured regressions do not justify grouping there; retain a
        // common budget. Explicit 'on' remains available for experiments.
        // An integrated azimuth occupies one output cell but evaluates the
        // entire cone. Pricing it as a single ray causes one noisy pole
        // to repeat every expensive interior row. Row-cost pilots also
        // explicitly assume that the production budgets are per row.
        if(e.localPolicy=="auto" && !UsesIntegratedPhi(e.args) && !e.phiRowCost
                && e.theta.size()*size_t(e.phi)<=256)e.local=false;
        e.TuneTracing(WorkingGrid(e,ids));
        e.TuneFinalResources(WorkingGrid(e,ids));
        SaveAdaptive(e,state);
    }
    double lastCI=0,lastInterpolation=0;size_t lastNodes=0;
    for(;state.round<e.roundLimit;++state.round){
        const auto ids=AdaptiveGuards(state.knots,e.theta.size());
        Require(ids.size()<=size_t(e.maxTheta),"theta budget exhausted");
        PromoteCoveredPOIntervals(e,state,ids);
        BoundInitialProduction(e,state,depths);
        PrepareResidualBudget(e,state);
        const auto x=Angles(e.theta,ids);lastNodes=ids.size();SaveAdaptive(e,state);
        e.State("evaluating",state.round,PeakBudgets(state.counts),ids.size(),lastCI,lastInterpolation,state.streak);
        bool mirrorRecalibrated=false;
        try{if(!e.VerifyMirror(x)){e.SetMirror(false);e.Calibrate(WorkingGrid(e,ids),true);mirrorRecalibrated=true;}}
        catch(const std::exception& error){if(!e.RecoverUnsupportedControls(error,WorkingGrid(e,ids),true))throw;mirrorRecalibrated=true;}
        if(mirrorRecalibrated){std::fill(state.valid.begin(),state.valid.end(),false);std::fill(state.coarse.begin(),state.coarse.end(),false);state.streak=0;SaveAdaptive(e,state);--state.round;continue;}
        // Native checkpoints are immutable under the controller lock. Keep
        // their verified graph across production, interpolation and prefix
        // stability within this round; a new round/resume gets a fresh scope.
        ValidationBatch roundValidation("one adaptive round");
        AdaptiveData stage;Samples data;Statistics stats;
        try{e.VerifyDepthSharing(WorkingGrid(e,ids));stage=EvaluateBudget(e,depths,state.counts,ids,e.seeds.data());data=Combine(stage.levels);
            const int recovery=RecoverNonpositiveProduction(e,state,depths,stage,ids,data,"production");
            if(recovery==2)return 4;
            if(recovery==1)continue;
            stats=Estimate(data);
            e.lastAnalyticError=0;for(size_t r=0;r<ids.size();++r)e.lastAnalyticError=std::max(e.lastAnalyticError,stage.analytic[r]/stats.mean[r][0]);
            Require(!e.controls||e.lastAnalyticError<=e.eps/64,"analytic mean numerical budget exceeded; use complete sampled PO or refine the analytic provider");}
        catch(const std::exception& error){if(!e.RecoverUnsupportedControls(error,WorkingGrid(e,ids),true))throw;std::fill(state.coarse.begin(),state.coarse.end(),false);std::fill(state.valid.begin(),state.valid.end(),false);state.streak=0;SaveAdaptive(e,state);--state.round;continue;}
        e.SetExecutionPhase("interpolation_validation",state.round);
        auto interp=InterpolateBudget(e,state.knots,ids,data,&stage,&state.counts);
        const bool allDirect=!e.go&&FullAutoAuditPlan::AllRowsAreKnots(state.knots,e.theta.size());
        bool common=!allDirect&&(!state.interpolationCounts.empty()||(e.local&&VaryingBudgets(state.counts,ids)));
        const std::string mode="{\"all_theta_direct\":"+std::string(allDirect?"true":"false")+",\"common_prefix\":"+std::string(common?"true":"false");
        e.Record(e.root+"/interpolation_production_mode.json",mode+"}");
        UniformSlopePrefix curvature;
        if(common){AdaptiveState residualState=state;
            const bool pair=curvature.Prepare(e,ids,state.counts,state.interpolationCounts,state.interpolationPhi);
            if(!state.interpolationCounts.empty())residualState.counts=state.interpolationCounts;
            auto checked=CommonPrefixInterpolation(e,residualState,depths,ids,e.seeds.data(),pair?&curvature:nullptr);CopyInterpolationCheck(interp,checked);}
        e.SetExecutionPhase("cached_prefix_validation",state.round);
        const auto geometryCounts=state.counts;const auto geometrySources=stage.sources;
        if(CheckCachedLevelPrefixes(e,depths,state,stage,ids,true)){
            data=Combine(stage.levels);
            const int recovery=RecoverNonpositiveProduction(e,state,depths,stage,ids,data,"cached_promotion");
            if(recovery==2)return 4;
            if(recovery==1)continue;
            stats=Estimate(data);
            e.lastAnalyticError=0;for(size_t r=0;r<ids.size();++r)e.lastAnalyticError=std::max(e.lastAnalyticError,stage.analytic[r]/stats.mean[r][0]);
            Require(!e.controls||e.lastAnalyticError<=e.eps/64,"cached output analytic mean numerical budget exceeded");
            auto promoted=InterpolateBudget(e,state.knots,ids,data,&stage,&state.counts);
            // The fixed-support interpolation bias was checked on matched
            // prefixes above. Output sampling intervals belong to the newly
            // assembled estimator, not the discarded shorter prefixes.
            CopyInterpolationCheck(promoted,interp);interp=std::move(promoted);
            // Publish the actual pre-promotion geometry sources. A uniform
            // paired residual has no common-prefix group files; claiming it
            // did made independent reconstruction impossible after promotion.
            std::ostringstream geometry;geometry<<"theta_deg";for(size_t l=0;l<depths.size();++l)geometry<<",N_level"<<l;geometry<<'\n';
            for(size_t id:ids){geometry<<Number(e.theta[id]);for(const auto& level:geometryCounts)geometry<<','<<level[id];geometry<<'\n';}
            Atomic(e.root+"/interpolation_geometry_budget.csv",geometry.str());Atomic(e.root+"/interpolation_geometry_sources.tsv",geometrySources);
            e.Record(e.root+"/interpolation_production_mode.json",mode+",\"output_cache_policy\":\"complete-compatible-prefixes-v1\",\"geometry_counts_frozen_before_output_promotion\":true,\"geometry_sources_saved\":true,\"output_statistics_recomputed\":true}");
            common=!allDirect;
        }
        // Interpolation bias is measured on matched sample counts. A zero
        // expectation slope control can only affect the production estimate
        // and its own eight-replica intervals, never the paired residual.
        if(common&&!allDirect)
            MatchProductionSlopes(e,state.knots,ids,state.counts.front(),depths.front(),stage,interp.output);
        if(common&&!allDirect&&!curvature.levels.empty())
            curvature.Apply(e,state.knots,ids,state.counts,depths,stage,interp.output);
        bool positive=true;for(const auto& m:Mean(interp.output))positive=positive&&m[0]>0;

        Statistics output;if(positive)output=Estimate(interp.output);double outputCI=positive?StatisticalError(e,output):1e100;
        double change=0;bool previous=true;for(size_t r=0;r<ids.size();++r){const size_t id=ids[r];previous=previous&&state.valid[id];if(state.valid[id])for(int j=0;j<16;++j)change=std::max(change,std::fabs(stats.mean[r][j]-state.previous[id][j])/stats.mean[r][0]);}
        if(!previous)change=1e100;
        if(positive&&common&&!allDirect&&ProbeOutputAngles(e,state,depths,ids,stats,output,interp,stage)){
            // A measured failure becomes a direct knot. Never publish or
            // certify the rejected support, even after a checkpoint resume.
            SaveAdaptive(e,state);--state.round;continue;
        }
        PointwiseDecision budget;if(positive)budget=CheckPointwiseBudget(e,stats,output,interp,ids,"production");
        const auto angularSampling=CheckAngularSampling(e,state,stage,ids,data,stats);
        e.angularSamplingStatus=",\"angular_sampling_checked\":true"+AngularSamplingFields(angularSampling)+",\"angular_sampling_round\":"+Number(state.round);
        const bool otherChecksPassed=positive&&budget.directPass&&budget.outputPass
            &&interp.maximum<=e.interpolation&&previous&&change<=NumericalBudget(e)&&angularSampling.passed;
        e.SetExecutionPhase("level_prefix_validation",state.round);
        const auto prefixCheck=CheckLevelPrefixes(e,depths,state,stage,ids,otherChecksPassed);
        const bool coarse=prefixCheck.passed;
        const bool pass=otherChecksPassed&&coarse;
        e.SetExecutionPhase("publishing_matrix",state.round);
        const std::string roundSnapshot=SaveRoundDiagnostics(e,state,stage,stats,ids,interp.errors,x);
        SaveAngularSampling(e,angularSampling,roundSnapshot);
        Atomic(e.root+"/angular_sampling.json",Read(roundSnapshot+"/angular_sampling.json"));
        Atomic(e.root+"/angular_sampling.csv",angularSampling.table);
        Atomic(e.root+"/angular_shape.csv",angularSampling.shapeTable);
        Atomic(e.root+"/angular_cohorts.csv",angularSampling.cohortTable);
        PlanCostedInterpolationKnots(e,state,ids,interp);
        WriteInterpolationNoise(e,interp,ids,roundSnapshot);
        Atomic(roundSnapshot+"/level_prefix_stability.csv",prefixCheck.table);
        Atomic(roundSnapshot+"/level_prefix_sources.tsv",prefixCheck.sources);
        Atomic(roundSnapshot+"/joint_prefix_stability.csv",prefixCheck.jointTable);
        for(const char* name:{"cached_prefix_consistency.csv","cached_prefix_consistency_sources.tsv"})
            Atomic(roundSnapshot+"/"+name,Read(e.root+"/"+name));
        if(positive){Atomic(roundSnapshot+"/pointwise_budget.csv",Read(e.root+"/pointwise_budget_production.csv"));WriteFullAutoIntegrals(e,roundSnapshot,interp.output,stage.sources,false);
            WritePOOutputAnnotations(e,roundSnapshot,state.knots,ids,stats,output,interp,common);
            if(!e.publicRoot.empty())WriteMatrix(roundSnapshot+"/mueller_fullauto.dat",e.theta,output.mean);}
        e.Log("round_decision","{\"round\":"+Number(state.round)+",\"statistics_pass\":"+(budget.directPass?"true":"false")
            +",\"output_statistics_pass\":"+(budget.outputPass?"true":"false")+AngularSamplingFields(angularSampling)+",\"interpolation_pass\":"+(interp.maximum<=e.interpolation?"true":"false")
            +",\"stability_pass\":"+(change<=NumericalBudget(e)?"true":"false")+",\"half_prefix_pass\":"+(coarse?"true":"false")+",\"previous_available\":"+(previous?"true":"false")
            +",\"prefix_stability_policy\":"+Quoted(PrefixStabilityPolicy(e))+",\"all_level_prefix_pass\":"+(prefixCheck.passed?"true":"false")
            +",\"output_positive_M11\":"+(positive?"true":"false")+",\"statistical95\":"+Number(StatisticalError(e,stats))+",\"output_statistical95\":"+Number(outputCI)
            +",\"error_budget_policy\":"+Quoted(BudgetPolicy())+",\"combined_direct95\":"+Number(positive?budget.direct:1e100)+",\"combined_output95\":"+Number(positive?budget.output:1e100)+",\"stability_budget\":"+Number(NumericalBudget(e))+",\"interpolation_residual95\":"+Number(interp.maximum)+",\"change_scaled_M11\":"+Number(change)+",\"statistical_budget\":"+Number(e.statistical)+",\"interpolation_budget\":"+Number(e.interpolation)+"}");
        UpdatePassStreak(e,state,pass,stage,roundSnapshot);lastCI=std::max(stats.maxInterval,positive?output.maxInterval:1e100);lastInterpolation=interp.maximum;e.lastRatio=std::max(stats.maxRatioInterval,positive?output.maxRatioInterval:1e100);
        e.Record(e.root+"/intermediate_current.json","{\"converged\":false"+e.RefinementFields()+",\"interpolation_policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent))+",\"round\":"+Number(state.round)+",\"snapshot_folder\":"+Quoted(roundSnapshot)
            +",\"matrix\":"+Quoted(roundSnapshot+"/mueller_evaluated.dat")+",\"accuracy_and_parameters\":"+Quoted(roundSnapshot+"/parameters_accuracy.csv")
            +SlopeSamplingField(e)+",\"matched_slope_rows\":"+Number(stage.slopeDelta.size())+",\"matched_slope_sources\":"+(stage.slopeReceipt.empty()?"null":Quoted(roundSnapshot+"/matched_slope_sources.tsv"))
            +",\"paired_output_rows\":"+Number(interp.outputChecks.size())+",\"paired_output_checks\":"+(stage.probeReceipt.empty()?"null":Quoted(roundSnapshot+"/paired_output_checks.tsv"))
            +",\"integrals\":"+(positive?Quoted(roundSnapshot+"/mueller_fullauto_integrals.tsv"):"null")+AngularSamplingFields(angularSampling)
            +",\"prefix_stability_policy\":"+Quoted(PrefixStabilityPolicy(e))+",\"all_level_prefix_pass\":"+(prefixCheck.passed?"true":"false")
            +",\"level_prefix_diagnostics\":"+Quoted(roundSnapshot+"/level_prefix_stability.csv")+",\"joint_prefix_diagnostics\":"+Quoted(roundSnapshot+"/joint_prefix_stability.csv")
            +",\"statistical95\":"+Number(StatisticalError(e,stats))+",\"output_statistical95\":"+Number(outputCI)+",\"interpolation_residual95\":"+Number(interp.maximum)
            +",\"error_budget_policy\":"+Quoted(BudgetPolicy())+",\"combined_direct95\":"+Number(positive?budget.direct:1e100)+",\"combined_output95\":"+Number(positive?budget.output:1e100)+",\"numerical_round_passed\":"+(pass?"true":"false")+",\"pass_streak\":"+Number(state.streak)+",\"required_stable_passes\":"+Number(e.stablePasses)+"}");
        e.State("active",state.round,PeakBudgets(state.counts),ids.size(),lastCI,lastInterpolation,state.streak);
        BudgetFile(e,state,ids);Atomic(e.root+"/final_stage_sources.tsv",stage.sources);
        if(!stage.slopeReceipt.empty()||Exists(e.root+"/matched_slope_sources.tsv"))
            Atomic(e.root+"/matched_slope_sources.tsv",stage.slopeReceipt);
        if(!stage.probeReceipt.empty()||Exists(e.root+"/paired_output_checks.tsv"))
            Atomic(e.root+"/paired_output_checks.tsv",stage.probeReceipt);
        std::ostringstream record;record<<state.round<<' '<<PeakBudgets(state.counts)[0]<<' '<<ids.size()<<' '<<state.knots.size()<<' '<<Number(stats.maxInterval)<<' '<<Number(outputCI)<<' '<<Number(interp.maximum)<<' '<<Number(change)<<' '<<state.streak;HistoryRecord(e,state.round,record.str());
        if(state.streak>=e.stablePasses){if(e.finalAudit)e.State("validating",state.round,PeakBudgets(state.counts),ids.size(),lastCI,lastInterpolation,state.streak);
            if(IndependentAudit(e,state,depths,stage,ids,&interp)){
                if(!e.AuditAutomaticCutoffs(x,PeakBudgets(state.counts)[0],state.round)){
                    e.Calibrate(x,true);state.streak=0;std::fill(state.valid.begin(),state.valid.end(),false);
                    std::fill(state.coarse.begin(),state.coarse.end(),false);SaveAdaptive(e,state);continue;
                }
                WriteMatrix(e.root+"/mueller_fullauto.dat",e.theta,output.mean);WriteMatrix(e.root+"/mueller_evaluated.dat",x,stats.mean);WriteGrid(e.root+"/theta_support.csv",Angles(e.theta,state.knots));WriteGrid(e.root+"/theta_evaluated.csv",x);
                SaveReplicaMatrices(e,"production_evaluated",data,x,e.seeds.data());SaveReplicaMatrices(e,"production_interpolated",interp.output,e.theta,e.seeds.data());
                std::ostringstream accuracy,ratio,guards;accuracy<<"theta_deg";ratio<<"theta_deg";for(int j=0;j<16;++j){accuracy<<",estimated95_M"<<j/4+1<<j%4+1<<"_scaled_M11";ratio<<",estimated95_M"<<j/4+1<<j%4+1<<"_over_M11";}accuracy<<'\n';ratio<<'\n';
                for(size_t i=0;i<e.theta.size();++i){accuracy<<Number(e.theta[i]);ratio<<Number(e.theta[i]);for(int j=0;j<16;++j){accuracy<<','<<Number(output.interval[i][j]);ratio<<','<<Number(output.ratioInterval[i][j]);}accuracy<<'\n';ratio<<'\n';}
                guards<<"theta_deg,is_support,M11,estimated_guard_error_plus95_scaled_M11\n";for(size_t r=0;r<ids.size();++r)guards<<Number(x[r])<<','<<std::binary_search(state.knots.begin(),state.knots.end(),ids[r])<<','<<Number(stats.mean[r][0])<<','<<Number(interp.errors[r])<<'\n';
                Atomic(e.root+"/all_mueller_confidence.csv",accuracy.str());Atomic(e.root+"/normalized_mueller_confidence.csv",ratio.str());Atomic(e.root+"/theta_validation.csv",guards.str());
                WritePOOutputAnnotations(e,e.root,state.knots,ids,stats,output,interp,common);
                const bool physics=PhysicsAudit(e,state,ids,stats.mean);
                e.Record(e.root+"/precision_contract.json","{\"output_cache_policy\":"+Quoted(OutputCachePolicy())+e.DepthAccuracyFields()+",\"interpolation_policy\":"+Quoted(POOutputInterpolationPolicy(e.go,e.coherent))+AngularSamplingFields(angularSampling)+",\"prefix_stability_policy\":"+Quoted(PrefixStabilityPolicy(e))+e.RefinementFields()+",\"all_level_and_joint_prefix_pass\":true,\"final_checks\":"+std::string(e.finalChecks?"true":"false")+",\"independent_audit_enabled\":"+std::string(e.finalAudit?"true":"false")+",\"error_budget_policy\":"+Quoted(BudgetPolicy())+",\"fixed_error_reserve\":"+Number(FixedBudgetReserve(e))+",\"statistics\":\"eight-scramble pointwise Student-t estimates\",\"normalized_ratios\":\"paired-covariance Fieller intervals for ratios of means\",\"interpolation_budget\":"+Number(e.interpolation)+",\"execution_budget\":"+Number((e.resourcePolicy=="auto"||e.config.useGpu)?e.eps/1024:0)+",\"rotation_budget\":"+Number((e.rotationBeta>1||e.rotationGamma>1)?e.eps/256:0)+",\"cutoff_budget\":"+Number(e.selectedCutoff!="requested"&&e.selectedCutoff!="off"?e.eps/8:0)+",\"selected_cutoff\":"+Quoted(e.selectedCutoff)+",\"automatic_cutoff_audit\":"+std::string(e.tuneCutoffs&&e.selectedCutoff!="off"?"true":"false")+",\"physical_depth\":"+Number(e.target)+",\"physical_accuracy_audited\":"+std::string(e.PhysicalAuditEnabled()?"true":"false")+",\"automatic_depth\":"+std::string(e.autoDepth?"true":"false")+",\"depth_budget\":"+Number(e.depthBudget)+",\"analytic_mean_error\":\"reported internal refinement, not an absolute bound\",\"global_simultaneous_confidence\":false}");
                if(!physics){SaveAdaptive(e,state,"physics_validation_failed");e.State("physics_validation_failed",state.round,PeakBudgets(state.counts),ids.size(),lastCI,lastInterpolation,state.streak);return 4;}
                WriteFullAutoIntegrals(e,e.root,interp.output,stage.sources,true);
                std::ostringstream finalHashes;for(const char* path:{"controller_command.json","interpolation_output_policy.json","angular_sampling_policy.json","angular_sampling.json","angular_sampling.csv","angular_shape.csv","angular_cohorts.csv","final_checks_policy.json","prefix_stability_policy.json","level_prefix_stability.csv","level_prefix_sources.tsv","joint_prefix_stability.csv","cached_prefix_consistency.csv","cached_prefix_consistency_sources.tsv","output_cache_policy.json","error_budget_policy.json","pointwise_budget_production.csv","mueller_fullauto.dat","mueller_evaluated.dat","all_mueller_confidence.csv","normalized_mueller_confidence.csv","theta_support.csv","theta_evaluated.csv","orientation_budget.csv","final_stage_sources.tsv","independent_final_validation.json","precision_contract.json","physics_validation.json","execution_tuning.tsv","resource_calibration.json","rotation_verification.json","cutoff_calibration.json","automatic_cutoff_validation.json"})finalHashes<<path<<' '<<Hash(Read(e.root+"/"+path))<<'\n';if(e.finalAudit)finalHashes<<"independent_orientation_budget.csv "<<Hash(Read(e.root+"/independent_orientation_budget.csv"))<<'\n';if(e.finalAudit){const auto name="pointwise_budget_independent_serial"+Number(state.auditSerial-1)+".csv";finalHashes<<name<<' '<<Hash(Read(e.root+"/"+name))<<'\n';}if(e.finalAudit)for(const char* name:{"angular_audit_plan.json","angular_audit_training.csv","angular_audit_budget.csv","angular_audit_groups.json","angular_audit_support.csv","angular_audit_sources.tsv","production_validation_receipt.tsv","independent_audit_plan.json","independent_audit_cost_gate.json","independent_audit_reservation.tsv","independent_final_sources.tsv","independent_theta.csv","interpolation_validation_mode.json","interpolation_validation_sources.tsv","interpolation_validation_budgets.csv"})if(Exists(e.root+"/"+name))finalHashes<<name<<' '<<Hash(Read(e.root+"/"+name))<<'\n';if(e.autoDepth)for(const char* name:{"automatic_depth.tsv","depth_selection.json"})finalHashes<<name<<' '<<Hash(Read(e.root+"/"+name))<<'\n';if(Exists(e.root+"/depth_startup.tsv"))for(const char* name:{"depth_startup.tsv","depth_startup.json"})finalHashes<<name<<' '<<Hash(Read(e.root+"/"+name))<<'\n';HashMatrixAnnotations(e.root,finalHashes);finalHashes<<"theta_validation.csv "<<FileHash(e.root+"/theta_validation.csv")<<'\n';HashIntegralProducts(e.root,finalHashes);HashSchedulingReceipts(e,finalHashes);if(e.refinementWindow)for(const char* path:{"refinement_window_policy.json","refinement_window_import_complete.json","analytic_reference_theta.csv"})finalHashes<<path<<' '<<Hash(Read(e.root+"/"+path))<<'\n';Atomic(e.root+"/final_outputs.fnv",finalHashes.str());
                SaveAdaptive(e,state,"converged");e.State("converged",state.round,PeakBudgets(state.counts),ids.size(),lastCI,lastInterpolation,state.streak);return 0;
            }
            state.streak=0;std::fill(state.valid.begin(),state.valid.end(),false);SaveAdaptive(e,state);continue;
        }
        for(size_t r=0;r<ids.size();++r){state.previous[ids[r]]=stats.mean[r];state.valid[ids[r]]=true;}
        if(!interp.bad.empty()||!positive){
            const auto statistics=PlanPointwiseStatistics(e,state,stage,ids,stats,interp);
            auto pending=InterpolationSamplingProposal(state,interp);MergeGrowingBudgets(pending,statistics);
            MergeGrowingBudgets(pending,angularSampling.proposed);
            const bool residualPending=!state.interpolationCounts.empty()&&interp.maximum>e.interpolation;
            if(!residualPending)RequirePrefixGrowth(prefixCheck,ids,pending);
            // Learn a cheap dominant correction before launching a large base
            // extension at unrelated angles. This path used to be skipped
            // entirely whenever any interpolation guard failed.
            const auto phiPlan=ReadWorkingPhi(e);
            if(positive&&!(phiPlan.oldPhi&&phiPlan.phase==0)
                    &&TryCorrectionProbe(e,state,depths,stage,ids,stats,pending,lastInterpolation)){
                --state.round;continue;
            }
            const auto before=state.counts;
            RefineInterpolationFailures(e,state,ids,interp,positive);
            MergeGrowingBudgets(state.counts,statistics);
            MergeGrowingBudgets(state.counts,angularSampling.proposed);
            if(!residualPending)RequirePrefixGrowth(prefixCheck,ids,state.counts);
            if(residualPending)e.Log("residual_before_prefix_growth","{\"round\":"+Number(state.round)+",\"acceptance_checks_preserved\":true,\"prefix_growth_deferred_not_accepted\":true}");
            const auto nextIds=AdaptiveGuards(state.knots,e.theta.size());
            auto baseline=before;Statistics priorities;priorities.interval.resize(nextIds.size());priorities.ratioInterval.resize(nextIds.size());
            for(size_t r=0;r<nextIds.size();++r){const size_t id=nextIds[r];auto at=std::lower_bound(ids.begin(),ids.end(),id);
                const size_t old=at==ids.end()?ids.size()-1:size_t(at-ids.begin());
                priorities.interval[r]=stats.interval[old];priorities.ratioInterval[r]=stats.ratioInterval[old];
                // Newly inserted guard rows are mandatory, not optional growth.
                if(at==ids.end()||*at!=id)for(size_t l=0;l<baseline.size();++l)baseline[l][id]=state.counts[l][id];}
            std::vector<std::vector<size_t>> cohorts;
            for(size_t id:interp.bad)if(state.interpolationCounts.empty()){const size_t row=std::lower_bound(ids.begin(),ids.end(),id)-ids.begin();const auto& p=interp.growth[row];
                if(positive&&!p.biasDominated&&p.level>=0&&!p.counts.empty()){
                    std::vector<size_t> nodes;for(const auto& n:p.counts)nodes.push_back(n.first);cohorts.push_back(nodes);}}
            AdditionalWork work(e,e.seeds.data());
            BoundRoundWork(e,work,baseline,state.counts,depths,nextIds,priorities,state.knots,cohorts,state.interpolationCounts.empty()?nullptr:&state.interpolationCounts,angularSampling.priorities);
            SaveAdaptive(e,state);continue;}
        Budgets proposed=state.counts;bool grew=false;
        for(size_t r=0;r<ids.size();++r){const size_t id=ids[r];double error=0;for(int j=0;j<16;++j){error=std::max(error,stats.interval[r][j]);if(e.ratios)error=std::max(error,stats.ratioInterval[r][j]);}
            const auto residual=ResidualAt(e,interp,ids,id);
            if(!MetricWithinBudget(e,BudgetMetric(e,stats,r,residual),residual)){auto ns=AllocateRow(e,stage,state.counts,ids,r,stats.mean,RemainingStatistics(e,residual));for(size_t l=0;l<ns.size();++l)proposed[l][id]=std::max(state.counts[l][id],std::min(e.maxCount,std::min(state.counts[l][id]>e.maxCount/4?e.maxCount:4*state.counts[l][id],ns[l])));}
            for(size_t level=0;level<proposed.size();++level)proposed[level][id]=std::max(proposed[level][id],prefixCheck.required[level][id]);
        }
        if(!e.local){for(size_t l=0;l<proposed.size();++l){int maximum=0;for(size_t id:ids)maximum=std::max(maximum,proposed[l][id]);for(size_t id:ids)proposed[l][id]=maximum;}}
        for(size_t l=0;l<proposed.size();++l)for(size_t id:ids)grew=grew||proposed[l][id]>state.counts[l][id];
        // A correction may dominate uncertainty while the base already has
        // millions of samples. Do not pay for another huge base before the
        // cheap correction has supplied a more informative variance estimate.
        AdditionalWork work(e,e.seeds.data());
        size_t deferred=0;double jointWork=0,stagedWork=0;std::ostringstream priorityRows;
        priorityRows<<"theta_deg,level,current_count,joint_proposal,staged_proposal,estimated_additional_worker_seconds_per_orientation,cost_profiled\n";
        for(size_t r=0;r<ids.size();++r){const size_t id=ids[r];std::vector<Samples> values;
            std::vector<double> costs;std::vector<int> current,next;std::vector<bool> profiled;
            for(size_t l=0;l<depths.size();++l){Samples row(8,Matrix(1));for(int s=0;s<8;++s)row[s][0]=stage.levels[l][s][r];
                values.push_back(row);costs.push_back(8*stage.costs[l][r]);current.push_back(state.counts[l][id]);next.push_back(proposed[l][id]);profiled.push_back(false);
                if(next.back()>current.back()){
                    const auto x=std::vector<double>{std::min(e.theta[id],e.theta[id==ids.front()?ids.back():ids.front()]),std::max(e.theta[id],e.theta[id==ids.front()?ids.back():ids.front()])};
                    auto requests=[&](int n){std::vector<Engine::WorkRequest> result={{n,0,depths[l],l&&e.depthSharing?depths[l-1]:0,x}};
                        if(l&&!e.depthSharing)result.push_back(Engine::WorkRequest{n,0,depths[l-1],0,x});
                        return result;
                        };
                    const auto before=work.Forecast(requests(current.back())),after=work.Forecast(requests(next.back()));
                    profiled[l]=before.profiled&&after.profiled;if(profiled[l])costs[l]=std::max(1e-18,(after.seconds-before.seconds)/(next.back()-current.back()));
                }}
            const auto selected=PrioritizeAllocation(values,costs,current,next,RemainingStatistics(e,ResidualAt(e,interp,ids,id)),e.ratios);
            for(size_t l=0;l<depths.size();++l){jointWork+=costs[l]*(next[l]-current[l]);stagedWork+=costs[l]*(selected[l]-current[l]);
                if(selected!=next)priorityRows<<Number(e.theta[id])<<','<<l<<','<<current[l]<<','<<next[l]<<','<<selected[l]<<','<<Number(costs[l])<<','<<profiled[l]<<'\n';
                deferred+=selected[l]<next[l];proposed[l][id]=selected[l];}
        }
        RequirePrefixGrowth(prefixCheck,ids,proposed);
        if(!e.local)for(auto& level:proposed){int maximum=0;for(size_t id:ids)maximum=std::max(maximum,level[id]);for(size_t id:ids)level[id]=maximum;}
        const std::string priorityFile="level_growth_priority_round"+Number(state.round)+"_"+Hash(priorityRows.str())+".csv";
        Atomic(e.root+"/"+priorityFile,priorityRows.str());
        e.Record(e.root+"/level_growth_priority.json","{\"policy\":\"cheap dominant correction first\",\"details\":"+Quoted(priorityFile)+",\"deferred_level_rows\":"+Number(deferred)
            +",\"joint_row_cost_proxy\":"+Number(jointWork)+",\"staged_row_cost_proxy\":"+Number(stagedWork)
            +",\"proxy_scope\":\"before shared tracing and local cost gate; not wall time\",\"minimum_efficiency_ratio\":8,\"accuracy_gates_unchanged\":true}");
        std::ostringstream refinement;refinement<<RefinementHeader();
        std::vector<RoundOutputPriority> outputPriorities,failedBaseSupports,failedCorrectionSupports;
        const bool packCorrection=e.ShareCutoffSlices()&&e.pricedSubround&&e.extendCutoffChild&&e.nonconvexGeometry;
        double worstOutputTotal=-1;
        if(positive&&!budget.outputPass)for(size_t q=0;q<e.theta.size();++q){const auto residual=ResidualAt(e,interp,ids,q);const auto metric=BudgetMetric(e,output,q,residual);if(MetricWithinBudget(e,metric,residual))continue;
            const auto support=QueryWeights(e,state.knots,e.theta[q]);
            std::vector<size_t> nodes;
            size_t level=depths.size();
            RefineError(e,work,depths,state.counts,proposed,ids,stage,support,metric,output.mean[q],e.theta[q],"interpolated_output",refinement,{},{},&nodes,&level);
            const double total=MetricTotal(e,metric,residual);
            if(level==0&&e.productivePadding&&e.automaticJoinedRosette&&std::isfinite(total))
                failedBaseSupports.push_back({total,nodes});
            if(level==1&&packCorrection&&std::isfinite(total))
                failedCorrectionSupports.push_back({total,nodes});
            if(total>worstOutputTotal){worstOutputTotal=total;outputPriorities={{metric.error,nodes}};}}
        MergeGrowingBudgets(proposed,angularSampling.proposed);
        outputPriorities.insert(outputPriorities.end(),angularSampling.priorities.begin(),angularSampling.priorities.end());
        grew=false;for(size_t l=0;l<proposed.size();++l)for(size_t id:ids)grew=grew||proposed[l][id]>state.counts[l][id];
        if(!grew){ // A fresh prefix is still required for a stability pass.
            size_t worst=0;for(size_t r=1;r<ids.size();++r)if(WorstMetric(stats,r,e.ratios).error>WorstMetric(stats,worst,e.ratios).error)worst=r;
            RefineError(e,work,depths,state.counts,proposed,ids,stage,{{ids[worst],1}},WorstMetric(stats,worst,e.ratios),stats.mean[worst],e.theta[ids[worst]],"stability",refinement);}
        RefinementLog(e,state.round,"error_growth_priority",refinement);
        const auto phiPlan=ReadWorkingPhi(e);
        if(!(phiPlan.oldPhi&&phiPlan.phase==0)&&TryCorrectionProbe(e,state,depths,stage,ids,stats,proposed,lastInterpolation,failedCorrectionSupports)){--state.round;continue;}
        if(TryWorkingPhi(e,state,depths,stage,ids,stats,lastInterpolation,&interp)){--state.round;continue;}
        GateLocalCost(e,work,proposed,depths,ids);
        BoundRoundWork(e,work,state.counts,proposed,depths,ids,stats,state.knots,{},state.interpolationCounts.empty()?nullptr:&state.interpolationCounts,outputPriorities,&prefixCheck.required,failedBaseSupports,failedCorrectionSupports);
        if(proposed==state.counts)break;
        state.counts=proposed;SaveAdaptive(e,state);
    }
    e.State("requires_further_sampling",state.round,PeakBudgets(state.counts),lastNodes,lastCI,lastInterpolation,state.streak);return 3;
}
} // anonymous namespace

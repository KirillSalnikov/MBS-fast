// An untested output angle is charged the entire interpolation allowance.
// Near convergence it may be cheaper to measure the missing residual than
// to double every production prefix in the surrounding derivative windows.
// This check changes neither the output estimator nor its statistical error.
namespace OutputChecks {
constexpr int count=256;
constexpr size_t limit=256;
struct Plan {
    std::vector<size_t> queries;
    std::set<size_t> support;
    std::vector<std::vector<size_t>> stencils;
};

bool Eligible(const Engine& e,const AdaptiveState& state,const std::vector<int>& depths){
    return MatchedSlopePolicy(e)&&e.QueueEnabled()&&e.config.useGpu&&e.kernel.pipeline&&
        e.selectedCutoff=="off"&&!e.phiCutoffPilot&&e.ratios&&e.eps>0&&e.interpolation>0&&
        e.orientationBlock>=count&&e.maxCount>=count&&e.minimum<=count&&
        state.interpolationPhi==e.phi&&state.knots.size()>=4&&!depths.empty()&&
        depths.back()==e.target&&depths.size()==state.counts.size()&&
        state.interpolationCounts.size()==depths.size();
}

// Fix the entire missing set and all eight sample sizes using only the
// existing production intervals, before reading any extra residuals.
Plan Select(const Engine& e,const AdaptiveState& state,const std::vector<size_t>& ids,
        const Statistics& direct,const Statistics& output,const InterpolationResult& interp){
    Plan plan;
    if(!interp.bad.empty()||interp.maximum>e.interpolation||!interp.outputChecks.empty())return plan;
    for(size_t r=0;r<ids.size();++r){
        const auto residual=ResidualAt(e,interp,ids,ids[r]);
        if(!MetricWithinBudget(e,BudgetMetric(e,direct,r,residual),residual))return {};
    }
    const auto& knots=state.knots;
    int peak=0;
    for(size_t q=0;q<e.theta.size();++q){
        const auto residual=ResidualAt(e,interp,ids,q);
        if(MetricWithinBudget(e,BudgetMetric(e,output,q,residual),residual))continue;
        if(residual.measured||!MetricWithinBudget(e,BudgetMetric(e,output,q,{}),{}))return {};
        if(plan.queries.size()>=std::min(limit,e.theta.size()/8))return {};
        const auto it=std::upper_bound(knots.begin(),knots.end(),q);
        if(it==knots.begin()||it==knots.end())return {};
        const size_t i=it-knots.begin()-1;
        const size_t lo=std::min(i?i-1:0,knots.size()-4),hi=std::min(i,knots.size()-4)+4;
        plan.queries.push_back(q);
        plan.stencils.emplace_back(knots.begin()+lo,knots.begin()+hi);
        for(size_t k:plan.stencils.back()){
            plan.support.insert(k);
            peak=std::max(peak,state.counts.front()[k]);
        }
    }
    if(peak<8*count||plan.queries.size()+ids.size()>size_t(e.maxTheta))return {};
    return plan;
}

struct Row {
    SlopeSamples samples{};
    std::array<std::string,8> sources;
    double analytic=0;
};
using Rows=std::map<size_t,Row>;

// At matching orientation count, offset, phi and scramble, the telescoping
// depth sum M0 + (M1-M0) + ... + (Mt-Mt-1) is exactly Mt. At 256 the staged
// correction is inactive. Read that unpruned final depth once per source.
bool Gather(Engine& e,const std::set<size_t>& ids,Rows& rows,
            std::map<std::string,bool>& validWeights){
    using ByParent=std::map<const Job*,std::vector<size_t>>;
    std::array<ByParent,8> bySeed;
    for(size_t id:ids){
        std::array<const Job*,8> chosen{};
        if(!FindMatchedParents(e,e.theta[id],count,e.target,chosen,validWeights))return false;
        for(size_t s=0;s<8;++s)bySeed[s][chosen[s]].push_back(id);
    }
    for(size_t s=0;s<8;++s)for(const auto& part:bySeed[s]){
        const auto p=e.Payload(*part.first);
        for(size_t id:part.second){
            const double x=e.theta[id];
            const size_t r=std::lower_bound(p->inputAngles.begin(),p->inputAngles.end(),x)-p->inputAngles.begin();
            Require(r<p->matrix.size()&&r<p->inputAngles.size()&&p->inputAngles[r]==x&&
                (!e.controls||r<p->controls.size()),"incomplete output check parent");
            auto& row=rows[id];
            row.sources[s]=p->identity;
            row.samples[s]=p->matrix[r];
            if(e.controls){
                if(!e.polarWeights.empty())e.CorrectPolarRow(*p,r,row.samples[s]);
                row.analytic=std::max(row.analytic,WeightedControlRefinement(*p,r,e.ScalarWeights(x),e.Polar(x),e.PrismRowControls()));
            }
        }
    }
    return true;
}

bool Valid(const Engine& e,const Row& row){
    double m11=0;
    for(const auto& sample:row.samples){
        for(double v:sample)if(!std::isfinite(v))return false;
        m11+=sample[0]/8;
    }
    return std::isfinite(m11)&&m11>0&&(!e.controls||row.analytic<=m11*e.eps/64);
}

struct Result {
    std::map<size_t,BudgetResidual> checks;
    std::vector<size_t> failed;
    double maximum=0;
};
Result Measure(const Engine& e,const AdaptiveState& state,const Plan& plan,const Rows& rows){
    Result result;Samples data(8),prediction(8);std::vector<size_t> valid;
    for(size_t i=0;i<plan.queries.size();++i){
        const size_t q=plan.queries[i];
        const auto& query=rows.at(q);
        if(!Valid(e,query)){result.failed.push_back(q);continue;}
        const auto& stencil=plan.stencils[i];
        const auto sx=Angles(e.theta,stencil);
        SlopeSamples predicted{};double m11=0;
        for(size_t s=0;s<8;++s){
            Matrix values;
            for(size_t k:stencil)values.push_back(rows.at(k).samples[s]);
            predicted[s]=POOutputInterpolate(e.go,e.coherent,sx,values,{e.theta[q]})[0];
            m11+=predicted[s][0]/8;
        }
        if(!(m11>0)||!std::isfinite(m11)){result.failed.push_back(q);continue;}
        valid.push_back(q);
        for(size_t s=0;s<8;++s){
            data[s].push_back(query.samples[s]);
            prediction[s].push_back(predicted[s]);
        }
    }
    if(valid.empty())return result;
    const auto measured=PairedInterpolationErrors(e,state.knots,valid,data,prediction);
    for(size_t r=0;r<valid.size();++r){
        const size_t q=valid[r];const double upper=measured.errors[r];
        BudgetResidual check;
        check.matrix=measured.matrixErrors[r];check.ratio=measured.ratioErrors[r];
        check.measured=check.outputOnly=true;
        bool passed=upper<=e.interpolation;
        for(int j=0;j<16;++j)
            passed=passed&&std::isfinite(check.matrix[j])&&std::isfinite(check.ratio[j]);
        if(!passed)result.failed.push_back(q);
        result.checks[q]=check;
        result.maximum=std::max(result.maximum,upper);
    }
    return result;
}

std::string Receipt(const Engine& e,const Plan& plan,const Rows& rows,const Result& result){
    std::ostringstream table;
    table<<"theta_deg\trole\tN\tdepth\tphi";
    for(unsigned seed:e.seeds)table<<"\tsource_"<<seed;
    for(int j=0;j<16;++j)table<<"\tresidual95_M"<<j/4+1<<j%4+1;
    for(int j=1;j<16;++j)table<<"\tresidual95_M"<<j/4+1<<j%4+1<<"_over_M11";
    table<<'\n';
    for(const auto& entry:rows){
        const bool support=plan.support.count(entry.first);
        const auto check=result.checks.find(entry.first);
        table<<Number(e.theta[entry.first])<<'\t'<<(support?"support":"check")<<'\t'
             <<count<<'\t'<<e.target<<'\t'<<e.phi;
        for(const auto& source:entry.second.sources)table<<'\t'<<source;
        if(check!=result.checks.end()){
            for(double v:check->second.matrix)table<<'\t'<<Number(v);
            for(int j=1;j<16;++j)table<<'\t'<<Number(check->second.ratio[j]);
        }else table<<std::string(31,'\t');
        table<<'\n';
    }
    return table.str();
}
} // namespace OutputChecks

// Return true only if a failed probe changed the support. A success still
// has to pass the entire pointwise, prefix and physical validation path.
bool ProbeOutputAngles(Engine& e,AdaptiveState& state,const std::vector<int>& depths,
        const std::vector<size_t>& ids,const Statistics& direct,const Statistics& output,
        InterpolationResult& interp,AdaptiveData& stage){
    namespace C=OutputChecks;
    if(!C::Eligible(e,state,depths))return false;
    const auto plan=C::Select(e,state,ids,direct,output,interp);
    if(plan.queries.empty())return false;
    const double start=Seconds();
    C::Rows rows;std::map<std::string,bool> validWeights;
    ValidationBatch validation("matched output checks");
    // No new support calculations. An unavailable or incompatible prefix
    // leaves the full allowance in effect at every untested output point.
    if(!C::Gather(e,plan.support,rows,validWeights))return false;
    for(const auto& item:rows)if(!C::Valid(e,item.second))return false;
    e.SetExecutionPhase("paired_output_checks",state.round);
    const auto fields="\"round\":"+Number(state.round)+",\"depth\":"+Number(e.target)
        +",\"phi\":"+Number(e.phi)+",\"orientations_per_seed\":"+Number(C::count)
        +",\"replicas\":8,\"query_rows\":"+Number(plan.queries.size())
        +",\"reused_support_rows\":"+Number(plan.support.size());
    const auto x=Angles(e.theta,plan.queries);
    std::ostringstream targets;
    for(double value:x)targets<<Number(value)<<' ';
    e.Log("paired_output_plan","{"+fields+",\"theta_fnv1a64\":"+Quoted(Hash(targets.str()))
        +",\"production_counts_unchanged\":true,\"selected_before_probe_values\":true}");
    auto packet=x;
    if(packet.size()==1){
        packet.push_back(e.theta[*plan.support.begin()]);
        std::sort(packet.begin(),packet.end());
    }
    e.Prefetch({Engine::WorkRequest{C::count,0,e.target,0,packet}},e.seeds.data());
    if(!C::Gather(e,std::set<size_t>(plan.queries.begin(),plan.queries.end()),rows,validWeights)){
        e.Log("paired_output_unavailable","{"+fields+",\"full_allowance_retained\":true}");
        return false;
    }
    auto result=C::Measure(e,state,plan,rows);
    const auto receipt=C::Receipt(e,plan,rows,result);
    const auto digest=Hash(receipt);
    e.Log("paired_output_check","{"+fields+",\"failed_rows\":"+Number(result.failed.size())
        +",\"maximum95\":"+Number(result.maximum)+",\"interpolation_limit\":"+Number(e.interpolation)
        +",\"seconds\":"+Number(Seconds()-start)+",\"sources_fnv1a64\":"+Quoted(digest)+"}");
    if(!result.failed.empty()){
        Atomic(e.root+"/paired_output_failed_"+digest+".tsv",receipt);
        std::set<size_t> support(state.knots.begin(),state.knots.end());
        support.insert(result.failed.begin(),result.failed.end());
        state.knots.assign(support.begin(),support.end());
        const auto next=AdaptiveGuards(state.knots,e.theta.size());
        ExtendPhiBudgets(e,state.interpolationCounts,ids,next);
        ExtendProductionGuards(e,state.counts,ids,next);
        state.streak=0;e.independentPassed=false;
        return true;
    }
    Require(result.checks.size()==plan.queries.size(),"missing paired output check");
    stage.probeReceipt=receipt;
    interp.outputChecks.swap(result.checks);
    interp.maximum=std::max(interp.maximum,result.maximum);
    return false;
}

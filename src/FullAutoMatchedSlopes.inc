// Included in FullAutoAdaptive.inc. Only interpolated production rows
// receive this control variate. Stencil geometry, direct measurements,
// interpolation residuals and higher depth differences do not change.
bool MatchedSlopePolicy(const Engine& e){
    return e.ShareCutoffSlices()&&e.local&&e.nonconvexGeometry&&e.angularCache&&
           e.incremental&&e.balancedCorrection&&e.cutoffPolicy=="staged-trace"&&
           !e.finalAudit&&e.seeds.size()==8;
}
bool UniformSlopePolicy(const Engine& e){
    return !e.go&&e.coherent&&e.config.useGpu&&!e.nonconvexGeometry&&
           !e.controls&&e.local&&e.incremental&&e.angularCache&&!e.finalAudit&&
           e.thetaPhi.empty()&&e.seeds.size()==8&&e.selectedCutoff=="off"&&
           e.balancedCorrection&&(e.cutoffPolicy=="staged"||e.cutoffPolicy=="staged-trace");
}
std::string SlopeSamplingField(const Engine& e){
    if(UniformSlopePolicy(e))return ",\"slope_sampling\":\"paired-curvature-v1\"";
    return MatchedSlopePolicy(e)?",\"slope_sampling\":\"paired-base-prefix-v1\"":"";
}
bool SameSlopeSampling(const Engine& e,const std::string& json){
    const bool paired=json.find("\"slope_sampling\":\"paired-base-prefix-v1\"")!=std::string::npos;
    const bool uniform=json.find("\"slope_sampling\":\"paired-curvature-v1\"")!=std::string::npos;
    return paired==MatchedSlopePolicy(e)&&uniform==UniformSlopePolicy(e);
}

struct MatchedSlopePlan {
    size_t index,more,less;
    int common;
    double coefficient;
};

// At an unevenly spaced knot a derivative can subtract two large terms.
// Match only the opposite part of the largest positive/negative coefficients.
// Select from geometry and budgets, never from the observed matrix or CI.
std::vector<MatchedSlopePlan> PlanMatchedSlopes(const std::vector<double>& theta,
        const std::vector<size_t>& knots,const std::vector<int>& counts){
    std::vector<MatchedSlopePlan> plans;
    if(knots.size()<4)return plans;
    const auto x=Angles(theta,knots);
    for(size_t i=1;i+1<x.size();++i){
        if(knots[i+1]-knots[i-1]<=2)continue;
        const size_t first=std::min(i-1,x.size()-4);
        size_t pos=i,neg=i;double high=0,low=0,norm=0;
        for(size_t j=first;j<first+4;++j){
            const double c=LocalDerivativeWeight(x,first,4,i,j);
            norm+=std::abs(c);
            if(c>high){high=c;pos=j;}
            if(c<low){low=c;neg=j;}
        }
        if(norm*std::max(x[i+1]-x[i],x[i]-x[i-1])<=8.||high<=0||low>=0)continue;
        const size_t a=knots[pos],b=knots[neg];
        const int n=std::min(counts[a],counts[b]);
        if(counts[a]==counts[b]||n<2048)continue;
        const bool plus=counts[a]>counts[b];
        plans.push_back({i,plus?a:b,plus?b:a,n,(plus?1.:-1.)*std::min(high,-low)});
    }
    return plans;
}

// Select compatible production parents without scheduling work. Callers
// validate each selected source graph through Payload before reading it.
bool FindMatchedParents(Engine& e,double theta,int count,int depth,
        std::array<const Job*,8>& chosen,
        std::map<std::string,bool>& validWeights){
    chosen.fill(nullptr);
    for(size_t s=0;s<8;++s){
        const auto seed=e.seeds[s];
        for(const auto& item:e.SamplingCandidates(count,seed,depth,0)){
            const auto& job=*item.second;
            if((chosen[s]&&chosen[s]->inputAngles.size()<=job.inputAngles.size())||
               job.pairedDepth||!e.SameSampling(job,count,seed,depth)||
               !std::binary_search(job.inputAngles.begin(),job.inputAngles.end(),theta))continue;
            auto valid=validWeights.emplace(job.identity,false);
            if(valid.second)valid.first->second=job.weightHash==Hash(e.EncodedWeights(job.inputAngles));
            if(valid.first->second)chosen[s]=&job;
        }
        if(!chosen[s])return false;
    }
    return true;
}

// Obtain all eight short estimates for the more heavily sampled knot.
// Never complete a missing prefix or write a weight file just to build a slope.
bool ReadMatchedSlope(Engine& e,const MatchedSlopePlan& plan,int depth,
        SlopeSamples& prefix,std::array<std::string,8>& identities,
        std::map<std::string,bool>& validWeights){
    const double theta=e.theta[plan.more];
    std::array<const Job*,8> chosen{};
    if(!FindMatchedParents(e,theta,plan.common,depth,chosen,validWeights))return false;
    for(size_t s=0;s<8;++s){
        const auto p=e.Payload(*chosen[s]);
        const size_t r=std::lower_bound(p->inputAngles.begin(),p->inputAngles.end(),theta)-p->inputAngles.begin();
        Require(r<p->matrix.size()&&p->inputAngles[r]==theta&&(!e.controls||r<p->controls.size()),
                "incomplete matched slope source");
        prefix[s]=p->matrix[r];
        if(e.controls&&!e.polarWeights.empty())e.CorrectPolarRow(*p,r,prefix[s]);
        identities[s]=p->identity;
    }
    return true;
}

// A Hermite derivative is shared by the intervals on either side. Use
// the same stochastic correction in both, vanishing exactly at all knots.
void AddMatchedSlope(const std::vector<double>& theta,const std::vector<size_t>& knots,
        size_t i,const SlopeSamples& difference,std::map<double,SlopeSamples>& delta){
    const size_t at=knots[i];
    for(size_t id=knots[i-1]+1;id<knots[i+1];++id){
        if(id==at)continue;
        const double a=theta[id<at?knots[i-1]:at],b=theta[id<at?at:knots[i+1]];
        const double u=(theta[id]-a)/(b-a);
        const double factor=(b-a)*(id<at?u*u*(u-1):u*(1-u)*(1-u));
        auto& dst=delta[theta[id]];
        for(size_t s=0;s<8;++s)for(int j=0;j<16;++j)dst[s][j]+=factor*difference[s][j];
    }
}

void MatchProductionSlopes(Engine& e,const std::vector<size_t>& knots,
        const std::vector<size_t>& ids,const std::vector<int>& counts,int depth,
        AdaptiveData& data,Samples& output){
    if(!MatchedSlopePolicy(e)||knots.size()==e.theta.size())return;
    const auto plans=PlanMatchedSlopes(e.theta,knots,counts);
    if(plans.empty())return;
    Require(data.slopeDelta.empty()&&data.slopeReceipt.empty(),"duplicate production slope correction");
    const size_t limit=size_t(std::min(64LL,std::max(0LL,e.hostBudgetMb/64)))*1024*1024;
    std::map<std::string,bool> validWeights;
    std::ostringstream table;
    table<<"knot_deg\tlong_deg\tshort_deg\tN_long\tN_common\tdepth\tcoefficient\tseed\tprefix_identity";
    for(int j=0;j<16;++j)table<<"\td_slope_M"<<j/4+1<<j%4+1;
    table<<'\n'<<std::setprecision(17);
    size_t applied=0;
    for(const auto& p:plans){
        const size_t span=knots[p.index+1]-knots[p.index-1];
        if((data.slopeDelta.size()+span)*(sizeof(SlopeSamples)+96)+(applied+1)*8192>limit)break;
        SlopeSamples difference{};std::array<std::string,8> identities;
        if(!ReadMatchedSlope(e,p,depth,difference,identities,validWeights))continue;
        const auto pos=std::lower_bound(ids.begin(),ids.end(),p.more);
        Require(pos!=ids.end()&&*pos==p.more,"missing matched slope support");
        for(size_t s=0;s<8;++s){
            // Replace c*(A_N-B_m) by c*(A_m-B_m) in the derivative,
            // N>m. E[A_m-A_N]=0 for the same fixed sampling recipe.
            table<<e.theta[knots[p.index]]<<'\t'<<e.theta[p.more]<<'\t'<<e.theta[p.less]
                 <<'\t'<<counts[p.more]<<'\t'<<p.common<<'\t'<<depth<<'\t'<<p.coefficient
                 <<'\t'<<e.seeds[s]<<'\t'<<identities[s];
            const auto& full=data.levels[0][s][pos-ids.begin()];
            for(int j=0;j<16;++j){
                difference[s][j]=p.coefficient*(difference[s][j]-full[j]);
                table<<'\t'<<difference[s][j];
            }
            table<<'\n';
        }
        AddMatchedSlope(e.theta,knots,p.index,difference,data.slopeDelta);++applied;
    }
    if(!applied)return;
    data.slopeReceipt=table.str();
    for(const auto& item:data.slopeDelta){
        const size_t r=std::lower_bound(e.theta.begin(),e.theta.end(),item.first)-e.theta.begin();
        for(size_t s=0;s<8;++s)for(int j=0;j<16;++j)output[s][r][j]+=item.second[s][j];
    }
    e.Log("matched_slope_prefixes","{\"candidates\":"+Number(plans.size())+
        ",\"slopes\":"+Number(applied)+",\"output_rows\":"+Number(data.slopeDelta.size())+
        ",\"sources_fnv1a64\":"+Quoted(Hash(data.slopeReceipt))+"}");
}

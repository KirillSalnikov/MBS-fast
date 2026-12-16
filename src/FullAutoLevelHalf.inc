// Included in Engine. The unpruned, 256-orientation level is costly on
// wide grids. The same worker can record its first 128 orientations before
// it continues. Do not turn those observations into an early growth test.
bool LevelHalfEnabled(int depth)const{
#ifdef MBS_GPU_FP32
    // The extra boundary can change FP32 accumulation. Keep it confined
    // to the phase mode, architecture and depths covered by the CUDA check.
#if defined(MBS_GPU_PHASE_DS) && defined(MBS_GPU_BUILD_ARCH) && MBS_GPU_BUILD_ARCH==86
    if(depth<8||depth>18||(depth&1))return false;
#else
    (void)depth;
    return false;
#endif
#else
    (void)depth;
#endif
    return productivePadding&&automaticJoinedRosette&&nonconvexGeometry&&coherent&&!go&&
           incremental&&angularCache&&balancedCorrection&&cutoffPolicy=="staged-trace"&&
           !depthSharing&&thetaPhi.empty()&&(!config.useGpu||kernel.pipeline)&&seeds.size()==8&&
           (!controls||(sharedMeans&&AnalyticFacetAverage::IndependentRefinementRows()));
}
bool SaveLevelHalf(const Job& j,const std::vector<std::string>& command)const{
    if(j.count!=256||j.offset||j.paired||j.pairedDepth||j.assembled||j.inputAngles.size()<64||
       !NativeWorkerCapabilities::OrientationPrefixOutput()||executionPhase!="evaluating"||
       !kernelTrialNonce.empty()||measuringPhiMemory||phiCutoffPilot||shortPacketVerifying||
       !LevelHalfEnabled(j.depth)||CorrectCutoffJob(j)||j.folder!=root+"/jobs/j"+j.identity||
       std::find(seeds.begin(),seeds.end(),j.seed)==seeds.end())return false;
    const auto profile=std::find(command.begin(),command.end(),"--cutoff-profile");
    if(profile==command.end()||profile+1==command.end()||profile[1]!="off")return false;
    for(const char* flag:{"--orientation-prefix-output","--phi-subrules","--no-shadow-output",
                         "--analytic-backscatter","--analytic-facet-samples","--analytic-azimuth-gaussian"})
        if(std::find(command.begin(),command.end(),flag)!=command.end())return false;
    // Bound a single extra matrix, including small allocations and control
    // arrays, to both 128 MiB and 1/8 of the per-worker RAM allowance.
    const char* cap=std::getenv("MBS_HOST_MEM_BUDGET_MB");
    const long long mb=cap?std::min(hostBudgetMb,std::atoll(cap)):hostBudgetMb;
    if(mb<=0||j.phi<=0||j.inputAngles.size()+1>
       size_t(std::min(mb,1024LL))*512/(size_t(j.phi)+1))return false;
    for(const auto& item:SamplingCandidates(j.count/2,j.seed,j.depth)){
        const auto& cached=*item.second;
        if(SameSampling(cached,j.count/2,j.seed,j.depth)&&
           std::includes(cached.inputAngles.begin(),cached.inputAngles.end(),
                         j.inputAngles.begin(),j.inputAngles.end()))return false;
    }
    return true;
}

// Only called for rows that would otherwise trigger native validation.
// The side output and its integral table are in the parent's authenticated
// native manifest. Views are materialized only for the needed seeds.
void UseLevelHalves(int n,int depth,const std::vector<double>& x){
    if(n!=128||x.empty()||!LevelHalfEnabled(depth))return;
    size_t views=0,rows=0;
    for(unsigned seed:seeds){
        std::set<double> missing(x.begin(),x.end());
        for(const auto& hit:SamplingCandidates(n,seed,depth)){
            const auto& j=*hit.second;
            if(SameSampling(j,n,seed,depth))
                MatchingAngularRows(j.inputAngles,x,[&](size_t k){missing.erase(j.inputAngles[k]);});
            if(missing.empty())break;
        }
        if(missing.empty())continue;
        for(const auto& hit:SamplingCandidates(2*n,seed,depth)){
            const auto& j=*hit.second;
            if(j.pairedDepth||!SameSampling(j,2*n,seed,depth)||
               j.folder!=root+"/jobs/j"+j.identity||j.inputAngles.size()<64)continue;
            bool needed=false;
            MatchingAngularRows(j.inputAngles,x,[&](size_t k){needed|=missing.count(j.inputAngles[k])!=0;});
            if(!needed)continue;
            const auto stem=j.folder+"/result/result_prefix128";
            if(!j.assembled&&!Exists(stem+".dat"))continue;
            const auto wf=WriteWeights(j.inputAngles);
            if(j.weightHash!=Hash(wf.empty()?"":Read(wf)))continue;
            if(j.assembled){
                if(!PromoteWideHalf(j))continue;
                ++views;
                MatchingAngularRows(j.inputAngles,x,[&](size_t k){rows+=missing.erase(j.inputAngles[k]);});
                if(missing.empty())break;
                continue;
            }
            std::set<std::string> seen;ValidateStoredJob(j.folder,seen);
            const auto manifest=Read(j.folder+"/integral_outputs.fnv");
            for(const char* ext:{".dat","_integrals.tsv","_analytic_facets.tsv"}){
                if(!j.hasControls&&std::string(ext)=="_analytic_facets.tsv")continue;
                const auto path=stem+ext;
                Require(manifest.find(path+" "+FileHash(path)+"\n")!=std::string::npos,
                        "level half lacks an authenticated native product");
            }
            CutoffPrefixView(j,n);
            ++views;
            MatchingAngularRows(j.inputAngles,x,[&](size_t k){rows+=missing.erase(j.inputAngles[k]);});
            if(missing.empty())break;
        }
    }
    if(views)Log("level_half_reuse","{\"depth\":"+Number(depth)+",\"count\":"+Number(n)+
        ",\"views\":"+Number(views)+",\"seed_rows\":"+Number(rows)+"}");
}

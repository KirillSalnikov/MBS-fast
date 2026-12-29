// Included in Engine. Recording the first half during an unpruned pass
// avoids retracing it when the level-stability check requests the same
// angles. Do not turn those observations into an early growth test.
bool HollowHalfEnabled(int depth)const{
#if defined(MBS_GPU_PHASE_DS) && defined(MBS_GPU_BUILD_ARCH) && MBS_GPU_BUILD_ARCH==86
    return !config.hollowFocus.empty() && config.useGpu && !go && coherent && nonconvexGeometry && !automaticJoinedRosette
        && args.IsCatched("p") && args.GetIntValue("p",0)==10 && !UsesIntegratedPhi(args)
        && ((depth>=4 && depth<=8 && !(depth&1)) || (DeepHollow() && depth==target)) && incremental && angularCache
        && !depthSharing && thetaPhi.empty() && kernel.pipeline && seeds.size()==8
        && (!controls || (sharedMeans && AnalyticFacetAverage::IndependentRefinementRows()));
#else
    (void)depth;
    return false;
#endif
}
bool LevelHalfEnabled(int depth)const{
    if(HollowHalfEnabled(depth))return true;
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
// Depth 9+ commonly reaches several thousand orientations, but only
// for a few detector rows. A saved prefix costs one matrix, independent
// of the size of the orientation batch. Keep the usual memory guard.
bool DeepHalfSource(int count,int depth)const{
    return DeepHollow() && HollowHalfEnabled(depth) && count>=256 &&
           count<=65536 && (count&(count-1))==0;
}
bool SupportsHalf(int count,int depth,size_t rows)const{
    if(DeepHalfSource(count,depth))return rows!=0;
    return rows>=64 && (count==256 || (count==512 && HollowHalfEnabled(depth)));
}
bool SaveLevelHalf(const Job& j,const std::vector<std::string>& command,bool corrected=false)const{
    if(!SupportsHalf(j.count,j.depth,j.inputAngles.size())||
       j.offset||j.paired||j.pairedDepth||j.assembled||
       !NativeWorkerCapabilities::OrientationPrefixOutput()||executionPhase!="evaluating"||
       !kernelTrialNonce.empty()||measuringPhiMemory||phiCutoffPilot||shortPacketVerifying||
       !LevelHalfEnabled(j.depth)||CorrectCutoffJob(j)!=corrected||j.folder!=root+"/jobs/j"+j.identity||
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

// Never use just the fast child as a validation observation. A half of
// C_N + O_m - C_m must contain all three terms at their prescribed counts, including scalar
// integral provenance, the identical control weights and the same scramble.
bool PromoteHollowHalf(const Job& level){
    if(!HollowCorrection() || !HollowHalfEnabled(level.depth) || !CorrectCutoffJob(level)
       || level.offset || level.pairedDepth || !SupportsHalf(level.count,level.depth,level.inputAngles.size()))return false;
    const int m=CorrectionSamples(level.count);
    // At the lower limit the two validation samples are exactly the same
    // for N and N/2. Keep both signed terms intact, including their provenance.
    const int halfM=CorrectionSamples(level.count/2);
    if(2*halfM!=m && halfM!=m)return false;
    std::vector<Job> sources;
    std::ostringstream signedSources;
    for(int i=0;i<3;++i){
        const int n=i==0?level.count:m;
        const int prefix=i==0 || halfM<m ? n/2 : 0;
        const auto id=CutoffChildIdentity(level,n,level.depth,0,i!=1,prefix);
        const auto found=cache.find(id);
        if(found==cache.end())return false;
        const auto& child=found->second;
        if(child.assembled||child.folder!=root+"/jobs/c"+id||child.inputAngles!=level.inputAngles
           ||child.weightHash!=level.weightHash||child.count!=n||child.seed!=level.seed
           ||child.depth!=level.depth||child.offset||child.pairedDepth)return false;
        const auto stem=child.folder+"/result/result_prefix"+Number(n/2);
        if(prefix && !Exists(stem+".dat"))return false;
        signedSources<<level.depth<<' '<<(i==2?-1:1)<<' '<<child.folder<<'\n';
        sources.push_back(child);
    }
    if(!Exists(level.folder+"/cutoff_sources.tsv")
       ||Read(level.folder+"/cutoff_sources.tsv")!=signedSources.str())return false;
    std::set<std::string> seen;
    ValidateStoredJob(level.folder,seen);
    std::vector<Job> parts;
    parts.push_back(CutoffPrefixView(sources[0],level.count/2));
    for(size_t i=1;i<sources.size();++i)
        parts.push_back(halfM==m ? Materialize(sources[i]) : CutoffPrefixView(sources[i],halfM));
    Job half=level;
    half.count/=2;
    half.identity=Hash(level.identity+"\nhollow corrected half v1");
    half.folder=root+"/jobs/v"+half.identity;
    half.data=half.folder+"/result/result.dat";
    half.summary=half.folder+"/result/result_analytic_facets.tsv";
    half.seconds=level.seconds/2;
    if(cache.count(half.identity))return true;
    if(!Exists(half.folder+"/complete.txt")){
        std::istringstream input(Read(level.folder+"/command.args"));
        std::string arg;std::getline(input,arg);
        std::vector<std::string> cmd;while(std::getline(input,arg))cmd.push_back(arg);
        const auto replay=CutoffChildCommand(cmd,half.count,half.depth,0,false,half.folder+"/result");
        Directory(half.folder+"/result");DerivedFileBatch files(half.folder,PrepareDerivedPublication());
        WriteCutoffMatrix(half,parts,replay,half.depth,half.folder+"/result/result",false);
        std::ostringstream links,terms,command;
        for(size_t i=0;i<parts.size();++i){
            links<<parts[i].folder<<'\t'<<FileHash(parts[i].folder+"/complete.txt")<<'\n';
            terms<<half.depth<<' '<<(i==2?-1:1)<<' '<<parts[i].folder<<'\n';
        }
        command<<exe<<'\n';for(const auto& s:replay)command<<s<<'\n';
        const auto path=half.folder+"/cutoff_sources.tsv";
        const auto integrity=path+" "+Hash(terms.str())+"\n";
        Atomic(path,terms.str());Atomic(half.folder+"/integral_outputs.fnv",integrity);
        Atomic(half.folder+"/angular_sources.tsv",links.str());
        Atomic(half.folder+"/command.args",command.str());
        Atomic(half.folder+"/stdout.log","C_N + O_m - C_m from saved source windows.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
        PublishDerivedComplete(half,half.identity+" "+Number(half.seconds)+" "+FileHash(half.data)+" "+
            (half.hasControls?FileHash(half.summary):"none")+" "+Hash(links.str())+" "+Hash(integrity)+"\n",files);
    }
    ValidateStoredJob(half.folder,seen);half=Load(half);CacheJob(half);
    return true;
}

// Only called for rows that would otherwise trigger native validation.
// The side output and its integral table are in the parent's authenticated
// native manifest. Views are materialized only for the needed seeds.
void UseLevelHalves(int n,int depth,const std::vector<double>& x){
    if(n<128 || n>32768 || x.empty() || !LevelHalfEnabled(depth) ||
       (n!=128 && !(n==256 && HollowHalfEnabled(depth)) && !DeepHalfSource(2*n,depth)))return;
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
        const int parent=(n==128 && depth==4 && HollowHalfEnabled(4))?512:2*n;
        for(const auto& hit:SamplingCandidates(parent,seed,depth)){
            const auto& j=*hit.second;
            if(j.pairedDepth||!SameSampling(j,parent,seed,depth)||
               j.folder!=root+"/jobs/j"+j.identity||!SupportsHalf(parent,depth,j.inputAngles.size()))continue;
            bool needed=false;
            MatchingAngularRows(j.inputAngles,x,[&](size_t k){needed|=missing.count(j.inputAngles[k])!=0;});
            if(!needed)continue;
            const auto stem=j.folder+"/result/result_prefix"+Number(n);
            if(!j.assembled&&!Exists(stem+".dat"))continue;
            const auto wf=WriteWeights(j.inputAngles);
            if(j.weightHash!=Hash(wf.empty()?"":Read(wf)))continue;
            if(j.assembled){
                if(automaticJoinedRosette ? (n!=128||!PromoteWideHalf(j)) : !PromoteHollowHalf(j))continue;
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

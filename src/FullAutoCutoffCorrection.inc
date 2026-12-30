struct CutoffSampleCounts {
    explicit CutoffSampleCounts(int orientations)
        : correction(std::max(64, orientations/8)), off(std::max(64, orientations/64)) {}
    bool BalancedTermsCancel() const { return correction == off; }
    int correction, off;
};

// Included inside Engine. A fixed control-variate estimator for beam pruning:
// C_N + (O_m - C_m), m=CorrectionSamples(N), on the SAME scramble and
// prefix offset. Deep hollow uses m=max(2,N/512) and a Jones cutoff.
// The depth-8 hollow profile uses m=max(16,N/8) and a fixed
// importance cutoff. Ordinary balanced/fast profiles use max(64,N/8).
// Its expectation is the unpruned target. Never select m from these samples.
// Each combined scramble remains one observation in all16/Fieller statistics.
std::string CutoffChildIdentity(const Job& parent,int count,int depth,int paired,bool pruned,int prefix)const{
    const auto recipe=parent.identity+"\ncutoff-child-v1 "+Number(count)+" "+Number(depth)+" "+Number(paired)+" "+Number(pruned)+(prefix?" prefix-v1 "+Number(prefix):"");
    return Hash(recipe+(StagedCutoff()?" staged-source-v1":""));
}
std::string CutoffPrefixRecipePath(const Job& parent)const{return parent.folder+(StagedCutoff()?"/cutoff_staged_prefix_recipe.txt":"/cutoff_prefix_recipe.txt");}
bool CorrectCutoffJob(const Job& j)const{
    return balancedCorrection&&j.count>=CutoffBlockMinimum()&&j.depth>=6&&!j.paired
        &&(DeepHollow()||phiCutoffPilot||std::find(seeds.begin(),seeds.end(),j.seed)!=seeds.end())
        &&j.executionHash==ExecutionHash();
}
std::vector<std::string> CutoffChildCommand(const std::vector<std::string>& original,int n,int depth,int pairedDepth,bool balanced,const std::string& output){
    auto c=original;
    auto remove=[&](const std::string& name){for(size_t i=0;i<c.size();)if(c[i]==name){Require(i+1<c.size(),"truncated cutoff child command");c.erase(c.begin()+i,c.begin()+i+2);}else ++i;};
    auto set=[&](const std::string& name,const std::string& value){remove(name);c.push_back(name);c.push_back(value);};
    for(size_t i=0;i+2<c.size();++i)if(c[i]=="--sobol-seed")c[i+1]=Number(n);
    remove("--orientation-prefix-output");
    set("--max-reflections",Number(depth));remove("--paired-depth");if(pairedDepth)set("--paired-depth",Number(pairedDepth));
    if(balanced){for(const char* name:{"--cutoff-profile","--beam-cutoff","--beam-cutoff-jones","--beam-cutoff-area","--beam-cutoff-importance","--trace-cutoff","--trace-cutoff-jones","--trace-cutoff-area","--trace-cutoff-importance","--beam-area-ratio"})remove(name);
        if(HollowCorrection()){
            const std::string threshold=HollowThreshold();
            set("--beam-cutoff","0");set("--trace-cutoff","0");
            // Clipping the same path in a different facet order can split it
            // into a different number of fragments. The Jones norm belongs
            // to the optical path and does not change with that partition.
            set("--beam-area-ratio",DeepHollow()?"1e30":"1e10");
            set(DeepHollow()?"--beam-cutoff-jones":"--beam-cutoff-importance",threshold);
            set(DeepHollow()?"--trace-cutoff-jones":"--trace-cutoff-importance",threshold);
        }else set("--cutoff-profile",CutoffBaseProfile());}
    set("--output",output);return c;
}
void WriteCutoffMatrix(Job& job,const std::vector<Job>& parts,const std::vector<std::string>& command,int depth,const std::string& stem,bool equalBalancedTerms){
    Require(parts.size()==3||parts.size()==5,"cutoff correction needs three or five terms");
    const auto& x=job.inputAngles;Matrix matrix(x.size(),Mueller{});std::vector<std::array<double,5>> cv(job.hasControls?x.size():0,std::array<double,5>{});
    double refinement=0,setup=0;
    for(size_t i=0;i<parts.size();++i){const auto& p=parts[i];const int sign=(i==2||i==4)?-1:1;
        Require(p.seed==job.seed&&p.offset==job.offset&&p.depth==depth&&p.angles.size()==x.size()&&p.hasControls==job.hasControls,"incompatible cutoff correction source");
        for(size_t r=0;r<x.size();++r){Require(std::fabs(p.angles[r]-x[r])<1e-10,"cutoff source theta differs");for(int j=0;j<16;++j)matrix[r][j]+=sign*p.matrix[r][j];
            if(job.hasControls)for(int j=0;j<5;++j)cv[r][j]+=sign*p.controls[r][j];}
        refinement+=p.controlRefinement;setup+=p.controlSetup;
    }
    // The facet-mean quadrature depends on the particle, angles, shadow
    // model and wavelength. All profiles use the same refinement bound.
    // Preserve the five-term allowance even when the balanced sample cancels.
    if(equalBalancedTerms)refinement+=2*parts[1].controlRefinement;
    // Keep the bound for each direction when all correction legs recorded it.
    // Older source summaries still supply the conservative packet maximum.
    std::vector<double> rowBounds;
    if(job.hasControls&&(productivePadding||PrismRowControls())&&sharedMeans&&
            std::all_of(parts.begin(),parts.end(),[&](const Job& p){return p.rowRefinement.size()==x.size();})){
        rowBounds.assign(x.size(),0.);
        for(const auto& part:parts)for(size_t r=0;r<x.size();++r)rowBounds[r]+=part.rowRefinement[r];
        if(equalBalancedTerms)for(size_t r=0;r<x.size();++r)rowBounds[r]+=2*parts[1].rowRefinement[r];
        if(!rowBounds.empty())refinement=*std::max_element(rowBounds.begin(),rowBounds.end());
    }
    WriteMatrix(stem+".dat",x,matrix);
    if(job.hasControls){std::vector<std::array<double,2>> coefficients(x.size(),{{1,1}});
        for(size_t i=0;i+1<command.size();++i)if(command[i]=="--analytic-control-weights"){
            std::istringstream input(Read(command[i+1]));std::string line;std::getline(input,line);
            for(size_t r=0;r<x.size();++r){double angle;Require(bool(input>>angle>>coefficients[r][0]>>coefficients[r][1])&&std::fabs(angle-x[r])<1e-10,"cutoff control weights differ");}}
        std::ostringstream out;out<<std::setprecision(17)<<"theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight";
        if(!rowBounds.empty())out<<"\trow_refinement";
        out<<'\n';
        for(size_t r=0;r<x.size();++r){const auto& c=cv[r];const auto& b=coefficients[r];out<<x[r];for(double v:c)out<<'\t'<<v;
            out<<'\t'<<c[0]-b[0]*c[3]-b[1]*c[4]<<'\t'<<matrix[r][0]<<'\t'<<refinement<<'\t'<<setup<<'\t'<<b[0]<<'\t'<<b[1];
            if(!rowBounds.empty())out<<'\t'<<rowBounds[r];
            out<<'\n';}
        Atomic(stem+"_analytic_facets.tsv",out.str());}
}
// Prefix products are part of the native transaction, including scalar
// diagnostics. A completion marker never blesses an unchecked prefix.
void AppendNativePrefixIntegrity(const Job& j,std::ostringstream& manifest)const{
    std::istringstream command(Read(j.folder+"/command.args"));std::string argument;std::vector<int> prefixes;
    while(std::getline(command,argument)){
        if(argument=="--orientation-prefix-output"){
            Require(bool(std::getline(command,argument)),"missing native prefix count");
            prefixes=OrientationPrefixCounts(argument,j.count);
        }else if(argument=="--phi-subrules"){
            Require(bool(std::getline(command,argument)),"missing native phi subrules");
            for(int phi:PhiSubrules(argument,j.phi)){
                const auto stem=j.folder+"/result/phi_"+Number(phi)+"/result";
                for(const char* suffix:{".dat","_integrals.tsv","_analytic_facets.tsv"}){
                    if(!j.hasControls&&std::string(suffix)=="_analytic_facets.tsv")continue;
                    const auto path=stem+suffix;
                    manifest<<path<<' '<<FileHash(path)<<'\n';
                }
            }
        }
    }
    for(int prefix:prefixes)
    for(int depth:{0,j.pairedDepth}){
        const auto stem=j.folder+"/result/result_prefix"+Number(prefix)+(depth?"_depth"+Number(depth):"");
        for(const char* suffix:{".dat","_integrals.tsv"}){const auto path=stem+suffix;manifest<<path<<' '<<FileHash(path)<<'\n';}
        if(j.hasControls){const auto path=stem+"_analytic_facets.tsv";manifest<<path<<' '<<FileHash(path)<<'\n';}
        if(depth){const auto path=stem+"_integrals_revision.txt";manifest<<path<<' '<<FileHash(path)<<'\n';}
        if(!j.pairedDepth)break;
    }
}
Job CutoffPrefixView(const Job& source,int count){
    Job job=source;job.count=count;job.assembled=true;
    job.identity=Hash(source.identity+"\nembedded cutoff prefix v1 "+Number(count));job.folder=root+"/jobs/v"+job.identity;
    job.data=job.folder+"/result/result.dat";job.summary=job.folder+"/result/result_analytic_facets.tsv";
    job.angles.clear();job.matrix.clear();job.controls.clear();job.seconds=std::max(1e-9,source.seconds*count/source.count);
    const auto found=cache.find(job.identity);if(found!=cache.end())return Materialize(found->second);
    if(!Exists(job.folder+"/complete.txt")){
        std::set<std::string> verified;ValidateStoredJob(source.folder,verified);Directory(job.folder+"/result");
        DerivedFileBatch outputFiles(job.folder,PrepareDerivedPublication());
        std::ostringstream integrity;
        for(int depth:{0,job.pairedDepth}){
            const std::string suffix=depth?"_depth"+Number(depth):"";
            const auto from=source.folder+"/result/result_prefix"+Number(count)+suffix,to=job.folder+"/result/result"+suffix;
            for(const char* extension:{".dat","_integrals.tsv"}){Atomic(to+extension,Read(from+extension));integrity<<to+extension<<' '<<FileHash(to+extension)<<'\n';}
            if(job.hasControls){const auto extension="_analytic_facets.tsv";Atomic(to+extension,Read(from+extension));integrity<<to+extension<<' '<<FileHash(to+extension)<<'\n';}
            if(depth){const auto extension="_integrals_revision.txt";Atomic(to+extension,Read(from+extension));integrity<<to+extension<<' '<<FileHash(to+extension)<<'\n';}
            if(!job.pairedDepth)break;
        }
        std::istringstream sourceCommand(Read(source.folder+"/command.args"));std::string argument;std::getline(sourceCommand,argument);
        std::vector<std::string> original;while(std::getline(sourceCommand,argument))original.push_back(argument);
        const auto replay=CutoffChildCommand(original,count,job.depth,job.pairedDepth,false,job.folder+"/result");
        std::ostringstream recipe;recipe<<exe<<'\n';for(const auto& part:replay)recipe<<part<<'\n';Atomic(job.folder+"/command.args",recipe.str());
        Atomic(job.folder+"/stdout.log","First orientations saved during native pass; no repeated trace or diffraction.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
        const auto sources=source.folder+"\t"+FileHash(source.folder+"/complete.txt")+"\n";
        Atomic(job.folder+"/angular_sources.tsv",sources);Atomic(job.folder+"/integral_outputs.fnv",integrity.str());
        PublishDerivedComplete(job,job.identity+" "+Number(job.seconds)+" "+FileHash(job.data)+" "+(job.hasControls?FileHash(job.summary):"none")+" "+Hash(sources)+" "+Hash(integrity.str())+"\n",outputFiles);
    }
    std::set<std::string> verified;ValidateStoredJob(job.folder,verified);job=Load(job);CacheJob(job);return job;
}
// FP32 accumulation is order-sensitive when the prefix boundary splits a
// prepared chunk. Spend one quarter of the existing execution reserve on an
// independent, cached numerical check of the FINAL corrected estimator.
std::map<std::string,bool> cutoffPrefixChecks;
std::string CutoffPrefixValidationKey(const Job& job)const{
    std::ostringstream profile;profile<<"cutoff-prefix-v2 "<<binaryHash<<' '<<job.executionHash<<' '<<std::min(job.count,1024)
        <<' '<<job.depth<<' '<<job.pairedDepth<<' '<<job.phi<<' '<<job.block<<' '<<job.warp<<' '<<job.pipeline
        <<' '<<dispatchPipeline<<' '<<job.mirrored<<' '<<job.hasControls<<' '<<workerChunk<<' '<<Number(eps)
        <<' '<<FullAutoPreparation::Bucket(job.inputAngles.size())<<' '<<int(job.inputAngles.front()/15)<<' '<<int(job.inputAngles.back()/15);
    for(const auto& row:weights)for(double value:row)profile<<' '<<Number(value);
    for(const auto& row:polarWeights)for(const auto& component:row)for(double value:component)profile<<' '<<Number(value);
    // Exact angles and the independent scramble selection are inputs to the
    // verification. Production N above the pilot cap is not an input.
    profile<<" angles "<<job.inputAngles.size();
    for(double angle:job.inputAngles)profile<<' '<<Number(angle);
    profile<<" seeds "<<seeds.size();
    for(unsigned seed:seeds)profile<<' '<<seed;
    return Hash(profile.str());
}
// The two comparison scrambles each run full, embedded, small and off.
static long long CutoffPrefixPilotOrientations(int productionCount){
    const int n=std::min(1024,productionCount);
    return 4LL*(n+std::max(64,n/8));
}
bool VerifyCutoffPrefix(const Job& job,const std::vector<std::string>& actualCommand,
                        const std::string& preparedKey="",long long plannedPrefixOrientations=-1, bool balancedProfile=false){
    if(!NativeWorkerCapabilities::OrientationPrefixOutput())return false;
#ifndef MBS_GPU_FP32
    (void)job;(void)actualCommand;(void)preparedKey;(void)plannedPrefixOrientations;(void)balancedProfile;return true;
#else
    if(!config.useGpu)return true;
    const int n=std::min(job.count,1024),m=std::max(64,n/8);
    const auto key=preparedKey.empty()?CutoffPrefixValidationKey(job):preparedKey,path=root+"/cutoff_prefix_validation_"+key+".json";
    const auto known=cutoffPrefixChecks.find(key);if(known!=cutoffPrefixChecks.end())return known->second;
    if(Exists(path)){const auto saved=CompactJson(Read(path));const bool passed=saved.find("\"passed\":true")!=std::string::npos;
        cutoffPrefixChecks[key]=passed;return passed;}
    // Without a receipt the ordinary separate prefix already gives the
    // reference estimator. Defer an expensive validation on small batches.
    // Do not cache this choice: a later, larger batch may justify the pilot.
    if(plannedPrefixOrientations>=0&&plannedPrefixOrientations<CutoffPrefixPilotOrientations(job.count))return false;
    const bool oldCollecting=collecting,oldCorrecting=correctionExecuting,oldVerifying=shortPacketVerifying;
    collecting=false;correctionExecuting=true;shortPacketVerifying=true;
    double error=0,baselineSeconds=0,candidateSeconds=0;size_t comparisons=0;const double started=Seconds();
    // Prepare independent pilots together so the existing bounded dispatcher
    // can keep all assigned workers busy. The estimator and comparisons below
    // still use exactly the same two scrambles and four jobs per scramble.
    std::vector<Job> pilotJobs;
    std::vector<std::vector<std::string>> pilotCommands;
    std::vector<size_t> pilotLaunch;
    auto rememberPilot=[&](Job j,std::vector<std::string> command,bool launch){
        const size_t index=pilotJobs.size();
        pilotJobs.push_back(std::move(j));pilotCommands.push_back(std::move(command));
        if(launch)pilotLaunch.push_back(index);
        return index;
    };
    auto pilot=[&](unsigned seed,const std::string& role,int count,bool balanced,bool embedded)->size_t{
        Job j=job;j.count=count;j.offset=0;j.seed=seed;j.assembled=false;j.pid=-1;j.seconds=0;j.matrix.clear();j.controls.clear();j.angles.clear();
        j.identity=Hash(key+" "+role+" "+Number(seed));j.executionHash=Hash(job.executionHash+" cutoff-prefix-pilot "+key+" "+role);
        j.folder=root+"/jobs/v"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
        const auto found=cache.find(j.identity);if(found!=cache.end())return rememberPilot(Materialize(found->second),{},false);
        if(Exists(j.folder+"/complete.txt")){std::set<std::string> visited;ValidateStoredJob(j.folder,visited);
            std::istringstream saved(Read(j.folder+"/complete.txt"));std::string identity;saved>>identity>>j.seconds;Require(identity==j.identity,"prefix pilot identity differs");j=Load(j);CacheJob(j);return rememberPilot(j,{},false);}
        Directory(j.folder);
        if(Exists(j.folder+"/worker.pid"))Require(!WorkerAlive(j.folder+"/worker.pid"),"prefix pilot still running");
        if(Exists(j.folder+"/result"))Require(RenamePath(j.folder+"/result",j.folder+"/result_incomplete_"+Number(getpid()))==0,"cannot preserve prefix pilot output");
        auto command=CutoffChildCommand(actualCommand,count,j.depth,j.pairedDepth,balanced,j.folder+"/result");
        if(balanced&&balancedProfile){
            const auto profile=std::find(command.begin(),command.end(),"--cutoff-profile");
            Require(profile!=command.end()&&std::next(profile)!=command.end(),"missing balanced pilot profile");
            *std::next(profile)="balanced";
        }
        for(size_t i=0;i+2<command.size();++i)if(command[i]=="--sobol-seed")command[i+2]=Number(seed);
        for(size_t i=0;i+1<command.size();)if(command[i]=="--sobol-offset")command.erase(command.begin()+i,command.begin()+i+2);else ++i;
        if(embedded){command.push_back("--orientation-prefix-output");command.push_back(Number(m));}
        return rememberPilot(j,std::move(command),true);
    };
    std::array<unsigned,2> pilotSeeds{{8803u,8819u}};
    for(size_t i=0;i<pilotSeeds.size();++i)while(std::find(seeds.begin(),seeds.end(),pilotSeeds[i])!=seeds.end()||(i&&pilotSeeds[i]==pilotSeeds[0]))++pilotSeeds[i];
    try{
        std::array<std::array<size_t,4>,2> pilots;
        for(size_t i=0;i<pilotSeeds.size();++i){
            const unsigned seed=pilotSeeds[i];
            if(i==0){pilots[i][0]=pilot(seed,"full",n,true,false);pilots[i][1]=pilot(seed,"small",m,true,false);pilots[i][2]=pilot(seed,"off",m,false,false);pilots[i][3]=pilot(seed,"embedded",n,true,true);}
            else {pilots[i][3]=pilot(seed,"embedded",n,true,true);pilots[i][2]=pilot(seed,"off",m,false,false);pilots[i][1]=pilot(seed,"small",m,true,false);pilots[i][0]=pilot(seed,"full",n,true,false);}
        }
        if(!pilotLaunch.empty())ExecutePrepared(pilotJobs,pilotCommands,pilotLaunch);
        for(const auto& indices:pilots){
            const Job& full=pilotJobs[indices[0]];
            const Job& small=pilotJobs[indices[1]];
            const Job& off=pilotJobs[indices[2]];
            const Job& candidate=pilotJobs[indices[3]];
            const Job embedded=CutoffPrefixView(candidate,m);
            baselineSeconds+=full.NativeWall()+small.NativeWall();candidateSeconds+=candidate.NativeWall();
            for(int depth:{job.depth,job.pairedDepth}){if(!depth)continue;
                auto data=[&](const Job& source){return Data({depth==job.depth?source:LowerView(source,depth)})[0];};
                const auto a=data(full),b=data(small),o=data(off),c=data(candidate),p=data(embedded);
                Require(a.size()==c.size()&&a.size()==o.size(),"prefix pilot theta count changed");
                for(size_t row=0;row<a.size();++row){Mueller reference{},result{};
                    for(int k=0;k<16;++k){reference[k]=a[row][k]+o[row][k]-b[row][k];result[k]=c[row][k]+o[row][k]-p[row][k];}
                    if(!(reference[0]>0&&result[0]>0)){error=1e100;continue;}
                    for(int k=0;k<16;++k){if(!std::isfinite(reference[k])||!std::isfinite(result[k])){error=1e100;continue;}
                        error=std::max(error,std::fabs(reference[k]-result[k])/reference[0]);
                        error=std::max(error,std::fabs(reference[k]/reference[0]-result[k]/result[0]));}
                    ++comparisons;
                }
            }
        }
    }catch(...){collecting=oldCollecting;correctionExecuting=oldCorrecting;shortPacketVerifying=oldVerifying;throw;}
    collecting=oldCollecting;correctionExecuting=oldCorrecting;shortPacketVerifying=oldVerifying;
    const double tolerance=eps/4096;
    const bool passed=comparisons&&error<=tolerance&&candidateSeconds<baselineSeconds*.97;
    const auto report="{\"passed\":"+std::string(passed?"true":"false")+",\"binary_fnv1a64\":"+Quoted(binaryHash)
        +",\"execution_profile\":"+Quoted(key)+",\"count_per_seed\":"+Number(n)+",\"independent_seeds\":["+Number(pilotSeeds[0])+","+Number(pilotSeeds[1])+"]"
        +",\"theta_rows\":"+Number(job.inputAngles.size())+",\"phi\":"+Number(job.phi)+",\"depth\":"+Number(job.depth)+",\"paired_depth\":"+Number(job.pairedDepth)
        +",\"max_all16_and_ratios_difference\":"+Number(error)+",\"numerical_tolerance\":"+Number(tolerance)
        +",\"baseline_processing_seconds\":"+Number(baselineSeconds)+",\"prefix_processing_seconds\":"+Number(candidateSeconds)
        +",\"pilot_elapsed_seconds\":"+Number(Seconds()-started)+",\"fallback\":\"original_three_leg_estimator\",\"production_sampling_unchanged\":true}";
    Record(path,report);Log("cutoff_prefix_validation",report);cutoffPrefixChecks[key]=passed;return passed;
#endif
}
// A completed native source can still be read after a controller-only upgrade
// removes the ability to produce new embedded prefixes. Never reinterpret or
// overwrite such a source; validate all prefix products before retaining it.
bool CompleteEmbeddedCutoffSource(const Job& parent,int prefix){
    Job source=parent;
    source.identity=CutoffChildIdentity(parent,parent.count,parent.depth,parent.pairedDepth,true,prefix);
    source.folder=root+"/jobs/c"+source.identity;
    const auto found=cache.find(source.identity);if(found!=cache.end())source=found->second;
    if(!Exists(source.folder+"/complete.txt")){
        Require(found==cache.end(),"indexed embedded cutoff source lost its completion marker");return false;
    }
    std::set<std::string> visited;ValidateStoredJob(source.folder,visited);
    std::istringstream marker(Read(source.folder+"/complete.txt"));std::string identity;marker>>identity;
    Require(identity==source.identity,"embedded cutoff source identity changed");
    const auto command=Read(source.folder+"/command.args");
    Require(command.find("\n--orientation-prefix-output\n"+Number(prefix)+"\n")!=std::string::npos,
        "completed embedded cutoff source lacks its prefix recipe");
    std::ostringstream products;AppendNativePrefixIntegrity(source,products);return true;
}
bool RestoreCutoffPrefixRecipe(const Job& parent,int prefix){
    const auto path=CutoffPrefixRecipePath(parent),recipe=Read(path);
    if(recipe=="three-leg-v1\n")return false;
    Require(recipe=="embedded-prefix-v1\n","unsupported cutoff prefix recipe");
    if(NativeWorkerCapabilities::OrientationPrefixOutput()||CompleteEmbeddedCutoffSource(parent,prefix))return true;
    Require(!Exists(parent.folder+"/complete.txt")&&!cache.count(parent.identity),
        "cannot migrate a completed cutoff estimator");
    // Commit the explanation and the original recipe first. If interrupted,
    // retrying this migration is safe and all partial native files remain.
    const auto saved=parent.folder+"/cutoff_prefix_recipe.before_fallback.txt";
    if(Exists(saved))Require(Read(saved)==recipe,"saved cutoff prefix recipe changed");else Atomic(saved,recipe);
    const auto receipt="{\"policy\":\"unavailable-native-prefix-three-leg-v1\",\"parent_identity\":"+Quoted(parent.identity)
        +",\"native_prefix_output\":false,\"old_recipe\":\"embedded-prefix-v1\",\"new_recipe\":\"three-leg-v1\""
        +",\"estimator\":\"B_N + O_m - B_m\",\"count\":"+Number(parent.count)+",\"prefix_count\":"+Number(prefix)
        +",\"completed_embedded_source\":false,\"partial_sources_preserved\":true}";
    Record(parent.folder+"/cutoff_prefix_fallback.json",receipt);
    Atomic(path,"three-leg-v1\n");Log("cutoff_prefix_recipe_fallback",receipt);return false;
}
#include "FullAutoCutoffGrowth.inc"
// The balanced part of F_N + B_m - F_m + O_k - B_k needs two
// windows of the same native calculation. Existing independent transactions
// and reusable, validated native windows take priority over a fresh pass.
bool UseBalancedCutoffPrefix(const Job& parent,const std::vector<std::string>& command,
                            CutoffSampleCounts counts,bool canReuse,
                            const std::string& validationKey,long long demand){
    const int m=counts.correction,k=counts.off;
    auto folder=[&](int count,int prefix){
        const auto id=CutoffChildIdentity(parent,count,parent.depth,0,true,prefix);
        return root+"/jobs/c"+Hash(id+" profile balanced");
    };
    const bool supported=NativeWorkerCapabilities::OrientationPrefixOutput();
    if(Exists(folder(m,k)))return supported||Exists(folder(m,k)+"/complete.txt");
    if(!supported||Exists(folder(m,0))||Exists(folder(k,0)))return false;
    Job leg=parent;leg.count=m;
    if(canReuse){
        leg.executionHash=Hash(parent.executionHash+" staged-balanced-child-v1");
        auto cmd=CutoffChildCommand(command,m,parent.depth,0,true,parent.folder+"/result");
        const auto profile=std::find(cmd.begin(),cmd.end(),"--cutoff-profile");
        Require(profile!=cmd.end()&&std::next(profile)!=cmd.end(),"missing staged balanced profile");
        *std::next(profile)="balanced";
        if(CutoffWindowSource(leg,m,cmd)||CutoffWindowSource(leg,k,cmd)
            ||(m/2!=k&&CutoffWindowSource(leg,m/2,cmd))
            ||(m/4!=k&&CanGrowCutoffQuarter(leg,cmd)&&CutoffWindowSource(leg,m/4,cmd)))return false;
    }
    leg.executionHash=parent.executionHash;
    return VerifyCutoffPrefix(leg,command,validationKey,demand,true);
}
bool ExecuteCorrected(std::vector<Job>& result,std::vector<std::vector<std::string>>& commands,const std::vector<size_t>& todo,const std::function<void(size_t)>& onComplete){
    bool any=false;for(size_t i:todo)any=any||CorrectCutoffJob(result[i]);if(!any)return false;
    IndexAppendBatch indexWrites(*this);
    struct Recipe {size_t parent;bool embeddedPrefix=false,balancedPrefix=false,staged=false,equalBalancedTerms=false;std::vector<size_t> children;};std::vector<Recipe> recipes;
    std::vector<Job> native;std::vector<std::vector<std::string>> nativeCommands;std::vector<size_t> launch;
    std::map<size_t,size_t> direct;
    auto add=[&](const Job& parent,const std::vector<std::string>& command,int n,int depth,int pairedDepth,bool balanced,int prefix,const std::string& overrideProfile)->size_t{
        Job j=parent;j.count=n;j.depth=depth;j.pairedDepth=pairedDepth;j.assembled=false;
        // Separate child identities from production targets: a corrected target
        // must never recursively consume its own correction source.
        j.identity=CutoffChildIdentity(parent,n,depth,pairedDepth,balanced,prefix);
        if(!overrideProfile.empty())j.identity=Hash(j.identity+" profile "+overrideProfile);
        j.executionHash=Hash(parent.executionHash+(balanced?(StagedCutoff()?" staged-fast-child-v1":" balanced-child-v1"):" off-child-v1"));
        if(!overrideProfile.empty())j.executionHash=Hash(parent.executionHash+" staged-balanced-child-v1");
        j.folder=root+"/jobs/c"+j.identity;j.data=j.folder+"/result/result.dat";j.summary=j.folder+"/result/result_analytic_facets.tsv";
        for(size_t existing=0;existing<native.size();++existing)if(native[existing].identity==j.identity)return existing;
        const size_t index=native.size();nativeCommands.push_back(CutoffChildCommand(command,n,depth,pairedDepth,balanced,j.folder+"/result"));
        if(!overrideProfile.empty())for(size_t a=0;a+1<nativeCommands.back().size();++a)if(nativeCommands.back()[a]=="--cutoff-profile")nativeCommands.back()[a+1]=overrideProfile;
        if(prefix){nativeCommands.back().push_back("--orientation-prefix-output");nativeCommands.back().push_back(Number(prefix));}
        if(cache.count(j.identity))j=Materialize(cache.at(j.identity));
        else if(Exists(j.folder+"/complete.txt")){std::set<std::string> seen;ValidateStoredJob(j.folder,seen);std::istringstream metadata(Read(j.folder+"/complete.txt"));std::string identity;metadata>>identity>>j.seconds;Require(identity==j.identity,"cutoff child identity changed");j=Load(j);CacheJob(j);}
        else{Directory(j.folder);if(Exists(j.folder+"/worker.pid"))Require(!WorkerAlive(j.folder+"/worker.pid"),"cutoff child still running");
            if(Exists(j.folder+"/result"))Require(RenamePath(j.folder+"/result",j.folder+"/result_incomplete_"+Number(getpid())+"_"+Number(index))==0,"cannot preserve cutoff child partial output");
            launch.push_back(index);}
        native.push_back(j);return index;
    };
    std::map<size_t,std::string> prefixKeys,balancedKeys;
    std::map<std::string,long long> plannedPrefixOrientations;
#ifdef MBS_GPU_FP32
    if(config.useGpu&&NativeWorkerCapabilities::OrientationPrefixOutput()){
        for(size_t i:todo){
            const Job& job=result[i];
            if(!CorrectCutoffJob(job))continue;
            const CutoffSampleCounts counts(job.count);
            if(StagedCutoff()&&!counts.BalancedTermsCancel()&&!job.pairedDepth&&!job.hasControls&&coherent){
                Job leg=job;leg.count=counts.correction;
                const auto key=Hash(CutoffPrefixValidationKey(leg)+" staged-balanced-prefix-v1");
                balancedKeys.emplace(i,key);plannedPrefixOrientations[key]+=counts.off;
            }
            if(Exists(CutoffPrefixRecipePath(job)))continue;
            const auto key=CutoffPrefixValidationKey(job);
            prefixKeys.emplace(i,key);
            plannedPrefixOrientations[key]+=std::max(64,job.count/8);
        }
    }
#endif
    for(size_t i:todo){const auto& j=result[i];
        if(!CorrectCutoffJob(j)){direct[i]=native.size();launch.push_back(native.size());native.push_back(j);nativeCommands.push_back(commands[i]);continue;}
        Recipe recipe;recipe.parent=i;recipe.staged=StagedCutoff();
        const CutoffSampleCounts counts(j.count);
        const int m=CorrectionSamples(j.count),k=counts.off;
        recipe.equalBalancedTerms=recipe.staged&&counts.BalancedTermsCancel();
        bool pairedBalanced=j.pairedDepth!=0;
        // Resume any existing five-leg transaction with its original children.
        // New transactions share both balanced depth traces and need three legs.
        if(pairedBalanced&&!recipe.staged)for(int n:{j.count,m})for(int depth:{j.depth,j.pairedDepth}){
            const auto identity=Hash(j.identity+"\ncutoff-child-v1 "+Number(n)+" "+Number(depth)+" 0 1");
            if(cache.count(identity)||Exists(root+"/jobs/c"+identity))pairedBalanced=false;
        }
        bool prefixEligible=NativeWorkerCapabilities::OrientationPrefixOutput() && !HollowCorrection();
        for(const char* flag:{"--no-shadow-output","--analytic-backscatter","--analytic-facet-samples","--analytic-azimuth-gaussian"})
            if(std::find(commands[i].begin(),commands[i].end(),flag)!=commands[i].end())prefixEligible=false;
        // Existing interrupted transactions retain their exact native recipe.
        // The durable choice is written before dispatching any of its children.
        const auto prefixRecipe=CutoffPrefixRecipePath(j);
        const bool canReuse=extendCutoffChild&&(!controls||sharedMeans)&&coherent&&!go&&!j.paired;
        const auto prunedWindow=[&](int requested,int saved){
            Job fast=j;fast.count=requested;fast.pairedDepth=pairedBalanced?j.pairedDepth:0;
            fast.executionHash=Hash(j.executionHash+(StagedCutoff()?" staged-fast-child-v1":" balanced-child-v1"));
            const auto cmd=CutoffChildCommand(commands[i],requested,j.depth,fast.pairedDepth,true,j.folder+"/result");
            return CutoffWindowSource(fast,saved,cmd);
        };
        if(prefixEligible&&canReuse&&!Exists(prefixRecipe)&&j.count>=128){
            // An embedded F_m would force a full F_N. Tracing a separate
            // F_m costs at most N/8 while a verified quarter saves N/4.
            if(prunedWindow(j.count,j.count/2)){
                prefixEligible=false;
                Log("cutoff_reuse_prior_half","{\"count\":"+Number(j.count)+",\"paired_depth\":"+Number(pairedBalanced?j.pairedDepth:0)+"}");
            }else if(CanGrowCutoffQuarter(j,commands[i])&&prunedWindow(j.count,j.count/4)){
                prefixEligible=false;
                Log("cutoff_reuse_prior_quarter","{\"count\":"+Number(j.count)+",\"correction\":"+Number(m)+"}");
            }
        }
        if(Exists(prefixRecipe))recipe.embeddedPrefix=RestoreCutoffPrefixRecipe(j,m);
        else if(prefixEligible&&(!j.pairedDepth||pairedBalanced)){
            bool existing=false;
            for(int n:{j.count,m})for(int depth:{j.depth,j.pairedDepth})if(depth)for(bool balanced:{false,true})for(int pair:{0,j.pairedDepth}){
                const auto identity=Hash(j.identity+"\ncutoff-child-v1 "+Number(n)+" "+Number(depth)+" "+Number(pair)+" "+Number(balanced));
                existing=existing||cache.count(identity)||Exists(root+"/jobs/c"+identity);
            }
            const auto key=prefixKeys.find(i);
            const std::string profile=key==prefixKeys.end()?"":key->second;
            const long long demand=key==prefixKeys.end()?-1:plannedPrefixOrientations.at(profile);
            if(!existing&&VerifyCutoffPrefix(j,commands[i],profile,demand)){
                // Both pruned windows can already supply the requested rows.
                // An embedded side output would force a duplicate native pass.
                // This branch follows the same FP32 validation as a new prefix.
                if(canReuse&&prunedWindow(j.count,j.count)&&prunedWindow(m,m))
                    Log("cutoff_reuse_native_pair","{\"count\":"+Number(j.count)+",\"prefix_count\":"+Number(m)+"}");
                else{
                    Atomic(prefixRecipe,"embedded-prefix-v1\n");
                    recipe.embeddedPrefix=true;
                }
            }
        }
        // An embedded recipe was created only with paired balanced depths.
        // Unrelated incomplete ordinary children must not change that identity.
        if(recipe.embeddedPrefix)pairedBalanced=j.pairedDepth!=0;
        const bool saveHalf=HollowCorrection() && !recipe.embeddedPrefix && SaveLevelHalf(j,commands[i],true);
        const int residualPrefix=saveHalf && CorrectionSamples(j.count/2)<m ? m/2 : 0;
        recipe.children.push_back(add(j,commands[i],j.count,j.depth,pairedBalanced?j.pairedDepth:0,true,
                                      recipe.embeddedPrefix?m:(saveHalf?j.count/2:0),""));
        const bool needBalanced=recipe.staged&&!recipe.equalBalancedTerms;
        if(needBalanced&&recipe.embeddedPrefix&&coherent&&!j.hasControls&&!j.pairedDepth){
            const auto key=balancedKeys.find(i);
            const auto profile=key==balancedKeys.end()?"":key->second;
            recipe.balancedPrefix=UseBalancedCutoffPrefix(j,commands[i],counts,canReuse,profile,
                profile.empty()?-1:plannedPrefixOrientations.at(profile));
        }
        recipe.children.push_back(add(j,commands[i],m,j.depth,j.pairedDepth,needBalanced,
                                      recipe.balancedPrefix?k:residualPrefix,needBalanced?"balanced":""));
        if(recipe.embeddedPrefix){
            // The view becomes ready only after its native source has a durable
            // completion marker. It consumes no worker slot.
            recipe.children.push_back(native.size());Job view=j;view.count=m;native.push_back(view);nativeCommands.emplace_back();
        }else recipe.children.push_back(add(j,commands[i],m,j.depth,pairedBalanced?j.pairedDepth:0,true,residualPrefix,""));
        if(needBalanced){
            recipe.children.push_back(add(j,commands[i],k,j.depth,j.pairedDepth,false,0,""));
            if(recipe.balancedPrefix){
                recipe.children.push_back(native.size());Job view=j;view.count=k;native.push_back(view);nativeCommands.emplace_back();
                Log("cutoff_balanced_prefix","{\"balanced_count\":"+Number(m)+",\"prefix_count\":"+Number(k)+",\"parent\":"+Quoted(j.folder)+"}");
            }else recipe.children.push_back(add(j,commands[i],k,j.depth,j.pairedDepth,true,0,"balanced"));}
        if(j.pairedDepth&&!pairedBalanced){recipe.children.push_back(add(j,commands[i],j.count,j.pairedDepth,0,true,0,""));recipe.children.push_back(add(j,commands[i],m,j.pairedDepth,0,true,0,""));}
        recipes.push_back(recipe);
        if(recipe.equalBalancedTerms)Log("cutoff_equal_balanced_terms","{\"count\":"+Number(j.count)+",\"equal_prefix\":"+Number(m)+",\"analytic_refinement_allowance_preserved\":true}");
        if(needBalanced)Log("cutoff_staged_recipe","{\"estimator\":\"F_N+B_m-F_m+O_k-B_k\",\"N\":"+Number(j.count)+",\"m\":"+Number(m)+",\"k\":"+Number(std::max(64,j.count/64))+",\"fixed_before_samples\":true}");
        Log("cutoff_correction_start","{\"folder\":"+Quoted(j.folder)+",\"profile\":"+Quoted(CutoffBaseProfile())+",\"physical_target\":\"off\",\"count\":"+Number(j.count)+",\"correction_count\":"+Number(m)+",\"seed\":"+Number(j.seed)+",\"offset\":"+Number(j.offset)+",\"depth\":"+Number(j.depth)+",\"paired_depth\":"+Number(j.pairedDepth)+",\"native_trace_jobs\":"+Number(recipe.children.size()-size_t(recipe.embeddedPrefix)-size_t(recipe.balancedPrefix))+",\"native_prefix_output_capability\":"+(NativeWorkerCapabilities::OrientationPrefixOutput()?"true":"false")+",\"embedded_balanced_prefix\":"+(recipe.embeddedPrefix?"true":"false")+",\"paired_balanced_depths\":"+(pairedBalanced?"true":"false")+",\"fraction_selected_before_samples\":true}");
    }
    std::map<size_t,size_t> balanced;
    if(extendCutoffChild&&ShareCutoffSlices()){
        const std::set<size_t> pending(launch.begin(),launch.end());
        for(const auto& r:recipes){
            if(!r.staged||r.equalBalancedTerms||r.balancedPrefix||r.children.size()!=5)continue;
            if(result[r.parent].count!=1024&&result[r.parent].count!=2048)continue;
            const auto b=r.children[1],k=r.children[4];
            if(pending.count(b)&&pending.count(k)&&
               CanFeedBalancedWindow(native[b],nativeCommands[b],native[k],nativeCommands[k]))
                balanced.emplace(b,k);
        }
    }
    std::map<size_t,CutoffGrowth> growth;
    PlanCutoffGrowth(native,nativeCommands,launch,growth,balanced);
    // Each parent is committed immediately after its last native source. The
    // executor has already fed the next GPU request before calling this code.
    auto assemble=[&](const Recipe& recipe){Job& j=result[recipe.parent];const auto& k=recipe.children;
        const double assemblyBegin=Seconds();
        std::vector<Job> upper{native[k[0]],native[k[1]],native[k[2]]};
        if(recipe.staged&&!recipe.equalBalancedTerms){upper.push_back(native[k[3]]);upper.push_back(native[k[4]]);}
        // Lower views can publish their own transactions. Finish those before
        // opening the parent's private write batch; never nest transactions.
        std::vector<Job> lower;
        if(j.pairedDepth&&recipe.staged){for(const auto& part:upper)lower.push_back(LowerView(part,j.pairedDepth));}
        else if(j.pairedDepth){Job low=LowerView(native[k[1]],j.pairedDepth);
            lower=k.size()==3?std::vector<Job>{LowerView(native[k[0]],j.pairedDepth),low,LowerView(native[k[2]],j.pairedDepth)}
                :std::vector<Job>{native[k[3]],low,native[k[4]]};}
        Directory(j.folder+"/result");DerivedFileBatch outputFiles(j.folder,PrepareDerivedPublication());
        WriteCutoffMatrix(j,upper,commands[recipe.parent],j.depth,j.folder+"/result/result",recipe.equalBalancedTerms);
        std::ostringstream sources,signedSources,integrity;
        for(size_t i=0;i<upper.size();++i)signedSources<<j.depth<<' '<<((i==2||i==4)?-1:1)<<' '<<upper[i].folder<<'\n';
        if(j.pairedDepth){const auto stem=j.folder+"/result/result_depth"+Number(j.pairedDepth);
            WriteCutoffMatrix(j,lower,commands[recipe.parent],j.pairedDepth,stem,recipe.equalBalancedTerms);
            for(size_t i=0;i<lower.size();++i){signedSources<<j.pairedDepth<<' '<<((i==2||i==4)?-1:1)<<' '<<lower[i].folder<<'\n';
                // Views are durable inputs too; validate their provenance on resume.
                sources<<lower[i].folder<<'\t'<<FileHash(lower[i].folder+"/complete.txt")<<'\n';}
            std::ostringstream pair;pair<<stem+".dat"<<' '<<FileHash(stem+".dat")<<'\n';if(j.hasControls)pair<<stem+"_analytic_facets.tsv"<<' '<<FileHash(stem+"_analytic_facets.tsv")<<'\n';
            Atomic(j.folder+"/paired_depth.tsv",pair.str());integrity<<j.folder+"/paired_depth.tsv"<<' '<<Hash(pair.str())<<'\n';}
        const auto step=growth.find(k[1]);
        const bool sharedB=recipe.balancedPrefix||(recipe.staged&&k.size()==5&&step!=growth.end()&&
            step->second.prefix.parts.size()==1&&step->second.prefix.parts[0]->folder==native[k[4]].folder);
        j.seconds=0;std::set<size_t> charged;
        for(size_t index:k){
            const auto& part=native[index];
            if((!recipe.embeddedPrefix||index!=k[2])&&(!sharedB||index!=k[4])&&charged.insert(index).second)
                j.seconds+=part.seconds;
            sources<<part.folder<<'\t'<<FileHash(part.folder+"/complete.txt")<<'\n';
        }
        Atomic(j.folder+"/cutoff_sources.tsv",signedSources.str());integrity<<j.folder+"/cutoff_sources.tsv"<<' '<<Hash(signedSources.str())<<'\n';
        Atomic(j.folder+"/integral_outputs.fnv",integrity.str());Atomic(j.folder+"/angular_sources.tsv",sources.str());
        std::ostringstream replay;replay<<exe<<'\n';for(const auto& c:commands[recipe.parent])replay<<c<<'\n';Atomic(j.folder+"/command.args",replay.str());
        Atomic(j.folder+"/stdout.log","Cutoff control-variate assembly (base="+CutoffEstimator()+"): "+(recipe.equalBalancedTerms?"F_N + O_m - F_m (equal balanced terms cancelled)":recipe.staged?"F_N + B_m - F_m + O_k - B_k":"C_N + O_m - C_m")+". command.args replays the physical unpruned target; cutoff_sources.tsv records the actual signed estimator.\nHard tree-limit hits: 0\nOrientations still incomplete: 0\n");
        j.assembled=true;
        PublishDerivedComplete(j,j.identity+" "+Number(j.seconds)+" "+FileHash(j.data)+" "+(j.hasControls?FileHash(j.summary):"none")+" "+Hash(sources.str())+" "+Hash(integrity.str())+"\n",outputFiles);
        std::set<std::string> verified;ValidateStoredJob(j.folder,verified);j=Load(j);CacheJob(j);
        Log("cutoff_correction_complete","{\"folder\":"+Quoted(j.folder)+",\"seconds\":"+Number(j.seconds)+",\"assembly_seconds\":"+Number(Seconds()-assemblyBegin)+",\"streaming_assembly\":true,\"combined_replica_enters_accuracy_estimate\":true,\"old_off_blocks_compatible\":true}");
    };
    const auto slices=PackCutoffSlices(native,nativeCommands,launch);
    // Only the workers actually dispatched need a directory.
    for(size_t i:launch)PrepareCutoffSlice(native[i],i);
    std::vector<bool> ready(native.size(),true),assembled(recipes.size(),false);
    for(size_t i:launch)ready[i]=false;
    for(const auto& group:slices)for(size_t child:group.second)ready[child]=false;
    for(const auto& recipe:recipes){
        if(recipe.embeddedPrefix)ready[recipe.children[2]]=false;
        if(recipe.balancedPrefix)ready[recipe.children[4]]=false;
    }
    std::vector<std::vector<size_t>> dependents(native.size());
    for(size_t i=0;i<recipes.size();++i)for(size_t child:recipes[i].children)dependents[child].push_back(i);
    auto finish=[&](size_t parent){
        if(assembled[parent])return;
        const auto& recipe=recipes[parent];
        if(recipe.embeddedPrefix&&ready[recipe.children[0]]&&!ready[recipe.children[2]]){
            native[recipe.children[2]]=CutoffPrefixView(native[recipe.children[0]],CorrectionSamples(native[recipe.children[0]].count));
            ready[recipe.children[2]]=true;
        }
        if(recipe.balancedPrefix&&ready[recipe.children[1]]&&!ready[recipe.children[4]]){
            const int count=CutoffSampleCounts(result[recipe.parent].count).off;
            native[recipe.children[4]]=CutoffPrefixView(native[recipe.children[1]],count);
            ready[recipe.children[4]]=true;
        }
        for(size_t child:recipe.children)if(!ready[child])return;
        assemble(recipes[parent]);assembled[parent]=true;
    };
    // A native slot can be the last half of a 4x growth. Both windows
    // may arrive in either order, including as durable results on restart.
    auto nativeReady=ready;
    std::vector<size_t> owner(native.size());
    std::iota(owner.begin(),owner.end(),size_t(0));
    std::map<size_t,std::vector<size_t>> followers;
    for(const auto& step:growth){
        ready[step.first]=false;
        if(step.second.secondQuarter)owner[step.second.secondQuarter]=step.first;
        if(!step.second.prefix){
            const auto source=balanced.at(step.first);
            Require(!growth.count(source),"cyclic balanced cutoff dependency");
            followers[source].push_back(step.first);
            const auto& j=step.second.target;
            Log("cutoff_balanced_window_growth","{\"depth\":"+Number(j.depth)+",\"seed\":"+Number(j.seed)+
                ",\"count\":"+Number(j.count)+",\"rows\":"+Number(j.inputAngles.size())+
                ",\"saved_native_orientations\":64}");
        }
    }
    auto commit=[&](size_t child){
        if(ready[child]||!nativeReady[child])return false;
        const auto step=growth.find(child);
        if(step!=growth.end()){
            const auto quarter=step->second.secondQuarter;
            if(quarter&&!nativeReady[quarter])return false;
            if(!step->second.prefix){
                const auto source=balanced.at(child);
                if(!ready[source])return false;
                // Native slots are now stable, including after common-slice packing.
                step->second.prefix.parts.push_back(&native[source]);
            }
            native[child]=CommitCutoffGrowth(step->second,&native[child],quarter?&native[quarter]:nullptr);
        }
        ready[child]=true;return true;
    };
    for(const auto& step:growth)commit(step.first);
    for(size_t i=0;i<recipes.size();++i)finish(i); // interrupted assembly: children already durable
    const bool wasCollecting=collecting;collecting=false;correctionExecuting=true;
    try{ExecutePrepared(native,nativeCommands,launch,[&](size_t index){
        auto complete=[&](size_t part){
            nativeReady[part]=true;
            const auto child=owner[part];
            if(!commit(child))return;
            for(size_t parent:dependents[child])finish(parent);
            const auto waiting=followers.find(child);
            if(waiting!=followers.end())for(size_t next:waiting->second)
                if(commit(next))for(size_t parent:dependents[next])finish(parent);
        };
        const auto group=slices.find(index);
        if(group==slices.end())complete(index);
        else{
            // Committing a half overwrites its slot with the parent. Copy
            // the immutable wide source before either parent can publish.
            for(size_t slot:group->second)if(slot!=index)native[slot]=native[index];
            for(size_t slot:group->second)complete(slot);
        }
        // This is a progress pump, not a parent-completion notification. It may
        // prepare the next bounded batch while current native work runs.
        if(onComplete)onComplete(index);
    });}catch(...){correctionExecuting=false;collecting=wasCollecting;throw;}
    correctionExecuting=false;collecting=wasCollecting;
    for(const auto& item:direct)result[item.first]=native[item.second];
    for(size_t i=0;i<recipes.size();++i)Require(assembled[i],"cutoff parent missing committed sources");
    indexWrites.Commit();
    return true;
}

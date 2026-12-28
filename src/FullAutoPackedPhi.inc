// The azimuth p*2*pi/P of an unshifted dyadic grid belongs to every
// coarser divisor whose stride divides p. Only the worker may select these
// cells, before the averages and the control regression. No interpolation
// of matrices between phi rules is valid.
struct PackedPhi {
    int parent=0;
    std::string rules;
    bool started=false,active=false;
    bool compact=false;
    size_t ruleCount=0;
};

PackedPhi PlanPackedPhi(const std::vector<int>& rules,int depth,size_t rows,bool startup)const{
    PackedPhi plan;
    // Keep joined rosettes on their separate cache/checkpoint policy.
    // For ordinary nonconvex particles price a shared trace even when the
    // physics pilot fits in memory and needs only a fraction of a second.
    const bool joined=args.IsCatched("rosette_joined");
    plan.compact=!joined&&nonconvexGeometry&&QueueEnabled()&&kernel.pipeline;
    if(joined){
        if(checkpointInterval<=0||rows>65||depth<6)return plan;
    }else if(!plan.compact||rows>FullAutoThetaPilotPlan::compactRows||depth<4||rules.size()<5)return plan;
    if(!startup||!config.useGpu||!incremental||!angularCache||go||!coherent||fixedPhi
       ||!controls||!sharedMeans||!memoryMode
       ||(joined?workerPolicy!="persistent":!PersistentEnabled())||WorkerGpus().size()!=1
       ||args.IsCatched("trace_cache_mb")||args.IsCatched("chunk")||workerChunk
       ||config.adaptive.loadedFromFile||args.IsCatched("fullauto_pilot")||pilot!=512
       ||rules.size()<3||rules.back()>64||rows<2
       ||!kernelTrialNonce.empty()||measuringPhiMemory||shortPacketVerifying||phiCutoffPilot
       ||collecting||correctionExecuting||!angleBatchPilotRecipe.empty())return plan;
    const auto off=std::find(base.begin(),base.end(),"--cutoff-profile");
    if(off==base.end()||off+1==base.end()||off[1]!="off")return plan;
    for(const char* flag:{"--phi-subrules","--orientation-prefix-output","--paired-depth","--no-shadow-output",
             "--fft","--fft-factor","--fft-tolerance","--analytic-azimuth-gaussian","--analytic-facet-samples",
             "--analytic-backscatter","--haar-mirror-audit","--haar-rotation-audit"})
        if(std::find(base.begin(),base.end(),flag)!=base.end())return plan;
    for(const auto seed:seeds)
        if(std::find(training,training+8,seed)!=training+8||
           std::find(validation,validation+8,seed)!=validation+8)return plan;
    for(size_t i=0;i<rules.size();++i)
        if(rules[i]<1||(rules[i]&(rules[i]-1))||(i&&rules[i]!=2*rules[i-1]))return plan;
    for(size_t i=0;i+1<rules.size();++i)plan.rules+=(i?",":"")+Number(rules[i]);
    plan.parent=rules.back();
    plan.ruleCount=rules.size();
    return plan;
}

// Keep the full parent in the normal cache with its unmodified native
// recipe and complete.txt including the digests of all side products.
std::vector<Job> PackedPhiParents(const PackedPhi& plan,int n,const unsigned* family,
                                  size_t ns,int depth,const std::vector<double>& x,int offset){
    struct Restore {
        Engine& e;int rule;size_t length;
        ~Restore(){e.base.resize(length);e.phi=rule;}
    } restore{*this,phi,base.size()};
    phi=plan.parent;
    base.push_back("--phi-subrules");base.push_back(plan.rules);
    return DirectStage(n,family,ns,depth,x,false,false,offset);
}

Job PhiPilotView(const PhiPilotPart& ids,size_t seed){
    const Job& meta=cache.at(ids[seed]);
    Job j=Materialize(meta);
    if(seed<ids.direct||ids.rule==ids.parent)return j;
    Require(ids.rule>0&&ids.parent==j.phi&&ids.rule<j.phi&&j.executionHash==ids.parentRecipe
            &&!j.assembled,"wrong native source of a phi pilot");
    // Load the additional output, never a new standalone sample index.
    const auto stem=j.folder+"/result/phi_"+Number(ids.rule)+"/result";
    j.data=stem+".dat";j.summary=stem+"_analytic_facets.tsv";
    j.angles.clear();j.controls.clear();j.matrix.clear();
    j=Load(std::move(j),false);
    Require(j.angles.size()==j.inputAngles.size(),"wrong nested phi pilot dimensions");
    for(size_t i=0;i<j.angles.size();++i)
        Require(std::abs(j.angles[i]-j.inputAngles[i])<1.e-10,"wrong nested phi pilot grid");
    j.phi=ids.rule;j.assembled=true;j.identity.clear();
    return j;
}

// A pair of independently timed standalone scrambles prices a cold solve.
// The elapsed time of the compound request cannot rank its subrules.
static double PlainPhiSeconds(const std::vector<Job>& jobs){
    Require(jobs.size()>=2,"missing standalone azimuth timings");
    return 4.*(std::max(1.e-6,jobs[0].seconds-jobs[0].controlSetup)
               +std::max(1.e-6,jobs[1].seconds-jobs[1].controlSetup));
}

static double PackedPhiDifference(const Job& a,const Job& b){
    if(a.seed!=b.seed||a.count!=b.count||a.offset!=b.offset||a.phi!=b.phi||a.depth!=b.depth
            ||a.inputAngles!=b.inputAngles||a.matrix.empty()||a.matrix.size()!=b.matrix.size()
            ||a.controls.size()!=a.matrix.size()||b.controls.size()!=b.matrix.size())return 1e100;
    double difference=0;
    for(size_t i=0;i<a.matrix.size();++i){
        const double raw=a.controls[i][0],left=a.matrix[i][0],right=b.matrix[i][0];
        if(!(raw>0)||!std::isfinite(raw)||!left||!right||std::signbit(left)!=std::signbit(right))return 1e100;
        auto observe=[&](double v){difference=std::isfinite(v)?std::max(difference,std::abs(v)):1e100;};
        for(size_t k=0;k<16;++k){
            observe((a.matrix[i][k]-b.matrix[i][k])/raw);
            observe(a.matrix[i][k]/left-b.matrix[i][k]/right);
        }
        for(size_t k=0;k<5;++k)observe((a.controls[i][k]-b.controls[i][k])/raw);
    }
    return difference;
}

void StartPackedPhi(PackedPhi& plan,int depth,const std::vector<double>& x){
    plan.active=false;
    if(!plan.parent||(!plan.started&&phi>plan.parent/4))return;
    const auto skip=[&](const std::string& reason){
        Log("phi_shared_gate",std::string("{\"phi\":")+Number(phi)+",\"parent_phi\":"+Number(plan.parent)
            +",\"count_per_seed\":"+Number(pilot)+",\"depth\":"+Number(depth)
            +",\"shared\":false,\"reason\":"+Quoted(reason)+",\"production_accuracy_accepted\":false}");
    };
    // Do not replace a standalone family started before an interruption or
    // a binary upgrade. The first two validation receipts are common to both.
    for(const unsigned* family:{training,validation})
        for(size_t s=family==training?0:2;s<8;++s)
            for(const auto& item:SamplingCandidates(pilot,family[s],depth,0)){
                const Job& j=*item.second;
                if(SameSampling(j,pilot,family[s],depth)&&j.inputAngles==x){
                    skip("standalone samples already started");return;
                }
            }
    auto cold=DirectStage(pilot,validation,2,depth,x,false);
    const double seconds=PlainPhiSeconds(cold)/8.;
    if(!plan.started){
        double wait=0,processing=0;
        for(const auto& j:cold){
            if(!(j.processingSeconds>0.)||!(j.preparedWaitSeconds>=0.)
                    ||!std::isfinite(j.processingSeconds)||!std::isfinite(j.preparedWaitSeconds)){
                skip("standalone pipeline timing unavailable");plan.parent=0;return;
            }
            wait+=j.preparedWaitSeconds;processing+=j.processingSeconds;
        }
        // Even when the GPU does not wait for beams, a parent can save
        // the repeated analytic controls. Price it directly for small
        // nonconvex jobs, retaining the rosette wait-time guard.
        if(plan.compact?seconds<.02:(wait<.5*processing||seconds<1.)){
            skip("short or diffraction-bound pilot");plan.parent=0;return;
        }
    }
    // The SAME additional parent checks the first validation seed of every
    // rule. A different controller never gets to price it as a cold subrule.
    const auto parent=PackedPhiParents(plan,pilot,validation,1,depth,x,0).front();
    PhiPilotPart ref;ref.ids[0]=parent.identity;ref.parent=plan.parent;ref.rule=phi;
    ref.parentRecipe=parent.executionHash;ref.direct=0;
    const double diff=PackedPhiDifference(cold[0],PhiPilotView(ref,0));
    const double hot=std::max(1.e-6,parent.seconds-parent.controlSetup);
    const double tolerance=std::min(eps/100.,1.e-5);
    // A cold pilot solves 16 seeds per rule. Sharing solves 15 parents
    // once plus two independent timed seeds per rule. Use only half the
    // nominal rule count as the price ceiling to leave ample headroom.
    double ceiling=(plan.compact?.5*plan.ruleCount:1.7)*seconds;
    double widestSeconds=0.;
    if(!plan.started && automaticRowCost && plan.compact && diff<=tolerance
            && hot>ceiling && phi<plan.parent){
        // Pricing every standalone rule as P=1 can reject sharing even
        // though P=64 alone costs almost as much as the entire parent.
        // Time the largest rule with its two ordinary validation seeds.
        // They are reused when its turn arrives, even if sharing is off.
        struct RestoreRule {int& rule;int saved;~RestoreRule(){rule=saved;}} restore{phi,phi};
        phi=plan.parent;
        widestSeconds=PlainPhiSeconds(DirectStage(pilot,validation,2,depth,x,false))/8.;
        const double standalone=(plan.ruleCount-1)*std::min(seconds,widestSeconds)+widestSeconds;
        // Each rule saves 14 standalone jobs. The shared parent needs
        // 14 jobs plus its independent comparison. Keep a 20% margin.
        ceiling=std::max(ceiling,.8*(14./15.)*standalone);
    }
    plan.active=diff<=tolerance&&(plan.started||hot<=ceiling);
    Log("phi_shared_gate",std::string("{\"phi\":")+Number(phi)+",\"parent_phi\":"+Number(plan.parent)
        +",\"count_per_seed\":"+Number(pilot)+",\"depth\":"+Number(depth)+",\"theta_rows\":"+Number(x.size())
        +",\"standalone_seconds\":"+Number(seconds)+",\"parent_seconds\":"+Number(hot)
        +",\"widest_standalone_seconds\":"+Number(widestSeconds)+",\"parent_price_ceiling_seconds\":"+Number(ceiling)
        +",\"max_difference\":"+Number(diff)+",\"limit\":"+Number(tolerance)
        +",\"shared\":"+(plan.active?"true":"false")+",\"production_accuracy_accepted\":false}");
    if(plan.active)plan.started=true;
    else plan.parent=0;
}

std::vector<Job> PackedPhiStage(const PackedPhi& plan,PhiPilotPart& part,int n,
                   const unsigned* family,int depth,const std::vector<double>& x,int offset){
    Require(plan.active&&(family==validation||family==training),"only training or validation may share azimuths");
    part.parent=plan.parent;part.rule=phi;part.direct=family==validation?2:0;
    part.recipe=ExecutionHash();
    std::vector<Job> result;
    if(part.direct)result=DirectStage(n,family,part.direct,depth,x,false,false,offset);
    for(size_t s=0;s<part.direct;++s)part[s]=result[s].identity;
    const auto before=nativeSubmitted;
    const auto shared=PackedPhiParents(plan,n,family+part.direct,8-part.direct,depth,x,offset);
    part.parentRecipe=shared.front().executionHash;
    for(const auto& job:shared){
        const size_t s=result.size();part[s]=job.identity;
        result.push_back(PhiPilotView(part,s));
    }
    Log("phi_shared_stage",std::string("{\"family\":")+Quoted(family==training?"training":"validation")
        +",\"phi\":"+Number(phi)+",\"parent_phi\":"+Number(plan.parent)+",\"depth\":"+Number(depth)
        +",\"count_per_seed\":"+Number(n)+",\"offset\":"+Number(offset)
        +",\"standalone_seeds\":"+Number(part.direct)+",\"shared_seeds\":"+Number(shared.size())
        +",\"new_parent_requests\":"+Number(nativeSubmitted-before)+",\"production_accuracy_accepted\":false}");
    return result;
}

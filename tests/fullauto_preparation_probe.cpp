// Regression for the preparation scheduler: historical GPU stalls must not
// pin CPU tracing to one thread, and fresh evidence must replace old profiles.
#include "../src/FullAuto.cpp"
int main(int argc,const char* argv[]){try{
    using namespace FullAuto;
    Require(argc==2||argc==3,"usage: fullauto_preparation_probe OUTPUT [PRODUCTION_PROFILES_TSV]");Directory(argv[1]);
    ArgPP args;RegisterCliOptions(args);RunConfig config;config.useGpu=true;
    Engine e(args,config);e.root=argv[1];e.workerThreads=1;e.prepareThreadCap=8;e.controls=false;e.phi=64;
    if(argc==3){
        std::ifstream input(argv[2]);Require(bool(input),"cannot read production profiles");int n,rows,threads;double trace,diffraction;int records=0;
        while(input>>n>>rows>>threads>>trace>>diffraction){Job j;j.identity="saved"+Number(records++);j.folder=j.identity;
            j.count=n;j.depth=4;j.phi=64;j.executionHash=e.ExecutionHash();j.inputAngles.resize(rows);
            j.preparationThreads=threads;j.traceSeconds=trace;j.diffractionSeconds=diffraction;e.CacheJob(j);}
        Require(input.eof()&&records>0,"invalid/empty production profiles");
        Require(e.AutoPrepareThreads(8192,4,0,26)==0,"split-only historical timings bypassed measured baseline requirement");
        Require(e.AutoPrepareThreads(8192,4,0,44)==0,"split-only historical timings bypassed measured baseline requirement");
        std::cout<<"PASS: replayed "<<records<<" split-only production profiles; measured baseline still required before a CPU-pool trial\n";return 0;
    }
    auto sample=[&](const std::string& name,int rows,double trace,double diffraction){
        Job j;j.identity=name;j.folder=name;j.count=8192;j.depth=4;j.phi=64;j.block=64;
        j.executionHash=e.ExecutionHash();j.inputAngles.resize(rows);j.preparationThreads=1;
        j.traceSeconds=trace;j.diffractionSeconds=diffraction;
        // Synthetic serial wall time: the current policy requires four
        // comparable measured baseline observations before trying more cores.
        j.processingSeconds=trace+diffraction;return j;
    };
    // Physical dispatch is not part of a saved estimator's execution identity.
    e.gpus={"0","1"};const std::string savedRecipe=e.ExecutionHash();
    Require(e.WorkerGpus()==e.gpus,"default dispatch changed");
    e.dispatchGpus={"3"};Require(e.WorkerGpus().size()==1&&e.WorkerGpus()[0]=="3","single-card relocation ignored");
    Require(e.ExecutionHash()==savedRecipe&&e.gpus.size()==2,"relocation invalidated the saved execution recipe");
    Require(FullAutoOptionPolicy("fullauto_dispatch_gpus")==FullAutoOptionPolicy("fullauto_gpus"),"dispatch option leaked into worker physics");
    e.dispatchGpus.clear();e.gpus={""};
    e.dispatchThreads=16;e.workerThreads=1;const auto originalRecipe=e.ExecutionHash();
    Job placed;placed.hasControls=true;std::vector<std::string> command={"--threads","1","--po-prepare-threads","8","--analytic-mean-threads","32"};
    e.ApplyDispatchThreads(placed,command);e.ApplyDispatchThreads(placed,command);
    Require(command==std::vector<std::string>({"--threads","1","--po-prepare-threads","16","--analytic-mean-threads","16"}),"manual dispatch did not replace CPU pools idempotently");
    Require(placed.preparationThreads==16&&e.AutoPrepareThreads(256,12,0,3078)==16,"manual CPU dispatch was retuned");
    Require(e.ExecutionHash()==originalRecipe,"manual CPU placement invalidated checkpoint recipe");
    Job plain;std::vector<std::string> bare={"--threads","1"};e.ApplyDispatchThreads(plain,bare);
    Require(bare==std::vector<std::string>({"--threads","1","--po-prepare-threads","16"}),"controls were introduced into raw PO");
    Require(FullAutoOptionPolicy("fullauto_dispatch_threads")==FullAutoOptionPolicy("fullauto_gpus"),"dispatch threads leaked into native physics");
    Require(FullAutoOptionPolicy("fullauto_dispatch_host_mib")=="controller","worker RAM option leaked into native physics");
    {
        const auto budget=e.hostBudgetMb;
        e.dispatchGpus={"0"};e.hostBudgetMb=4096;
        const auto initial=e.WorkerIdentity("0");
        HostMemoryReserve::Snapshot live;live.totalKb=64LL*1024*1024;
        live.availableKb=HostMemoryReserve::ReserveKb(live.totalKb)+4096LL*1024;
        e.dispatchHostMiB=4096;e.ValidateDispatchHost(live);
        const pid_t child=fork();Require(child>=0,"cannot test worker environment");
        if(child==0){
            setenv("MBS_HOST_MEM_BUDGET_MB","2048",1);e.ConfigureWorkerEnvironment("0");
            _exit(std::string(getenv("MBS_HOST_MEM_BUDGET_MB"))=="4096"?0:1);
        }
        int status=0;Require(waitpid(child,&status,0)==child&&WIFEXITED(status)&&WEXITSTATUS(status)==0,"child RAM allowance not set");
        Require(e.ExecutionHash()==originalRecipe&&e.WorkerIdentity("0")!=initial,"dispatch memory changed saved physics");
        auto rejected=[&](){try{e.ValidateDispatchHost(live);return false;}catch(const std::exception&){return true;}};
        --live.availableKb;Require(rejected(),"host reserve not enforced");++live.availableKb;
        e.hostBudgetMb=4095;Require(rejected(),"controller budget not enforced");e.hostBudgetMb=4096;
        e.dispatchGpus.push_back("0");Require(rejected(),"multiple workers accepted a single RAM override");
        e.dispatchGpus.pop_back();e.dispatchHostMiB=0;
        Require(e.WorkerIdentity("0")==initial&&e.DispatchHostField().empty(),"default worker identity changed");
        e.dispatchGpus.clear();e.hostBudgetMb=budget;
    }
    e.dispatchThreads=0;
    Job shortJob;shortJob.count=8192;shortJob.phi=64;shortJob.inputAngles.resize(7);e.kernel.pipeline=true;
    // Pipeline workers cap every packet at 1/8 of the request themselves; the
    // narrow-packet trial is retired (FullAuto.cpp, WorkerCapsPipelinePackets).
    Require(e.ShortPacketChunk(shortJob)==0,"narrow-packet trial scheduled although workers cap pipeline packets");
    e.workerChunk=512;Require(e.ShortPacketChunk(shortJob)==0,"existing candidate cap was revalidated");e.workerChunk=0;
    e.resourcePolicy="off";Require(e.ShortPacketChunk(shortJob)==0,"disabled resource policy was overridden");e.resourcePolicy="auto";
    shortJob.inputAngles.resize(44);Require(e.ShortPacketChunk(shortJob)==0,"wide packet chunk changed");
    shortJob.inputAngles.resize(7);e.shortPacketPolicy="off";Require(e.ShortPacketChunk(shortJob)==0,"explicit short-packet opt-out ignored");e.shortPacketPolicy="auto";
    {ArgPP fixed;RegisterCliOptions(fixed);const char* av[]={"probe","--orientation-chunk","64"};fixed.Parse(3,av);
     Engine explicitEngine(fixed,config);explicitEngine.kernel.pipeline=true;
     Require(explicitEngine.ShortPacketChunk(shortJob)==0,"explicit orientation chunk was overridden");}
    {
        ArgPP flags;RegisterCliOptions(flags);const char* av[]={"probe","--particle","2","10","9.85"};flags.Parse(5,av);
        Engine trace(flags,config);trace.gpus={"0"};trace.tracePolicy="auto";trace.shortPacketPolicy="auto";trace.workerThreads=4;
        Job request;request.depth=14;request.count=8192;request.inputAngles={45,155};
        std::vector<std::string> command={"--po-trace-backend","cpu"};
        Require(trace.PacketTracingCandidate(request,command),"8192-orientation convex packet rejected");
        const auto profile=trace.ShortPacketValidationKey(request,true);trace.root=std::string(argv[1])+"/unverified_packet";
        Require(!trace.VerifyShortPacketChunk(request,command,true,profile,false)&&trace.shortPacketChecks.empty(),"small request incurred a pilot or cached a refusal");
        trace.shortPacketChecks[profile]=true;
        Require(trace.ApplyPacketTracing(request,command,profile,8192)&&command.back()=="packet-hybrid","eligible small packet failed to reuse verified recipe");
        command={"--po-trace-backend","cpu","--orientation-prefix-output","1024"};
        Require(!trace.PacketTracingCandidate(request,command),"unchecked prefix was rerouted");
        command={"--po-trace-backend","cpu"};request.count=4096;
        Require(!trace.PacketTracingCandidate(request,command),"tiny request admitted to trace calibration");
    }
    // Measured epyc1 production values, seconds per complete native block.
    for(int i=0;i<4;++i)e.CacheJob(sample("comparable"+Number(i),26,1.890,.693));
    for(int i=0;i<20;++i)e.CacheJob(sample("old_two_row_stall"+Number(i),2,1.743,7.8));
    Require(e.AutoPrepareThreads(8192,4,0,26)==8,"unrelated two-row GPU stalls disabled preparation pool");
    // A transient slow GPU in the same bucket cannot dominate its median.
    for(int i=0;i<5;++i)e.CacheJob(sample("steady"+Number(i),26,1.890,.693));
    e.CacheJob(sample("stall",26,1.890,20));e.preparationProfiles.clear();
    Require(e.AutoPrepareThreads(8192,4,0,26)==8,"one stalled job disabled preparation pool");
    for(int i=0;i<32;++i)e.ObservePreparation(sample("new_gpu_bound",26,1.890,10));
    Require(e.AutoPrepareThreads(8192,4,0,26)==0,"fresh GPU-bound work did not replace restored profile");
    for(int i=0;i<32;++i)e.ObservePreparation(sample("new_cpu_bound",26,1.890,.693));
    Require(e.AutoPrepareThreads(8192,4,0,26)==8,"fresh CPU-bound work did not replace stale profile");
    Require(e.AutoPrepareThreads(512,4,0,26)==0,"tiny pilots changed preparation resources");
    e.resourcePolicy="off";Require(e.AutoPrepareThreads(8192,4,0,26)==0,"explicit resource policy ignored");e.resourcePolicy="auto";
    e.go=true;Require(e.AutoPrepareThreads(8192,4,0,26)==0,"PO preparation applied to GO");e.go=false;
    config.useGpu=false;Require(e.AutoPrepareThreads(8192,4,0,26)==0,"CPU worker resource override");config.useGpu=true;
    for(const char* flag:{"--threads","--po-prepare-threads"}){
        ArgPP fixed;RegisterCliOptions(fixed);const char* av[]={"probe",flag,"2"};fixed.Parse(3,av);
        Engine explicitEngine(fixed,config);explicitEngine.workerThreads=1;explicitEngine.prepareThreadCap=8;
        Require(explicitEngine.AutoPrepareThreads(8192,4,0,26)==0,"explicit thread override ignored");
        // A requested dispatch override changes only the preparation pool;
        // the saved flags and ordered accumulation thread count stay intact.
        const auto identity=explicitEngine.ExecutionHash();
        explicitEngine.dispatchThreads=8;
        Job restored;std::vector<std::string> command={"--threads","2","--po-prepare-threads","2"};
        explicitEngine.ApplyDispatchThreads(restored,command);
        Require(command==std::vector<std::string>({"--threads","2","--po-prepare-threads","8"}),"saved pool could not be explicitly reassigned");
        Require(explicitEngine.ExecutionHash()==identity&&fixed.GetIntValue(flag==std::string("--threads")?"threads":"po_prepare_threads")==2,"dispatch changed saved numerical identity or user flags");
    }
    for(size_t n:{size_t(1),size_t(2),size_t(3),size_t(26),size_t(8192)}){
        size_t b=FullAutoPreparation::Bucket(n);Require(b<=n&&b>n/2,"invalid comparable-work bucket");
    }
    std::cout<<"PASS: comparable production profiles, outlier resistance, live refresh, explicit overrides, CPU/GO guards\n";
    return 0;
}catch(const std::exception& error){std::cerr<<error.what()<<std::endl;return 1;}}

// Included inside Engine. Observation only: never used by allocation or by
// an accuracy/acceptance gate. A native batch is not a whole adaptive round.
struct LiveNativeRequest {
    std::string folder,gpu;int count,offset,depth,phi;unsigned seed;size_t rows,dispatchLevel;
    double thetaMin,thetaMax,started;
};
std::map<pid_t,LiveNativeRequest> liveNative;
std::string executionPhase="native_execution";
int executionRound=-1;
struct UnknownRoundObservation {
    std::string recipe;
    int round=-1;
    size_t rows=0;
    double started=0,workerSeconds=0;
    uint64_t nativeBlocks=0;
} unknownRound;
struct CohortTime {
    int round=-1;
    size_t rows=0;
    double updated=0,latest=0,previous=0;
};
std::map<std::string,CohortTime> recentCohortTimes;
void FinishTimedCohort(double now) {
    const auto last=unknownRound;
    unknownRound={};
    for(auto it=recentCohortTimes.begin();it!=recentCohortTimes.end();) {
        if(executionRound-it->second.round>12||now-it->second.updated>900.)
            it=recentCohortTimes.erase(it);
        else ++it;
    }
    if(!last.rows||last.round+1!=executionRound||nativeCommitted<=last.nativeBlocks)return;
    const double elapsed=std::max(now-last.started,nativeWorkerSeconds-last.workerSeconds);
    if(!std::isfinite(elapsed)||elapsed<=0)return;
    auto& time=recentCohortTimes[last.recipe];
    time.previous=time.latest;time.latest=elapsed/last.rows;
    time.rows=last.rows;time.round=executionRound;time.updated=now;
}
double executionPhaseStarted=Seconds(),executionProgressWritten=-1,lastNativeCommit=-1;
uint64_t nativeAbandoned=0,nativeSubmitted=0,nativeReturned=0,nativeCommitted=0,nativeRetries=0,nativeOrientations=0;
double nativeWorkerSeconds=0,nativeCheckpointSeconds=0;
double nativeTraceSeconds=0,nativeConsumerSeconds=0,nativeProcessingSeconds=0;
double nativeGpuDiffractionSeconds=0,nativeAnalyticControlSeconds=0,nativeAnalyticSetupSeconds=0;
double nativePreparedWaitSeconds=0,nativeProducerWaitSeconds=0;
uint64_t nativeProfiledBlocks=0,nativeGpuProfiledBlocks=0,nativePipelineChunks=0;
// Memory-backed runs throttle individual history events. Aggregate the same
// completed jobs as native_phase_totals here, without per-block I/O.
struct WidthTiming {
    uint64_t jobs=0,timedWait=0,orientations=0;
    double processing=0,wait=0,waitWall=0;
};
std::array<WidthTiming,7> widthTimings{};
void ObserveWidth(const Job& job){
    size_t i=0;
    while(i+1<widthTimings.size()&&job.inputAngles.size()>(size_t(2)<<i))++i;
    auto& p=widthTimings[i];
    ++p.jobs;p.orientations+=job.count;p.processing+=job.processingSeconds;
    if(job.preparedWaitSeconds>=0.){
        ++p.timedWait;p.wait+=job.preparedWaitSeconds;p.waitWall+=job.processingSeconds;
    }
}
struct DispatchProgress {size_t requested=0,committed=0;};
std::vector<DispatchProgress> dispatchProgress;
struct CompletedNativeBlock {std::string folder;unsigned seed;int offset,count,depth,phi;size_t rows;double lo,hi,completed;};
std::vector<CompletedNativeBlock> recentNativeBlocks;
uint64_t phaseNativeCommitted=0,phaseAngleOrientationSamples=0;
uint64_t progressPublications=0;
double progressPublicationWall=0,progressPublicationPeak=0;

void WriteExecutionProgress(bool force=false){
    const double now=Seconds();
    if(!force&&executionProgressWritten>=0&&now-executionProgressWritten<(memoryMode&&!btrfsOutput?2:10))return;
    const double utc=std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
    std::ostringstream out;out<<std::setprecision(17)
        <<"{\"schema\":1,\"controller_pid\":"<<getpid()<<",\"unix_seconds\":"<<utc
        <<",\"prior_progress_publications\":"<<progressPublications
        <<",\"prior_progress_publish_wall_seconds\":"<<progressPublicationWall
        <<",\"longest_prior_progress_publish_seconds\":"<<progressPublicationPeak
        <<",\"round\":"<<executionRound<<",\"phase\":"<<Quoted(executionPhase)
        <<",\"phase_elapsed_seconds\":"<<now-executionPhaseStarted
        <<",\"phase_native_blocks_committed\":"<<phaseNativeCommitted
        <<",\"phase_angle_orientation_samples_committed\":"<<phaseAngleOrientationSamples
        <<",\"native_requests_submitted\":"<<nativeSubmitted<<",\"native_requests_returned\":"<<nativeReturned
        <<",\"native_requests_committed\":"<<nativeCommitted<<",\"native_requests_retried\":"<<nativeRetries
        <<",\"native_requests_abandoned\":"<<nativeAbandoned
        <<",\"committed_orientation_samples_all_seeds\":"<<nativeOrientations
        <<",\"summed_worker_seconds\":"<<nativeWorkerSeconds<<",\"checkpoint_seconds\":"<<nativeCheckpointSeconds
        <<",\"native_phase_totals\":{\"profiled_blocks\":"<<nativeProfiledBlocks
        <<",\"gpu_split_profiled_blocks\":"<<nativeGpuProfiledBlocks<<",\"pipeline_chunks\":"<<nativePipelineChunks
        <<",\"trace_prepare\":"<<nativeTraceSeconds<<",\"diffraction_and_controls\":"<<nativeConsumerSeconds
        <<",\"gpu_diffraction_including_packing\":"<<nativeGpuDiffractionSeconds
        <<",\"analytic_controls\":"<<nativeAnalyticControlSeconds<<",\"analytic_setup\":"<<nativeAnalyticSetupSeconds
        <<",\"processing_wall\":"<<nativeProcessingSeconds
        <<",\"pipeline_wait_for_prepared\":"<<nativePreparedWaitSeconds
        <<",\"pipeline_producer_wait\":"<<nativeProducerWaitSeconds
        <<",\"scope\":\"completed native requests in this invocation; stage sums overlap; GPU stages include host overhead, not device busy time\"}"
        <<",\"native_width_seconds\":[";
    bool comma=false;
    for(size_t i=0;i<widthTimings.size();++i){
        const auto& p=widthTimings[i];if(!p.jobs)continue;
        out<<(comma?",":"")<<"{\"min_rows\":"<<(i?(size_t(1)<<i)+1:1)
           <<",\"max_rows\":"<<(i+1==widthTimings.size()?"null":Number(size_t(2)<<i))
           <<",\"blocks\":"<<p.jobs<<",\"orientations\":"<<p.orientations
           <<",\"processing_wall\":"<<p.processing<<",\"wait_measured_blocks\":"<<p.timedWait
           <<",\"wait_measured_wall\":"<<p.waitWall<<",\"pipeline_wait_for_prepared\":"<<p.wait<<"}";
        comma=true;
    }
    out<<"],\"completed_job_storage\":"<<Quoted(memoryMode?"memory_with_temporary_spill":packJobs?"packed":"individual_files")
        <<",\"native_blocks_durable\":"<<(memoryMode?"false":"true")
        <<",\"recovery_snapshot_interval_seconds\":"<<(memoryMode?checkpointInterval:0)
        <<",\"packed_inodes_released_this_invocation\":"<<packedInodesReleased
        <<",\"oversized_jobs_left_unpacked_this_invocation\":"<<unpackedOversizeJobs.size()
        <<",\"last_native_commit_age_seconds\":"<<(lastNativeCommit>=0?Number(now-lastNativeCommit):"null")
        <<",\"batch_requested\":"<<(dispatchProgress.empty()?0:dispatchProgress.back().requested)
        <<",\"batch_committed\":"<<(dispatchProgress.empty()?0:dispatchProgress.back().committed)
        <<",\"batch_active\":"<<(dispatchProgress.empty()?"false":"true")
        <<",\"counter_scope\":\"this controller invocation; child corrections count separately\""
        <<",\"batch_scope\":\"current native dispatch only; not whole-round completion\""
        <<",\"accuracy_source\":\"intermediate_current.json\",\"accuracy_recomputed\":false,\"active_workers\":[";
    bool first=true;for(const auto& item:liveNative){const auto& w=item.second;
        out<<(first?"":",")<<"{\"pid\":"<<item.first<<",\"gpu\":"<<Quoted(w.gpu)
            <<",\"folder\":"<<Quoted(w.folder)<<",\"count\":"<<w.count<<",\"offset\":"<<w.offset
            <<",\"seed\":"<<w.seed<<",\"depth\":"<<w.depth<<",\"phi\":"<<w.phi
            <<",\"theta_rows\":"<<w.rows<<",\"theta_min\":"<<w.thetaMin<<",\"theta_max\":"<<w.thetaMax
            <<",\"elapsed_seconds\":"<<now-w.started<<"}";first=false;}
    out<<"],\"recent_completed_blocks\":[";first=true;
    for(const auto& b:recentNativeBlocks){
        out<<(first?"":",")<<"{\"folder\":"<<Quoted(b.folder)<<",\"seed\":"<<b.seed<<",\"offset\":"<<b.offset
            <<",\"count\":"<<b.count<<",\"depth\":"<<b.depth<<",\"phi\":"<<b.phi<<",\"theta_rows\":"<<b.rows
            <<",\"theta_min\":"<<b.lo<<",\"theta_max\":"<<b.hi<<",\"committed_age_seconds\":"<<now-b.completed<<"}";first=false;
    }
    out<<"],\"completed_block_scope\":"<<Quoted(memoryMode
        ?"verified working values; recovery requires a published periodic snapshot; angular bounds may contain gaps; not a new accuracy estimate"
        :"durably saved native blocks; folder is a logical path when packed; angular bounds may contain gaps; not a new accuracy estimate")<<"}";
    Record(root+"/execution_progress.json",out.str());
    // On a slow virtual disk one publication can take longer than the
    // sampling period. Start the next interval once this update is visible.
    executionProgressWritten=Seconds();
    const double elapsed=executionProgressWritten-now;
    ++progressPublications;progressPublicationWall+=elapsed;
    progressPublicationPeak=std::max(progressPublicationPeak,elapsed);
}
void SetExecutionPhase(const std::string& phase,int round=-1){
    executionPhase=phase;if(round>=0)executionRound=round;executionPhaseStarted=Seconds();
    phaseNativeCommitted=0;phaseAngleOrientationSamples=0;recentNativeBlocks.clear();
    WriteExecutionProgress(true);
}
void NativeStarted(const Job& job,const std::string& gpu){
    Require(job.pid>0&&!job.inputAngles.empty(),"invalid live native request");
    LiveNativeRequest info;info.folder=job.folder;info.gpu=gpu;info.count=job.count;info.offset=job.offset;
    info.depth=job.depth;info.phi=job.phi;info.seed=job.seed;info.rows=job.inputAngles.size();
    info.thetaMin=job.inputAngles.front();info.thetaMax=job.inputAngles.back();info.started=Seconds();
    info.dispatchLevel=dispatchProgress.size();
    liveNative[job.pid]=info;++nativeSubmitted;WriteExecutionProgress();
}
void NativeReturned(const Job& job,bool retry=false){
    const auto found=liveNative.find(job.pid);
    Require(found!=liveNative.end()&&found->second.folder==job.folder,"live worker identity changed");
    liveNative.erase(found);if(retry)++nativeRetries;else ++nativeReturned;
}
// A long, dense diffraction block can dominate the wall-clock total even
// while the short packets in the same round spend most of their time waiting
// for rays. Keep a bounded, process-local sample of comparable packets. It
// never participates in sampling, identities, or the convergence tests.
struct TraceWaitSample {
    uint64_t serial=0;
    int depth=0,phi=0,threads=0;
    unsigned seed=0;
    size_t rows=0;
    double processing=0,waiting=0;
};
std::array<TraceWaitSample,96> traceWaitSamples;
void ObserveTraceWait(const Job& j){
    if(!j.pipeline||j.assembled||j.paired||j.pairedDepth||j.pipelineChunks<2||
       j.inputAngles.empty()||j.inputAngles.size()>32||j.preparationThreads<=0||
       !(j.processingSeconds>0.)||!std::isfinite(j.processingSeconds)||
       !(j.preparedWaitSeconds>=0.&&j.preparedWaitSeconds<=j.processingSeconds))return;
    TraceWaitSample& s=traceWaitSamples[nativeCommitted%traceWaitSamples.size()];
    s.serial=nativeCommitted;s.depth=j.depth;s.phi=j.phi;s.threads=j.preparationThreads;
    s.seed=j.seed;s.rows=j.inputAngles.size();
    s.processing=j.processingSeconds;s.waiting=j.preparedWaitSeconds;
}
double MatchingTraceWait(int depth,int phi,size_t rows)const{
    if(!rows||rows>32)return -1;
    double total=0,wait=0;int threads=0;
    size_t blocks=0;unsigned first=0;bool independent=false;
    for(const auto& s:traceWaitSamples){
        if(!s.serial||nativeCommitted-s.serial>=traceWaitSamples.size()||
           s.depth!=depth||s.phi!=phi||s.rows>2*rows||rows>2*s.rows)continue;
        if(!blocks){first=s.seed;threads=s.threads;}
        if(threads!=s.threads)return -1;
        independent=independent||first!=s.seed;
        ++blocks;total+=s.processing;wait+=s.waiting;
    }
    return blocks>=4&&independent&&total>=1.?wait/total:-1.;
}
std::map<std::pair<int,int>,FullAutoAngleReuse::Rates> traceRowRates;
void NativeCommitted(const Job& job,double checkpointSeconds){
    if(executionRound==0 && executionPhase=="evaluating" && config.useGpu && nonconvexGeometry
       && job.pipeline && !job.assembled && !job.paired && !job.pairedDepth
       && !args.IsCatched("rosette_joined") && theta.size()<=FullAutoThetaPilotPlan::compactRows
       && job.inputAngles.size()>=std::min<size_t>(theta.size(),33)
       && std::includes(theta.begin(),theta.end(),job.inputAngles.begin(),job.inputAngles.end())
       && std::find(seeds.begin(),seeds.end(),job.seed)!=seeds.end())
        traceRowRates[{job.depth,job.phi}].observe(job.seed,job.inputAngles.size(),
                                                   job.traceSeconds,job.diffractionSeconds);
    ++nativeCommitted;ObserveTraceWait(job);nativeOrientations+=uint64_t(job.count);nativeWorkerSeconds+=job.seconds;
    if(job.processingSeconds>=0){ObserveWidth(job);++nativeProfiledBlocks;nativeTraceSeconds+=job.traceSeconds;
        nativeConsumerSeconds+=job.diffractionSeconds;nativeProcessingSeconds+=job.processingSeconds;
        nativePreparedWaitSeconds+=std::max(0.,job.preparedWaitSeconds);
        nativeProducerWaitSeconds+=std::max(0.,job.producerWaitSeconds);nativePipelineChunks+=job.pipelineChunks;}
    if(job.gpuDiffractionSeconds>=0&&job.analyticControlSeconds>=0){++nativeGpuProfiledBlocks;
        nativeGpuDiffractionSeconds+=job.gpuDiffractionSeconds;nativeAnalyticControlSeconds+=job.analyticControlSeconds;}
    nativeAnalyticSetupSeconds+=std::max(0.,job.controlSetup);
    nativeCheckpointSeconds+=checkpointSeconds;lastNativeCommit=Seconds();
    Require(!dispatchProgress.empty(),"native commit outside dispatch progress");
    ++dispatchProgress.back().committed;++phaseNativeCommitted;
    phaseAngleOrientationSamples+=uint64_t(job.count)*job.inputAngles.size()*job.phi;
    if(recentNativeBlocks.size()==16)recentNativeBlocks.erase(recentNativeBlocks.begin());
    recentNativeBlocks.push_back({job.folder,job.seed,job.offset,job.count,job.depth,job.phi,
        job.inputAngles.size(),job.inputAngles.front(),job.inputAngles.back(),lastNativeCommit});
    WriteExecutionProgress();
}
struct DispatchProgressScope {
    Engine& engine;
    DispatchProgressScope(Engine& e,size_t count):engine(e){DispatchProgress p;p.requested=count;engine.dispatchProgress.push_back(p);}
    ~DispatchProgressScope(){
        const auto level=engine.dispatchProgress.size();
        engine.dispatchProgress.pop_back();
        bool abandoned=false;
        for(auto it=engine.liveNative.begin();it!=engine.liveNative.end();){
            if(it->second.dispatchLevel==level){
                it=engine.liveNative.erase(it);
                ++engine.nativeAbandoned;
                abandoned=true;
            }else ++it;
        }
        // Best-effort telemetry during unwinding must preserve the worker error.
        if(abandoned||std::uncaught_exception()){
            try{engine.WriteExecutionProgress(true);}catch(...){}
        }
    }
};

// Included inside Engine, after FullAutoTiledPhi.inc (PhiPilotTable).
//
// One worker request for all phi candidates (plan 01 stage H, design in
// docs/PHI_SHARED_REQUEST.md). The worker's azimuths are p*2pi/N with no
// offset, so for power-of-two candidates the grid of a smaller rule is every
// k-th point of the largest one. A request at the largest candidate with
// --phi-subrules writes each smaller rule's output from the same cells
// (result/phi_N/), equal to a separate request at N up to rounding.
//
// Pricing ("time 2 own runs", chosen 2026-12-11) is the same as
// the tiled rosette path: every candidate runs validation scrambles 0 and 1 as
// ordinary standalone requests, and their time x 4 is its cost in the score.
// They run as their own batches, one candidate at a time, so that no timed
// request shares the GPU with a request at the largest candidate. The shared
// validation batch (scrambles 2..7) runs first: it builds the analytic mean
// cache, as the first candidate's training did on the old path, so no timed
// candidate is charged for that one-off setup.
//
// Training: with the score floor on, training is planned when a candidate
// needs it: shared among the candidates the floor cannot yet rule out, when
// that is not dearer than training alone (SharedPhiTraining). Without the
// floor every candidate is fitted, so all training is shared up front.
//
// The splits stay in memory (PhiPilotTable), as in the tiled path: the
// training and validation seeds are used only inside Calibrate, and a later
// Calibrate runs at another depth, mirror setting or theta grid. The shared
// requests are ordinary cached jobs whose receipt covers the phi_N files, so
// a resume splits them again from verified files.

bool CanSharePhi(const std::vector<int>& rules,int depth,const std::vector<double>& x){
    if(!phiShared||rules.size()<2)return false;
    std::string reason;
    const int top=*std::max_element(rules.begin(),rules.end());
    for(int rule:rules){
        const int stride=rule>0&&top%rule==0?top/rule:0;
        if(stride<=0||(stride&(stride-1)))reason="candidate does not divide the largest one by a power of two";
    }
    if(go||fixedPhi)reason="fixed phi or geometric optics";
    else if(phiCutoffPilot)reason="cutoff-corrected phi pilots";
    else if(!kernelTrialNonce.empty())reason="inside a kernel timing trial";
    // The worker refuses --phi-subrules with these (RunConfig.cpp).
    for(const char* key:{"paired_depth","orientation_prefix_output","analytic_backscatter","analytic_facet_samples",
                         "analytic_azimuth_gaussian","noshadow_output","fft","fft_factor","fft_tolerance",
                         "haar_mirror_audit","haar_rotation_audit","auto_tgrid","multigrid"})
        if(args.IsCatched(key))reason=std::string("worker option ")+key;
    // Subrule outputs were checked on the CPU and resident GPU tracers only.
    // Dispatch never switches a subrule request to packet tracing
    // (PacketTracingCandidate).
    const auto backend=std::find(base.begin(),base.end(),"--po-trace-backend");
    if(backend!=base.end()&&backend+1!=base.end()&&*(backend+1)!="cpu"&&*(backend+1)!="resident")
        reason="trace backend "+*(backend+1)+" not checked with phi subrules";
    if(!reason.empty()){
        Log("phi_shared_decision","{\"use_shared_request\":false,\"reason\":"+Quoted(reason)+",\"depth\":"+Number(depth)
            +",\"theta_rows\":"+Number(x.size())+",\"candidates\":"+Number(rules.size())+"}");
        return false;
    }
    return true;
}

// One rule's output of a shared request, read from result/phi_N/ after its
// receipt (integral_outputs.fnv, authenticated by complete.txt) is checked.
Job SplitPhiSubrule(const Job& shared,int rule,const std::vector<double>& x){
    Job j=shared;DropPayload(j);
    const std::string stem=shared.folder+"/result/phi_"+std::to_string(rule)+"/result";
    j.phi=rule;j.phiSubrules.clear();j.assembled=false;
    j.data=stem+".dat";j.summary=stem+"_analytic_facets.tsv";
    j.identity=Hash(shared.identity+"\nphi subrule "+std::to_string(rule)+"\n");
    const std::string manifest=Read(shared.folder+"/integral_outputs.fnv");
    std::vector<std::string> files{j.data,stem+"_integrals.tsv"};
    if(controls)files.push_back(j.summary);
    for(const auto& path:files){
        const auto at=manifest.find(path+' ');
        Require(at!=std::string::npos&&(at==0||manifest[at-1]=='\n'),"phi subrule output missing from its request's receipt: "+path);
        std::istringstream row(manifest.substr(at+path.size()+1));std::string hash;
        Require(bool(row>>hash)&&FileHash(path)==hash,"phi subrule output changed: "+path);
    }
    j=Load(j,false);
    Require(j.matrix.size()==x.size()&&j.angles.size()==x.size(),"phi subrule returned wrong theta count");
    for(size_t r=0;r<x.size();++r)Require(std::fabs(j.angles[r]-x[r])<1e-10,"phi subrule returned wrong theta coordinates");
    if(controls)Require(j.controls.size()==x.size(),"phi subrule returned incomplete controls");
    return j;
}

// One batch of requests at the largest of `rules`, one per seed, each also
// writing every smaller rule. Returns rule -> jobs in seed order. The largest
// rule's jobs are the requests themselves.
std::map<int,std::vector<Job>> SharedPhiBatch(std::vector<int> rules,const unsigned* seeds,size_t count,int depth,
                                              const std::vector<double>& x,uint64_t& requests){
    struct Restore {
        int& phi;int old;std::vector<int>& subrules;
        ~Restore(){phi=old;subrules.clear();}
    } restore{phi,phi,requestPhiSubrules};
    std::sort(rules.begin(),rules.end());
    const int top=rules.back();
    phi=top;requestPhiSubrules.assign(rules.begin(),rules.end()-1);
    const auto before=nativeSubmitted;
    auto shared=DirectStage(pilot,seeds,count,depth,x,false);
    requests=nativeSubmitted-before;
    requestPhiSubrules.clear();
    Require(shared.size()==count,"shared phi requests incomplete");
    std::map<int,std::vector<Job>> out;
    for(size_t s=0;s<count;++s){
        Require(shared[s].seed==seeds[s]&&shared[s].phi==top&&shared[s].matrix.size()==x.size(),"shared phi request out of order");
        {std::set<std::string> visited;ValidateStoredJob(shared[s].folder,visited);}
        for(int rule:rules)out[rule].push_back(rule==top?shared[s]:SplitPhiSubrule(shared[s],rule,x));
    }
    return out;
}

bool BuildSharedPhi(const std::vector<int>& rules,int depth,const std::vector<double>& x,PhiPilotTable& t){
    struct Restore {int& phi;int old;~Restore(){phi=old;}} restore{phi,phi};
    std::vector<int> ordered=rules;std::sort(ordered.begin(),ordered.end());
    const double start=Seconds();
    // 1. Validation scrambles 2..7 (and, without the score floor, all
    // training) at the largest candidate, as one batch.
    const bool eagerTraining=controls&&!phiScoreFloor;
    std::vector<unsigned> seeds(validation+2,validation+8);
    if(eagerTraining)seeds.insert(seeds.end(),training,training+8);
    uint64_t sharedRequests=0;
    auto shared=SharedPhiBatch(ordered,seeds.data(),seeds.size(),depth,x,sharedRequests);
    const double sharedWall=Seconds()-start;
    // 2. Cold standalone timing: validation scrambles 0 and 1 per candidate.
    const double timingStart=Seconds();
    const auto timingBefore=nativeSubmitted;
    for(int rule:ordered){
        phi=rule;
        auto refs=Stage(pilot,validation,2,depth,x,false);
        Require(refs.size()==2,"phi timing pair incomplete");
        double seconds=0,setup=0;
        for(const auto& j:refs){seconds+=std::max(1e-6,j.seconds-j.controlSetup);setup=std::max(setup,j.controlSetup);}
        t.standaloneSeconds[rule]=4*seconds;
        // Validation in seed order: the two timed requests, then the shared
        // scrambles. The candidate's price and setup come from its own two
        // requests only; a shared request's time and setup never enter it.
        auto& valid=t.validation[rule];valid=std::move(refs);
        for(size_t s=0;s<6;++s){
            Job split=shared.at(rule).at(s);
            split.seconds=t.standaloneSeconds.at(rule)/8;split.controlSetup=setup;
            valid.push_back(std::move(split));
        }
        Require(valid.size()==8,"shared phi validation incomplete");
        if(eagerTraining){
            auto& fit=t.fit[rule];fit.assign(shared.at(rule).begin()+6,shared.at(rule).end());
            Require(fit.size()==8,"shared phi training incomplete");
        }
    }
    const double timingWall=Seconds()-timingStart;
    std::ostringstream list;for(size_t i=0;i<ordered.size();++i)list<<(i?",":"")<<ordered[i];
    Log("shared_phi_calibration","{\"rules\":["+list.str()+"],\"shared_phi\":"+Number(ordered.back())+",\"depth\":"+Number(depth)
        +",\"count_per_seed\":"+Number(pilot)+",\"theta_rows\":"+Number(x.size())
        +",\"standalone_timing_seeds\":["+Number(validation[0])+","+Number(validation[1])+"],\"timing_requests\":"+Number(nativeSubmitted-timingBefore)
        +",\"timing_wall_seconds\":"+Number(timingWall)+",\"shared_requests\":"+Number(sharedRequests)
        +",\"shared_scrambles\":"+Number(seeds.size())+",\"shared_wall_seconds\":"+Number(sharedWall)
        +",\"training\":"+Quoted(!controls?"none":eagerTraining?"shared up front":"planned per candidate: shared among those the score floor keeps when that is cheaper")
        +",\"wall_seconds\":"+Number(Seconds()-start)
        +",\"pricing\":\"standalone validation scrambles 0 and 1 x 4\",\"accuracy_accepted\":false}");
    return true;
}

// Lower bound of a prepared candidate's score: the score-floor screen's
// expression in Calibrate, with this table's price and validation.
bool SharedPhiFloor(const PhiPilotTable& t,int rule,double& floor) const {
    const auto& valid=t.validation.at(rule);
    double setup=0,errorFloor=0;
    for(const Job& j:valid)setup=std::max(setup,j.controlSetup);
    if(!PhiValidationErrorFloor(valid,errorFloor))return false;
    floor=t.standaloneSeconds.at(rule)*std::max(double(initial)/pilot,std::pow(errorFloor/statistical,2))+setup;
    return true;
}

// Training for `candidate` on the shared path with the score floor on. The
// set that may still train is this candidate and every later one that the
// floor cannot yet rule out against the current best (all later ones before
// any score exists; the best only falls, so this is a superset). One shared
// batch at the set's largest rule costs about that rule's standalone price;
// training alone costs this candidate's price now and at least the cheapest
// other's later if any other trains. Share only when the batch is not dearer
// than that, so an expensive largest rule that the floor will likely screen
// (phi 64 at a large theta grid) is not paid for training cheaper rules.
// Decisions are unchanged either way: only who supplies the same scrambles.
const std::vector<Job>& SharedPhiTraining(int candidate,const std::vector<int>& later,bool scored,bool bestResolved,
                                          double best,int depth,const std::vector<double>& x,PhiPilotTable& t){
    const auto found=t.fit.find(candidate);
    if(found!=t.fit.end())return found->second;
    std::vector<int> need{candidate};
    for(int rule:later){
        if(t.fit.count(rule))continue;
        double floor=0;
        if(scored&&bestResolved&&SharedPhiFloor(t,rule,floor)&&floor>best*(1+1e-8))continue;
        need.push_back(rule);
    }
    bool share=need.size()>1;
    double sharedPrice=0,alonePrice=0;
    if(share){
        double cheapestOther=std::numeric_limits<double>::max();int top=candidate;
        for(int rule:need){top=std::max(top,rule);if(rule!=candidate)cheapestOther=std::min(cheapestOther,t.standaloneSeconds.at(rule));}
        sharedPrice=t.standaloneSeconds.at(top);alonePrice=t.standaloneSeconds.at(candidate)+cheapestOther;
        share=sharedPrice<=alonePrice;
        if(!share)need.assign(1,candidate);
    }
    const double start=Seconds();
    uint64_t requests=0;
    if(!share){
        const auto before=nativeSubmitted;
        t.fit[candidate]=Stage(pilot,training,8,depth,x,false);
        requests=nativeSubmitted-before;
    }else{
        auto shared=SharedPhiBatch(need,training,8,depth,x,requests);
        for(int rule:need)t.fit[rule]=std::move(shared.at(rule));
    }
    std::ostringstream list;for(size_t i=0;i<need.size();++i)list<<(i?",":"")<<need[i];
    Log("shared_phi_training","{\"candidate\":"+Number(candidate)+",\"rules\":["+list.str()+"],\"shared\":"+(share?"true":"false")
        +",\"shared_price_seconds\":"+Number(sharedPrice)+",\"alone_price_seconds\":"+Number(alonePrice)
        +",\"requests\":"+Number(requests)+",\"depth\":"+Number(depth)+",\"wall_seconds\":"+Number(Seconds()-start)+"}");
    Require(t.fit.at(candidate).size()==8,"phi training incomplete");
    return t.fit.at(candidate);
}

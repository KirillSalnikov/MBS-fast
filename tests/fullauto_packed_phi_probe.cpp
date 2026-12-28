#define MBS_TEST_IMPORT_PREFIX
#include "fullauto_phi_prefix_probe.cpp"
#undef MBS_TEST_IMPORT_PREFIX

static void HollowRowCost(){
    for (const char* policy:{"auto","peak","rows"}) {
        ArgPP args;RegisterCliOptions(args);
        const char* argv[]={"probe","--particle","10","1",".7","48.81407483429",
                            "--fullauto-phi-cost",policy};
        const bool automatic=std::string(policy)=="auto";
        args.Parse(automatic?6:8,argv);
        RunConfig config;config.useGpu=true;config.wavelengthUm=.532;
        Engine e(args,config);
        e.nonconvexGeometry=true;e.kernel.pipeline=true;e.maximumDiameter=54.;
        for(int i=0;i<=180;++i)e.theta.push_back(i);
        e.ConfigurePlanning(true);
        Require(e.automaticRowCost==automatic && e.phiRowCost==(std::string(policy)!="peak"),
                "wrong hollow-column scoring policy");
        Require(!e.phiRowCost || !e.phiScoreFloor,"peak score floor used for row cost");
        if(!automatic)continue;
        const auto check=[&](){e.ConfigurePlanning(true);Require(!e.phiRowCost,"unsafe row cost default");};
        e.compatibleHash="old";check();e.compatibleHash.clear();
        e.local=false;check();e.local=true;
        e.workQueuePolicy="off";check();e.workQueuePolicy="auto";
        e.fixedPhi=16;check();e.fixedPhi=0;
        config.useGpu=false;check();config.useGpu=true;
        e.maximumDiameter=.1;check();e.maximumDiameter=54.;
        e.theta.resize(17);check();
    }
}

// Use a cheap real prism worker for the matrix, checkpoint and side-product
// tests. Admission of the expensive GPU rosette is tested separately.
static void CompactPilot(const std::string& root,const std::string& worker){
    ArgPP args;RegisterCliOptions(args);
    const char* argv[]={"probe"};
    args.Parse(1,argv);
    RunConfig config;
    Engine e(args,config);
    SetupMemory(e,root,worker,true);
    e.pilot=512;e.workerPolicy="auto";e.checkpointInterval=0;e.memoryMode=true;
    e.kernel.pipeline=true;e.nonconvexGeometry=true;config.useGpu=true;
    const std::vector<int> rules={1,2,4,8,16,32,64};
    auto plan=e.PlanPackedPhi(rules,4,181,true);
    Require(plan.compact&&plan.parent==64&&plan.rules=="1,2,4,8,16,32"&&plan.ruleCount==7,
            "nonconvex azimuth pilot was not admitted");
    Require(e.PlanPackedPhi(rules,4,295,true).parent&&
            e.PlanPackedPhi(rules,4,512,true).parent&&
            !e.PlanPackedPhi(rules,4,513,true).parent&&
            !e.PlanPackedPhi(rules,3,181,true).parent&&
            !e.PlanPackedPhi({1,2,4,8},4,181,true).parent,"unpriced short pilot");
    e.workQueuePolicy="off";
    Require(!e.PlanPackedPhi(rules,4,181,true).parent,"disabled work queue");
    e.workQueuePolicy="auto";e.nonconvexGeometry=false;
    Require(!e.PlanPackedPhi(rules,4,181,true).parent,"convex pilot modified");
}

static void PackedRecovery(const std::string& root,const std::string& worker){
    ArgPP args;RegisterCliOptions(args);
    const char* argv[]={"probe","--rosette-joined"};
    args.Parse(2,argv);
    RunConfig config;
    std::vector<Job> references;
    for(int pass=0;pass<2;++pass){
        Engine e(args,config);
        SetupMemory(e,root,worker,true);
        e.theta={0.,63.,159.,175.,180.};e.pilot=512;e.eps=.04;e.controlPolicy="auto";
        e.memoryMode=true;e.checkpointInterval=3600;e.memoryCheckpointAt=Seconds();
        e.memoryStore.reset(new FullAutoMemoryStore::Store(root,8*1024*1024,root));
        if(pass)Require(e.memoryStore->Restore(root+"/fullauto_checkpoint.bin")==e.signature+"\n",
                        "wrong shared phi checkpoint");
        e.memoryScope.reset(new FullAutoMemoryStore::Scope(*e.memoryStore));
        Directory(root);Directory(root+"/jobs");WriteGrid(e.MeanReferenceGrid(),e.theta);
        WriteGrid(root+"/requested_theta.csv",e.theta);
        config.useGpu=true;
        const std::vector<int> rules={1,2,4};
        auto plan=e.PlanPackedPhi(rules,6,e.theta.size(),true);
        Require(plan.parent==4&&plan.rules=="1,2"&&!plan.active,"invalid pilot policy");
        Require(!e.PlanPackedPhi({1,3,4},6,e.theta.size(),true).parent
            &&!e.PlanPackedPhi(rules,6,66,true).parent
            &&!e.PlanPackedPhi(rules,6,5,false).parent,"wrong pilot admitted");
        e.fixedPhi=4;Require(!e.PlanPackedPhi(rules,6,5,true).parent,"ignored fixed phi");e.fixedPhi=0;
        e.workerChunk=1;Require(!e.PlanPackedPhi(rules,6,5,true).parent,"overrode chunk");e.workerChunk=0;
        e.checkpointInterval=0;Require(!e.PlanPackedPhi(rules,6,5,true).parent,"replaced tiled policy");e.checkpointInterval=3600;
        e.base.push_back("--phi-subrules");
        Require(!e.PlanPackedPhi(rules,6,5,true).parent,"overrode user subrules");e.base.pop_back();
        e.gpus.push_back("2");Require(!e.PlanPackedPhi(rules,6,5,true).parent,"mixed devices");e.gpus.pop_back();
        e.phiCutoffPilot=true;Require(!e.PlanPackedPhi(rules,6,5,true).parent,"changed cutoff");e.phiCutoffPilot=false;
        config.useGpu=false;
        Require(!e.PlanPackedPhi(rules,6,5,true).parent,"automatic CPU sharing");
        if(pass){e.WarmCache();e.forbidNativeWork=true;}
        for(int p:rules){
            e.phi=p;
            const auto prior=e.ExecutionHash();
            Engine::PhiPilotParts train,valid;
            const auto before=e.nativeSubmitted;
            const auto leaders=e.DirectStage(512,validation,2,6,e.theta,false);
            if(p==1){
                // Feed the CPU fixture a GPU-like trace-bound timing only.
                // All matrix and checkpoint data come from the native worker.
                auto update=[&](double wait){
                    for(auto j:leaders){
                        j.seconds=j.controlSetup+60.;j.processingSeconds=60.;j.preparedWaitSeconds=wait;
                        e.CacheJob(j);
                    }
                };
                auto noWait=plan;update(2.);
                e.StartPackedPhi(noWait,6,e.theta);
                Require(!noWait.active&&!noWait.parent,"shared when GPU is already busy");
                update(49.);
            }
            e.StartPackedPhi(plan,6,e.theta);
            Require(plan.active&&plan.started,"numerical or timing gate did not pass");
            for(const auto& j:leaders)e.CacheJob(j);
            Require(e.phi==p&&e.ExecutionHash()==prior,"probe leaked its parent options");
            for(int n:{512,1024}){
                auto f=e.PhiPilotStage(train,n,training,6,e.theta,&plan);
                auto v=e.PhiPilotStage(valid,n,validation,6,e.theta,&plan);
                Require(f.size()==8&&v.size()==8&&train.back().direct==0&&valid.back().direct==2
                    &&valid.back().rule==p&&valid.back().parent==4&&e.phi==p&&e.ExecutionHash()==prior,
                        "sharing lost a rule, seed, or execution recipe");
                Require(Engine::PlainPhiSeconds(v)>0,"lost independent timings");
                const double t=Engine::PlainPhiSeconds(v);
                v[3].seconds+=1.e6;
                Require(t==Engine::PlainPhiSeconds(v),"charged shared timing to a single rule");
                e.RememberRawPhi(valid,n,6,e.theta);
                const auto* raw=e.FindRawPhi(p,n,6,e.theta);
                Require(raw&&raw->parts==valid,"missing raw pilot input");
                auto bad=valid;bad.front().parentRecipe=prior;
                Require(!e.MatchPhiParts(bad,validation,p,n,6,e.theta,true),"accepted wrong shared command");
                bad=valid;bad.front().direct=1;
                Require(!e.MatchPhiParts(bad,validation,p,n,6,e.theta,true),"accepted mixed time samples");
                if(n==1024){
                    if(!pass)references.push_back(v[3]);
                    else Compare(v[3],references.at(p==1?0:p==2?1:2));
                }
            }
            // 14 shared parents per interval only once. Two direct timings
            // per interval per rule.
            Require(e.nativeSubmitted-before==(pass?0:p==1?33:4),"extra shared phi work");
        }
        Require(e.cache.size()==41,"unexpected native receipt count");
        for(const auto& ref:references){
            const auto* src=e.FindRawPhi(ref.phi,1024,6,e.theta);
            Require(src&&src->parts.size()==2,"lost raw validation observations");
            Compare(e.JoinPhiPilot(src->parts,3),ref);
        }
        if(pass){
            // Corrupt an actual secondary result behind the original marker.
            // Validate on first materialisation just like a fresh process.
            const auto part=e.FindRawPhi(1,1024,6,e.theta)->parts.front();
            const auto path=e.cache.at(part[3]).folder+"/result/phi_1/result.dat";
            Require(Exists(path),"missing nested pilot data");
            e.memoryStore->Write(path,Read(path)+"\n");
            e.payloads.Clear();
            bool rejected=false;
            try{e.PhiPilotView(part,3);}catch(const std::runtime_error&){rejected=true;}
            Require(rejected,"corrupted side matrix reused after recovery");
        }else{
            // The direct 1024 reference is not part of the controller state.
            // A prior full job would correctly suppress prefix growth.
            e.memoryStore->SnapshotIncremental(root+"/fullauto_checkpoint.bin",e.signature+"\n");
            for(auto& shared:references){
                e.phi=shared.phi;
                const auto direct=e.DirectStage(1024,validation+3,1,6,e.theta,false).front();
                Compare(shared,direct);
                Require(Engine::PackedPhiDifference(shared,direct)<1.e-9,"wrong packed estimate");
                auto broken=shared;broken.controls[0][1]+=direct.controls[0][0];
                Require(Engine::PackedPhiDifference(broken,direct)>.9,"damaged summary accepted");
            }
        }
    }
}

int main(int argc,char** argv){
    try{
        Require(argc==3&&!Exists(argv[1]),"fresh output and native worker required");
        HollowRowCost();
        CompactPilot(std::string(argv[1])+"_compact",argv[2]);
        PackedRecovery(argv[1],argv[2]);
        std::cout<<"PASS shared azimuth cells, timing isolation, dyadic samples and checkpoint replay\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

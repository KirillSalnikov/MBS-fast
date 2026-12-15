#define main fullauto_cutoff_correction_main
#include "fullauto_cutoff_correction_probe.cpp"
#undef main

static void CheckWindowReceipt(const std::string& root){
    Directory(root);
    const auto peer=root+"/prior",current=root+"/current",evidence=root+"/direct.json";
    const std::string profile="\nCUDA profile\n",origin="112233",target="123abc";
    Atomic(peer,"never execute this test fixture\n");
    const auto priorHash=FileHash(peer);
    const auto receipt=current+".native-windows.tsv";
    auto query=[&](){return VerifiedCutoffSources(current,origin,target,profile);};
    Require(query().empty(),"missing direct evidence accepted");
    Atomic(evidence,"matched\n");
    const auto digest=FileHash(evidence);
    const auto row=origin+" "+target+" "+Hash(profile)+" "+priorHash+" "+peer+" "+evidence+" "+digest+"\n";
    const auto report="FULLAUTO_NATIVE_WINDOWS_V1\n"+row;
    Atomic(receipt,Hash(report)+"\n"+report);
    Require(query().empty(),"missing original to intermediate test accepted");
    const auto p0=root+"/previous.json";
    Atomic(p0,"matched prior\n");
    const auto previous="FULLAUTO_NATIVE_COMPATIBILITY_V1\n"+origin+" "+priorHash+" "+p0+" "+FileHash(p0)+"\n";
    Atomic(peer+".native-compatibility.tsv",Hash(previous)+"\n"+previous);
    Require(query()==std::set<std::string>{peer},"certified direct intermediate test ignored");
    Require(VerifiedCutoffSources(current,"000",target,profile).empty(),"other original accepted");
    Require(VerifiedCutoffSources(current,origin,"000",profile).empty(),"other target accepted");
    Require(VerifiedCutoffSources(current,origin,target,profile+"changed").empty(),"other profile accepted");
    Atomic(receipt,Hash(report)+"\n"+report+"tamper");
    Require(query().empty(),"changed receipt accepted");
    Atomic(receipt,Hash(report)+"\n"+report);
    Atomic(evidence,"changed\n");
    Require(query().empty(),"changed direct evidence accepted");
    Atomic(evidence,"matched\n");
    Atomic(peer,"replacement\n");
    Require(query().empty(),"changed source accepted");
}

static void ConfigureUnion(Engine& e,const std::string& root,const std::string& binary,bool cv){
    Setup(e,root,binary,cv,false);
    e.balancedCorrection=true;
    e.cutoffPolicy="staged-trace";
    e.ConfigurePlanning(true);
    e.productivePadding=true;
    e.automaticJoinedRosette=true;
    e.sharedMeans=cv;
    e.dispatchThreads=1;
    e.theta={0,12.5,90,170,175,180};
    if(cv){
        e.weightTheta={0,180};
        e.weights={{{.2,-.15}},{{-.1,.6}}};
        WriteGrid(e.MeanReferenceGrid(),e.theta);
    }
}
static void CompareWindow(const Job& used,const Job& direct){
    Require(used.inputAngles==direct.inputAngles&&used.angles==direct.angles,"different theta grid");
    for(size_t r=0;r<used.angles.size();++r){
        for(int k=0;k<16;++k){
            Close(used.matrix.at(r)[k],direct.matrix.at(r)[k],"union Mueller differs");
            Close(used.matrix.at(r)[k]/used.matrix.at(r)[0],direct.matrix.at(r)[k]/direct.matrix.at(r)[0],"union ratio differs");
        }
        if(used.hasControls)for(int k=0;k<5;++k)
            Close(used.controls.at(r)[k],direct.controls.at(r)[k],"union control differs");
    }
    Close(used.controlRefinement,direct.controlRefinement,"union bound differs");
    Require(used.rowRefinement==direct.rowRefinement,"angular bound differs");
    IntegralReader ir;
    const auto a=ir.Resolve(used.folder,8),b=ir.Resolve(direct.folder,8);
    Close(a.ext,b.ext,"window counted twice in Cext");
    Close(a.area,b.area,"window counted twice in area");
}
static std::vector<std::string> Parts(const Job& result){
    std::istringstream corrected(Read(result.folder+"/cutoff_sources.tsv"));
    int depth,sign;std::string fast;
    Require(bool(corrected>>depth>>sign>>fast)&&depth==8&&sign==1,"missing fast child");
    std::istringstream rows(Read(fast+"/angular_sources.tsv"));
    std::vector<std::string> sources;std::string folder,marker;
    while(rows>>folder>>marker){
        Require(FileHash(folder+"/complete.txt")==marker,"wrong saved source hash");
        sources.push_back(folder);
    }
    return sources;
}
static void CheckGuards(Engine& source,Engine& assembled,const Job& joined){
    std::istringstream corrected(Read(joined.folder+"/cutoff_sources.tsv"));
    int depth,sign;std::string fast;
    Require(bool(corrected>>depth>>sign>>fast),"missing child");
    const Job request=*assembled.folderIndex.at(fast);
    std::istringstream replay(Read(fast+"/command.args"));
    std::vector<std::string> cmd;std::string arg;std::getline(replay,arg);
    while(std::getline(replay,arg))cmd.push_back(arg);
    source.dispatchThreads=2;
    Require(source.CutoffWindowSource(request,512,cmd).parts.size()==2,"control case failed");
    source.productivePadding=false;
    Require(!source.CutoffWindowSource(request,512,cmd),"disabled union used");
    source.productivePadding=true;
    Job wrong=request;wrong.seed+=1000;
    Require(!source.CutoffWindowSource(wrong,512,cmd),"mixed seed");
    wrong=request;wrong.offset+=512;
    Require(!source.CutoffWindowSource(wrong,512,cmd),"mixed interval");
    wrong=request;wrong.inputAngles.push_back(180);
    Require(!source.CutoffWindowSource(wrong,512,cmd),"accepted incomplete directions");
    auto other=cmd;
    auto profile=std::find(other.begin(),other.end(),"--cutoff-profile");
    Require(profile!=other.end()&&profile[1]=="fast-trace","unexpected cutoff");
    profile[1]="balanced";
    Require(!source.CutoffWindowSource(request,512,other),"mixed cutoffs");
    other=cmd;
    auto threads=std::find(other.begin(),other.end(),"--threads");
    Require(threads!=other.end(),"missing worker threads");threads[1]="17";
    Require(!source.CutoffWindowSource(request,512,other),"mixed accumulation threads");
    if(request.hasControls){
        other=cmd;
        auto weights=std::find(other.begin(),other.end(),"--analytic-control-weights");
        Require(weights!=other.end(),"missing weights");
        source.weights[1][0]+=.01;
        weights[1]=source.WriteWeights(request.inputAngles);
        wrong=request;wrong.weightHash=FileHash(weights[1]);
        Require(!source.CutoffWindowSource(wrong,512,other),"mixed control weights");
    }
    const auto previous=source.exe;
    source.compatibleBinary=previous;
    source.exe+=".new";
    Require(!source.CutoffWindowSource(request,512,cmd),"uncertified binary accepted");
    source.certifiedCutoffOrigin=true;
    Require(source.CutoffWindowSource(request,512,cmd).parts.size()==2,"same-profile receipt ignored");
    source.compatibleBinary+=".different";
    Require(!source.CutoffWindowSource(request,512,cmd),"wrong origin accepted");
    source.certifiedCutoffSources.insert(previous);
    Require(source.CutoffWindowSource(request,512,cmd).parts.size()==2,"intermediate ignored");
    source.certifiedCutoffOrigin=false;
    Require(!source.CutoffWindowSource(request,512,cmd),"uncertified bridge accepted");
}
static std::string StopAfterSecondQuarter(Engine& e,const std::vector<double>& x){
    struct Interrupt {};
    e.collecting=true;
    e.DirectStage(2048,e.seeds.data(),1,8,x);
    e.collecting=false;
    Require(e.pendingJobs.size()==1,"missing fourfold pending parent");
    const auto parent=e.pendingJobs.front().folder;
    try{
        e.ExecutePrepared(e.pendingJobs,e.pendingCommands,{0},[](size_t){throw Interrupt{};});
    }catch(const Interrupt&){
        Require(!Exists(parent+"/complete.txt"),"published a partial fourfold parent");
        for(const auto& record:e.cache){
            const auto& job=record.second;
            if(job.count==512&&job.offset==512&&job.inputAngles==x&&
               job.folder==e.root+"/jobs/h"+job.identity&&Exists(job.folder+"/complete.txt"))
                return job.folder;
        }
    }
    throw std::runtime_error("missing durable second quarter");
}
int main(int argc,char** argv){
    try{
        Require(argc==3,"OUTPUT BINARY");
        CheckWindowReceipt(std::string(argv[1])+"/receipts");
        ArgPP args;RunConfig config;
        for(bool cv:{false,true})for(int count:{512,1024,2048}){
            const bool grow=count>512;
            const auto path=std::string(argv[1])+"/"+Number(cv)+"-"+Number(count);
            Engine e(args,config),direct(args,config);
            ConfigureUnion(e,path+"/cached",argv[2],cv);
            ConfigureUnion(direct,path+"/fresh",argv[2],cv);
            const std::vector<double> x={12.5,90,170};
            for(const auto& set:{std::vector<double>{0,12.5,90},std::vector<double>{90,170,175}})
                e.DirectStage(512,e.seeds.data(),1,8,set);
            std::string durable,durableMarker;
            if(count==2048){
                Engine partial(args,config);
                ConfigureUnion(partial,e.root,argv[2],cv);
                partial.WarmCache();
                durable=StopAfterSecondQuarter(partial,x);
                durableMarker=Read(durable+"/complete.txt");
            }
            Engine restored(args,config);ConfigureUnion(restored,e.root,argv[2],cv);
            restored.WarmCache();
            restored.dispatchThreads=direct.dispatchThreads=2;
            restored.forbidNativeWork=!grow;
            const auto joined=restored.DirectStage(count,restored.seeds.data(),1,8,x).at(0);
            const auto reference=direct.DirectStage(count,direct.seeds.data(),1,8,x).at(0);
            const auto sources=Parts(joined);
            if(!durable.empty()){
                Require(sources.at(2)==durable,"restart did not use the committed quarter");
                Require(Read(durable+"/complete.txt")==durableMarker,"the quarter was recomputed");
            }
            CheckGuards(e,restored,joined);
            Require(sources.size()==(count==2048?4:grow?3:2),"missing multiple native windows");
            for(size_t k=0;k<sources.size();++k){
                const auto& w=*restored.folderIndex.at(sources[k]);
                Require(w.count==(k<3?512:1024)&&w.offset==(k<2?0:k==2?512:1024)&&w.seed==e.seeds[0],
                        "wrong Sobol window");
            }
            CompareWindow(joined,reference);
            Engine again(args,config);ConfigureUnion(again,e.root,argv[2],cv);
            again.WarmCache();again.forbidNativeWork=true;
            const auto resumed=again.DirectStage(count,again.seeds.data(),1,8,x).at(0);
            CompareWindow(resumed,reference);
            Require(resumed.matrix==joined.matrix,"checkpoint changed after restore");
            const auto marker=sources[1]+"/complete.txt";
            Atomic(marker,Read(marker)+"changed");
            bool rejected=false;
            try{std::set<std::string> visited;ValidateStoredJob(joined.folder,visited);}
            catch(const std::exception&){rejected=true;}
            Require(rejected,"changed second prefix accepted");
            std::cout<<"union controls="<<cv<<" count="<<count<<" verified\n";
        }
        std::cout<<"PASS full, half and quarter native cutoff unions, overlaps, integrity, bounds and integrals\n";
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}

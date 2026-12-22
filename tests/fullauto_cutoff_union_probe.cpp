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
static void CompareWindow(const Job& used,const Job& direct,double angleTolerance=0){
    Require(used.inputAngles==direct.inputAngles&&used.angles.size()==direct.angles.size(),"different theta grid");
    for(size_t r=0;r<used.angles.size();++r){
        Require(std::abs(used.angles[r]-direct.angles[r])<=angleTolerance,"different theta value");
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
    Require(used.depth==direct.depth,"different integration depth");
    const auto a=ir.Resolve(used.folder,used.depth),b=ir.Resolve(direct.folder,direct.depth);
    Close(a.ext,b.ext,"window counted twice in Cext");
    Close(a.area,b.area,"window counted twice in area");
}
static std::string FastChild(const Job& result){
    std::istringstream corrected(Read(result.folder+"/cutoff_sources.tsv"));
    int depth,sign;std::string fast;
    Require(bool(corrected>>depth>>sign>>fast)&&depth==8&&sign==1,"missing fast child");
    return fast;
}
static std::vector<std::string> Parts(const Job& result){
    std::istringstream rows(Read(FastChild(result)+"/angular_sources.tsv"));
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
// One target crosses an N/4 grid and a different N/2 grid. A second
// quarter must never be added to a row which already contains it.
static void CheckMixedPrefixes(const std::string& path,const std::string& binary,bool cv,bool stop){
    ArgPP args;RunConfig config;
    auto init=[&](Engine& e,const std::string& location){
        ConfigureUnion(e,location,binary,cv);e.depthSharing=false;
    };
    const std::vector<double> x{12.5,90,170};
    Engine e(args,config),direct(args,config);
    init(e,path+"/cached");init(direct,path+"/fresh");
    const auto quarter=e.DirectStage(512,e.seeds.data(),1,8,{0,12.5,90}).front();
    const auto half=e.DirectStage(1024,e.seeds.data(),1,8,{170,175}).front();
    std::string durable,marker;
    if(stop){
        Engine partial(args,config);init(partial,e.root);partial.WarmCache();
        durable=StopAfterSecondQuarter(partial,x);marker=Read(durable+"/complete.txt");
    }
    Engine resume(args,config);init(resume,e.root);resume.WarmCache();
    resume.dispatchThreads=direct.dispatchThreads=2;
    const auto joined=resume.DirectStage(2048,resume.seeds.data(),1,8,x).front();
    const auto reference=direct.DirectStage(2048,direct.seeds.data(),1,8,x).front();
    CompareWindow(joined,reference);
    const auto parts=Parts(joined);
    Require(parts.size()==2,"mixed growth lacks two disjoint halves");
    IntegralReader ir;
    const auto a=ir.Sampling(parts[0]),b=ir.Sampling(parts[1]);
    Require(a.count==1024&&a.offset==0&&b.count==1024&&b.offset==1024,"wrong half coverage");
    std::istringstream first(Read(parts[0]+"/angular_sources.tsv"));
    std::vector<std::string> folders;std::string folder,hash;
    while(first>>folder>>hash){
        Require(hash==FileHash(folder+"/complete.txt"),"wrong nested source receipt");
        folders.push_back(folder);
    }
    Require(folders.size()==3&&folders[0]==FastChild(quarter)&&folders[1]==FastChild(half)&&
            ir.Sampling(folders[2]).offset==512&&ir.Sampling(folders[2]).count==512,
            "mixed prefix did not reuse both grids");
    if(stop)Require(folders[2]==durable&&Read(durable+"/complete.txt")==marker,
                    "lost durable second quarter");
    if(stop){
        // Simulate exit after the half is durable but before publishing
        // the growth and the corrected parent. An indexed missing marker
        // is corruption, so drop the two uncommitted journal entries too.
        const auto fast=FastChild(joined);
        for(const auto& parent:{joined.folder,fast})
            Require(!std::remove((parent+"/complete.txt").c_str()),"remove test completion");
        DropUncommittedJournalJobs(e.root,{joined.folder,fast});
    }
    Engine check(args,config);init(check,e.root);check.WarmCache();check.forbidNativeWork=true;
    const auto repeated=check.DirectStage(2048,check.seeds.data(),1,8,x).front();
    Require(repeated.matrix==joined.matrix,"mixed native result changed after resume");
    CompareWindow(repeated,reference);
    const auto file=folders[1]+"/complete.txt";
    Atomic(file,Read(file)+"changed");
    bool rejected=false;
    try{std::set<std::string> seen;ValidateStoredJob(joined.folder,seen);}
    catch(const std::exception&){rejected=true;}
    Require(rejected,"changed half accepted in nested prefix");
    std::cout<<"mixed prefixes controls="<<cv<<" interrupted="<<stop<<" verified\n";
}
// Only paths rebuilt for the joint grid may vary on the worker command.
static void CheckSliceGuards(const std::string& path,const std::string& binary){
    ArgPP args;RunConfig config;Engine e(args,config);
    ConfigureUnion(e,path,binary,false);e.depthSharing=false;
    Job first;first.seed=17;first.depth=8;first.count=first.offset=512;first.phi=4;
    first.executionHash="test";first.weightHash=Hash("");
    first.identity="first";first.folder=path+"/jobs/hfirst";first.inputAngles={0,12.5};
    Job second=first;second.identity="second";second.folder=path+"/jobs/hsecond";
    second.inputAngles={12.5,90,170};
    const std::vector<std::string> command={"--haar-alpha","--theta-grid-file","a","--output","b",
        "--cutoff-profile","fast-trace","--sobol-offset","512"};
    for(int test=0;test<=17;++test){
        std::vector<Job> jobs{first,second};std::vector<size_t> launch{0,1};
        std::vector<std::vector<std::string>> commands{command,command};
        auto& j=jobs[1];auto& cmd=commands[1];cmd[2]="c";cmd[4]="d";
        switch(test){
        case 0: ++j.seed;break;
        case 1: ++j.depth;break;
        case 2: ++j.phi;break;
        case 3: ++j.offset;break;
        case 4: ++j.count;break;
        case 5: j.executionHash="other";break;
        case 6: j.pairedDepth=6;break;
        case 7: j.weightHash="missing";break;
        case 8: cmd[6]="balanced";break;
        case 9: cmd.push_back("--orientation-prefix-output");break;
        case 10: cmd[8]="1024";break;
        case 11: j.mirrored=true;break;
        case 12: j.assembled=true;break;
        case 13: e.depthSharing=true;break;
        case 14: e.coherent=false;break;
        case 15: case 16:
            j.inputAngles.clear();
            for(int t=1;t<=(test==15?63:62);++t)j.inputAngles.push_back(t);
            break;
        }
        const auto groups=e.PackCutoffSlices(jobs,commands,launch);
        e.depthSharing=false;e.coherent=true;
        if(test<16)Require(groups.empty()&&launch.size()==2,"incompatible workers were packed");
        else if(test==16)Require(groups.size()==1&&launch.size()==1&&jobs[0].inputAngles.size()==64,
                                "unequal widths within capacity were not packed");
        else Require(groups.size()==1&&launch.size()==1&&jobs[0].inputAngles==std::vector<double>({0,12.5,90,170}),
                     "common angle is missing or repeated");
    }
    Job b=first;b.offset=0;b.count=256;b.folder=path+"/jobs/cfirst";
    Job raw=b;raw.count=64;raw.identity="second";raw.folder=path+"/jobs/csecond";
    const auto child=[](const Job& j){
        return std::vector<std::string>{"--haar-alpha","--theta-grid-file","g","--output",j.folder+"/result",
            "--cutoff-profile","balanced","--sobol-seed",Number(j.count),Number(j.seed)};
    };
    Require(e.CanFeedBalancedWindow(b,child(b),raw,child(raw)),"compatible B_64 was rejected");
    for(int test=0;test<14;++test){
        auto k=raw;
        auto cmd=child(k);
        switch(test){
        case 0: ++k.seed;break;
        case 1: ++k.depth;break;
        case 2: ++k.offset;break;
        case 3: ++k.count;break;
        case 4: k.inputAngles[1]=17.;break;
        case 5: k.weightHash="other";break;
        case 6: k.pairedDepth=6;break;
        case 7: cmd[9]="91";break;
        case 8: cmd[6]="fast-trace";break;
        case 9: cmd[2]="different";break;
        case 10: cmd.push_back("--orientation-prefix-output");break;
        case 11: k.mirrored=true;break;
        case 12: k.executionHash="other";break;
        case 13: k.assembled=true;break;
        }
        Require(!e.CanFeedBalancedWindow(b,child(b),k,cmd),"incompatible live balanced source");
    }
}
// [512,1024) is needed by two different growths. The side outputs must
// retain their own theta grids and their own integral normalization even
// when the controller is interrupted immediately after the shared worker.
static void CheckSharedSuffix(const std::string& path,const std::string& binary,bool cv,int stop){
    ArgPP args;RunConfig config;
    const std::vector<double> a={0,12.5},b={90,170,175};
    const std::vector<double> wide={0,12.5,90,170,175};
    auto init=[&](Engine& e,const std::string& location){
        ConfigureUnion(e,location,binary,cv);
        e.depthSharing=false;
    };
    const auto root=path+"/shared";
    Engine e(args,config);init(e,root);
    e.DirectStage(512,e.seeds.data(),1,8,wide);
    e.collecting=true;
    e.DirectStage(1024,e.seeds.data(),1,8,a);
    e.DirectStage(2048,e.seeds.data(),1,8,b);
    e.collecting=false;
    Require(e.pendingJobs.size()==2,"missing concurrent refinements");
    const auto first=e.pendingJobs[0].folder,second=e.pendingJobs[1].folder;
    struct Interrupt {};
    std::string shared,marker,correction,correctionMarker;
    const auto balancedHash=Hash(e.pendingJobs[0].executionHash+" staged-balanced-child-v1");
    bool interrupted=false;
    try{
        std::vector<size_t> order=stop?std::vector<size_t>{1,0}:std::vector<size_t>{0,1};
        e.ExecutePrepared(e.pendingJobs,e.pendingCommands,order,[&](size_t){
            for(const auto& record:e.cache){
                const auto& job=record.second;
                if(job.executionHash==balancedHash&&job.count==64){
                    if(job.offset==64&&job.inputAngles==wide){
                        correction=job.folder;
                        correctionMarker=Read(correction+"/complete.txt");
                        if(stop==2)throw Interrupt{};
                    }
                    if(stop==3&&!job.offset)throw Interrupt{};
                }
                if(job.count!=512||job.offset!=512||job.inputAngles!=wide||
                   job.folder!=root+"/jobs/h"+job.identity)continue;
                shared=job.folder;marker=Read(shared+"/complete.txt");
                if(stop==1)throw Interrupt{};
            }
        });
    }catch(const Interrupt&){interrupted=true;}
    Require(interrupted==bool(stop)&&!shared.empty(),"common Sobol interval did not run as one worker");
    if(stop==1)Require(!Exists(second+"/complete.txt"),"published a fourfold parent before its final half");
    if(!stop)Require(Exists(first+"/complete.txt")&&Exists(second+"/complete.txt"),"missing completed parents");
    if(!stop||stop==2)Require(!correction.empty(),"missing common balanced window");
    if(stop==2)Require(!Exists(first+"/complete.txt"),"published before signed B_64 was available");
    Engine resumed(args,config),ref(args,config);
    init(resumed,root);resumed.WarmCache();
    init(ref,path+"/reference");ref.extendCutoffChild=false;
    if(!stop)resumed.forbidNativeWork=true;
    for(int count:{1024,2048}){
        const auto& x=count==1024?a:b;
        const auto used=resumed.DirectStage(count,resumed.seeds.data(),1,8,x).at(0);
        const auto baseline=ref.DirectStage(count,ref.seeds.data(),1,8,x).at(0);
        CompareWindow(used,baseline);
        const auto parts=Parts(used);
        Require(std::count(parts.begin(),parts.end(),shared)==1,"shared trace omitted or charged twice");
        std::istringstream signedRows(Read(used.folder+"/cutoff_sources.tsv"));
        std::vector<std::string> terms;
        int depth,sign;std::string folder;
        while(signedRows>>depth>>sign>>folder){
            Require(depth==8&&sign==((terms.size()==2||terms.size()==4)?-1:1),"changed signed recipe");
            terms.push_back(folder);
        }
        Require(terms.size()==5,"lost a correction term");
        std::istringstream origins(Read(terms[1]+"/angular_sources.tsv"));
        std::vector<std::string> windows;std::string digest;
        while(origins>>folder>>digest){
            Require(digest==FileHash(folder+"/complete.txt"),"bad balanced window signature");
            windows.push_back(folder);
        }
        Require(windows.size()==(count==1024?2u:3u)&&windows[0]==terms[4],
                "first B_64 was duplicated or lost on recovery");
        if(!correction.empty())Require(windows[1]==correction,"failed to restore shared balanced window");
    }
    Require(marker==Read(shared+"/complete.txt"),"shared native worker was rerun");
    if(!correction.empty())Require(correctionMarker==Read(correction+"/complete.txt"),"shared balanced worker was rerun");
    for(const auto& item:resumed.cache){
        const auto& j=item.second;
        if(j.count==512&&j.offset==512&&j.folder==root+"/jobs/h"+j.identity)
            Require(j.inputAngles==wide,"ran a redundant narrow interval");
    }
    std::cout<<"common interval controls="<<cv<<" interrupted="<<stop<<" verified\n";
}
// The 4096 and 8192 estimators share exactly two new suffixes. The
// unpruned correction at 8192 must not be extended to the shorter target.
static void CheckLongSharedSuffix(const std::string& path,const std::string& binary,bool cv){
    ArgPP args;RunConfig config;
    const std::vector<double> a={0,170,175},b={12.5,90},all={0,12.5,90,170,175};
    auto init=[&](Engine& e,const std::string& root){
        ConfigureUnion(e,root,binary,cv);e.depthSharing=false;e.orientationBlock=8192;
    };
    const auto root=path+"/shared";
    Engine e(args,config);init(e,root);
    for(int n:{512,1024,2048})e.DirectStage(n,e.seeds.data(),1,8,all);
    e.collecting=true;
    e.DirectStage(4096,e.seeds.data(),1,8,a);
    e.DirectStage(8192,e.seeds.data(),1,8,b);
    e.collecting=false;
    Require(e.pendingJobs.size()==2,"missing long concurrent refinements");
    const auto h=e.ExecutionHash();
    const auto f=Hash(h+" staged-fast-child-v1"),balanced=Hash(h+" staged-balanced-child-v1");
    const auto off=Hash(h+" off-child-v1");
    e.ExecutePrepared(e.pendingJobs,e.pendingCommands,{1,0},[](size_t){});
    Engine resumed(args,config),ref(args,config);
    init(resumed,root);resumed.WarmCache();resumed.forbidNativeWork=true;
    init(ref,path+"/reference");ref.extendCutoffChild=false;
    size_t fast=0,medium=0,unpruned=0;
    for(const auto& item:resumed.cache){
        const auto& job=item.second;
        if(job.folder!=root+"/jobs/h"+job.identity||job.count!=job.offset)continue;
        if(job.executionHash==f&&job.count==2048){
            Require(job.inputAngles==all,"fast suffix split");++fast;
        }
        if(job.executionHash==balanced&&job.count==256){
            Require(job.inputAngles==all,"balanced suffix split");++medium;
        }
        if(job.executionHash==off&&job.count==64){
            Require(job.inputAngles==b,"off suffix widened");++unpruned;
        }
    }
    Require(fast==1&&medium==1&&unpruned==1,"wrong multiplicity of native suffixes");
    for(int n:{4096,8192}){
        const auto& grid=n==4096?a:b;
        const auto job=resumed.DirectStage(n,resumed.seeds.data(),1,8,grid).at(0);
        CompareWindow(job,ref.DirectStage(n,ref.seeds.data(),1,8,grid).at(0));
    }
    std::cout<<"common 2048 and 256 suffixes controls="<<cv<<" verified\n";
}
// With one missing angle the native grid contains a second, already
// complete direction. Its full F_N is not an F_(N/2) prefix.
static void CheckCompleteAnchor(const std::string& path,const std::string& binary,bool cv,bool stop){
    ArgPP args;RunConfig config;
    const std::string root=path+"/cache";
    const std::vector<double> rows={0,170};
    auto init=[&](Engine& e,const std::string& folder){
        ConfigureUnion(e,folder,binary,cv);e.depthSharing=false;
    };
    Engine e(args,config);init(e,root);
    e.DirectStage(512,e.seeds.data(),1,8,{90,170,175});
    e.DirectStage(1024,e.seeds.data(),1,8,{0,12.5});
    e.collecting=true;e.DirectStage(1024,e.seeds.data(),1,8,rows);e.collecting=false;
    Require(e.pendingJobs.size()==1,"missing singleton transaction");
    const auto parent=e.pendingJobs.front().folder;
    std::string suffix,marker;
    struct Interrupt {};
    bool interrupted=false;
    try{
        e.ExecutePrepared(e.pendingJobs,e.pendingCommands,{0},[&](size_t){
            for(const auto& record:e.cache){
                const auto& job=record.second;
                if(job.count!=512||job.offset!=512||job.inputAngles!=rows||
                   job.folder!=root+"/jobs/h"+job.identity)continue;
                suffix=job.folder;marker=Read(suffix+"/complete.txt");
                if(stop)throw Interrupt{};
            }
        });
    }catch(const Interrupt&){interrupted=true;}
    Require(interrupted==stop&&!suffix.empty(),"complete anchor prevented use of the other half");
    if(stop)Require(!Exists(parent+"/complete.txt"),"published before suffix assembly");
    Engine resumed(args,config),direct(args,config);
    init(resumed,root);resumed.WarmCache();init(direct,path+"/reference");
    if(!stop)resumed.forbidNativeWork=true;
    const auto mixed=resumed.DirectStage(1024,resumed.seeds.data(),1,8,rows).at(0);
    const auto fresh=direct.DirectStage(1024,direct.seeds.data(),1,8,rows).at(0);
    CompareWindow(mixed,fresh);
    const auto parts=Parts(mixed);
    Require(parts.size()==3&&parts.back()==suffix&&marker==Read(suffix+"/complete.txt"),
        "lost or reran the singleton suffix");
    const auto& half=*resumed.folderIndex.at(parts[0]);
    const auto& whole=*resumed.folderIndex.at(parts[1]);
    Require(half.count==512&&!half.offset&&whole.count==1024&&!whole.offset,
        "incorrect whole and half windows");
    const auto& tail=*resumed.folderIndex.at(parts.back());
    const auto& fast=*resumed.folderIndex.at(FastChild(mixed));
    Require(std::abs(fast.seconds-(half.seconds+tail.seconds))<=1e-10*std::max(1.,fast.seconds),
        "complete anchor charged again as a half");
    auto stored=Read(parts[1]+"/complete.txt");
    Atomic(parts[1]+"/complete.txt",stored+"altered");
    bool rejected=false;
    try{std::set<std::string> seen;ValidateStoredJob(mixed.folder,seen);}
    catch(const std::exception&){rejected=true;}
    Require(rejected,"corrupt anchor accepted");
    std::cout<<"cached anchor controls="<<cv<<" interrupted="<<stop<<" verified\n";
}
static void CheckPhiSubrule(const std::string& path,const std::string& binary,bool cv,bool pack){
    ArgPP args;RunConfig config;
    auto init=[&](Engine& e,const std::string& r){
        ConfigureUnion(e,r,binary,cv);e.depthSharing=false;e.phi=32;e.maxPhi=64;
        e.workerPolicy="persistent";e.packJobs=pack;
    };
    const std::string common=path+"/shared";
    Engine direct(args,config);init(direct,path+"/direct");
    unsigned seeds[8];for(int i=0;i<8;++i)seeds[i]=1758000000+17*i;
    const std::vector<double> x={0,170,175};
    auto compare=[&](const std::vector<Job>& u,const std::vector<Job>& v){
        Require(u.size()==8&&v.size()==8,"wrong subrule sample count");
        for(size_t i=0;i<u.size();++i){
            Require(u[i].angles==v[i].angles&&u[i].phi==v[i].phi&&u[i].seed==v[i].seed,
                    "wrong subrule sampling");
            Require(u[i].rowRefinement==v[i].rowRefinement,"wrong subrule error bound");
            for(size_t t=0;t<x.size();++t){
                for(int k=0;k<16;++k)Close(u[i].matrix[t][k],v[i].matrix[t][k],"subrule matrix");
                if(cv)for(int k=0;k<5;++k)Close(u[i].controls[t][k],v[i].controls[t][k],"subrule controls");
            }
        }
    };
    const auto coarse=direct.DirectStage(256,seeds,8,8,x);
    {
        Engine fresh(args,config);init(fresh,common);
        compare(PairedPilotAzimuth(fresh,seeds,8,x),coarse);
        Require(fresh.phi==32&&fresh.base==direct.base,"leaked pilot options");
    }
    Engine resumed(args,config);init(resumed,common);resumed.WarmCache();resumed.forbidNativeWork=true;
    const auto shared=PairedPilotAzimuth(resumed,seeds,8,x);
    compare(shared,coarse);
    resumed.phi=direct.phi=64;
    const auto fine=PairedPilotAzimuth(resumed,seeds,8,x);
    compare(fine,direct.DirectStage(256,seeds,8,8,x));
    Require(resumed.cache.size()==8&&resumed.phi==64&&resumed.base==direct.base,"duplicate subrule jobs");
    if(!pack){
        Atomic(shared[0].data,Read(shared[0].data)+"altered");
        bool rejected=false;
        try{std::set<std::string> seen;ValidateStoredJob(fine[0].folder,seen);}
        catch(const std::exception&){rejected=true;}
        Require(rejected,"subrule corruption accepted");
    }
    std::cout<<"cached phi 32/64 controls="<<cv<<" packed="<<pack<<" verified\n";
}
// A production prefix is already durable on only part of the scramble
// set. Explicitly enable the native work queue for the real CPU optics
// worker to check the source graph, frozen weights and warm restore.
static void CheckSeedGrids(const std::string& path,const std::string& binary,bool cv){
    ArgPP args;RunConfig config;config.useGpu=false;
    const auto init=[&](Engine& e,const std::string& folder){
        ConfigureUnion(e,folder,binary,cv);
        e.nonconvexGeometry=e.local=e.incremental=e.angularCache=true;e.kernel.pipeline=false;
        e.depthSharing=false;e.orientationBlock=2048;e.target=12;e.workQueuePolicy="on";
        WriteGrid(e.root+"/requested_theta.csv",e.theta);
    };
    const auto root=path+"/seeds";
    Engine begin(args,config);init(begin,root);
    const std::vector<double> saved={0,90,175},missing={12.5,170,180};
    Require(begin.CanUseSeedGrids(1024,0,8,0,begin.seeds.data()),"seed grids disabled");
    const auto first=begin.DirectStage(1024,begin.seeds.data(),5,8,saved);
    const std::vector<double> extra={12.5,170},withMate={12.5,180};
    const auto second=begin.DirectStage(1024,begin.seeds.data()+4,1,8,extra);
    // Retain a parent folder from a dispatch interrupted before the
    // native worker's completion marker. Recovery must keep its grid.
    begin.collecting=true;
    begin.DirectStage(1024,begin.seeds.data(),1,8,begin.theta);
    Require(begin.pendingJobs.size()==1,"missing interrupted parent");
    const auto parent=begin.pendingJobs[0].folder;
    Engine e(args,config);init(e,root);e.WarmCache();
    e.Prefetch({{1024,0,8,0,e.theta}},e.seeds.data());
    Require(Exists(parent+"/complete.txt"),"interrupted original request displaced");
    for(size_t i=0;i<8;++i){
        size_t active=0;
        for(const auto& item:e.SamplingCandidates(1024,e.seeds[i],8,0)){
            const auto& job=*item.second;
            if(!e.SameSampling(job,1024,e.seeds[i],8,0)||job.inputAngles==saved||
               (i==4&&job.inputAngles==extra))continue;
            Require(job.inputAngles==(i==4?withMate:(i>0&&i<5?missing:e.theta)),
                    "repeated rows or changed an original request");
            ++active;
        }
        Require(active==1,"unexpected number of native root requests");
    }
    Engine resume(args,config),ref(args,config);init(resume,root);resume.WarmCache();
    resume.forbidNativeWork=true;
    resume.Prefetch({{1024,0,8,0,resume.theta}},resume.seeds.data());
    const auto merged=resume.Stage(1024,resume.seeds.data(),8,8,resume.theta);
    init(ref,path+"/reference");
    const auto direct=ref.DirectStage(1024,ref.seeds.data(),8,8,ref.theta);
    for(size_t i=0;i<8;++i)CompareWindow(merged[i],direct[i]);
    Require(Exists(first.front().folder+"/complete.txt")&&Exists(second.front().folder+"/complete.txt"),
            "saved source removed");
    std::cout<<"cached seed subsets controls="<<cv<<" verified\n";
}
// Save the first half of a wide, unpruned initial run. Recovery and the
// final prefix comparison must use it without changing early decisions.
static void CheckWideRecovery(const std::string& root,const std::string& binary){
    ArgPP args;RegisterCliOptions(args);RunConfig config;config.useGpu=false;
    Directory(root);
    const auto flag=root+"/yield_after_checkpoint";
    // Interrupt every range in turn. The final restart may only assemble,
    // even if the worker scheduler had already submitted the next range.
    for(unsigned completed=0;completed<=4;++completed){
        Engine e(args,config);
        ConfigureUnion(e,root,binary,true);
        e.nonconvexGeometry=e.local=e.incremental=e.angularCache=true;
        e.kernel.pipeline=false;e.depthSharing=false;e.executionPhase="evaluating";
        e.hostBudgetMb=2048;e.orientationBlock=2048;e.analyticMeanThreads=1;
        e.workerPolicy="persistent";e.memoryMode=true;e.checkpointInterval=3600;
        e.memoryStore.reset(new FullAutoMemoryStore::Store(root,8*1024*1024,root));
        if(completed)Require(e.memoryStore->Restore(root+"/fullauto_checkpoint.bin")==e.signature+"\n",
                             "wide level recovery identity changed");
        e.memoryScope.reset(new FullAutoMemoryStore::Scope(*e.memoryStore));
        Directory(root);Directory(root+"/jobs");
        e.theta.clear();for(int k=0;k<=64;++k)e.theta.push_back(180.*k/64);
        WriteGrid(root+"/requested_theta.csv",e.theta);WriteGrid(e.MeanReferenceGrid(),e.theta);
        if(completed)e.WarmCache();
        Require(e.cache.size()==completed,"incomplete range counted or completed range lost");
        e.collecting=true;e.DirectStage(256,e.seeds.data(),1,14,e.theta);e.collecting=false;
        if(!e.LevelHalfEnabled(14))return;
        const auto level=e.pendingJobs.at(0);const auto command=e.pendingCommands.at(0);
        if(completed<4){
            std::ofstream(flag)<<"yield\n";bool stopped=false;
            try{e.ExecuteWideLevel(level,command);}
            catch(const CheckpointYield&){stopped=true;}
            Require(::unlink(flag.c_str())==0&&stopped&&e.nativeCommitted==1&&e.nativeSubmitted==1,
                    "did not yield at one native window");
        }else{
            e.forbidNativeWork=true;
            const auto joined=e.ExecuteWideLevel(level,command);
            e.UseLevelHalves(128,14,e.theta);
            Require(e.cache.size()==8&&joined.count==256&&e.nativeSubmitted==0,
                    "wide level re-executed after four saved ranges");
            IntegralReader reader;
            Require(reader.Resolve(joined.folder,14).area>0,"restored integral not available");
        }
    }
    std::cout<<"PASS: four consecutive checkpoint restores without repeated orientations\n";
}
static void CheckWideLevel(const std::string& path,const std::string& binary,bool cv){
    ArgPP args;RunConfig config;config.useGpu=false;
    const auto init=[&](Engine& e,const std::string& folder){
        ConfigureUnion(e,folder,binary,cv);
        e.nonconvexGeometry=e.local=e.incremental=e.angularCache=true;
        e.kernel.pipeline=false;e.depthSharing=false;e.executionPhase="evaluating";
        e.hostBudgetMb=2048;e.orientationBlock=2048;
        e.theta.clear();for(int k=0;k<=64;++k)e.theta.push_back(180.*k/64);
        WriteGrid(e.root+"/requested_theta.csv",e.theta);
        if(cv)WriteGrid(e.MeanReferenceGrid(),e.theta);
    };
    const std::string root=path+"/shared";
    Engine begin(args,config);init(begin,root);
    const int depth=14;
    if(!begin.LevelHalfEnabled(depth))return;
    begin.collecting=true;
    begin.DirectStage(256,begin.seeds.data(),1,depth,begin.theta);
    begin.collecting=false;
    const auto level=begin.pendingJobs.at(0);
    const auto command=begin.pendingCommands.at(0);
    auto wide=level;wide.phi=begin.phi=32;wide.inputAngles.resize(1024);
    begin.workerPolicy="persistent";
    Require(begin.WideLevelRequest(wide,command),"wide checkpoint window rejected");
    auto bad=command;bad.push_back("--sobol-offset");bad.push_back("64");
    Require(!begin.WideLevelRequest(wide,bad),"shifted wide level admitted");
    bad=command;*std::next(std::find(bad.begin(),bad.end(),"--cutoff-profile"))="fast";
    Require(!begin.WideLevelRequest(wide,bad),"pruned wide level admitted");
    wide.inputAngles.resize(1023);
    Require(!begin.WideLevelRequest(wide,command),"small grid split into checkpoint windows");
    begin.phi=level.phi;begin.workerPolicy="process";
    // Keep the physical test affordable by using the same execution path
    // on 65 angles. Stop after three real workers, then reopen the index.
    std::vector<Job> parts;
    std::vector<std::vector<std::string>> cmds;
    for(int q=0;q<3;++q){
        parts.push_back(begin.WidePart(level,64,q*64));
        Directory(parts.back().folder);
        cmds.push_back(begin.WidePartCommand(parts.back(),command));
    }
    begin.ExecutePrepared(parts,cmds,{0,1,2});
    Engine resume(args,config);init(resume,root);resume.WarmCache();
    Require(resume.cache.size()==3,"missing raw windows on recovery");
    for(const auto& part:parts)Require(!resume.SameSampling(part,64,level.seed,depth,part.offset),"raw window leaked");
    const auto result=resume.ExecuteWideLevel(level,command);
    Require(resume.cache.size()==7&&result.assembled,"missing unpruned level");
    Engine direct(args,config);init(direct,path+"/reference");direct.productivePadding=false;
    const auto ref=direct.DirectStage(256,direct.seeds.data(),1,depth,direct.theta);
    // The raw worker prints theta after a degrees/radians round trip.
    // The assembled job prints the original input grid.
    CompareWindow(result,ref.front(),1e-12);
    const auto half=direct.DirectStage(128,direct.seeds.data(),1,depth,direct.theta);
    Engine warm(args,config);init(warm,root);warm.WarmCache();warm.forbidNativeWork=true;
    const auto replay=warm.DirectStage(256,warm.seeds.data(),1,depth,warm.theta);
    CompareWindow(replay.front(),ref.front(),1e-12);
    Require(warm.cache.size()==7,"premature half-level publication");
    warm.UseLevelHalves(128,depth,warm.theta);
    Require(warm.cache.size()==8,"missing half-level promotion");
    const auto used=warm.Stage(128,warm.seeds.data(),1,depth,warm.theta);
    CompareWindow(used.front(),half.front(),1e-12);
    const auto& left=warm.cache.at(warm.WidePart(level,128,0).identity);
    auto right=warm.Materialize(warm.cache.at(warm.WidePart(level,128,128).identity));
    auto corrupted=right;corrupted.weightHash="changed";
    bool rejected=false;
    try{warm.WideLevelSourceHash(level,{level,{{&left}},command,0},&corrupted,nullptr);}
    catch(const std::exception&){rejected=true;}
    Require(rejected,"changed control weights promoted into a production level");
    Job off=warm.WidePart(level,64,0);off.identity="other";off.folder=root+"/jobs/cother";
    const auto exact=warm.CutoffWindowSource(off,64,warm.WidePartCommand(off,command));
    Require(exact&&exact.parts.front()->identity==parts.front().identity,"first quarter unavailable to subsequent off leg");
    std::cout<<"PASS: checkpoint windows, half promotion, unpruned correction and integrals cv="<<cv<<'\n';
}
static void CheckLevelHalf(const std::string& path,const std::string& binary,bool cv,bool pack){
    ArgPP args;RunConfig config;config.useGpu=false;
    const auto init=[&](Engine& e,const std::string& folder){
        ConfigureUnion(e,folder,binary,cv);
        e.nonconvexGeometry=e.local=e.incremental=e.angularCache=true;e.kernel.pipeline=false;
        e.depthSharing=false;e.orientationBlock=2048;e.target=12;e.workQueuePolicy="on";
        e.executionPhase="evaluating";e.hostBudgetMb=2048;e.packJobs=pack;
        e.theta.clear();for(int k=0;k<=64;++k)e.theta.push_back(180.*k/64);
        WriteGrid(e.root+"/requested_theta.csv",e.theta);
        if(cv)WriteGrid(e.MeanReferenceGrid(),e.theta);
    };
    const auto root=path+"/shared";
    Engine begin(args,config),direct(args,config);init(begin,root);init(direct,path+"/reference");
    direct.productivePadding=false;
#ifdef MBS_GPU_FP32
    for(int depth:{6,9,13,15,17,19,20,22})
        Require(!begin.LevelHalfEnabled(depth),"unverified float depth enabled");
#if !defined(MBS_GPU_PHASE_DS) || !defined(MBS_GPU_BUILD_ARCH) || MBS_GPU_BUILD_ARCH!=86
    for(int depth:{8,10,12,14,16,18})
        Require(!begin.LevelHalfEnabled(depth),"unverified float profile enabled");
    return;
#endif
#endif
    for(int depth:{8,10,12,14,16,18})
        Require(begin.LevelHalfEnabled(depth)&&!direct.LevelHalfEnabled(depth),"wrong level half selection");
    const int depth=cv?(pack?18:16):(pack?14:8);
    Job candidate;begin.SetSampling(candidate,256,begin.seeds[0],depth,begin.theta,false);
    candidate.identity="sample";candidate.folder=root+"/jobs/jsample";
    Require(begin.SaveLevelHalf(candidate,begin.base),"eligible parent rejected");
    auto other=begin.base;other.back()="fast";
    Require(!begin.SaveLevelHalf(candidate,other),"pruned parent accepted");
    candidate.offset=256;Require(!begin.SaveLevelHalf(candidate,begin.base),"shifted parent accepted");
    candidate.offset=0;candidate.inputAngles.resize(63);
    Require(!begin.SaveLevelHalf(candidate,begin.base),"small parent accepted");
    candidate.inputAngles.resize(65536);candidate.phi=64;
    Require(!begin.SaveLevelHalf(candidate,begin.base),"oversized side matrix accepted");
    const auto full=begin.DirectStage(256,begin.seeds.data(),8,depth,begin.theta);
    const auto ref=direct.DirectStage(256,direct.seeds.data(),8,depth,direct.theta);
    const auto half=direct.DirectStage(128,direct.seeds.data(),8,depth,direct.theta);
    for(size_t i=0;i<8;++i){
        CompareWindow(full[i],ref[i]);
        Require(Exists(full[i].folder+"/result/result_prefix128.dat")&&
                !Exists(ref[i].folder+"/result/result_prefix128.dat"),"wrong side output");
    }
    Engine resume(args,config);init(resume,root);resume.WarmCache();resume.forbidNativeWork=true;
    std::vector<size_t> ids;for(size_t k=0;k<resume.theta.size();++k)ids.push_back(k);
    AdaptiveState state;state.coarse.assign(ids.size(),false);
    state.counts={std::vector<int>(ids.size(),256)};
    const auto stage=EvaluateBudget(resume,{depth},state.counts,ids,resume.seeds.data(),false);
    CheckLevelPrefixes(resume,{depth},state,stage,ids,false);
    Require(resume.cache.size()==8,"premature use of a saved level half");
    const auto checked=CheckLevelPrefixes(resume,{depth},state,stage,ids,true);
    Require(resume.cache.size()==16&&!checked.sources.empty(),"missing level half");
    const auto merged=resume.Stage(128,resume.seeds.data(),8,depth,resume.theta);
    for(size_t i=0;i<8;++i)CompareWindow(merged[i],half[i]);
    Engine warm(args,config);init(warm,root);warm.WarmCache();warm.forbidNativeWork=true;
    const auto again=warm.Stage(128,warm.seeds.data(),8,depth,warm.theta);
    for(size_t i=0;i<8;++i)CompareWindow(again[i],half[i]);
    if(!pack){
        Atomic(full[0].folder+"/result/result_prefix128.dat","damaged\n");
        bool rejected=false;
        try{std::set<std::string> seen;ValidateStoredJob(merged[0].folder,seen);}
        catch(const std::exception&){rejected=true;}
        Require(rejected,"changed level prefix accepted");
    }
    std::cout<<"cached level halves controls="<<cv<<" packed="<<pack<<" depth="<<depth<<" verified\n";
}
// A singleton in the final prefix check should not force tracing unrelated
// directions from zero. Exercise native files, restoration and fitted controls.
static void CheckPrefixCompanion(const std::string& path,const std::string& binary,bool cv){
    ArgPP args;RunConfig config;config.useGpu=false;
    const auto init=[&](Engine& e,const std::string& folder){
        ConfigureUnion(e,folder,binary,cv);
        e.nonconvexGeometry=e.local=e.incremental=e.angularCache=e.extendCutoffChild=true;
        e.depthSharing=false;e.orientationBlock=8192;e.target=12;e.workQueuePolicy="on";
        e.executionPhase="level_prefix_validation";e.theta={0,170,170.25,180};
        WriteGrid(e.root+"/requested_theta.csv",e.theta);
        if(cv)WriteGrid(e.MeanReferenceGrid(),e.theta);
    };
    const std::string root=path+"/shared";
    Engine begin(args,config);init(begin,root);
    const std::vector<double> pair={170,170.25};
    const auto choose=[](Engine& e){return StagedPrefixCompanion(e,8192,8,170.25,0,e.seeds.data());};
    begin.DirectStage(4096,begin.seeds.data(),7,8,pair);
    Require(choose(begin)==0,"missing scramble permitted");
    begin.DirectStage(4096,begin.seeds.data()+7,1,8,pair);
    Require(choose(begin)==170,"common prefix not found");
    begin.executionPhase="evaluating";Require(choose(begin)==0,"production grid changed");
    begin.executionPhase="level_prefix_validation";
    begin.phi*=2;Require(choose(begin)==0,"phi mismatch");begin.phi/=2;
    Require(StagedPrefixCompanion(begin,8192,8,170.25,0,training)==0,"training seed changed");
    begin.DirectStage(8192,begin.seeds.data(),1,8,pair);
    Engine e(args,config);init(e,root);e.WarmCache();
    Require(choose(e)==170,"partly committed companion changed");
    Budgets counts(1,std::vector<int>(e.theta.size(),8192));
    const auto actual=EvaluateBudget(e,{8},counts,{2},e.seeds.data());
    Engine ref(args,config);init(ref,path+"/reference");ref.productivePadding=false;
    const auto direct=ref.DirectStage(8192,ref.seeds.data(),8,8,{0,170.25});
    Engine resume(args,config);init(resume,root);resume.WarmCache();resume.forbidNativeWork=true;
    const auto restored=EvaluateBudget(resume,{8},counts,{2},resume.seeds.data(),false);
    for(size_t s=0;s<8;++s){
        bool suffix=false;
        for(const auto& item:e.SamplingCandidates(4096,e.seeds[s],8,4096))
            if(item.second->inputAngles==pair)suffix=true;
        Require(suffix,"singleton worker repeated the full trace");
        Require(actual.levels[0][s].size()==1,"padding promoted into result");
        for(int k=0;k<16;++k){
            const auto v=actual.levels[0][s][0][k];
            Close(v,direct[s].matrix[1][k],"singleton Mueller differs");
            Close(v,restored.levels[0][s][0][k],"singleton changed on recovery");
        }
    }
    std::cout<<"staged singleton controls="<<cv<<" verified\n";
}
int main(int argc,char** argv){
    try{
        if(argc==4&&std::string(argv[1])=="--shared-balanced"){
            for(bool cv:{false,true})for(int stop:{0,1,2,3})
                CheckSharedSuffix(std::string(argv[2])+"/"+Number(cv)+Number(stop),argv[3],cv,stop);
            for(bool cv:{false,true})
                CheckLongSharedSuffix(std::string(argv[2])+"/long"+Number(cv),argv[3],cv);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--mixed-prefixes"){
            for(bool cv:{false,true})for(bool stop:{false,true})
                CheckMixedPrefixes(std::string(argv[2])+"/"+Number(cv)+Number(stop),argv[3],cv,stop);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--prefix-companion"){
            for(bool cv:{false,true})CheckPrefixCompanion(std::string(argv[2])+"/"+Number(cv),argv[3],cv);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--level-half"){
            for(bool cv:{false,true})for(bool pack:{false,true})
                CheckLevelHalf(std::string(argv[2])+"/"+Number(cv)+Number(pack),argv[3],cv,pack);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--wide-level"){
            for(bool cv:{false,true})CheckWideLevel(std::string(argv[2])+"/"+Number(cv),argv[3],cv);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--wide-recovery"){
            CheckWideRecovery(argv[2],argv[3]);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--seed-grids"){
            for(bool cv:{false,true})CheckSeedGrids(std::string(argv[2])+"/"+Number(cv),argv[3],cv);
            return 0;
        }
        if(argc==4&&std::string(argv[1])=="--phi-pair"){
            for(bool cv:{false,true})for(bool pack:{false,true})
                CheckPhiSubrule(std::string(argv[2])+"/"+Number(cv)+Number(pack),argv[3],cv,pack);
            return 0;
        }
        Require(argc==3,"OUTPUT BINARY");
        CheckWindowReceipt(std::string(argv[1])+"/receipts");
        for(bool cv:{false,true})
            CheckMixedPrefixes(std::string(argv[1])+"/mixed"+Number(cv),argv[2],cv,true);
        CheckPrefixCompanion(std::string(argv[1])+"/companion",argv[2],true);
        CheckWideRecovery(std::string(argv[1])+"/wide-recovery",argv[2]);
        CheckSliceGuards(std::string(argv[1])+"/guards",argv[2]);
        for(bool cv:{false,true}){
            CheckLevelHalf(std::string(argv[1])+"/halves"+Number(cv),argv[2],cv,cv);
            CheckWideLevel(std::string(argv[1])+"/wide"+Number(cv),argv[2],cv);
        }
        for(bool cv:{false,true})
            CheckSeedGrids(std::string(argv[1])+"/seeds"+Number(cv),argv[2],cv);
        for(bool cv:{false,true})for(int stop:{0,1,2,3})
            CheckSharedSuffix(std::string(argv[1])+"/common"+Number(cv)+Number(stop),argv[2],cv,stop);
        for(bool cv:{false,true})
            CheckLongSharedSuffix(std::string(argv[1])+"/long"+Number(cv),argv[2],cv);
        for(bool cv:{false,true})for(bool stop:{false,true})
            CheckCompleteAnchor(std::string(argv[1])+"/anchor"+Number(cv)+Number(stop),argv[2],cv,stop);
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

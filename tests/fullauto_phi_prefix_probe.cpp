#define main old_lazy_main
#include "fullauto_lazy_restore_probe.cpp"
#undef main

static void Compare(const Job& split,const Job& direct){
    Require(split.count==direct.count&&split.offset==0&&split.seed==direct.seed
        &&split.depth==direct.depth&&split.phi==direct.phi&&split.matrix.size()==direct.matrix.size(),
        "pilot lost its sample or angular layout");
    for(size_t r=0;r<direct.matrix.size();++r){
        const double scale=std::max(1.e-25,std::abs(direct.matrix[r][0]));
        for(size_t j=0;j<16;++j){
            Require(std::abs(split.matrix[r][j]-direct.matrix[r][j])<1.e-9*scale,
                "split pilot disagrees with a full Mueller element");
            Require(std::abs(split.matrix[r][j]/split.matrix[r][0]-direct.matrix[r][j]/direct.matrix[r][0])<1.e-9,
                "split pilot disagrees with a full Mueller ratio");
        }
        if(direct.hasControls)for(size_t j=0;j<5;++j)
            Require(std::abs(split.controls[r][j]-direct.controls[r][j])<1.e-9*scale,
                "split pilot disagrees with a facet or shadow observation");
    }
}

// Exercise all four sample sizes with distinguishable exact, dyadic values.
// In particular, averaging four means at once would give the wrong answer.
static void DyadicFixture(){
    ArgPP args;RegisterCliOptions(args);
    const char* argv[]={"probe","--rosette-joined"};
    args.Parse(2,argv);
    RunConfig config;Engine e(args,config);
    e.base={"--cutoff-profile","off"};e.memoryMode=e.controls=e.sharedMeans=true;
    e.workerPolicy="persistent";e.phi=4;e.theta={151.,170.};
    e.seeds.assign(production,production+8);
    Engine::PhiPilotParts parts;
    for(int offset:{0,512,1024,2048}){
        if(offset)Require(e.ExtendPhiPilot(parts,training,2*offset,14,e.theta),"cannot extend dyadic pilot");
        std::array<std::string,8> ids;
        for(size_t s=0;s<8;++s){
            Job j;e.SetSampling(j,std::max(offset,512),training[s],14,e.theta,false);
            j.angles=e.theta;j.offset=offset;j.weightHash=Hash("");
            j.identity=ids[s]=Number(offset)+"_"+Number(s);j.folder="fixture/"+j.identity;
            j.seconds=3.;j.controlSetup=1.;
            j.matrix.resize(2);j.controls.resize(2);
            j.rowRefinement={.001,offset/4096.};j.controlRefinement=*std::max_element(j.rowRefinement.begin(),j.rowRefinement.end());
            for(size_t r=0;r<2;++r){
                j.matrix[r].fill(offset+16*s+r);
                j.controls[r].fill(offset+32*s+r);
            }
            e.CacheJob(j);
        }
        parts.push_back(ids);
    }
    Require(e.MatchPhiParts(parts,training,4,4096,14,e.theta,true)
        &&!e.ExtendPhiPilot(parts,training,8192,14,e.theta),"invalid extension limit");
    for(size_t s=0;s<8;++s){
        const auto j=e.JoinPhiPilot(parts,s);
        // 0/8 + 512/8 + 1024/4 + 2048/2 = 1344
        Require(j.count==4096&&j.seconds==9.&&j.controlSetup==1.&&j.controlRefinement==.5
            &&j.rowRefinement==std::vector<double>({.001,.5})&&j.identity.empty(),"wrong time or control bounds");
        for(size_t r=0;r<2;++r){
            for(double x:j.matrix[r])Require(x==1344+16*s+r,"wrong dyadic matrix weight");
            for(double x:j.controls[r])Require(x==1344+32*s+r,"wrong dyadic control weight");
        }
    }
    auto& j=e.cache.at(parts[2][4]);j.weightHash=Hash("different");
    Require(!e.MatchPhiParts(parts,training,4,4096,14,e.theta,true),"accepted weighted sampling");
    j.weightHash=Hash("");j.pairedDepth=12;
    Require(!e.MatchPhiParts(parts,training,4,4096,14,e.theta,true),"accepted paired depth");
}

static void Run(const std::string& root,const std::string& worker){
    ArgPP args;RegisterCliOptions(args);
    const char* argv[]={"probe","--rosette-joined"};
    args.Parse(2,argv);
    RunConfig config;Engine e(args,config);
    SetupMemory(e,root,worker,true);
    e.base={"--method","po","--backend","cpu","--particle","3","0.2","0.4","--rosette-joined",
            "--ri","1.3194","0","--wavelength-um",".400","--symmetry","2","2","--cutoff-profile","off"};
    e.memoryMode=true;
    e.memoryStore.reset(new FullAutoMemoryStore::Store(e.root,8*1024*1024,e.root));
    e.memoryScope.reset(new FullAutoMemoryStore::Scope(*e.memoryStore));
    e.theta={0.,32.,171.,180.};e.pilot=512;e.eps=.04;e.controlPolicy="auto";
    WriteGrid(e.MeanReferenceGrid(),e.theta);
    Engine::PhiPilotParts parts;
    auto first=e.PhiPilotStage(parts,512,validation,6,e.theta);
    Require(parts.size()==1&&e.nativeSubmitted==8,"initial pilot request changed");
    auto mayGrow=[&](){return e.ExtendPhiPilot(parts,validation,1024,6,e.theta);};
    Require(mayGrow(),"ordinary rosette phi growth unavailable");
    Require(!e.ExtendPhiPilot(parts,training,1024,6,e.theta)
        &&!e.ExtendPhiPilot(parts,production,1024,6,e.theta)
        &&!e.ExtendPhiPilot(parts,validation,1024,8,e.theta)
        &&!e.ExtendPhiPilot(parts,validation,2048,6,e.theta)
        &&!e.ExtendPhiPilot(parts,validation,1024,6,{0.,32.,172.,180.}),"mixed pilot recipe");
    e.incremental=false;Require(!mayGrow(),"ignored explicit opt out");e.incremental=true;
    e.phi=2;Require(!mayGrow(),"changed phi");e.phi=1;
    e.mirror=true;Require(!mayGrow(),"changed mirror");e.mirror=false;
    e.controls=false;Require(!mayGrow(),"changed controls");e.controls=true;
    e.phiCutoffPilot=true;Require(!mayGrow(),"corrected cutoff prefix reused");e.phiCutoffPilot=false;
    e.seeds[5]=validation[5];Require(!mayGrow(),"production scramble reused");e.seeds[5]=production[5];
    auto blend=e.PhiPilotStage(parts,1024,validation,6,e.theta);
    Require(parts.size()==2&&e.nativeSubmitted==16&&e.cache.size()==16,
            "synthesized samples entered the production cache");
    for(size_t s=0;s<8;++s){
        const auto& j=e.cache.at(parts[1][s]);
        Require(j.offset==512&&j.count==512&&j.seed==validation[s]&&blend[s].identity.empty(),
                "second half did not preserve the scramble");
    }
    const auto two=parts;
    Require(e.ExtendPhiPilot(parts,validation,2048,6,e.theta),"third interval rejected");
    auto broken=two;broken[1][0]=broken[0][0];
    Require(!e.ExtendPhiPilot(broken,validation,2048,6,e.theta),"duplicate interval accepted");
    broken=two;broken[1][3]=broken[1][4];
    Require(!e.ExtendPhiPilot(broken,validation,2048,6,e.theta),"foreign scramble accepted");
    broken=two;broken[1][3]="missing";
    Require(!e.ExtendPhiPilot(broken,validation,2048,6,e.theta),"partial interval accepted");
    Engine::PhiPilotParts replay;
    e.PhiPilotStage(replay,512,validation,6,e.theta);
    const auto recovered=e.PhiPilotStage(replay,1024,validation,6,e.theta);
    Require(e.nativeSubmitted==16&&replay==two,"cached range replay scheduled work");
    e.RememberRawPhi(parts,1024,6,e.theta);
    const auto direct=e.DirectStage(1024,validation,1,6,e.theta,false);
    Compare(blend.front(),direct.front());Compare(recovered.front(),direct.front());
    replay.resize(1);
    Require(!e.ExtendPhiPilot(replay,validation,1024,6,e.theta),"existing native receipt bypassed");
    e.controls=false;
    const auto* src=e.FindRawPhi(1,1024,6,e.theta);
    Require(src&&src->parts==two,"plain PO cannot recover all signed sample observations");
    double sec=0;
    const auto raw=e.CheckedRawPhi(*src,1024,6,e.theta,sec);
    Require(raw.size()==8&&sec>0&&e.nativeSubmitted==19,"two-seed direct validation lost");
    for(size_t s=2;s<8;++s)for(size_t r=0;r<e.theta.size();++r)
        Require(raw[s][r][0]==blend[s].controls[r][0],"raw pilot used corrected M11");
    std::cout<<"PASS phi pilot prefix: eight native halves, full PO comparison and independent raw fallback\n";
}
#ifndef MBS_TEST_IMPORT_PREFIX
int main(int argc,char** argv){
    try{DyadicFixture();
        if(argc==2&&std::string(argv[1])=="--dyadic")return 0;
        Require(argc==3&&!Exists(argv[1]),"fresh output and native worker required");
        Run(argv[1],argv[2]);return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif

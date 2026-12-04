// Compare the native work and all 16 entries with an independent, complete
// same-seed request. The first six scrambles already cover the narrower grid.
#include "../src/FullAuto.cpp"
using namespace FullAuto;
int main(int argc,char** argv){
    try{
        Require(argc==5,"provide worker executable, fresh directory, cpu/cuda, and baseline/candidate/prefetch/paired");
        const bool gpu=std::string(argv[3])=="cuda";
        const std::string mode=argv[4];
        const bool reference=mode=="baseline",paired=mode=="paired";
        Require(reference||paired||mode=="prefetch"||mode=="candidate","unknown test mode");
        ArgPP args;RunConfig config;config.useGpu=gpu;Engine e(args,config);
        e.root=argv[2];Directory(e.root);Directory(e.root+"/jobs");
        e.exe=argv[1];e.binaryHash=FileHash(e.exe);e.signature="partial-seed-reuse-v1";
        e.workerPolicy="persistent";e.gpus={gpu?"0":""};e.workerThreads=2;e.resourcePolicy="off";
        e.controls=false;e.depthSharing=false;e.phi=16;e.orientationBlock=512;e.hostBudgetMb=1024;
        e.seeds.assign(production,production+8);
        e.theta={163.10803618946247,165.91804151144225,168.72804683342204,171.5380521554018};
        e.base={"--method","po","--backend",argv[3],"--particle","3","10.798625995016684","10.342704931352412","--rosette-joined",
            "--ri","1.3243","0","--wavelength-um","0.355","--symmetry","2","2","--cutoff-profile","balanced"};
        const int count=32,depth=14;const std::vector<double> query={e.theta[1],e.theta[2]};
        if(paired)e.base={"--method","po","--backend",argv[3],"--particle","1",".2",".1",
            "--ri","1.3243","0","--wavelength-um","0.355","--symmetry","2","2","--cutoff-profile","off"};
        e.DirectStage(count,e.seeds.data(),6,depth,e.theta,true,false,0,paired?depth-2:0);
        const auto before=e.nativeCommitted;const double start=Seconds();
        // Previous fallback for a grid absent on two of the eight scrambles.
        if(mode=="prefetch"){
            e.workQueuePolicy="on";
            e.Prefetch({{count,0,depth,0,query}},e.seeds.data());
        }
        const auto pair=paired?e.SharedStage(count,e.seeds.data(),8,depth,depth-2,query)
                              :std::pair<std::vector<Job>,std::vector<Job>>{};
        const auto jobs=paired?pair.first:reference?e.PrefixStage(count,e.seeds.data(),8,depth,query)
                                 :e.Stage(count,e.seeds.data(),8,depth,query);
        const double elapsed=Seconds()-start;
        Require(e.nativeCommitted-before==(reference?8u:2u),"unexpected native retrace count");
        const auto matrices=e.Data(jobs);
        for(size_t i=0;i<8;++i){
            Require(jobs[i].seed==e.seeds[i]&&jobs[i].inputAngles==query,"seed or grid changed");
            WriteMatrix(e.root+"/sample"+Number(i)+".dat",query,matrices[i]);
        }
        if(!reference){
            e.forbidNativeWork=true;
            const auto reused=e.Data(e.Stage(count,e.seeds.data(),8,depth,query));
            Require(reused==matrices,"cache replay changed samples");
            if(paired)Require(e.Data(e.Stage(count,e.seeds.data(),8,depth-2,query))==e.Data(pair.second),
                              "paired lower depth changed on cache replay");
        }
        std::cout<<"BENCH "<<elapsed<<" "<<e.nativeCommitted-before<<"\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}

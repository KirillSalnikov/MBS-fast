#define main lazy_restore_test_main
#include "fullauto_lazy_restore_probe.cpp"
#undef main
// A restart can restore analytic controls before the *raw* depth pilot is
// finished. The first three requested rows must then reuse the larger grids.
static void ResumeRawDepthPilot(const std::string& root,const std::string& binary){
    ArgPP args;RegisterCliOptions(args);const char* av[]={"probe","--threads","1"};args.Parse(3,av);
    RunConfig config;
    auto setup=[&](Engine& e,bool controls){
        SetupMemory(e,root,binary,controls);
        e.autoDepth=true;e.depthOrder="sampling-first";e.depthSharing=false;e.depthBudget=.15;
        e.depthStart=e.depthMaximum=6;e.depthPilot=e.initial=e.maxCount=64;
        e.maxTheta=5;e.SetMirror(false);
    };
    {
        Engine writer(args,config);setup(writer,false);
        unsigned seeds[8];for(int i=0;i<8;i++)seeds[i]=1700006144u+17u*i;
        for(int n:{6,writer.ReferenceDepth(),writer.AnchorDepth()})
            writer.Stage(64,seeds,8,n,writer.theta);
    }
    Engine resumed(args,config);setup(resumed,true);resumed.maxTheta=3;resumed.WarmCache();
    Require(resumed.cache.empty(),"raw pilots were mislabeled as controlled jobs");
    resumed.forbidNativeWork=true;
    Require(SelectAutomaticDepth(resumed)&&resumed.target==6,"cached depth pilot did not complete");
    Require(resumed.controls&&resumed.cache.size()>=24,"pilot inputs or production controls lost");
    std::cout<<"PASS raw depth pilot resumed from wider checkpoints without native work\n";
}
int main(int argc,char** argv){try{
    Require(argc==3,"OUTPUT BINARY");
    ResumeRawDepthPilot(std::string(argv[1])+"/depth-resume",argv[2]);
    for(int fixed:{0,3}){
        ArgPP args;RegisterCliOptions(args);const char* av[]={"probe","--threads","1","--orientation-chunk","64","--fullauto-orientation-block","64"};args.Parse(7,av);
        RunConfig config;Engine e(args,config);SetupMemory(e,std::string(argv[1])+"/fixed"+Number(fixed),argv[2],true);
        e.autoDepth=true;e.depthOrder="sampling-first";e.depthBudget=.005;e.pilot=128;e.kernelCount=128;e.minPhi=2;e.maxPhi=8;e.fixedPhi=fixed;
        e.workQueuePolicy="off";e.workerPolicy="persistent";e.depthPilot=128;e.maxCount=128;e.initial=128;
        PrepareDepthStartup(e);
        Require(e.controls&&e.pilot==128&&e.kernelCount==128&&e.startupKernel,"startup did not restore production settings");
        Require(fixed?e.phi==fixed:(e.phi==4||e.phi==8),"startup phi outside bounded/explicit candidates");
        const auto history=Read(e.root+"/fullauto_history.jsonl");
        Require(history.find("\"event\":\"phi_candidate\"")==std::string::npos&&history.find("phi_pilot_refinement")==std::string::npos,"startup ran broad or growing phi search");
        size_t candidates=0,at=0;while((at=history.find("\"event\":\"startup_phi_candidate\"",at))!=std::string::npos){++candidates;++at;}
        Require(candidates==size_t(fixed?0:2),"incorrect number of bounded startup candidates");
        for(const auto& entry:e.cache){Require(entry.second.count<=64,"startup pilot grew beyond bound");Require(!entry.second.hasControls,"preliminary pilot fitted controls");}
        e.resourcePolicy="auto";e.rotationPolicy="off";e.cutoffPolicy="off";e.workerChunk=64;
        e.PrepareTuning(e.theta);
        Require(Read(e.root+"/resource_calibration.json").find("\"deferred_until_final_phi\":true")!=std::string::npos,"resources benchmarked before final phi");
        e.phi=fixed?fixed:8;e.weightTheta=e.theta;e.weights.assign(e.theta.size(),{{0.25,0.125}});
        const auto coefficients=e.weights;const int phi=e.phi;e.TuneFinalResources(e.theta);
        const auto resources=Read(e.root+"/resource_calibration.json");
        Require(resources.find("\"phi\":"+Number(phi))!=std::string::npos&&e.phi==phi,"resource calibration used preliminary phi");
        Require(e.controls&&e.weights==coefficients&&resources.find("\"controls\":true")!=std::string::npos,"resource tuning changed final controls");
        Require(e.workerThreads==1&&e.workerChunk==64&&e.orientationBlock==64,"explicit resource controls were retuned");
        std::cout<<"PASS fixed_phi="<<fixed<<": bounded startup, full search deferred, controls restored, resources use final phi, explicit thread/chunk/block retained\n";
    }
    return 0;
}catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}}

#include "Control.h"
#include <iostream>
using namespace mbsprism;
static Options fixture(std::string wave, std::string k, int limit=28, int start=0, std::string theta="180", int memory=1024, int tile=0) {
    std::vector<std::string> flags{"run","--prism-fem","--backend","cuda","--method","po",
        "--particle","1","281.8","116.84","--symmetry","2","6","--wavelength-um",wave,
        "--ri","1.3116",k,"--fullauto",".04","--fullauto-theta-range","150",theta,
        "--fullauto-memory-mib",std::to_string(memory),"--fullauto-depth-max",std::to_string(limit),
        "--output","test-options"};
    if(start)flags.insert(flags.end(),{"--fullauto-depth-start",std::to_string(start)});
    if(tile)flags.insert(flags.end(),{"--prism-tile",std::to_string(tile)});
    std::vector<char*> argv;
    for(auto& s:flags)argv.push_back(s.data());
    return Options(int(argv.size()),argv.data());
}
static void extendedPilot(){
    constexpr double limit=.0025;
    std::vector<Statistics> rows(3);
    std::vector<int> counts(3,128);
    // Actual 60-degree pilot for a 31.62 x 20.35 bullet at 0.355 um.
    rows[1].change=.0010962893916099392;
    rows[1].paired=.003110033709141992;
    rows[0].change=limit;
    rows[0].paired=limit;
    rows[2].change=.0032;
    rows[2].paired=.0073;
    auto step=[&](int cap=16384){return depthPilotStep(rows,limit,cap,counts);};
    check(step()==PilotAction::deepen && counts==std::vector<int>({128,128,128}),
          "a resolved discrepancy did not advance depth immediately");
    rows[2].change=.001;
    rows[2].paired=.003;
    check(step()==PilotAction::refine && counts==std::vector<int>({128,256,256}),
          "pilot changed a settled row");
    rows[2].paired=limit;
    for(int n:{512,1024,2048}){
        check(step()==PilotAction::refine && counts==std::vector<int>({128,n,256}),
              "pilot must extend only the remaining uncertain angle");
        if(n==1024)check(step(n)==PilotAction::limit && counts[1]==n,"user sample cap ignored");
    }
    check(step()==PilotAction::limit && counts[1]==2048,"uncertain pilot was accepted at its cap");
    rows[1].paired=limit;
    check(step()==PilotAction::accept && counts==std::vector<int>({128,2048,256}),
          "resolved pilot was not accepted");
}
int main(){
    extendedPilot();
    auto weak=fixture(".532","1.4898e-9"), real=fixture(".4","0"), high=fixture("1.55",".00042407");
    check(weak.depthFloor()==26&&weak.useCeiling()&&weak.model(26).extra==28&&weak.tile==2048,"thin rear");
    check(weak.model(26).middle==24 && weak.model(26).extra==28 && high.model(18).middle==12,"paired correction");
    check(weak.shortPilot&&weak.joinDepth&&weak.model(26).joint,"share rear absorption test");
    check(real.shortPilot&&real.joinDepth,"share lossless high order");
    check(!high.shortPilot&&!high.joinDepth,"reference path for strong attenuation");
    check(real.depthFloor()==26&&real.useCeiling(),"real rear");
    check(high.depthFloor()==18&&!high.useCeiling()&&high.tile==1024,"strong attenuation");
    check(fixture(".532","0",18).depthFloor()==18,"honor depth limit");
    check(fixture(".532","0",24).depthFloor()==22,"nondefault limit");
    check(!fixture(".532","0",28,16).useCeiling(),"honor explicit start");
    check(fixture(".532","0",28,0,"170").depthFloor()==18,"side band");
    check(fixture(".532","0",28,0,"180",512).tile==1024,"small RAM");
    check(fixture(".532","0",28,0,"180",1024,51).tile==51,"custom tile");
    check(weak.grid==4805&&weak.depthBudget()==.01&&weak.statBudget()==.016,"unchanged grid and budget");
    check(refineOnGrid(.02184,.06048,.01),"noisy 174.75-degree pilot");
    check(!refineOnGrid(.031,.035,.01),"resolved pilot");
    Statistics s{};
    s.change=.018;s.paired=.055;s.scaled=.18;
    check(!rejectDepth(s,512,1<<20,.01),"no premature global restart");
    check(!rejectDepth(s,8192,1<<20,.01),"uncertain at doubled sample");
    s.scaled=.01;s.change=.012;s.paired=.016;
    check(!rejectDepth(s,16384,1<<20,.01),"crossing interval");
    s.paired=.0128;
    check(rejectDepth(s,4096,1<<20,.01),"resolved increase");
    s.change=.006;s.paired=.011;
    check(rejectDepth(s,65536,1<<20,.01)&&rejectDepth(s,512,512,.01),"finite limit");
    s.paired=.01;
    check(!rejectDepth(s,65536,1<<20,.01),"tight resolved bound");
    std::cout<<"depth policy and grid passed\n";
}

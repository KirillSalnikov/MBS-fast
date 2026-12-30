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
int main(){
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
    std::cout<<"depth policy and grid passed\n";
}

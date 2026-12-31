#include "Publish.h"

// Exercise the status clock without a long simulation or a real GPU.
int main(int argc,char** argv){
    using namespace mbsprism;
    Options opts(argc,argv);
    Report r(opts);
    r.depth=12;
    r.tileEnd=1;
    auto output=[&]{std::cout<<contents(opts.out/"fullauto_status.json");};
    r.publish("evaluating",.03,1,{512,256,128,128},.01);
    output();
    r.progress(1,1,128,256,512,false);
    output();
    r.lastProgress-=61.;
    r.progress(3,1,1024,1200,2048,true);
    output();
    r.publish("stopped");
    output();
}

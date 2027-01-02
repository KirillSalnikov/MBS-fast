#include "Transport.h"
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <iostream>
using namespace mbsprism;
int main(int argc,char** argv){
    const int width=argc>1?std::stoi(argv[1]):96;
    const int thumb=argc>2?std::stoi(argv[2]):2;
    const int mult=argc>3?std::stoi(argv[3]):0;
    const int span=argc>4?std::stoi(argv[4]):8;
    const int level=argc>5?std::stoi(argv[5]):4;
    const bool repeat=argc>6&&std::stoi(argv[6]);
    Model m{44.67,25.3,.532,1.3116,0.,1.e-7,.01,level,level,level,level+2,
            4,16,330472,2048,false,true,false};
    m.kind=thumb;
    if(thumb==4){m.H=63.1;m.D=63.1;}
    m.batchLimit=mult;
    std::vector<double> x{0.};
    for(int i=0;i<width;++i)x.push_back(180.-span+double(i)*span/width);
    x.push_back(180.);
    std::vector<Counts> targets(x.size(),{128,128,128,128});
    std::vector<Row> ref;
    for(int pass=0;pass<(repeat?4:3);++pass){
        int v=pass==3?1:pass;
        m.fieldBlocks=v>0;
        m.phaseGroups=v==2;
        auto start=std::chrono::steady_clock::now();
        auto solver=make(m,x);
        solver->fill(targets);
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        const auto info=solver->timing();
        double error=0.,ratio=0.;
        for(int i=0;i<int(x.size());++i){
            Row data=solver->read(i);
            if(!v){ref.push_back(data);continue;}
            auto check=[&](const Samples& a,const Samples& b){
                for(int s=0;s<8;++s)for(int j=0;j<16;++j){
                    if(!std::isfinite(a[s][j]+b[s][j])||!(a[s][0]>0.)||!(b[s][0]>0.))
                        throw std::runtime_error("invalid phase comparison");
                    error=std::max(error,std::abs(a[s][j]-b[s][j])/a[s][0]);
                    ratio=std::max(ratio,std::abs(a[s][j]/a[s][0]-b[s][j]/b[s][0]));
                }
            };
            check(ref[i].final,data.final);check(ref[i].deeper,data.deeper);
        }
        std::cout<<v<<" targets="<<info.arcTargets<<" nodes="<<info.arcNodes
                 <<" apertures="<<info.phaseEvaluated<<"/"<<info.phaseBase<<" groups="<<info.phaseGroups
                 <<" raw="<<error<<" ratio="<<ratio<<" elapsed="<<seconds<<std::endl;
        if(error>5.e-8||ratio>5.e-8||info.phaseEvaluated>info.phaseBase||
           (!v && info.arcTargets)||(v && !info.arcTargets)||
           (v==1&&info.phaseEvaluated!=info.phaseBase)||
           (v==2&&(!info.phaseGroups||info.phaseEvaluated==info.phaseBase)))
            throw std::runtime_error("phase coverage or agreement failed");
    }
}

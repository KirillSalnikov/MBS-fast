#include "Transport.h"
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <unistd.h>

using namespace mbsprism;
namespace {
// Break the azimuth and mid-plane symmetries. All triangular faces are
// planar by construction. The two apices project inside the equator.
struct Bipyramid {
    char path[40]="./phase-ice-XXXXXX";
    Bipyramid(){
        int fd=mkstemp(path);
        if(fd<0)throw std::runtime_error("cannot make test particle");
        close(fd);
        std::ofstream out(path);
        out<<"0\n0\n180 360\n"<<std::setprecision(17);
        const auto vertex=[&](int i){
            double t=2.*pi*i/8.;
            out<<std::cos(t)<<' '<<.86*std::sin(t)<<" 0\n";
        };
        for(int i=0;i<8;i++){
            out<<"\n0.36 -0.15 1.17\n"; vertex(i); vertex((i+1)%8);
            out<<"\n-0.21 0.07 -0.97\n"; vertex((i+1)%8); vertex(i);
        }
        out.close();
        if(!out){std::remove(path);throw std::runtime_error("particle write failed");}
    }
    ~Bipyramid(){std::remove(path);}
};

struct Error {
    double raw=0.,ratio=0.,individual=0.;
    void compare(const Samples& ref,const Samples& test){
        Cell a{},b{};
        for(int s=0;s<8;s++){
            const double scale=ref[s][0];
            if(!(scale>0. && test[s][0]>0.))throw std::runtime_error("non-positive M11");
            for(int i=0;i<16;++i){
                const double r=ref[s][i],v=test[s][i];
                if(!std::isfinite(r) || !std::isfinite(v))throw std::runtime_error("non-finite sample");
                individual=std::max(individual,std::abs(v-r)/scale);
                a[i]+=r;b[i]+=v;
            }
        }
        for(int i=0;i<16;i++){
            raw=std::max(raw,std::abs(a[i]-b[i])/a[0]);
            ratio=std::max(ratio,std::abs(a[i]/a[0]-b[i]/b[0]));
        }
    }
};

void exercise(const char* body,int n,bool proposal,bool grouping){
    Model m{891.3,891.3,.400,1.3194,0.,1.e-7,.01,12,24,26,192,
            32,128,90117,4194304,true,false,false,0,body};
    m.guideAzimuth=m.meshControl=true;
    m.gpuBudgetMiB=2048;
    const int steps=int(std::ceil(16*pi*m.D/m.lambda));
    const double center=proposal?91.4:176.1;
    const int begin=int(std::round(steps*center/180.))-n/2;
    std::vector<double> x;
    for(int j=0;j<n;++j)x.push_back((begin+j)*180./steps);
    if(proposal){
        m.angleAuto=m.previewAzimuth=true;
        m.proposalAngles.assign(x.size(),.5*(x.front()+x.back()));
    }
    std::vector<Counts> targets(x.size(),{128,128,128,128});
    std::vector<Row> base;
    for(int mode=0;mode<3;++mode){
        m.fieldBlocks=mode>0;
        m.phaseGroups=mode==2;
        auto solver=make(m,x);
        solver->fill(targets);
        Error err;
        for(int j=0;j<n;++j){
            auto row=solver->read(j);
            if(!mode)base.push_back(row);
            err.compare(base[j].final,row.final);
            err.compare(base[j].deeper,row.deeper);
            if(base[j].counts!=row.counts)throw std::runtime_error("changed incident counts");
        }
        auto t=solver->timing();
        std::cout<<"phase-mode "<<mode<<" theta "<<n<<" guide "<<proposal
                 <<" nodes "<<t.arcNodes<<" groups "<<t.phaseGroups
                 <<" work "<<t.phaseEvaluated<<"/"<<t.phaseBase<<" raw "<<err.raw
                 <<" ratios "<<err.ratio<<" individual "<<err.individual<<std::endl;
        if((mode==0 && t.arcTargets) || (mode!=0 && !t.arcTargets) ||
           t.phaseEvaluated>t.phaseBase || (mode<2 && t.phaseGroups) ||
           (mode==2 && grouping!=bool(t.phaseGroups && t.phaseEvaluated<t.phaseBase)))
            throw std::runtime_error("CUDA path was not exercised as requested");
        if(err.raw>.001 || err.ratio>.001 || err.individual>.005)
            throw std::runtime_error("mixed CUDA field reconstruction error");
    }
}
}
int main(){
    Bipyramid b;
    exercise(b.path,128,true,false);
    exercise(b.path,1024,false,true);
    exercise(b.path,1024,true,true);
}

#include "Transport.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace mbsprism;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
double compare(const Samples& x,const Samples& y){
    double high=0;
    for(int k=0;k<8;++k){
        require(std::isfinite(x[k][0])&&std::isfinite(y[k][0])&&x[k][0] >0,"invalid intensity");
        for(int j=0;j<16;++j){
            double v=std::abs(x[k][j]-y[k][j])/x[k][0];
            require(std::isfinite(v),"nonfinite difference");
            high=std::max(high,v);
        }
    }
    return high;
}
void test(int n,int phi,double loss,bool cpu,bool mixed){
    Model m{32.,11.25,.532,1.3116,loss,1e-7,.024,6,std::min(12,n),n,n+2,
            phi,16,330472,2048,mixed,cpu,false};
    std::vector<double> angles{0.,.1,42.,92.,169.,175.,179.97,180.};
    std::vector<Counts> equal(angles.size(),{128,128,128,128}),unequal=equal;
    for(size_t j=0;j<angles.size();j++)unequal[j]={512,256,j%2?128:256,128};
    std::vector<Counts> follow(angles.size(),{512,256,256,256});
    auto independent=make(m,angles);
    independent->fill(equal);
    m.joint=true;
    double delta=0;
    {
        auto check=make(m,angles);
        check->fillPilot(128,true);
        for(size_t i=0;i<angles.size();i++){
            auto a=independent->read(int(i)),b=check->readPilot(int(i),true);
            delta=std::max({delta,compare(a.final,b.final),compare(a.deeper,b.deeper)});
        }
    }
    {
        auto check=make(m,angles);
        check->fillPilot(128,false);
        for(size_t i=0;i<angles.size();i++)
            delta=std::max(delta,compare(independent->read(int(i)).final,check->readPilot(int(i),false).final));
        bool rejected=false;
        try{check->fillPilot(256,true);}catch(const std::invalid_argument&){rejected=true;}
        require(rejected,"pilot accepted an unpaired audit prefix");
        rejected=false;
        try{check->readPilot(0,true);}catch(const std::logic_error&){rejected=true;}
        require(rejected,"pilot returned an absent audit");
    }
    auto coupled=make(m,angles);
    for(const auto* batch:{&equal,&unequal,&follow}){
        independent->fill(*batch);
        coupled->fill(*batch);
        for(size_t i=0;i<angles.size();i++){
            auto a=independent->read(int(i)),b=coupled->read(int(i));
            require(a.counts==b.counts && a.counts==batch->at(i),"sample count changed");
            delta=std::max({delta,compare(a.final,b.final),compare(a.deeper,b.deeper)});
        }
    }
    auto old=independent->timing(),current=coupled->timing();
    std::cout<<"n="<<n<<" phi="<<phi<<" im="<<loss<<" mixed="<<mixed<<" baseline="<<old.traced
             <<" paired="<<current.traced<<" shared="<<current.joined<<" max="<<delta<<std::endl;
    if(!cpu && (n<=26 || loss>0))require(current.joined>0&&current.traced<old.traced,"joint trace never ran");
    require(delta<((mixed&&!cpu)?5e-5:5e-10),"paired coherent field changed");
}
}
int main(int argc,char**argv){
    bool cpu=argc>1&&std::string(argv[1])=="cpu";
    test(8,16,0.,cpu,false);
    if(cpu)return 0;
    test(12,32,.00042407,false,true);
    test(18,16,0.,false,true);
    test(26,32,1.4898e-9,false,true);
    test(28,32,0.,false,true);
    test(28,16,1.4898e-9,false,true);
}

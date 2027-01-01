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
void test(int n,int phi,double loss,bool cpu,bool mixed,int habit=1,double solidH=0.,bool large=false,
          bool column=false){
    Model m{32.,11.25,.532,1.3116,loss,1e-7,.024,6,std::min(12,n),n,n+2,
            phi,16,330472,2048,mixed,cpu,false};
    std::vector<double> angles{0.,.1,42.,92.,169.,175.,179.97,180.};
    if(solidH>0.){
        m.H=solidH;m.D=56.23;m.extra=192;m.guideAzimuth=true;
        if(large){
            m.D=solidH>=125.9?56.23:125.9;
            m.low=10;m.middle=24;m.resolvedControl=true;
            if(column){
                m.low=18;m.middle=36;m.columnControl=true;
                require(m.guideDepth()==14 && m.pairDepth()==6 && m.middle<=n,"column controls");
            }
            require(m.largeFacetedIce() && m.pairDepth()==6,"unexpected prism pair depth");
        }
        require(m.beamAzimuth(angles) && m.guides(angles[3]) && !m.guides(angles[1]),
                "test requires a tile with both azimuth laws");
    }else if(habit!=1){
        m.kind=habit;m.H=44.67;m.D=habit==2?25.3:63.1;m.extra=192;m.guideAzimuth=true;
        if(large){
            m.H=125.9;m.D=habit==2?48.6:125.9;
            m.low=10;m.middle=24;m.resolvedControl=true;
            require(m.guides(angles[2]) && m.guideDepth()==6,"missing six-order guide");
            require(m.apertureGuide(angles)==(habit==2),"unexpected aperture law");
        }
        require(m.beamAzimuth(angles),"test requires beam-guided angles");
    }
    std::vector<Counts> equal(angles.size(),{128,128,128,128}),unequal=equal;
    for(size_t j=0;j<angles.size();j++)unequal[j]={512,256,j%2?128:256,128};
    std::vector<Counts> follow(angles.size(),{512,256,256,256});
    auto independent=make(m,angles);
    independent->fill(equal);
    double delta=0;
    if(!cpu && mixed && m.extra>m.depth+2){
        // Compare both depths for every shift. A missing shadow sign,
        // a stale incidence index or a change of chart is visible here
        // even if averaging over all eight shifts hides it.
        auto reference=m;
        reference.directExits=false;
        reference.cacheFaces=false;
        auto old=make(reference,angles);
        old->fill(equal);
        double packDelta=0.;
        for(int i=0;i<int(angles.size());++i){
            auto a=old->read(i),b=independent->read(i);
            require(a.counts==b.counts,"direct pack changed the prefix");
            packDelta=std::max({packDelta,compare(a.final,b.final),compare(a.deeper,b.deeper)});
        }
        std::cout<<"reference projection n="<<n<<" habit="<<habit
                 <<" moments="<<m.apertureGuide(angles)<<" delta/M11 "<<packDelta<<std::endl;
        require(packDelta<1.e-5,"projection or direct packing changed the sampled field");
        delta=std::max(delta,packDelta);
    }
    if(m.beamAzimuth()){
        // A sparse pass can lose every guided angle, or consist only of
        // guided angles. Both must retain the original shifted samples.
        for(int i:{1,2,3,5,6,7}){
            if(i>=5 && m.sideStart()>180.)continue;
            auto isolated=m;
            if(!m.guides(angles[i]))isolated.guideAzimuth=false;
            auto one=make(isolated,{angles[i]});
            one->fill({equal[i]});
            auto a=independent->read(i),b=one->read(0);
            require(compare(a.final,b.final)<5.e-5 && compare(a.deeper,b.deeper)<5.e-5,
                    "proposal depends on adjacent angles");
        }
        if(large){
            // Same guide, shorter coarse level. All additional paths
            // must telescope at equal prefix lengths.
            auto shortControl=m;
            shortControl.low=m.guideDepth();
            if(column)shortControl.middle=24;
            auto simple=make(shortControl,angles);
            simple->fill(equal);
            for(int i=0;i<int(angles.size());++i){
                auto a=independent->read(i),b=simple->read(i);
                require(compare(a.final,b.final)<5.e-5 && compare(a.deeper,b.deeper)<5.e-5,
                        "coarse control changed the target");
            }
        }
    }
    m.joint=true;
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
    if(n==8 || n==18){
        // A sparse extension has to reuse its old prefixes and leave every
        // settled angle untouched. Compare with a fresh uniform calculation.
        auto perAngle=make(m,angles);
        perAngle->fillPilot(128,true);
        const auto settled=perAngle->readPilot(0,true);
        const auto before=perAngle->timing();
        std::vector<int> counts(angles.size(),128);
        counts[2]=counts.back()=256;
        perAngle->fillPilot(counts,true);
        const auto after=perAngle->timing();
        require(after.traced>before.traced,"pilot extension was skipped");
        perAngle->fillPilot(counts,true);
        require(perAngle->timing().traced==after.traced,"equal targets repeated traces");
        require(perAngle->readPilot(0,true).final==settled.final &&
                perAngle->readPilot(0,true).deeper==settled.deeper,"settled pilot changed");
        auto fresh=make(m,angles);
        fresh->fillPilot(256,true);
        for(size_t i=0;i<angles.size();++i){
            auto a=perAngle->readPilot(int(i),true);
            require(a.counts[2]==counts[i] && a.counts[3]==counts[i],"pilot extended the wrong row");
            if(counts[i]==256){
                auto b=fresh->readPilot(int(i),true);
                delta=std::max({delta,compare(a.final,b.final),compare(a.deeper,b.deeper)});
            }
        }
        for(const auto& bad:{std::vector<int>{128},std::vector<int>(angles.size(),128),
                             std::vector<int>(angles.size(),257),std::vector<int>(angles.size(),4096)}){
            bool rejected=false;
            try {perAngle->fillPilot(bad,true);} catch(const std::invalid_argument&) {rejected=true;}
            require(rejected,"pilot accepted a missing, shrinking or invalid prefix");
        }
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
    std::cout<<"n="<<n<<" phi="<<phi<<" im="<<loss<<" mixed="<<mixed<<" habit="<<habit<<" baseline="<<old.traced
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
    test(26,32,1.4898e-9,false,true,4);
    test(40,32,1.4898e-9,false,true,2);
    test(40,32,1.4898e-9,false,true,1,79.43);
    test(40,32,1.4898e-9,false,true,1,12.33);
    test(40,32,1.4898e-9,false,true,4,0.,true);
    test(64,32,1.4898e-9,false,true,2,0.,true);
    test(64,32,1.4898e-9,false,true,1,125.9,true);
    test(96,32,1.4898e-9,false,true,1,158.5,true,true);
    test(96,32,1.4898e-9,false,true,1,17.71356272746,true);
}

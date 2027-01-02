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
void checkAngularPrefix(bool cpu){
    // Difference two saved direct solutions. Only the lowest level
    // changes between calls, so it must match the paired correction.
    Model m{32.,11.25,.532,1.3116,0.,1e-7,.01,6,8,8,10,16,16,
            330472,2048,!cpu,cpu,false};
    auto engine=make(m,{90.,90.01,90.04});
    bool rejected=false;
    try {engine->proposals({90.02,90.02,90.02});}catch(const std::invalid_argument&){rejected=true;}
    require(rejected,"enabled an incompatible guide");
    engine->proposals({-1.,-1.,-1.});
    engine->proposals({});
    const Counts small{128,128,128,128},large{256,128,128,128};
    engine->fill({small,small,small});
    bool frozen=false;
    try {engine->proposals({});}catch(const std::logic_error&){frozen=true;}
    require(frozen,"changed importance distribution during a production shift");
    Row left=engine->read(0),center=engine->read(1),right=engine->read(2);
    {
        ScoutClock shortTime, longTime;
        const auto probes=engine->scout(128,{1,0,1},0,&shortTime);
        require(shortTime.level[0].incidents==1024 && shortTime.level[1].incidents==1024 &&
                shortTime.level[2].incidents==0,"wrong first pilot price");
        require(probes.size()==3 && probes[1].low==Samples{} && probes[1].middle==Samples{},
                "angular pilot included inactive rows");
        const auto again=engine->scout(128,{1,0,1},128,&longTime);
        for(const auto& step:longTime.level)
            require(step.incidents==1024 && step.trace>=0. && step.field>=0.,
                    "wrong pilot level price");
        require(again[0].fine!=Samples{} && again[1].fine==Samples{},
                "missing or extraneous unscreened pilot contribution");
        require(compare(probes[0].low,again[0].low)<1.e-5,"unstable pilot shifts");
        require(compare(probes[0].low,left.final)>1.e-5,"pilot did not use independent shifts");
        require(engine->read(0).final==left.final && engine->read(1).counts==small,
                "pilot modified production prefixes");
        auto reference=make(m,{90.,90.01,90.04});
        reference->fill({large,small,large});
        engine->fill({large,small,large});
        require(compare(reference->read(0).final,engine->read(0).final)<1.e-5,
                "pilot changed subsequent production shifts");
        // All three terms have a common length. Their sum should differ
        // from the production result only because the shifts are different.
        auto q=probes[0].low;
        for(int k=0;k<8;++k)for(int j=0;j<16;++j)
            q[k][j]+=probes[0].middle[k][j]+again[0].fine[k][j];
        require(compare(q,left.final)>1.e-5,"reused a production prefix for pilot");
    }
    engine->fill({large,small,large});
    const auto a=engine->read(0),b=engine->read(2);
    AngularPrefix p{128,256,0,2,.25};
    const auto shared=engine->read(1,&p);
    for(auto fld:{&Row::final,&Row::deeper}){
        for(int k=0;k<8;++k)for(int j=0;j<16;++j)
            (center.*fld)[k][j]+=.75*((a.*fld)[k][j]-(left.*fld)[k][j])+
                                 .25*((b.*fld)[k][j]-(right.*fld)[k][j]);
        require(compare(center.*fld,shared.*fld)<1.e-12,"mismatched angular control term");
    }
    require(shared.counts==large && engine->read(1).counts==small,"angular prefix changed a direct count");
    p.logical=p.direct;
    const auto saved=engine->read(0,&p);
    require(saved.counts==small && compare(saved.final,left.final)==0. &&
            saved.variation==left.variation,"extra anchor work changed a settled row");
    bool missing=false;
    p.logical=512;
    try {engine->read(1,&p);}catch(const std::out_of_range&){missing=true;}
    require(missing,"used an absent angular prefix");
    // At fixed low order, advancing only the middle order changes
    // precisely the paired term. Test both terms separately and together.
    const Counts two{256,256,128,128};
    engine->fill({two,small,two});
    const auto fullL=engine->read(0),fullR=engine->read(2);
    for(bool useLow:{false,true}){
        p={128,useLow?256:128,0,2,.25,128,256};
        if(!useLow){
            // Increasing only the middle target cannot exceed the low
            // target at the same detector.
            bool rejected=false;
            try{engine->read(1,&p);}catch(const std::logic_error&){rejected=true;}
            require(rejected,"middle target exceeds low target");
            engine->fill({two,large,two});
            p.direct=p.logical=256;
        }
        AngularPrefix shortTerm{p.direct,p.direct,1,1,0.,128,128};
        auto expected=engine->read(1,&shortTerm);
        const auto result=engine->read(1,&p);
        require(result.counts==two,"logical paired counts missing");
        for(auto fld:{&Row::final,&Row::deeper}){
            const auto& x=(useLow?left:a).*fld;
            const auto& y=(useLow?right:b).*fld;
            for(int k=0;k<8;++k)for(int j=0;j<16;++j)
                (expected.*fld)[k][j]+=.75*((fullL.*fld)[k][j]-x[k][j])+
                                        .25*((fullR.*fld)[k][j]-y[k][j]);
            require(compare(expected.*fld,result.*fld)<1.e-12,"middle increment was not paired");
        }
    }
    AngularPrefix original{128,128,0,0,0.,128,128};
    const auto originalRow=engine->read(0,&original);
    require(compare(originalRow.final,left.final)==0. && originalRow.variation==left.variation,
            "longer paired prefixes changed the selected anchor estimate");
    // Compare the entire quadratic increment, for both inexpensive terms,
    // to independent differences of ordinary full rows. The third anchor
    // has exactly half the support at the interval ends.
    auto other=make(m,{90.,90.01,90.02,90.04});
    const Counts longPair{512,512,128,128};
    other->fill({small,small,small,small});
    const auto lo=other->read(0),c0=other->read(2),hi=other->read(3);
    auto direct=other->read(1);
    other->fill({two,small,two,two});
    const auto cl=other->read(0),cc=other->read(2),cr=other->read(3);
    other->fill({longPair,small,two,longPair});
    const auto full0=other->read(0),full3=other->read(3);
    AngularPrefix quadratic{128,512,0,3,.25,128,512,2,.5};
    const auto corrected=other->read(1,&quadratic);
    for(auto fld:{&Row::final,&Row::deeper}){
        for(int k=0;k<8;++k)for(int j=0;j<16;++j){
            const auto v=[&](const Row& x){return (x.*fld)[k][j];};
            const double curv=v(cc)-v(c0)-.5*((v(cl)-v(lo))+(v(cr)-v(hi)));
            (direct.*fld)[k][j]+=.75*(v(full0)-v(lo))+.25*(v(full3)-v(hi))+.75*curv;
        }
        require(compare(direct.*fld,corrected.*fld)<1.e-12,"curvature used unequal matched prefixes");
    }
    quadratic.pivotWeight=0.;
    bool invalid=false;
    try {other->read(1,&quadratic);}catch(const std::logic_error&){invalid=true;}
    require(invalid,"accepted singular angular midpoint");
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
void testProposals(){
    Model m{32.,11.25,.532,1.3116,0.,1e-7,.01,6,8,8,18,32,16,
            330472,2048,true,false};
    m.angleAuto=m.previewAzimuth=true;
    const std::vector<double> x{0.,70.,171.,171.01,180.};
    const std::vector<double> centers{-1.,-1.,171.005,171.005,-1.};
    const std::vector<uint8_t> selected{0,1,1,1,0};
    auto engine=make(m,x);
    auto fail=[&](std::vector<double> p){
        try {engine->proposals(p);}catch(const std::invalid_argument&){return true;}
        return false;
    };
    require(fail({0.})&&fail({1.,-1.,-1.,-1.,-1.})&&fail({-1.,-1.,-1.,-1.,179.})&&
            fail({-1.,-1.,-1.,-2.,-1.}),"invalid alternate guide accepted");
    const auto a=engine->scout(128,selected,128);
    engine->proposals(centers);
    const auto b=engine->scout(128,selected,128);
    engine->proposals({});
    const auto c=engine->scout(128,selected,128);
    require(compare(a[1].low,b[1].low)<1.e-5 && compare(a[2].low,b[2].low)>1.e-5 &&
            compare(a[2].low,c[2].low)<1.e-5,"incorrect pilot proposal routing");
    engine->proposals(centers);
    m.proposalAngles=centers;
    auto fresh=make(m,x);
    const std::vector<Counts> targets(x.size(),{128,128,128,128});
    engine->fill(targets);fresh->fill(targets);
    for(int i=0;i<int(x.size());++i)
        require(compare(engine->read(i).final,fresh->read(i).final)<1.e-5 &&
                compare(engine->read(i).deeper,fresh->read(i).deeper)<1.e-5,
                "new transport changed a locked guide");
}
int main(int argc,char**argv){
    bool cpu=argc>1&&std::string(argv[1])=="cpu";
    checkAngularPrefix(cpu);
    test(8,16,0.,cpu,false);
    if(cpu)return 0;
    testProposals();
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

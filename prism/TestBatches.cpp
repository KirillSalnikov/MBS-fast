#include "Transport.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace mbsprism;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
double difference(const Samples& ref,const Samples& test){
    double e=0.;
    for(int k=0;k<8;++k){
        require(ref[k][0]>0 && std::isfinite(ref[k][0]),"invalid reference");
        for(int j=0;j<16;++j){
            double v=std::abs(ref[k][j]-test[k][j])/ref[k][0];
            require(std::isfinite(v),"nonfinite difference");
            e=std::max(e,v);
        }
    }
    return e;
}
struct Trial { Timing t;std::vector<Row> rows; };
void checkMeridian(){
    Model m{0.,112.2,.532,1.3116,1.4898e-9,1.e-7,.01,6,24,40,192,
            32,0,82091,16777216,true,false,true};
    m.kind=4; // The ordinary hexagon uses a distinct cone law for each theta.
    m.gpuBudgetMiB=2800;
    m.guideAzimuth=true;
    std::vector<double> x{0.};
    for(int j=1;j<=640;++j)x.push_back(j*.006);
    for(int j=0;j<68;++j)x.push_back(90.+j*.006);
    for(int j=64;j>0;--j)x.push_back(180.-j*.006);
    x.push_back(180.);
    auto calc=[&](bool enable){
        m.fieldBlocks=enable;
        auto engine=make(m,x);
        std::vector<Counts> targets(x.size(),{128,128,128,128});
        engine->fill(targets);
        auto dense=engine->timing();
        targets.at(1)=targets.at(91)=targets.at(667)={256,256,256,256};
        engine->fill(targets);
        Trial result{engine->timing(),{}};
        require(result.t.arcTargets==dense.arcTargets,"sparse continuation used stale field nodes");
        for(int i=0;i<int(x.size());++i){
            result.rows.push_back(engine->read(i));
            require(result.rows.back().counts==targets[i],"field interpolation changed sample count");
        }
        return result;
    };
    auto a=calc(false),b=calc(true);
    require(a.t.arcTargets==0 && b.t.arcTargets>b.t.windowTargets && b.t.windowTargets>0,
            "expected both local Fourier and short meridian scans");
    require(b.t.pivotNodes<b.t.pivotTargets && b.t.windowTargets+b.t.pivotTargets<=b.t.arcTargets,
            "missing or overlapping harmonic stencils");
    require(b.t.arcNodes<b.t.arcTargets && b.t.windowNodes<b.t.windowTargets &&
            b.t.joined==a.t.joined && b.t.traced==a.t.traced,"meridian did extra work");
    double e=0.;
    for(size_t j=0;j<x.size();++j){
        const auto& u=a.rows[j];
        const auto& v=b.rows[j];
        e=std::max({e,difference(u.final,v.final),difference(u.deeper,v.deeper)});
    }
    std::cout<<"field nodes "<<b.t.arcNodes<<"/"<<b.t.arcTargets
             <<" local Fourier "<<b.t.windowNodes<<"/"<<b.t.windowTargets
             <<" max replica difference/M11 "<<e<<std::endl;
    require(e<5.e-4,"meridian altered the mixed-precision estimate");
}
void checkColumnPackets(){
    Model m{1000.,220.1,.532,1.3116,1.4898e-9,1.e-7,.01,6,24,128,192,
            32,0,82091,16777216,true,false,true};
    m.gpuBudgetMiB=2800;
    m.guideAzimuth=true;
    auto calculate=[&](int limit,bool paired){
        m.batchLimit=limit;
        auto engine=make(m,{180.});
        engine->fillPilot(128,paired);
        return Trial{engine->timing(),{engine->readPilot(0,paired)}};
    };
    double e=0.;
    for(bool paired:{false,true}){
        const auto old=calculate(512,paired),now=calculate(0,paired);
        const int level=paired?3:2;
        require(now.t.traced==old.t.traced && now.t.joined==old.t.joined &&
                (now.t.joined>0)==paired,"column packet changed the traced prefix");
        require(now.t.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"column memory limit");
        require(old.t.batches[level]==512 && now.t.batches[level]==1024 &&
                now.t.reductions[level]==0,"column incidence plan not exercised");
        const auto& a=old.rows[0]; const auto& b=now.rows[0];
        require(a.counts==b.counts,"column sample count");
        e=std::max({e,difference(a.final,b.final),difference(a.deeper,b.deeper)});
    }
    std::cout<<"column packets 512 vs 1024, max replica difference/M11 "<<e<<std::endl;
    require(e<1.e-5,"column batches changed the estimator");
    // Both proposals share a tile. Only the exact pole may use the wide packet.
    int rear=0,pole=0;
    m.onIncidences=[&](int level,int active,int first,int next,int end,bool joint){
        require(level==3 && joint && first==0 && end==1024,"unexpected column pilot range");
        if(active==1){
            require(next==1024,"pole packet was split");
            ++pole;
        }else{
            require(active==2 && next==512*(rear+1),"incorrect rear packet");
            ++rear;
        }
    };
    auto engine=make(m,{179.,179.97,180.});
    engine->fillPilot(128,true);
    require(pole==1 && rear==2 && engine->timing().reductions[3]==0,
            "mixed rear tile required an allocation retry");
}
void checkPlatePackets(Model m){
    m.D=223.9;m.H=22.938692246464168;m.lambda=.355;m.re=1.3243;m.im=0.;
    m.depth=160;m.extra=224;m.gpuBudgetMiB=4608;
    m.guideAzimuth=true;m.bins=0;
    const std::vector<double> angles{100.,172.68,178.2,180.};
    auto calculate=[&](int limit){
        m.batchLimit=limit;
        auto engine=make(m,angles);
        engine->fillPilot(128,true);
        auto timing=engine->timing();
        require(timing.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"plate memory limit");
        require(!limit || timing.batches[3]<=limit,"explicit plate batch limit");
        Trial result{timing,{}};
        for(int i=0;i<int(angles.size());++i)
            result.rows.push_back(engine->readPilot(i,true));
        return result;
    };
    auto small=calculate(16),dynamic=calculate(0);
    double e=0.;
    for(size_t j=0;j<angles.size();++j){
        require(small.rows[j].counts==dynamic.rows[j].counts,"plate sample count");
        e=std::max({e,difference(small.rows[j].final,dynamic.rows[j].final),
                       difference(small.rows[j].deeper,dynamic.rows[j].deeper)});
    }
    std::cout<<"plate sectors, last batch "<<dynamic.t.batches[3]<<" retries "
             <<dynamic.t.reductions[3]<<" max replica difference/M11 "<<e<<std::endl;
    require(e<1.e-5,"plate batch replay changed an accumulated field");
}
void checkGuideIndex(Model m){
    m.guideAzimuth=true;
    const std::vector<double> angles{1.,6.,20.,40.,55.,60.,90.,111.,142.,164.,174.,174.9};
    require(m.beamAzimuth(angles),"expected mixed azimuth tile");
    auto sample=[&](bool batch){
        m.batchGuides=batch;
        auto engine=make(m,angles);
        std::vector<Counts> targets(angles.size(),{1024,256,128,128});
        engine->fill(targets);
        // A later order revisits only two guided rows. It must see the
        // same beams as a dense tile and keep the original detector index.
        targets[3]=targets[8]={2048,512,256,256};
        engine->fill(targets);
        Trial result{engine->timing(),{}};
        for(int i=0;i<int(angles.size());++i){
            result.rows.push_back(engine->read(i));
            require(result.rows.back().counts==targets[i],"guide changed prefix lengths");
        }
        return result;
    };
    auto before=sample(false),after=sample(true);
    require(!before.t.indexedGuides && !before.t.splitFields && after.t.indexedGuides>0 &&
            after.t.splitFields>0,"did not exercise both guide paths");
    require(before.t.traced==after.t.traced && before.t.joined==after.t.joined &&
            after.t.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"guide changed trace or budget");
    double e=0.;
    for(size_t j=0;j<angles.size();++j)
        e=std::max({e,difference(before.rows[j].final,after.rows[j].final),
                       difference(before.rows[j].deeper,after.rows[j].deeper)});
    std::cout<<"indexed guides "<<after.t.indexedGuides<<" split fields "<<after.t.splitFields
             <<" max replica difference/M11 "<<e<<std::endl;
    require(e<1.e-5,"guide changed a paired estimate");
}
Trial run(Model m){
    const std::vector<double> x{0.,87.3,178.5,180.};
    auto engine=make(m,x);
    std::vector<Counts> targets(x.size(),{1024,128,128,128});
    engine->fill(targets);
    targets.back()={2048,256,256,128};
    engine->fill(targets);
    Trial result{engine->timing(),{}};
    engine->fill(targets);
    require(result.t.traced==engine->timing().traced,"committed interval repeated");
    for(int j=0;j<int(x.size());++j){
        auto r=engine->read(j);
        require(r.counts==targets[j],"incorrect count after allocation retry");
        result.rows.push_back(r);
    }
    return result;
}
void checkWindow(Model m,int width){
    m.reflectionWindow=1;
    auto single=run(m);
    m.reflectionWindow=width;
    auto group=run(m);
    const auto& t=group.t;
    require(!single.t.interiorReads && !single.t.interiorOrders,"serial traversal was not selected");
    require(t.interiorReads>0 && t.interiorOrders>t.interiorReads,"no grouped orders");
    require(t.interiorGrows>0,"did not exercise a partially completed window");
    require(t.joined>0 && t.joined==single.t.joined && t.traced==single.t.traced,
            "different ordered sample count");
    require(t.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"window exceeded budget");
    double e=0.;
    for(size_t j=0;j<single.rows.size();++j){
        const auto& a=single.rows[j];
        const auto& b=group.rows[j];
        require(a.counts==b.counts,"changed sample range");
        e=std::max({e,difference(a.final,b.final),difference(a.deeper,b.deeper)});
    }
    std::cout<<"group "<<width<<" kind "<<m.kind<<" orders "<<t.interiorOrders
             <<" reads "<<t.interiorReads<<" grows "<<t.interiorGrows
             <<" front hints "<<t.frontReuse<<" retries "<<t.frontRetries
             <<" max replica difference/M11 "<<e<<std::endl;
    require(e<1.e-5,"window changed the estimator");
}
void checkPole(Model m,double theta){
    m.bins=0;
    auto one=[&](bool wide){
        m.parallelPole=wide;
        auto engine=make(m,{theta});
        engine->fill({Counts{512,256,128,128}});
        const auto t=engine->timing();
        require((t.poleTiles>0)==wide && t.joined>0,"incorrect pole dispatch");
        return engine->read(0);
    };
    const auto a=one(false),b=one(true);
    const double e=std::max(difference(a.final,b.final),difference(a.deeper,b.deeper));
    std::cout<<"on axis "<<theta<<" kind "<<m.kind<<" max replica difference/M11 "<<e<<std::endl;
    require(a.counts==b.counts && e<1.e-5,"parallel aperture reduction changed the estimator");
}
void checkCancellation(Model m){
    struct Cancel {};
    m.batchLimit=64;
    const std::vector<Counts> targets{Counts{128,128,128,128}};
    const std::vector<double> angles{87.3};
    auto reference=make(m,angles);
    reference->fill(targets);
    auto ref=reference->read(0);
    reference.reset();
    bool cancel=true,paired=false;
    m.onIncidences=[&](int level,int active,int first,int next,int end,bool joint){
        require(level>=0 && level<4 && active==1 && first<next && next<=end,"bad incidence cursor");
        if(joint){
            require(level==3,"unexpected joint level");
            paired=true;
        }
        if(cancel){
            require(level==0 && first==0 && next==64 && next<end,"did not see the first batch");
            throw Cancel{};
        }
    };
    auto resumed=make(m,angles);
    try { resumed->fill(targets);require(false,"did not stop between batches"); }
    catch(const Cancel&) { cancel=false; }
    resumed->fill(targets);
    auto row=resumed->read(0);
    require(paired && row.counts==ref.counts && difference(ref.final,row.final)<1.e-5 &&
            difference(ref.deeper,row.deeper)<1.e-5,"interrupted batch contributed twice");
    std::cout<<"cancelled at 64 incidences, paired replay passed"<<std::endl;
}
}

int main(){
    checkMeridian();
    checkColumnPackets();
    // At 192 orders, a grazing ray through this thin plate produces a
    // broad fan. The shallow trace of the same illumination is inexpensive.
    Model m{18.655556017032392,141.3,.85,1.304,1.83e-7,1.e-7,.004,6,24,96,192,
            32,128,82091,16777216,true,false,true};
    m.gpuBudgetMiB=2800;
    checkGuideIndex(m);
    checkPlatePackets(m);
    checkWindow(m,16);
    m.predictFronts=false;
    auto cold=run(m);
    m.predictFronts=true;
    auto predicted=run(m);
    require(!cold.t.frontReuse && predicted.t.frontReuse>0,"front capacity reuse not exercised");
    require(cold.t.traced==predicted.t.traced && cold.t.joined==predicted.t.joined,
            "capacity prediction changed the trace count");
    require(predicted.t.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"capacity prediction exceeded budget");
    for(size_t j=0;j<cold.rows.size();++j){
        const auto& a=cold.rows[j]; const auto& b=predicted.rows[j];
        require(a.counts==b.counts && difference(a.final,b.final)<1.e-5 &&
                difference(a.deeper,b.deeper)<1.e-5,"capacity prediction changed the estimate");
    }
    auto imported=m;
    imported.kind=4;
    imported.D=112.2;
    imported.H=0.;
    imported.depth=40;
    imported.im=0.;
    checkWindow(imported,7);
    checkPole(m,180.);
    checkPole(imported,0.);
    checkPole(imported,180.);
    auto column=m;
    column.H=100.;
    column.D=69.6;
    column.depth=64;
    checkCancellation(column);
    checkPole(column,180.);
    column.kind=2;
    column.D=42.04;
    checkPole(column,180.);
    auto roomy=run(m);
    m.gpuBudgetMiB=1280;
    auto local=run(m);
    require(local.t.batches[0]==4096 && local.t.reductions[0]==0,"shallow batch was capped");
    require(local.t.interiorGrows>0 && local.t.interiorReads>0,"window retry was not exercised");
    require(local.t.reductions[3]>0 && local.t.batches[3]<roomy.t.batches[3],"deep pressure not exercised");
    require(local.t.peak<=uint64_t(m.gpuBudgetMiB)*1048576,"exceeded GPU budget");
    require(local.t.joined>0 && local.t.joined==roomy.t.joined,"different paired sample count");
    double e=0.;
    for(size_t j=0;j<roomy.rows.size();++j)
        e=std::max({e,difference(roomy.rows[j].final,local.rows[j].final),
                       difference(roomy.rows[j].deeper,local.rows[j].deeper)});
    std::cout<<"batches";
    for(int n:local.t.batches)std::cout<<" "<<n;
    std::cout<<" retries";
    for(int n:local.t.reductions)std::cout<<" "<<n;
    std::cout<<" max replica difference/M11 "<<e<<std::endl;
    require(e<1.e-5,"batch retry changed the estimator");
}

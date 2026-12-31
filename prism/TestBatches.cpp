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
    // At 192 orders, a grazing ray through this thin plate produces a
    // broad fan. The shallow trace of the same illumination is inexpensive.
    Model m{18.655556017032392,141.3,.85,1.304,1.83e-7,1.e-7,.004,6,24,96,192,
            32,128,82091,16777216,true,false,true};
    m.gpuBudgetMiB=2800;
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

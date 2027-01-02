#include "AngularControl.h"
#include "AngularSurvey.h"
using namespace mbsprism;
using namespace mbsprism::angular;

namespace {
Model model(){
    return Model{125.,76.,.532,1.3116,0.,1.e-7,.004,10,24,40,192,32,128,82091,16777216,true,false};
}
std::vector<double> grid(){
    std::vector<double> x;
    for(int i=0;i<65;++i)x.push_back(90.+i/128.);
    return x;
}
std::vector<AngularPilot> fields(const std::vector<double>& x,int length,int mode){
    std::vector<AngularPilot> out(x.size());
    for(size_t i=0;i<x.size();++i)for(int k=0;k<8;++k){
        // A known shift-dependent slope. A peak in the mean itself need
        // not spoil the control if all the *fluctuations* are affine.
        const double q=(k-3.5)*.043*std::sqrt(128./length);
        auto& a=out[i].low[k];
        a[0]=(i==32?1.5:1.)+q*(1.+x[i]-90.);
        a[5]=.5*a[0];
        if(mode==1 || mode==4 || (mode==2 && (i==32 || i==33)))
            a[15]=.8*q*(i%2?-1.:1.);
        if(mode==3)for(auto& v:a)v=1.;
        out[i].middle[k][1]=mode==3?0.:q*.25*((mode==1 && i%2)?-1.:1.);
    }
    return out;
}
Plan plan(const Model& m,int mode){
    const auto x=grid();
    const auto first=std::vector<Counts>(x.size(),{4096,128,128,128});
    Planner p(m,x,first);
    const Prices cost{{1.,1.},{6.5,6.5},256.,2304.,16640.};
    const auto a=p.choose({{0,64}},fields(x,128,0),false,cost);
    check(a.rows==63 && a.chosen.size()==1,"an affine pilot should span the entire interval");
    return p.choose({{0,64}},fields(x,1024,mode),true,cost);
}
void scattering(){
    const auto x=grid();
    auto fields0=fields(x,128,0);
    Detector a,b,c;
    a.set(fields0.front());b.set(fields0.back());c.set(fields0[32]);
    check(a.good && b.good && c.good,"invalid shift means");
    const auto base=c.measure(&a,&b,.5);
    check(base[0].worst()<1.e-25 && base[1].worst()<1.e-25,"centered controls on a narrow peak");
    for(int j=0;j<16;++j){
        auto changed=fields0[32];
        for(int k=0;k<8;++k)changed.low[k][j]+=(k%2?1.:-1.)*.01;
        c.set(changed);
        auto v=c.measure(&a,&b,.5);
        check(v[0].matrix>1.e-6 && v[2].matrix>1.e-6,"unobserved raw Mueller entry");
        if(j)check(v[2].ratio>1.e-6,"unobserved normalized Mueller entry");
    }
    // The target ratio is 1/2. Anticorrelated fluctuations in the
    // numerator and denominator amplify the normalized variance by 2.25.
    auto z=fields0[32];
    for(int k=0;k<8;++k){
        z.low[k][0]+=(k%2?1.:-1.)*.01;
        z.low[k][5]-=(k%2?1.:-1.)*.01;
    }
    c.set(z);
    const auto v=c.measure(&a,&b,.5);
    check(std::abs(v[2].ratio/v[2].matrix-2.25)<1.e-10,"ignored ratio covariance");
    z=fields0[32];
    for(int k=0;k<8;++k)z.fine[k][11]=(k%2?1.:-1.)*.01;
    c.set(z);
    const auto full=c.measure(&a,&b,.5);
    check(full[0].worst()<1.e-25 && full[1].worst()<1.e-25 &&
          full[2].matrix>1.e-6 && full[2].ratio>1.e-6,
          "pilot ignored the unscreened contribution to M34");
    c.set({});
    check(!c.good,"zero intensity used in a pilot");
}
void budget(){
    auto m=model();
    const auto affine=plan(m,0),variable=plan(m,2);
    check(affine.rows==63 && affine.chosen.front().factor[0]>1,"smooth shifts not coupled");
    check(variable.rows>0 && variable.chosen.size()>1,"changing variance did not subdivide a span");
    check(plan(m,1).rows==0,"oscillating residuals passed cost test");
    const auto middle=plan(m,4);
    check(middle.rows==63 && middle.chosen.front().factor[0]==1 &&
          middle.chosen.front().factor[1]>1,"smooth and rough levels were coupled together");
    check(plan(m,3).rows==0,"zero variance is not evidence for a correction");
    for(int kind:{0,1,2,4}){
        m.kind=kind;
        check(plan(m,0).rows==affine.rows,"angular estimator depends on particle type");
    }
    const auto x=grid();
    auto first=std::vector<Counts>(x.size(),{4096,128,128,128});
    Planner expensive(m,x,first);
    const Prices costly{{1.,1.},{6.5,6.5},256.,2304.,1.e12};
    check(expensive.choose({{0,64}},fields(x,128,0),false,costly).rows==0,"ignored pilot overhead");
    const Prices sparse{{1.,1.},{6.5,6.5},256.,2304.,1600.};
    check(sparse.pilot(4,4)<18000. && sparse.pilot(65,4)>18000.,
          "small validation mask failed to pay for shared rays");
    // Sharing a divisor also shares trace work. The outlier would
    // trigger a separate long replay, so only that span goes direct.
    Plan trace;
    for(int i=0;i<3;++i){
        Group span{4*i,4*i+4,{8,1}};
        span.gross[0]=100.;span.extra[0]=i==2?50.:15.;
        trace.blocks.push_back(span);
    }
    trace.priceTraces({10.,10.});
    check(trace.chosen.size()==2 && trace.rows==6 && trace.pruned==1 &&
          trace.savings==50. && trace.retrace==150.,"incorrect shared trace cost");
    Group g{0,4,{8,1}};
    AngularControl c(m,x,{g});
    const auto& original=c.targets(first);
    check(original[2]==first[2],"unexpected transfer before the floor");
    first[2][0]*=2;
    const auto& single=c.targets(first);
    check(c.fallbacks()==1 && single[2]==first[2] && single[0]==first[0] &&
          single[4]==first[4] && !c.spec(2)->shared(),"one detector doubled both anchors");
    first[1][0]=first[3][0]=first[4][0]=first[0][0]=8192;
    const auto& shared=c.targets(first);
    check(c.fallbacks()==0 && shared[1][0]<8192 && shared[2]==first[2],"lost a direct prefix");
    for(auto& row:first)row[0]=m.cap;
    check(c.targets(first)==first,"cap must use direct estimates");
}
void prices(){
    auto m=model();
    ScoutClock first{},final{};
    // Two groups of incidence directions. A single shared ray is
    // equivalent to 3 low-order field calls on level 0 and 11 on
    // level 1. One field on the latter level takes 5 times longer.
    auto fill=[](ScoutClock& c,int rows,int n){
        c.level[0]={6.*n,1.*n*rows,16LL*n};
        c.level[1]={22.*n,5.*n*rows,16LL*n};
    };
    fill(first,64,128);
    fill(final,40,1024);
    final.level[2]={100.,500.,2048};
    auto p=Prices::estimate(m,first,64,&final,40);
    check(p.ray[0]==3. && p.ray[1]==11. && p.field[0]==1. && p.field[1]==5.,
          "priced two distinct orders at their average cost");
    check(p.pilot(64,40)==(28.+64.*6.)*128+(28.+40.*6.)*1024+600.,
          "did not pay for both pilots exactly once");
    // Each span would lose money with its own replay. The marginally
    // cheaper estimate of the second uses the first span's replay.
    Plan test;
    for(int k=0;k<2;++k){
        Group g{4*k,4*k+4,{k?2:4,1}};
        g.gross[0]=10.;g.extra[0]=3.;
        g.options[0]={{2,k?10.:-2.,3.},{4,k?8.:10.,3.}};
        test.blocks.push_back(g);
    }
    test.poolTraces({5.,0.});
    check(test.chosen.size()==2 && test.savings==3. && test.retrace==15. &&
          test.common[0]==4,"unprofitable isolated replays were not shared");
    check(test.chosen[0].factor[0]==4 && test.chosen[1].factor[0]==4,
          "inconsistent pooled prefixes");
    // At the next extension the endpoints would have to replay [2048,8192)
    // although the interior already holds that prefix. Using fewer field
    // calls alone would choose the more expensive schedule.
    const std::vector<double> x{18.,18.1,18.2,18.3,18.4};
    AngularControl c(m,x,{{0,4,{8,1}}},Prices{{1.,1.},{10.,2.}});
    std::vector<Counts> targets(x.size(),{2048,128,128,128});
    for(int i=1;i<=3;++i)targets[i][0]=8192;
    c.targets(targets);
    for(int i=1;i<=3;++i)targets[i][0]=32768;
    check(c.targets(targets)==targets && c.sectorFallbacks()==1 &&
          c.directWork()==13.*(32768-8192) && c.proposedWork()==12.*(32768-2048) &&
          c.scheduledWork()==c.directWork(),"expensive replay replaced direct work");
    Group separated{4,8,{4,1}};
    separated.domain=1;
    separated.gross[0]=10.;separated.extra[0]=3.;
    Plan split;
    split.blocks={test.chosen.front(),separated};
    split.priceTraces({5.,0.});
    check(split.chosen.empty(),"shared a trace across incompatible incidence domains");
}
void screenPrices(){
    auto m=model();
    const auto x=grid();
    auto first=std::vector<Counts>(x.size(),{4096,128,128,128});
    const Prices cost{{1.,1.},{6.5,6.5},256.,2304.,16640.};
    Planner planner(m,x,first);
    auto prefix=fields(x,128,0);
    auto plan=planner.choose({{0,64}},prefix,false,cost);
    check(plan.chosen.size()==1,"missing screening candidates");
    const auto mask=plan.sample(x.size());
    check(cardinality(mask)==3 && mask.front() && mask[32] && mask.back(),
          "screening did not sample both anchors and the center");
    const auto confirmed=fields(x,1024,0);
    auto sparse=confirmed;
    for(size_t i=0;i<mask.size();++i)if(!mask[i])sparse[i]={};
    const auto yes=planner.screen(plan,sparse,cost,true);
    check(yes==Planner::Intervals{{0,64}},"unexpected rejection by sparse check");
    check(planner.choose(yes,sparse,true,cost).rows==0,
          "sparse check accepted an unsampled interval");
    for(auto& d:sparse){
        for(int k=0;k<8;++k){
            for(double& v:d.low[k])v*=.001;
            d.low[k][0]+=1.;
            for(double& v:d.middle[k])v*=.001;
        }
    }
    check(planner.screen(plan,sparse,cost,true).empty(),"wasteful long survey");
    check(decay(0.,0.)==1. && decay(1.,.5)==1. && std::abs(decay(64.,1.)-2.)<1.e-12 &&
          demand(16.,128,1.)==2048. && demand(16.,128,2.)==512.,"variance rate forecast");
    ScoutClock a,b;
    a.level[0]={10.,2.,128};b.level[0]={20.,3.,64};
    combine(a,b);
    check(a.level[0].trace==30. && a.level[0].field==5. && a.level[0].incidents==192,
          "second pass was charged incorrectly");
}
void survey(){
    auto m=model();
    m.angleAuto=m.previewAzimuth=true;
    const auto x=grid();
    check(m.canPreview(),"failed to create a proposal fixture");
    const Regions regions(m,x);
    const ProposalSurvey plan(m,x,regions,125.);
    check(plan.count>0 && plan.count<int(x.size()) && plan.zones.size()==1,
          "proposal calibration did not subsample the region");
    {
        Model q=m;q.fieldBlocks=true;
        double turn=180.*q.lambda/(pi*125.);
        const int p=ProposalSurvey::phaseTurns(q,125.,turn/16.);
        check(p>1 && p*pi<=48. && ProposalSurvey::phaseTurns(q,125.,turn)==1,
              "field timing pilot crossed its spectral limit");
        check(ProposalSurvey::phaseTurns(m,125.,turn/16.)==1,
              "default proposal span changed");
        std::vector<double> dense;
        for(int j=0;j<800;++j)dense.push_back(30.+j*turn/16.);
        ProposalSurvey shortTrial(m,dense,Regions(m,dense),125.);
        ProposalSurvey wideTrial(q,dense,Regions(q,dense),125.);
        check(wideTrial.count>0 && wideTrial.count<=shortTrial.count+2*(16*p+1),
              "disproportionate cost of joint field survey");
        for(size_t j=0;j<dense.size();++j)
            check(wideTrial.center[j]<0. || std::abs(dense[j]-wideTrial.center[j])<=p*turn/2.+1.e-11,
                  "shared azimuth exceeded physical cell width");
    }
    for(size_t i=0;i<x.size();++i)
        check(plan.center[i]<0. || std::abs(plan.center[i]-x[i])<=90./pi*m.lambda/125.+1.e-12,
              "inconsistent phase span of azimuth centre");
    struct Mock {
        int ordinary=0,alt=0,n=0;
        std::vector<double> density;
        std::vector<AngularPilot> scout(int samples,const std::vector<uint8_t>& mask,int fine,
                                       ScoutClock* cost){
            check(fine==0 && samples==(n%2?1024:128),"bad azimuth calibration order");
            ++n;
            const int count=cardinality(mask);
            for(int j=0;j<2;++j)cost->level[j]={double(samples),double(samples)*count,8LL*samples};
            auto v=fields(grid(),samples,density.empty()?ordinary:alt);
            if(!density.empty() && alt==3)for(auto& sample:v)
                sample.low[0][0]+=.001; // resolved but not the zero-variance sentinel
            for(size_t i=0;i<mask.size();++i)if(!mask[i])v[i]=AngularPilot{};
            return v;
        }
        void proposals(const std::vector<double>& a){density=a;}
    };
    const std::vector<Counts> first(x.size(),{4096,128,128,128});
    for(int k=0;k<3;++k){
        Mock f;
        f.ordinary=k==0?3:1;
        f.alt=k==2?3:1;
        auto current=regions;
        auto decision=plan.screen(f,m,x,first,current);
        check(f.n==(k==0?1:4),"unprofitable long survey or missing calibration");
        check(bool(decision.changed)==(k==2) && (!f.density.empty())==(k==2),
              "candidate not accepted or old proposal not restored");
        check(decision.skipped+current.count==int(x.size()),"rejected probes kept active");
    }
    m.previewAzimuth=false;
    check(ProposalSurvey(m,x,regions,125.).count==0,"explicit law was not preserved");
    m.previewAzimuth=true;
    m.cpu=true;
    check(ProposalSurvey(m,x,regions,125.).count==0,"tested a GPU-only law on a CPU");
    m.cpu=false;m.cap=1024;
    check(ProposalSurvey(m,x,regions,125.).count==0,"tested an unaffordable law");
    using S=ProposalSurvey;
    S::Pair current{{10.,8.,true},{30.,22.,true},1.},other{{7.,4.,true},{18.,14.,true},1.};
    check(S::approve(current,other,2.) && !S::approve(current,other,5.),
          "did not charge both azimuth pilots");
    other.confirmed.base=31.;
    check(!S::approve(current,other,2.),"accepted a more expensive direct fallback");
}
void sameDirectInterval(){
    auto m=model();
    const std::vector<double> x{40.,40.1,40.2,40.3,40.4,119.,119.1,119.2};
    Regions region(m,x);
    struct D{Counts counts={4096,256,128,128};};
    std::vector<D> rows(x.size());
    const Counts old=rows.front().counts;
    std::vector<Counts> before(x.size(),old);
    before[0][0]=before[2][0]=before[4][0]=before[5][0]=8192;
    auto plans=before;
    AngularControl empty(m,x,{},Prices{});
    check(empty.includeDirect(region,rows,before,plans,m.cap)==2 &&
          plans[1]==before[0] && plans[3]==before[0] && plans[6]==old,
          "direct interval was skipped or bridged a hole");
    plans=before;plans[2]=old;
    check(!empty.includeDirect(region,rows,before,plans,m.cap),"followed a deferred incident wave");
    plans=before;plans[1]=before[1];plans[3]=before[3];
    check(!empty.includeDirect(region,rows,before,plans,8192),"forced the cap on an accepted row");
    auto doubled=before;
    doubled[0][0]=8192;doubled[4][0]=8192;
    rows.front().counts=doubled.front();
    doubled[1][1]=512;
    plans=doubled;plans[1]=old;
    check(empty.includeDirect(region,rows,doubled,plans,m.cap)==1 && plans[1]==old,
          "direct recheck replaced an unfinished correction");
    before[3]=before[1]=old;plans=before;
    check(empty.includeDirect(region,rows,before,plans,m.cap)==2 && plans[1]==before[0],
          "missed a wave after a neighbour advanced earlier");
    // Seven adjacent early stops before the next anchor. A pending
    // extension on either side suffices. No re-trace or change to higher levels.
    const std::vector<double> y{40.,40.01,40.02,40.03,40.04,40.05,40.06,40.07,40.08};
    Regions band(m,y);
    std::vector<D> data(y.size());
    std::vector<Counts> intent(y.size(),old);
    intent.front()[0]=intent.back()[0]=8192;
    plans=intent;
    check(empty.includeDirect(band,data,intent,plans,m.cap,y,.081)==7 &&
          std::count(plans.begin(),plans.end(),intent.front())==9,"missed a short quiet band");
    plans=intent;
    check(!empty.includeDirect(band,data,intent,plans,m.cap,y,.079),"crossed a resolved angular gap");
    plans=intent;plans.back()=old;
    check(!empty.includeDirect(band,data,intent,plans,m.cap,y,.081),"crossed a deferred incident wave");
    plans=intent;
    data.front().counts=data.back().counts=intent.front();
    check(!empty.includeDirect(band,data,intent,plans,m.cap,y,.081),"launched a new incident wave");
    // A weak band between two ordinary direct runs, 33.05 degrees on
    // the 14,101-point grid. Every row must keep its own Mueller samples.
    std::vector<double> t;
    for(int k=2587;k<=2606;++k)t.push_back(k*180./14100.);
    Regions weak(m,t);
    data.assign(t.size(),D{});
    intent.assign(t.size(),old);
    intent.front()[0]=intent.back()[0]=2*old[0];
    plans=intent;
    const double gap=AngularControl::bridgeWidth(.4,112.2);
    check(empty.includeDirect(weak,data,intent,plans,m.cap,t,gap)==18 &&
          std::all_of(plans.begin(),plans.end(),[&](Counts n){return n==intent.front();}),
          "missed a quiet prefix shared across a diffraction lobe");
    plans=intent;
    check(empty.includeDirect(weak,data,intent,plans,m.cap,t,gap*.5)==0 && plans==intent,
          "updated through a gap wider than two diffraction widths");
    check(!AngularControl::bridgeWidth(.4,0.) && !AngularControl::bridgeWidth(-1.,1.),
          "invalid physical support received a positive width");
}
void gridBreaks(){
    auto m=model();
    auto x=std::vector<double>{0.,1.,1.1,1.3,1.4,174.8,174.85,174.9,175.,175.1,175.2,180.};
    const Regions r(m,x);
    check(!r.active.front() && !r.active.back() && r.span.size()==3 &&
          r.span[0].second==4 && r.span[1].second==7,"crossed a pole, a gap or an incidence change");
    check(Regions(m,{.01,.02}).count==0,"isolated pair was treated as a triple");
}
}
int main(){
    scattering();
    budget();
    prices();
    screenPrices();
    survey();
    sameDirectInterval();
    gridBreaks();
}

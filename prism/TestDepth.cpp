#include "Control.h"
#include "AngularControl.h"
#include "BatchPlan.h"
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
static void extendedPilot(){
    auto grid=fixture(".532","0");
    auto plate=grid.model(26);
    plate.H=17.71356272746;plate.D=125.9;
    check(!plate.plateCone(),"local depth test must retain original sampling");
    plate.extra=192;
    check(plate.plateCone() && grid.containsRearAngles(),"missed plate cone");
    auto other=plate;other.kind=2;
    check(!other.plateCone(),"bullet treated as a plate");
    other=plate;other.H=150.;
    check(!other.plateCone(),"column treated as a plate");
    other=plate;other.D=24.;other.H=7.;
    check(!other.plateCone(),"small particle treated as a large plate");
    {
        auto o=grid;
        o.a=0.;o.b=180.;o.tail=true;o.maxDepth=192;o.tau=1.e-7;
        o.epsilon=.01;
        const Counts shortPrefix{1024,128,128,128},protectedPrefix{8192,128,128,128};
        o.H=o.D=100.;
        for(int shape:{0,2,4}){
            o.kind=shape;
            auto m=o.model(40);
            check(m.beamAzimuth() && o.model(40,true).beamAzimuth(),"mixed mesh pilot proposal");
            check(o.shareTrace(m)==(shape!=0) && !o.shareTrace(o.model(64)),
                  "unverified deep shared trace plan");
            check(o.firstSample(m,90.)==shortPrefix,"mesh sample floor changed");
            check(!m.beamAzimuth({0.,15.,175.1,180.}) && m.beamAzimuth({0.,90.,180.}),
                  "mesh angular eligibility");
            check(m.guides(m.beamFirst()) && m.guides(m.beamLast()) &&
                  !m.guides(m.beamFirst()-.01) && !m.guides(m.beamLast()+.01),"guide boundary");
            auto u=m;u.cpu=true;check(!u.beamAzimuth(),"CPU beam proposal");
            check(!o.shareTrace(u),"CPU shared trace");
            u=m;u.mixed=false;check(!u.beamAzimuth(),"double beam proposal");
            u=m;u.phi=16;check(!u.beamAzimuth(),"non-warp detector packet");
            u=m;u.extra=u.depth+2;check(!u.beamAzimuth(),"local quadrature changed");
            u=m;u.H=u.D=79.*u.lambda;check(!u.beamAzimuth(),"small particle proposal");
            o.uniformAzimuth=true;check(!o.model(40).beamAzimuth(),"uniform override ignored");
            o.uniformAzimuth=false;
        }
        {
            auto prism=o;
            prism.kind=1;prism.H=398.1;prism.D=138.9;
            check(prism.shareTrace(prism.model(26)) && !prism.shareTrace(prism.model(96)),
                  "column trace policy");
            std::swap(prism.H,prism.D);
            check(!prism.shareTrace(prism.model(26)),"unexpected plate barrier");
        }
        {
            auto file=o;
            file.kind=0;file.H=file.D=200.*o.lambda;
            const auto m=file.model(40),p=file.model(40,true);
            check(m.beamAzimuth() && m.guides(6.) && !m.guides(5.999) &&
                  m.guides(172.) && !m.guides(172.001) && p.guides(6.) && p.guides(172.),
                  "extended convex-file guide interval");
            check(!m.resolvedControl && m.low==6 && m.pairDepth()==2 &&
                  m.guideDepth()==4 && m.controlScreen()==8.e-4 &&
                  m.sideStart()>180. && file.firstSample(m,12.)==shortPrefix,
                  "convex file inherited the built-in mesh law");
            auto large=file;
            large.D=256.*large.lambda;
            const auto guided=large.model(26),trial=large.model(26,true);
            {
                auto paired=large;
                paired.angleControl=true;
                check(paired.firstSample(guided,6.)==shortPrefix,"single-level prefix changed");
                paired.pairMiddle=true;
                for(double theta:{6.,6.32050,90.,172.})
                    check(paired.firstSample(guided,theta)==Counts{2048,128,128,128},
                          "guided mesh row accepted before the angular minimum");
                for(double theta:{0.,5.999,172.001,180.})
                    check(paired.firstSample(guided,theta)==shortPrefix,
                          "uniform prefix changed");
                check(paired.firstSample(m,12.)==shortPrefix,"small convex prefix changed");
                paired.orientationAuto=paired.angleAuto=true;
                check(paired.firstSample(guided,34.04681)==Counts{4096,128,128,128} &&
                      paired.firstSample(guided,5.999)==shortPrefix &&
                      paired.firstSample(m,34.)==shortPrefix,"adaptive proposal prefix");
                paired.cap=2048;
                check(paired.firstSample(guided,34.)==Counts{2048,128,128,128},
                      "adaptive proposal exceeded the sample cap");
            }
            auto mesh=guided;
            mesh.cap=65536;
            std::vector<double> dense{0.,5.999};
            for(int i=0;i<17;++i)dense.push_back(6.+.01*i);
            for(int i=0;i<18;++i)dense.push_back(171.84+.01*i);
            dense.push_back(180.);
            AngularControl panel(true,mesh,dense);
            check(!AngularControl(false,mesh,dense).enabled() &&
                  !AngularControl(true,m,dense).enabled() &&
                  !AngularControl(true,mesh,{0.,5.,90.,180.}).enabled() &&
                  panel.enabled(),"angular controls applied outside dense guided files");
            {
                const Counts start{4096,256,128,128},next{8192,512,256,256};
                std::vector<Row> rows(dense.size());
                for(auto& row:rows)row.counts=start;
                std::vector<Counts> proposals(dense.size(),start);
                proposals[9]=proposals[11]=next;
                auto goals=proposals;
                // Include an interior *anchor*, keeping the order and depth
                // decisions local. Disabled controls never reschedule it.
                check(!AngularControl(false,mesh,dense).includeIsolated(rows,proposals,goals) &&
                      goals==proposals,"disabled angular control joined an interval");
                check(panel.includeIsolated(rows,proposals,goals)==1 &&
                      goals[10]==Counts{8192,512,128,128} &&
                      goals[9]==next && goals[11]==next,"isolated anchor omitted");
                goals=proposals;
                goals[11]=start;
                check(!panel.includeIsolated(rows,proposals,goals),"borrowed a deferred neighbor");
                goals=proposals;
                proposals[10]=next;
                check(!panel.includeIsolated(rows,proposals,goals),"changed a deferred correction");
                proposals[10]=start;
                rows[10].counts[0]=2048;
                goals[10]=proposals[10]=rows[10].counts;
                check(!panel.includeIsolated(rows,proposals,goals),"joined a short pilot");
                rows[10].counts=start;
                for(int index:{2,18,19,35}){
                    proposals.assign(rows.size(),start);
                    proposals[index-1]=proposals[index+1]=next;
                    goals=proposals;
                    check(!panel.includeIsolated(rows,proposals,goals),"crossed a gap or guide boundary");
                }
                proposals.assign(rows.size(),start);
                proposals[4]=proposals[7]=next;
                goals=proposals;
                check(!panel.includeIsolated(rows,proposals,goals),"cascaded across two settled rows");
                proposals[7]=start;
                proposals[4]=proposals[6]=Counts{8192,256,256,128};
                goals=proposals;
                check(panel.includeIsolated(rows,proposals,goals)==1 &&
                      goals[5]==Counts{8192,256,128,128},"low prefix forced a higher correction");
                proposals[4]=proposals[6]=Counts{4096,512,128,128};
                goals=proposals;
                check(panel.includeIsolated(rows,proposals,goals)==1 &&
                      goals[5]==Counts{4096,512,128,128},"middle interval failed to join");
                proposals[4]=proposals[6]=Counts{mesh.cap,256,128,128};
                goals=proposals;
                check(!panel.includeIsolated(rows,proposals,goals),"forced a cap fallback");
                goals.pop_back();
                bool invalid=false;
                try{panel.includeIsolated(rows,proposals,goals);}catch(const std::runtime_error&){invalid=true;}
                check(invalid,"accepted a short neighbor plan");
            }
            std::vector<Counts> expected(dense.size(),shortPrefix);
            check(panel.targets(expected)==expected,"unexpected short angular reduction");
            expected[3][0]=32768;
            auto raw=panel.targets(expected);
            const auto* stencil=panel.spec(3);
            check(stencil && stencil->shared() && stencil->left==2 && stencil->right==10 &&
                  std::abs(stencil->weight-.125)<1.e-12 && raw[2][0]==32768 &&
                  raw[10][0]==32768 && raw[3][0]==4096 &&
                  raw[1]==shortPrefix && raw[19]==shortPrefix &&
                  !panel.spec(2)->shared(),"angular prefix did not respect grid boundaries");
            expected[3][1]=16384;
            check(panel.targets(expected)[3][0]==16384,"unpaired middle correction");
            expected[3][0]=mesh.cap;
            raw=panel.targets(expected);
            check(raw[3][0]==mesh.cap && raw[2][0]==32768 && raw[10][0]==32768 &&
                  !panel.spec(3)->shared(),"sample cap did not restore the direct estimator");
            bool rejected=false;
            expected[3][0]=32768;
            try{panel.targets(expected);}catch(const std::runtime_error&){rejected=true;}
            check(rejected,"decreasing logical control prefix");
            {
                std::vector<double> x;
                for(int i=0;i<33;++i)x.push_back(90.+.01*i);
                AngularControl dual(true,mesh,x,true);
                check(dual.enabled(),"missing dual control");
                std::vector<Counts> k(x.size(),shortPrefix);
                k[1]={32768,8192,128,128};
                k[17]={32768,16384,8192,256};
                auto got=dual.targets(k);
                check(got[1]==Counts{2048,2048,128,128} &&
                      got[17]==Counts{8192,8192,8192,256} &&
                      got[0]==Counts{32768,8192,128,128} &&
                      got[16]==Counts{32768,16384,128,128} &&
                      got[32]==got[16] && dual.spec(1)->sharedMiddle() &&
                      dual.spec(16)->logicalMiddle==128 &&
                      dual.evaluated(16,0,1)==16384,"missing paired angular terms");
                k[1][0]=mesh.cap;
                got=dual.targets(k);
                check(!dual.spec(1)->sharedMiddle() && got[1]==k[1] &&
                      got[0][1]==8192,"sample cap dropped an existing anchor");
                k[17][1]=8192;
                bool refused=false;
                try{dual.targets(k);}catch(const std::runtime_error&){refused=true;}
                check(refused,"decreasing middle prefix accepted");
            }
            {
                std::vector<double> x;
                for(int i=0;i<33;++i)x.push_back(90.+.01*i);
                AngularControl dual(true,mesh,x,true);
                std::vector<Counts> k(x.size(),shortPrefix);
                k[1]={32768,8192,128,128};
                k[2]={8192,512,128,128};
                k[17]={16384,1024,128,128};
                k[18]={8192,512,128,128};
                auto got=dual.targets(k);
                check(dual.reuseAvailable()==5 && !dual.reuseAvailable(),
                      "reusing the same anchors twice");
                check(dual.spec(16)->logical==32768 && dual.spec(16)->direct==32768 &&
                      dual.spec(16)->directMiddle==8192 && !dual.spec(16)->sharedMiddle() &&
                      dual.spec(32)->direct==16384 && dual.spec(32)->directMiddle==1024,
                      "leaving a short estimate at a fully traced support");
                check(dual.spec(2)->logical==32768 && dual.spec(2)->direct==2048 &&
                      dual.spec(2)->logicalMiddle==2048 && dual.spec(2)->directMiddle==512 &&
                      dual.spec(18)->logical==16384 && dual.spec(18)->logicalMiddle==1024,
                      "missing, unbalanced or too short angular supports");
                check(dual.spec(3)->logical==1024 && dual.spec(3)->logicalMiddle==128 &&
                      dual.spec(3)->direct==1024 && dual.spec(3)->directMiddle==128,
                      "reused a short immature prefix");
                for(size_t i=0;i<k.size();++i){
                    k[i][0]=dual.spec(i)->logical;
                    k[i][1]=dual.spec(i)->logicalMiddle;
                }
                check(got==dual.targets(k),"reuse added physical work");
                k[2][0]=mesh.cap;
                got=dual.targets(k);
                dual.reuseAvailable();
                check(!dual.spec(2)->shared() && !dual.spec(2)->sharedMiddle() &&
                      dual.spec(2)->direct==mesh.cap && got[2]==k[2],
                      "reuse changed the direct cap fallback");
                AngularControl single(true,mesh,x);
                single.targets(k);
                check(!single.reuseAvailable() && !AngularControl(false,mesh,x,true).reuseAvailable(),
                      "changed an unpaired estimator");
            }
            {
                std::vector<double> x;
                for(int i=0;i<33;++i)x.push_back(90.+.01*i);
                std::vector<Row> rows(x.size());
                const Counts start{32768,4096,128,128};
                for(auto& row:rows)row.counts=start;
                auto plans=std::vector<Counts>(x.size(),start);
                AngularControl dual(true,mesh,x,true);
                dual.targets(plans);
                plans[5][0]=plans[6][0]=mesh.cap;
                check(!dual.refineLocal(rows,plans) && plans[5][0]==mesh.cap,
                      "interrupted a common long trace");
                plans[5]=plans[6]=start;
                plans[0][0]=mesh.cap;
                check(!dual.refineLocal(rows,plans),"shortened a direct anchor");
                plans[0]=start;
                plans[6]={mesh.cap,mesh.cap,256,256};
                check(!dual.refineLocal(rows,plans),"postponed a required middle prefix");
                plans[6]={mesh.cap,8192,256,256};
                check(!AngularControl(false,mesh,x,true).refineLocal(rows,plans) &&
                      !AngularControl(true,mesh,x,false).refineLocal(rows,plans),
                      "changed an unpaired schedule");
                check(dual.refineLocal(rows,plans)==1 && plans[6]==Counts{32768,8192,256,256},
                      "missing direct refinement or dropped corrections");
                auto got=dual.targets(plans);
                check(got[6]==Counts{4096,2048,256,256} && got[0][0]==32768 &&
                      got[16][0]==32768 && dual.spec(6)->logical==32768,
                      "extra long anchor prefix in a local refinement");
                rows[6].counts=plans[6];
                plans[6][0]=mesh.cap;
                check(!dual.refineLocal(rows,plans) && dual.targets(plans)[6]==plans[6] &&
                      !dual.spec(6)->shared(),"repeated a local trial at fixed length");
                AngularControl ready(true,mesh,x,true);
                plans[6]=start;
                rows[6].counts=start;
                rows[0].counts[0]=plans[0][0]=mesh.cap;
                rows[16].counts[0]=plans[16][0]=mesh.cap;
                ready.targets(plans);
                plans[6][0]=mesh.cap;
                check(!ready.refineLocal(rows,plans),"ignored available anchor prefixes");
            }
            {
                // Long, isolated rear detector from the 223.9 um replay.
                // A second direct doubling must preserve all requested
                // corrections and leave the long support counts unchanged.
                auto tail=guided;
                tail.D=223.9;tail.lambda=.4;tail.cap=16777216;
                std::vector<double> x;
                for(int i=0;i<129;++i)x.push_back((27207+i)*180./28137.);
                AngularControl dual(true,tail,x,true,true);
                std::vector<Row> rows(x.size());
                const int N=2097152;
                std::vector<Counts> k(x.size(),Counts{N,32768,128,128});
                for(size_t i=0;i<k.size();++i)rows[i].counts=k[i];
                dual.targets(k);
                check(dual.spec(10)->direct==65536,"wrong rear replay geometry");
                k[10][0]=2*N;
                bool again=true;
                check(dual.refineLocal(rows,k,&again)==1 && !again && k[10][0]==N,
                      "first attempt not scheduled");
                dual.targets(k);
                check(dual.spec(10)->direct==131072,"first attempt not executed");
                k[10]=k[11]=Counts{2*N,65536,256,256};
                check(!dual.refineLocal(rows,k,&again) && !again && k[10][0]==2*N,
                      "second attempt postponed a shared prefix");
                k[11]=rows[11].counts;
                check(dual.refineLocal(rows,k,&again)==1 && again &&
                      k[10]==Counts{N,65536,256,256},"dropped a requested correction");
                const auto& targets=dual.targets(k);
                check(targets[10]==Counts{262144,8192,256,256} &&
                      targets[0][0]==N && targets[16][0]==N,
                      "second refinement increased its anchors");
                rows[10].counts=k[10];
                k[10][0]=2*N;
                check(!dual.refineLocal(rows,k,&again) && !again && k[10][0]==2*N,
                      "unbounded local retry");
                dual.targets(k);
                check(dual.spec(10)->logical==2*N,"lost normal prefix growth");
            }
            {
                // The two azimuth proposals can share the incidence trace,
                // but an interpolant must not cross the law or the pole.
                auto fixed=mesh;
                fixed.cap=131072;
                std::vector<double> x;
                for(int i=-32;i<=33;++i)x.push_back(172.+.01*i);
                for(int i=-33;i<=0;++i)x.push_back(180.+.01*i);
                AngularControl mainOnly(true,fixed,x,true);
                AngularControl both(true,fixed,x,true,true);
                std::vector<Counts> k(x.size(),{65536,8192,128,128});
                const auto a=mainOnly.targets(k),b=both.targets(k);
                check(a[31]==Counts{4096,2048,128,128} && a[31]==b[31] &&
                      both.spec(31)->right==32 && b[32]==k[32] &&
                      b[33]==k[33] && a[34]==k[34] &&
                      b[34]==Counts{2048,1024,128,128} &&
                      both.spec(34)->left==33 && both.spec(34)->right==49 &&
                      b[65]==k[65] && b[66]==k[66] &&
                      b[97]==Counts{8192,4096,128,128} && b[98]==k[98] &&
                      both.spec(97)->left==94 &&
                      both.spec(97)->right==98 && b[99]==k[99] &&
                      !both.spec(99)->shared(),"uniform rear segment crossed a law, a gap or the pole");
                k[35]={65536,16384,4096,128};
                k[36][0]=fixed.cap;
                const auto& c=both.targets(k);
                check(c[35]==Counts{4096,4096,4096,128} &&
                      c[36]==k[36] && !both.spec(36)->sharedMiddle() &&
                      c[33][1]==16384 && c[49][1]==16384,
                      "uniform control lost a matching prefix");
                check(!AngularControl(true,fixed,{172.,173.,179.99,180.},true,true).enabled(),
                      "short uniform interval accepted");
                std::vector<double> flank;
                for(int j=0;j<=32;++j)flank.push_back(177.+.005*j);
                AngularControl medium(true,fixed,flank,true,true);
                auto lo=medium.targets(std::vector<Counts>(flank.size(),k.front()));
                check(lo[1]==Counts{4096,2048,128,128} && medium.spec(1)->right==8,
                      "intermediate rear support spacing");
                auto larger=fixed;
                larger.D*=2.;
                AngularControl distant(true,larger,flank,true,true);
                lo=distant.targets(std::vector<Counts>(flank.size(),k.front()));
                check(lo[1]==Counts{2048,1024,128,128} && distant.spec(1)->right==16,
                      "rear support widths did not scale with the particle");
            }
            {
                auto g=guided;
                g.D=316.2;g.lambda=.4;g.cap=4194304;
                auto joint=large;
                const double dt=180./g.groupIntervals();
                std::vector<double> d{0.,dt*4096,dt*4150,dt*4223,dt*4224,175.,180.};
                check(joint.fieldCenters(g,d).empty(),"unexpected proposal sharing");
                joint.azimuthSpan=128;
                auto c=joint.fieldCenters(g,d);
                check(c.size()==d.size() && c.front()==-1. && c.back()==-1. && c[5]==-1. &&
                      c[1]==c[2] && c[2]==c[3] && c[3]!=c[4] &&
                      joint.fieldCenters(g,{d[2],d[4]})==std::vector<double>{c[2],c[4]} &&
                      joint.fieldCenters(g,{0.,180.}).empty(),
                      "fixed azimuth proposal moved at a new tile or a pole");
                g.angleGroups=true;
                check(g.groupStep()==48 && g.groupDivisor()==16 && g.groupAzimuthCenter(0.)==0. &&
                      g.groupAzimuthCenter(175.)==175. && g.groupAzimuthCenter(180.)==180.,
                      "outside the angular group domain");
                std::vector<double> x;
                for(int q=0;q<245;++q)x.push_back((49*400+q)*180./g.groupIntervals());
                AngularControl p(true,g,x,true,true);
                std::vector<Counts> k(x.size(),Counts{131072,8192,128,128});
                auto a=p.targets(k);
                check(a[0]==k[0] && a[48]==k[0] && a[49]==k[0] &&
                      a[24]==Counts{65536,4096,128,128} &&
                      a[1]==Counts{8192,2048,128,128} && p.spec(1)->pivot==24,
                      "wrong three-support schedule");
                for(size_t t=0;t<x.size();++t){
                    const auto *v=p.spec(t);
                    check(g.groupAzimuthCenter(x[t])==g.groupAzimuthCenter(x[v->left]) &&
                          g.groupAzimuthCenter(x[t])==g.groupAzimuthCenter(x[v->right]),
                          "different azimuth laws in one group");
                }
                k[4]={1048576,65536,1024,128};
                auto b=p.targets(k);
                check(b[24]==Counts{524288,32768,128,128} && b[0]==Counts{1048576,65536,128,128},
                      "missing direct prefixes of the center");
                p.reuseAvailable();
                for(size_t t=0;t<k.size();++t){
                    k[t][0]=p.spec(t)->logical;
                    k[t][1]=p.spec(t)->logicalMiddle;
                }
                k[4][0]=g.cap;
                check(p.targets(k)[4][0]==g.cap && !p.spec(4)->shared() &&
                      !p.spec(4)->sharedMiddle(),"lost full fallback at cap");
                // Shift the first detector with respect to the physical
                // grid and remove a row in the middle of a group.
                x.erase(x.begin(),x.begin()+7);
                x.erase(x.begin()+113);
                AngularControl shifted(true,g,x,true,true);
                check(shifted.enabled(),"test grid has no angular support");
                for(size_t t=0;t<x.size();++t){
                    const auto *v=shifted.spec(t);
                    check((t<113)==(v->left<113) && (t<113)==(v->right<113) &&
                          g.groupIndex(x[t])==g.groupIndex(x[v->left]) &&
                          g.groupIndex(x[t])==g.groupIndex(x[v->right]),"crossed group or gap");
                }
                g.D=112.2;
                check(g.groupStep()==16 && g.groupDivisor()==8,"lower group width");
                g.D=1000.;
                check(g.groupStep()==48 && g.groupDivisor()==32,"upper group width");
            }
            check(guided.meshControl && guided.low==12 && guided.guideDepth()==guided.low &&
                  guided.middle==24 && guided.depth==26 && guided.extra==192 &&
                  guided.pairDepth()==2 && guided.controlScreen()==8.e-4 &&
                  guided.guideScreen()==guided.controlScreen() && guided.middleFlux()==1.e-5 &&
                  guided.middleArea()==2.e-5 && !guided.resolvedControl && !guided.columnControl &&
                  guided.sideStart()>180. && !guided.apertureGuide() &&
                  large.firstSample(guided,90.)==shortPrefix,
                  "convex-file detector ladder");
            check(trial.meshControl && trial.low==guided.low && trial.guideDepth()==guided.guideDepth() &&
                  trial.seed!=guided.seed && trial.bins==0 && !guided.beamAzimuth({179.,180.}) &&
                  guided.beamAzimuth({92.}) && !large.model(18).meshControl,
                  "mesh pilot, active subset or short reference changed");
            auto original=[](const Options& run){
                const auto a=run.model(26);
                check(!a.meshControl && a.low==6 && a.guideDepth()==4,
                      "convex-file fallback changed");
            };
            auto variant=large;variant.uniformAzimuth=true;original(variant);
            variant=large;variant.im=.00042407;original(variant);
            variant=large;variant.phi=16;original(variant);
            variant=large;variant.cpu=true;original(variant);
            variant=large;variant.mixed=false;original(variant);
            variant=large;variant.epsilon=.04;original(variant);
            variant=large;variant.explicitAngles={0.,180.};variant.grid=2;original(variant);
            // Hold a whole correction pair, leave an already completed row
            // alone, and always advance at least one requested interval.
            std::vector<Row> current(4);
            current[0].counts={4096,256,128,128};
            current[1].counts={4096,128,128,128};
            current[2].counts={1024,128,128,128};
            current[3].counts={8192,512,256,128};
            std::vector<Counts> goals{{8192,512,256,256},{4096,256,128,128},
                                     current[2].counts,current[3].counts};
            const auto planned=goals;
            check(groupIncidentPrefixes(current,goals)==1 && goals[0]==current[0].counts &&
                  goals[1]==planned[1] && goals[2]==planned[2] && goals[3]==planned[3],
                  "shared incidence group lost a correction");
            current[1].counts=goals[1];
            goals[0]=goals[1]=planned[0];
            check(groupIncidentPrefixes(current,goals)==0 && goals[0]==planned[0] &&
                  goals[1]==goals[0],"ready prefixes failed to advance together");
            current[0].counts=current[1].counts=goals[0];
            check(!groupIncidentPrefixes(current,goals),"settled rows were rescheduled");
            large.cap=16777216;large.grid=4097;large.rounds=138;
            check(!large.canGroupPrefixes(0,2048,2048) &&
                  large.canGroupPrefixes(0,4096,2048) &&
                  !large.canGroupPrefixes(69,4096,2048),"ignored remaining round budget");
            file.uniformAzimuth=true;
            check(!file.model(40).beamAzimuth(),"uniform file proposal");
            file.uniformAzimuth=false;
            file.im=.00042407;
            check(!file.model(40).guides(10.) && !file.model(40).guides(170.),
                  "absorbing file guide changed");
        }
        for(int shape:{2,4}){
            o.kind=shape;
            o.H=o.D=200.*o.lambda;
            auto m=o.model(40),p=o.model(40,true);
            const double first=shape==2?21.:20.;
            check(m.apertureGuide()==(shape==2) && p.apertureGuide()==m.apertureGuide(),
                  "different aperture laws in pilot and production");
            check(!m.apertureGuide({0.,20.,172.01,180.}) &&
                  m.apertureGuide({21.,172.})==(shape==2),"angular support of aperture proposal");
            check(m.beamAzimuth() && m.guides(first) && !m.guides(first-.001) &&
                  m.guides(m.beamLast()) && !m.guides(m.beamLast()+.001),"extended guide interval");
            check(m.low==10 && m.guideDepth()==6 && m.controlScreen()==2.e-4 &&
                  p.low==m.low && p.guideDepth()==m.guideDepth() && m.middle==24 &&
                  m.depth==40 && m.extra==192,"mismatched control levels");
            auto smallCap=o;
            smallCap.cap=2048;
            check(o.firstSample(m,first)==Counts{4096,128,128,128} &&
                  o.firstSample(m,first-.001)==shortPrefix &&
                  smallCap.firstSample(smallCap.model(40),first)==Counts{2048,128,128,128},
                  "resolved mesh prefix or orientation limit");
            auto loose=o;
            loose.epsilon=.02;
            check(loose.firstSample(loose.model(40),first)==shortPrefix,"loose mesh prefix");
            auto sparse=o;
            sparse.grid=2;sparse.explicitAngles={0.,180.};
            auto onlyPoles=sparse.model(40);
            check(!onlyPoles.beamAzimuth() && onlyPoles.low==m.low &&
                  onlyPoles.controlScreen()==m.controlScreen(),"tile-dependent control");
            check(m.sideStart()==(shape==4?175.:173.) && onlyPoles.sideStart()==m.sideStart() &&
                  p.sideStart()==m.sideStart(),"tile-dependent side sampling");
            check(m.beamLast()==(shape==4?175.:179.) && m.guides(m.sideStart()) &&
                  !m.guides(179.001),"changed azimuth interval around the side proposal");
            if(shape==2){
                auto sparseTail=o;
                sparseTail.grid=3;sparseTail.explicitAngles={0.,175.,180.};
                check(sparseTail.model(40).beamAzimuth() && !sparseTail.model(40).apertureGuide(),
                      "no aperture moments on a disconnected grid outside their support");
                auto otherCutoff=o;
                otherCutoff.tau=1.e-6;
                check(!otherCutoff.model(40).apertureGuide(),"changed custom cutoff proposal");
                check(otherCutoff.model(40).sideStart()>180. &&
                      otherCutoff.model(40).beamLast()==173.,"custom cutoff changed the cone");
            }
            o.uniformAzimuth=true;
            auto uniform=o.model(40);
            check(!uniform.beamAzimuth() && uniform.sideStart()>180. && uniform.low==6 &&
                  uniform.controlScreen()==8.e-4,"uniform sampler override");
            o.uniformAzimuth=false;
            o.H=o.D=199.*o.lambda;
            m=o.model(40);
            check(!m.guides(first) && m.sideStart()>180. && m.low==6 && m.guideDepth()==4 &&
                  m.controlScreen()==8.e-4,"small mesh control changed");
        }
        o.kind=1;
        for(bool thin:{false,true}){
            auto prism=o;
            prism.H=(thin?20.:220.)*o.lambda;
            prism.D=(thin?220.:80.)*o.lambda;
            const auto guided=prism.model(64);
            check(guided.pairDepth()==6 && guided.depth==64 && guided.extra==192,
                  "prism pair or final depth changed");
            if(thin){
                check(!guided.columnControl && guided.guideDepth()==6 && guided.low==10 &&
                      guided.middle==24 && guided.controlScreen()==8.e-4 &&
                      guided.guideScreen()==8.e-4 && guided.middleFlux()==1.e-5 &&
                      guided.middleArea()==2.e-5,"plate control levels");
            }else{
                for(auto m:{guided,prism.model(64,true),prism.model(96),prism.model(192)})
                    check(m.columnControl && m.guideDepth()==14 && m.low==18 &&
                          m.middle==36 && m.guideDepth()<=m.low && m.pairDepth()==6 &&
                          m.controlScreen()==1.e-4 && m.guideScreen()==m.controlScreen() &&
                          m.middleFlux()==4.e-6 && m.middleArea()==8.e-6 &&
                          m.depth>=64 && m.extra==prism.reference(m.depth),"column control ladder");
                check(prism.model(40).low==10 && !prism.model(40).columnControl &&
                      prism.model(40).middle==24,"column short ladder");
                auto sparse=prism;sparse.explicitAngles={5.,160.,180.};sparse.grid=3;
                check(!sparse.model(96).beamAzimuth() && sparse.model(96).columnControl &&
                      sparse.model(96).middle==36,"control depends on detector selection");
                auto other=prism;other.H=other.D=220.*o.lambda;
                check(!other.model(64).columnControl,"equiaxed column changed");
                other=prism;other.epsilon=.02;
                check(!other.model(64).columnControl,"coarse tolerance changed");
                other=prism;other.tau=1.e-6;
                check(!other.model(64).columnControl,"custom threshold changed");
            }
            auto dense=prism;
            dense.im=.00042407;
            check(dense.model(64).low==6 && dense.model(64).guideDepth()==4,"absorbing prism levels");
            prism.classicAzimuth=true;
            check(prism.model(64).low==6 && prism.model(64).guideDepth()==4,"classic control levels");
        }
        o.H=o.D=100.;
        auto solid=o.model(40);
        check(o.firstSample(solid,44.)==protectedPrefix && o.firstSample(solid,124.)==protectedPrefix &&
              o.firstSample(solid,43.99)==shortPrefix && o.firstSample(solid,124.01)==shortPrefix,
              "column prefix crossed the proposal boundary");
        check(solid.beamAzimuth({44.,124.}) && solid.guides(44.) && solid.guides(124.) &&
              !solid.beamAzimuth({0.,43.99,124.01,175.,180.}),"column proposal interval");
        solid.H=solid.D=139.*solid.lambda;
        check(!solid.beamAzimuth(),"small column changed");
        o.H=14.;
        solid=o.model(40);
        check(o.firstSample(solid,6.)==protectedPrefix && o.firstSample(solid,174.)==protectedPrefix &&
              o.firstSample(solid,5.99)==shortPrefix && o.firstSample(solid,174.01)==shortPrefix,
              "plate prefix crossed the proposal boundary");
        auto looser=o;looser.epsilon=.02;
        check(looser.firstSample(solid,90.)==shortPrefix,"loose prefix");
        auto limited=o;limited.cap=2048;
        check(limited.firstSample(solid,90.)==Counts{2048,128,128,128},"guided sample cap ignored");
        auto classic=solid;classic.guideAzimuth=false;
        check(o.firstSample(classic,90.)==shortPrefix,"classic prefix");
        check(solid.beamAzimuth() && solid.guides(6.) && solid.guides(174.) &&
              !solid.beamAzimuth({0.,5.99,174.01,179.5,180.}),"plate proposal interval");
        check(solid.plateCone() && solid.basalPole(),"plate incidence distribution lost");
        solid.D=99.*solid.lambda;
        check(!solid.beamAzimuth(),"small plate changed");
        o.classicAzimuth=true;
        check(!o.model(40).beamAzimuth() && o.model(40).plateCone(),"solid override ignored");
        o.classicAzimuth=false;
        o.H=67.;check(!o.model(40).beamAzimuth(),"unprofiled aspect ratio");
        o.H=o.D=100.;
        o.kind=2;o.grid=3;o.explicitAngles={0.,16.,180.};
        check(!o.model(40).beamAzimuth(),"empty angular intersection");
        o.explicitAngles[1]=100.;
        check(o.model(40).beamAzimuth(),"missed isolated angle");
    }
    grid.explicitAngles={0.,174.9,180.};grid.grid=3;
    check(!grid.containsRearAngles(),"sparse grid has no angle in the open cone");
    grid.explicitAngles[1]=175.;
    check(grid.containsRearAngles(),"missed the first angle in the cone");
    constexpr double limit=.0025;
    std::vector<Statistics> rows(3);
    std::vector<int> counts(3,128);
    // Actual 60-degree pilot for a 31.62 x 20.35 bullet at 0.355 um.
    rows[1].change=.0010962893916099392;
    rows[1].paired=.003110033709141992;
    rows[0].change=limit;
    rows[0].paired=limit;
    rows[2].change=.0032;
    rows[2].paired=.0073;
    auto step=[&](int cap=16384){return depthPilotStep(rows,limit,cap,counts);};
    check(step()==PilotAction::deepen && counts==std::vector<int>({128,128,128}),
          "a resolved discrepancy did not advance depth immediately");
    rows[2].change=.001;
    rows[2].paired=.003;
    check(step()==PilotAction::refine && counts==std::vector<int>({128,256,256}),
          "pilot changed a settled row");
    rows[2].paired=limit;
    for(int n:{512,1024,2048}){
        check(step()==PilotAction::refine && counts==std::vector<int>({128,n,256}),
              "pilot must extend only the remaining uncertain angle");
        if(n==1024)check(step(n)==PilotAction::limit && counts[1]==n,"user sample cap ignored");
    }
    check(step()==PilotAction::limit && counts[1]==2048,"uncertain pilot was accepted at its cap");
    rows[1].paired=limit;
    check(step()==PilotAction::accept && counts==std::vector<int>({128,2048,256}),
          "resolved pilot was not accepted");
}
static void iceSchedule(){
    auto o=fixture(".532","0");
    o.tail=true;o.maxDepth=192;o.epsilon=.01;o.a=0.;o.b=180.;
    o.tile=2048;o.grid=10603;o.kind=4;o.D=112.2;
    check(o.depthFloor()==40 && o.reference(40)==192 && o.nextDepth(40)==64,"droxtal start");
    check(o.firstThetaIndex()==10240 && o.thetaIndex(362)==10602 && o.thetaIndex(363)==0,
          "backward block index");
    o.D=100.;check(o.depthFloor()==26,"smaller droxtal");
    o.kind=2;o.H=100.;check(o.depthFloor()==64,"bullet start");
    o.epsilon=.02;check(o.depthFloor()==26,"looser request");o.epsilon=.01;
    o.im=.00042407;check(o.iceStart()==0,"strong absorption");o.im=0.;
    o.b=150.;check(o.firstThetaIndex()==0 && o.iceStart()==0,"no backscatter");
    o.b=180.;o.kind=1;check(o.firstThetaIndex()==0 && o.iceStart()==0,"solid prism");
    const Counts pole{8192,128,128,128},regular{1024,128,128,128};
    check(o.model(40,true).basalPole() && o.firstSample(o.model(40),180.)==pole &&
          o.firstSample(o.model(40),179.99999)==regular,"column pole only");
    o.D=600.;
    check(o.model(40).basalPole() && o.firstSample(o.model(40),180.)==pole,"plate pole");
    o.cap=2048;
    check(o.firstSample(o.model(40),180.)==Counts{2048,128,128,128},"pole exceeded cap");
    o.cap=16384;o.epsilon=.02;
    check(o.firstSample(o.model(40),180.)==regular,"loose pole prefix");
    o.epsilon=.01;o.tail=false;
    check(!o.model(40).basalPole() && o.firstSample(o.model(40),180.)==regular,"local pole");
    o.tail=true;o.kind=4;
    check(!o.model(40).basalPole() && o.firstSample(o.model(40),180.)==regular,"mesh pole");
    o.D=100.;
    o.kind=4;o.explicitAngles={0.,180.};
    check(o.firstThetaIndex()==0 && o.iceStart()==0,"explicit angles");
    {
        auto subset=o;
        subset.grid=3;subset.H=subset.D=220.*o.lambda;
        subset.explicitAngles={0.,174.9,180.};
        check(subset.iceStart()==0,"file skipped the back cone");
        subset.explicitAngles[1]=175.;
        check(subset.iceStart()==40 && subset.firstThetaIndex()==0,"rear file start");
        subset.explicitAngles={175.5,179.,179.2};
        subset.a=175.5;subset.b=179.2;subset.epsilon=.005;
        check(subset.depthFloor()==40,"droxtal partial back cone");
        subset.kind=2;
        check(subset.depthFloor()==64,"bullet partial back cone");
        subset.explicitStart=true;
        check(subset.iceStart()==0,"explicit depth overridden");
        subset.explicitStart=false;subset.explicitAngles.clear();
        check(subset.depthFloor()==64,"matching angular range");
    }
    o.explicitAngles.clear();o.checkpoint=true;
    check(o.firstThetaIndex()==0,"checkpoint order");o.checkpoint=false;
    // Split a block at runtime, including a last block shorter than the
    // critical band and a grid with no partial block at all.
    for(int n:{1,8,33,2048,2049,4096,4097,4128,4129,10603,13352}){
        o.grid=n;
        std::vector<int> seen(n);
        for(int ordinal=0;ordinal<n;){
            int j=o.thetaIndex(ordinal),end=o.blockEnd(j,ordinal==0?1024:701);
            check(j<end && end<=n,"empty interval");
            for(;j<end;j++,ordinal++)
                check(o.thetaIndex(ordinal)==j && ++seen[j]==1,"skipped or repeated row");
        }
        check(std::count(seen.begin(),seen.end(),1)==n,"incomplete grid");
    }
}
static void incidencePackets(){
    Model m{100.,42.04,.532,1.3116,1.4898e-9,1.e-7,.004,6,24,96,192,
            32,128,82091,16777216,true,false,true};
    Counts baseline{512,409,64,64},large{4096,2048,512,512},regular{4096,1024,256,256};
    auto plan=[&](int panels,bool convex=true,double last=160.,unsigned budget=2800){
        return incidentPlan(m,panels,convex,last,budget,baseline);
    };
    const Counts column{4096,2048,1024,1024};
    check(columnPacketLimit(256,174.99)==1024 && columnPacketLimit(257,90.)==512,
          "column active group width");
    check(columnPacketLimit(1,175.)==512 && columnPacketLimit(1,179.99)==512 &&
          columnPacketLimit(1,180.)==1024,"rear cone includes exact pole");
    check(plan(0)==column && plan(0,true,180.)==column,"column incidence packets");
    check(plan(0,true,180.,2799)==large && plan(0,true,180.,2699)==regular &&
          plan(0,true,180.,1500)==baseline,"column headroom");
    m.batchLimit=128;
    check(plan(0)==Counts{128,128,128,128},"explicit column ceiling");
    m.batchLimit=2048;
    check(plan(0)==Counts{2048,2048,1024,1024},"ceiling enlarged a packet");
    m.batchLimit=0;
    m.depth=192;m.extra=256;
    check(plan(0)==Counts{4096,2048,1024,512},"separate deep reference packet");
    m.depth=224;m.extra=288;
    check(plan(0)==large,"unmeasured depth");
    m.depth=96;m.extra=192;
    m.mixed=false;
    check(plan(0)==baseline,"double reference");
    m.mixed=true;m.phi=64;
    check(plan(0)==large,"nonstandard azimuth count");
    m.phi=32;m.D=19.;
    check(plan(0)==large,"untested column aspect ratio");
    m.D=120.;
    check(plan(0)==large,"plate near unit aspect ratio");
    m.D=700.;
    check(plan(0)==large && plan(0,true,175.)==baseline,"grazing plate");
    m.D=950.;
    check(plan(0)==baseline,"very thin plate");
    check(plateLimits(m,2800,192,32)==PlateLimits{},"low memory guard");
    check(plateLimits(m,5600,192,32)==PlateLimits{512,128,16},"plate sector limits");
    check(plateLimits(m,8192,128,60)==PlateLimits{512,256,64},"plate batch ceilings");
    m.batchLimit=30;
    check(plateLimits(m,8192,160,50)==PlateLimits{30,30,30},"plate override ignored");
    m.batchLimit=0;
    m.kind=2;m.D=42.04;
    check(plateLimits(m,8192,160,60)==PlateLimits{},"plate tuning on a bullet");
    check(plan(13)==large && plan(13,true,180.,2400)==regular,"bullet packets");
    m.kind=4;
    check(plan(20)==regular && plan(20,false)==baseline,"droxtal packets");
    m.kind=0;
    check(plan(24)==regular && plan(25)==baseline,"unfamiliar mesh");
    m.batchLimit=32;
    check(plan(24)==Counts{32,32,32,32},"explicit packet ceiling");
    m.batchLimit=0;m.cpu=true;
    check(plan(24)==baseline,"CPU reference");
    m.cpu=false;m.extra=m.depth+2;
    check(plan(24)==baseline,"standard depth packets");
}
int main(){
    incidencePackets();
    extendedPilot();
    iceSchedule();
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
    check(refineOnGrid(.02184,.06048,.01),"noisy 174.75-degree pilot");
    check(!refineOnGrid(.031,.035,.01),"resolved pilot");
    Statistics s{};
    s.change=.018;s.paired=.055;s.scaled=.18;
    check(!rejectDepth(s,512,1<<20,.01),"no premature global restart");
    check(!rejectDepth(s,8192,1<<20,.01),"uncertain at doubled sample");
    s.scaled=.01;s.change=.012;s.paired=.016;
    check(!rejectDepth(s,16384,1<<20,.01),"crossing interval");
    s.paired=.0128;
    check(rejectDepth(s,4096,1<<20,.01),"resolved increase");
    s.change=.006;s.paired=.011;
    check(rejectDepth(s,65536,1<<20,.01)&&rejectDepth(s,512,512,.01),"finite limit");
    s.paired=.01;
    check(!rejectDepth(s,65536,1<<20,.01),"tight resolved bound");
    std::cout<<"depth policy and grid passed\n";
}

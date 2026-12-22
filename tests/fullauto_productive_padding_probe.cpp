// Check prefetch placement when a two-row request has one uncached angle.
#include "../src/FullAuto.cpp"
int main(){
    using namespace FullAuto;
    try{
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);
        e.nonconvexGeometry=true;e.controls=false;e.coherent=true;e.phi=8;e.seeds.assign(production,production+8);
        setenv("MBS_FULLAUTO_PRODUCTIVE_PADDING","1",1);e.ConfigurePlanning(true);
        Engine::WorkRequest request{512,0,12,0,{0,179.5}};
        auto& demand=e.paddingDemand[{12,8}];demand.counts[179.5]=256;
        demand.angles[256]={100,179.375,179.5,179.625};
        std::vector<std::set<double>> covered(8,std::set<double>{0,179.375});
        auto choose=[&]{return e.PrefixPadding(request,covered,179.5,0,e.seeds.data());};
        Require(choose()==179.625,"compatible uncovered direction missed");
        covered[3].insert(179.5);Require(choose()==0,"partly complete exact request changed");covered[3].erase(179.5);
        covered[0].erase(0);Require(choose()==0,"missing reference row");covered[0].insert(0);
        covered[7].insert(179.625);Require(choose()==0,"partial secondary coverage or distant row selected");covered[7].erase(179.625);
        e.controls=true;Require(choose()==0,"analytic weights require original grid");e.controls=false;
        request.pairedDepth=10;Require(choose()==0,"paired source changed");request.pairedDepth=0;
        Require(e.PrefixPadding(request,covered,179.5,0,training)==0,"pilot row selected");
        e.phi=4;Require(choose()==0,"azimuth mismatch");e.phi=8;
        e.nonconvexGeometry=false;e.ConfigurePlanning(true);Require(choose()==0,"convex schedule changed");
        unsetenv("MBS_FULLAUTO_PRODUCTIVE_PADDING");e.nonconvexGeometry=true;e.ConfigurePlanning(true);
        Require(choose()==0,"option unexpectedly active");
        e.productivePadding=e.automaticJoinedRosette=e.kernel.pipeline=e.local=e.incremental=true;
        e.angularCache=e.balancedCorrection=true;e.cutoffPolicy="staged-trace";e.target=18;
        e.orientationBlock=65536;e.depthSharing=false;
        const auto eligible=[&](){return e.CanUseSeedGrids(2048,0,14,0,e.seeds.data());};
        Require(eligible()&&!e.CanUseSeedGrids(2048,1024,14,0,e.seeds.data())&&
            !e.CanUseSeedGrids(2048,0,14,12,e.seeds.data())&&!e.CanUseSeedGrids(2048,0,16,0,e.seeds.data())&&
            !e.CanUseSeedGrids(2048,0,14,0,training),"partial grids escaped the production base");
        e.controls=true;e.sharedMeans=false;Require(!eligible(),"local analytic means on another grid");
        e.controls=false;e.coherent=false;Require(!eligible(),"incoherent grid changed");
        e.coherent=true;e.phiCutoffPilot=true;Require(!eligible(),"pilot grid changed");
        e.phiCutoffPilot=false;e.automaticJoinedRosette=false;Require(!eligible(),"different geometry changed");
        const std::vector<double> angles={100,101,102,103,104};
        covered.assign(8,{});
        for(size_t i=0;i<5;++i)covered[i]={100,102,104};
        covered[5]={100,101,102,103};
        covered[6]={100,101,102,103,104};
        Engine::SeedGrids grids;grids.Select(covered,e.seeds.data(),angles);
        Require(grids.subsets.size()==5&&!grids.Defer(e.seeds[5],"")&&!grids.Defer(e.seeds[6],"")&&
                !grids.Defer(e.seeds[7],""),"repacked a singleton, finished seed or fresh seed");
        Require(!grids.Defer(e.seeds[1],"."),"incomplete parent command was changed");
        for(size_t i=0;i<5;++i)
            Require(grids.Defer(e.seeds[i],"/dev/null/nonexistent-job"),"failed to use signed seed rows");
        Require(grids.deferred.size()==1&&grids.deferred.begin()->first==std::vector<double>({101,103})&&
                grids.deferred.begin()->second==std::vector<unsigned>(e.seeds.begin(),e.seeds.begin()+5),
                "equal missing grids not batched in seed order");
        {
            std::vector<std::set<double>> partial(8);
            partial[0]=partial[1]={100,101,102,103};
            partial[2]={100,102,103};
            partial[3]={100,103};
            Engine::SeedGrids single;single.Select(partial,e.seeds.data(),angles);
            for(size_t i=0;i<3;++i)
                Require(single.subsets.at(e.seeds[i])==std::vector<double>({101,104}),
                        "wrong companion for a single fresh anchor");
            Require(single.subsets.size()==4&&single.subsets.at(e.seeds[3])==std::vector<double>({101,102,104})&&
                    !single.Defer(e.seeds[0],"."),"lost an original singleton request");
            partial.assign(8,{100,101,102,103});
            Engine::SeedGrids alone;alone.Select(partial,e.seeds.data(),angles);
            Require(alone.subsets.empty(),"invented a companion with no outstanding work");
        }
        // Two expensive neighbours of a failing interpolated row. Retaining
        // their observations must never mean dropping them from the estimate.
        e.maxCount=1048576;e.automaticJoinedRosette=true;
        const std::vector<size_t> ids={0,1,2,3,4};
        std::vector<int> n={32768,32768,32768,262144,262144};
        std::vector<std::pair<size_t,double>> weights={{0,.2},{1,.4},{2,.2},{3,.1},{4,.1}};
        auto candidate=[&](double tail,double amplitude=1.){
            AdaptiveData d;d.levels.assign(1,Samples(8,Matrix(5)));
            std::array<double,8> base,total;
            for(int seed=0;seed<8;++seed){
                total[seed]=seed%2?1.:-1.;base[seed]=amplitude*total[seed];
                for(int i=0;i<5;++i)d.levels[0][seed][i][0]=10+
                    total[seed]*(i<3?(amplitude-tail)/.8:tail/.2);
            }
            const double a=(1-std::sqrt(.5))*amplitude;
            auto plan=ShorterBaseSupport(e,n,ids,d,weights,0,0,base,total,8*a*(2-a)/7);
            const auto samples=WeightedLevels(d,ids,weights);
            for(int seed=0;seed<8;++seed)
                Require(std::abs(samples[0][seed][0][0]-10-base[seed])<1e-12,"lost retained samples");
            return plan;
        };
        auto fast=candidate(-.06);
        Require(fast.growing==std::vector<size_t>({0,1,2})&&fast.retainedGain>=1&&
                fast.PriceFraction()==.5,"unnecessary expensive tail");
        Require(candidate(.06).growing.empty()&&candidate(-.11).growing.empty()&&
                candidate(-.06,.25).growing.empty(),"weakly predicted gain");
        n[2]=131072;Require(candidate(-.06).growing.empty(),"expensive remainder");n[2]=32768;
        e.thetaPhi[4]=16;Require(candidate(-.06).growing.empty(),"mixed phi");e.thetaPhi.clear();
        e.automaticJoinedRosette=false;
        Require(candidate(-.06).growing.empty()&&candidate(-.04).growing.size()==3&&
                candidate(-.04).PriceFraction()==.70,"other geometry changed");
        std::cout<<"PASS fullauto productive singleton padding\n";return 0;
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}

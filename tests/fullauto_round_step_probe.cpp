// Scheduling regressions only. Timing and coverage fixtures do not
// claim optical convergence or measured GPU speedup.
#include "../src/FullAuto.cpp"
using namespace FullAuto;
namespace {
void Init(Engine& e,const std::string& root){
    e.root=root;e.signature="round-prefix-step-probe";Directory(root);
    e.exe="/bin/true";e.binaryHash=FileHash(e.exe);e.controls=false;
    e.depthSharing=false;e.gpus={""};e.seeds.assign(production,production+8);
    e.local=true;e.incremental=true;e.angularCache=true;e.orientationBlock=256;
    e.phi=1;e.target=6;e.initial=2048;e.maxCount=65536;
    e.theta.clear();for(size_t i=0;i<32;++i)e.theta.push_back(150+i*.1);
}
void Coverage(Engine& e,double seconds){
    for(int offset=0;offset<2048;offset+=256)for(unsigned seed:e.seeds){
        Job job;e.SetSampling(job,256,seed,6,e.theta,false);job.offset=offset;
        job.identity=Number(offset)+"_"+Number(seed);job.folder=e.root+"/fake_"+job.identity;
        job.seconds=seconds;job.traceSeconds=.01;job.diffractionSeconds=seconds-.01;
        e.CacheJob(job);
    }
}
void CheckBounds(const Budgets& before,const Budgets& wanted,const Budgets& after){
    for(size_t l=0;l<before.size();++l)for(size_t r=0;r<before[l].size();++r)
        Require(after[l][r]>=before[l][r]&&after[l][r]<=wanted[l][r]
            &&!(after[l][r]&(after[l][r]-1)),"invalid/shrinking selected prefix");
}
void Run(const std::string& root,double timing,bool pair,bool expectWithin){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=true;
    if(timing>0)Coverage(e,timing);
    std::vector<size_t> ids;Statistics stats;stats.interval.resize(e.theta.size());stats.ratioInterval.resize(e.theta.size());
    std::vector<RoundOutputPriority> groups;
    for(size_t r=0;r<e.theta.size();++r){ids.push_back(r);stats.interval[r][0]=.1;}
    for(size_t r=0;r<e.theta.size();r+=pair?2:1)
        groups.push_back({1.-r*.01,pair?std::vector<size_t>{r,r+1}:std::vector<size_t>{r}});
    Budgets current(1,std::vector<int>(32,2048)),wanted(1,std::vector<int>(32,8192)),selected=wanted;
    const auto seeds=e.seeds;AdditionalWork work(e,e.seeds.data());
    BoundRoundWork(e,work,current,selected,{6},ids,stats,{}, {},nullptr,groups);
    CheckBounds(current,wanted,selected);Require(e.seeds==seeds&&e.seeds.size()==8,"replica selection changed");
    for(const auto& group:groups)for(size_t r:group.nodes)
        Require(selected[0][r]==selected[0][group.nodes.front()],"complete paired cohort split");
    const auto receipt=Read(root+"/round_work_limit.json");
    if(!timing){
        Require(selected[0][0]==8192&&selected[0][2]==2048,"unknown-cost complete-cohort fallback changed");
        Require(receipt.find("\"bounded_prefix_step_applied\":false")!=std::string::npos,"unknown cost was treated as measured");
    }else{
        const auto forecast=work.Forecast(BudgetRequests(e,{6},selected,ids));
        Require(selected[0][0]==4096,"oversized highest-priority cohort did not receive one 2x step");
        Require(forecast.profiled&&(forecast.seconds<=1800)==expectWithin,"forecast budget receipt inconsistent");
        Require(receipt.find("\"bounded_prefix_step_applied\":true")!=std::string::npos,"shortened-prefix receipt absent");
        if(expectWithin&&!pair)Require(selected[0][1]==4096&&selected[0][2]==4096,
            "remaining budget did not widen to other whole ranked cohorts");
        if(!expectWithin&&!pair){
            auto singleton=current;singleton[0][0]=4096;
            const auto one=work.Forecast(BudgetRequests(e,{6},singleton,ids));
            Require(selected[0][1]==4096&&selected[0][2]==2048&&forecast.jobs<=one.jobs&&forecast.seconds<=one.seconds,
                "irreducible prefix wasted its second native row or increased forecast cost");
        }
        for(int count:selected[0])Require(count==2048||count==4096,"one-step growth bound lost");
        std::cout<<"known_timing="<<timing<<" paired_cohort="<<pair<<" forecast_seconds="<<forecast.seconds<<'\n';
    }
    // Replay of the same frozen metadata must choose exactly the same plan.
    auto repeated=wanted;BoundRoundWork(e,work,current,repeated,{6},ids,stats,{}, {},nullptr,groups);
    Require(repeated==selected,"selection depends on proposal traversal history");
}
void LastFloorEvaluation(const std::string& root){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);Coverage(e,280);
    e.roundLimit=512;std::vector<size_t> ids;Statistics stats;
    stats.interval.resize(e.theta.size());stats.ratioInterval.resize(e.theta.size());
    for(size_t i=0;i<e.theta.size();++i){ids.push_back(i);stats.interval[i][0]=.1;}
    Budgets current(1,std::vector<int>(ids.size(),2048)),floor(1,std::vector<int>(ids.size(),4096));
    AdditionalWork work(e,e.seeds.data());
    for(int round:{509,510}){
        e.executionRound=round;auto selected=floor;
        BoundRoundWork(e,work,current,selected,{6},ids,stats);
        Require((selected==floor)==(round==510),"minimum-only work lost its last evaluation or escaped limiting too soon");
        CheckBounds(current,floor,selected);
    }
    Require(Read(root+"/round_work_limit.json").find("last_evaluation_requires_all_planned_prefixes")!=std::string::npos,"missing final floor decision");
    auto excess=floor;excess[0].front()*=2;auto selected=excess;
    BoundRoundWork(e,work,current,selected,{6},ids,stats);
    Require(selected!=excess,"optional growth mistaken for mandatory final floor");
    auto cheap=current;e.executionRound=511;
    BoundRoundWork(e,work,current,cheap,{6},ids,stats);
    const auto receipt=Read(root+"/round_work_limit.json");
    Require(receipt.find("\"decision_after_round\":511")!=std::string::npos&&receipt.find("\"selected_growing_rows\":0")!=std::string::npos
        &&receipt.find("\"reason\":\"within_forecast_budget\"")!=std::string::npos,"cheap plan left a stale receipt");
}
void UnchangedCases(const std::string& root,bool local){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);Coverage(e,840);e.local=local;
    std::vector<size_t> ids;Statistics stats;stats.interval.resize(e.theta.size());stats.ratioInterval.resize(e.theta.size());
    for(size_t r=0;r<e.theta.size();++r){ids.push_back(r);stats.interval[r][0]=.1;}
    Budgets current(1,std::vector<int>(32,2048)),wanted(1,std::vector<int>(32,local?4096:8192)),selected=wanted;
    AdditionalWork work(e,e.seeds.data());
    BoundRoundWork(e,work,current,selected,{6},ids,stats,{}, {},nullptr,{{1.,ids}});
    Require(selected==wanted,local?"already 2x irreducible whole cohort changed":"nonlocal allocation changed");
    Require(Read(root+"/round_work_limit.json").find("\"bounded_prefix_step_applied\":false")!=std::string::npos,
        "inactive prefix-step policy reported as applied");
}
void CompatibleBackfill(const std::string& root){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);
    std::vector<size_t> ids;Statistics stats;stats.interval.resize(32);stats.ratioInterval.resize(32);
    for(size_t r=0;r<32;++r){ids.push_back(r);stats.interval[r][0]=.1;}
    Budgets current(1,std::vector<int>(32,2048));current[0][0]=current[0][31]=65536;current[0][2]=8192;
    auto wanted=current;for(size_t id:{size_t(1),size_t(2),size_t(3),size_t(4),size_t(5)})wanted[0][id]*=4;
    Job timing;e.SetSampling(timing,256,9999,6,e.theta,false);timing.identity="timing";timing.folder=root+"/timing";
    timing.seconds=280;timing.traceSeconds=.01;timing.diffractionSeconds=279.99;e.CacheJob(timing);
    for(int offset=0;offset<65536;offset+=256){std::vector<double> rows;
        for(size_t id:ids)if(current[0][id]>=offset+256)rows.push_back(e.theta[id]);
        for(unsigned seed:e.seeds){Job job;e.SetSampling(job,256,seed,6,rows,false);job.offset=offset;job.assembled=true;
            job.identity=Number(offset)+"_"+Number(seed);job.folder=root+"/"+job.identity;e.CacheJob(job);}
    }
    // The second-ranked cohort occupies a disjoint, much longer prefix.
    // Later whole cohorts can share the first one's exact Sobol interval.
    const std::vector<RoundOutputPriority> groups={{1.,{1}},{.9,{2}},{.8,{3,6}},{.7,{4,7}},{.6,{5,8}}};
    auto selected=wanted;AdditionalWork work(e,e.seeds.data());
    BoundRoundWork(e,work,current,selected,{6},ids,stats,{}, {},nullptr,groups);
    CheckBounds(current,wanted,selected);
    Require(selected[0][1]==4096&&selected[0][2]==8192&&selected[0][3]==4096&&selected[0][4]==4096
        &&selected[0][5]==2048,"costly intervening cohort hid compatible higher-priority backfill");
    for(size_t id:{size_t(6),size_t(7),size_t(8)})Require(selected[0][id]==current[0][id],"backfill invented unwanted stencil growth");
    const auto forecast=work.Forecast(BudgetRequests(e,{6},selected,ids));
    Require(forecast.profiled&&forecast.seconds<=1800,"compatible backfill exceeded exact budget");
    const auto receipt=Read(root+"/round_work_limit.json");
    Require(receipt.find("\"sharing_backfill_cohorts\":2")!=std::string::npos
        &&receipt.find("\"selected_cohorts\":3")!=std::string::npos,"non-prefix admissions omitted from receipt");
    std::cout<<"PASS blocked-rank backfill: worst cohort retained, free padding replacement then three useful rows, "<<forecast.seconds<<" forecast seconds\n";
}

void TraceSharingBatch(const std::string& root){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);
    const size_t rows=192;e.theta.clear();std::vector<size_t> ids;Statistics stats;
    stats.interval.resize(rows);stats.ratioInterval.resize(rows);
    for(size_t i=0;i<rows;++i){ids.push_back(i);e.theta.push_back(i*.5);stats.interval[i][0]=1.+double(rows-i)/rows;}
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,256,seed,6,e.theta,false);j.identity=Number(seed);j.folder=root+"/"+j.identity;
        j.seconds=750;j.traceSeconds=60;j.diffractionSeconds=690;e.CacheJob(j);
    }
    Budgets current(1,std::vector<int>(rows,256)),wanted(1,std::vector<int>(rows,512));
    AdditionalWork work(e,e.seeds.data());
    auto narrow=wanted;BoundRoundWork(e,work,current,narrow,{6},ids,stats);
    e.nonconvexGeometry=true;auto wide=wanted;BoundRoundWork(e,work,current,wide,{6},ids,stats);
    const auto before=work.Forecast(BudgetRequests(e,{6},narrow,ids));
    const auto after=work.Forecast(BudgetRequests(e,{6},wide,ids));
    const auto oldRows=std::count(narrow[0].begin(),narrow[0].end(),512);
    const auto newRows=std::count(wide[0].begin(),wide[0].end(),512);
    std::cout<<"compatible rows "<<oldRows<<" -> "<<newRows<<" forecast "<<before.seconds<<" -> "<<after.seconds
             <<" jobs "<<before.jobs<<" -> "<<after.jobs<<'\n';
    CheckBounds(current,wanted,wide);
    Require(newRows>oldRows&&before.profiled&&after.profiled&&after.jobs==before.jobs&&after.seconds<=1800,
            "same-prefix batch failed to widen within the existing jobs and time budget");
    for(size_t id:ids)Require(wide[0][id]==(id<size_t(newRows)?512:256),"compatible rows lost ranked order");
}
void NativePrefixCost(const std::string& root){
    for(int test=0;test<16;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.dispatchThreads=8;e.gpus={"0"};e.workQueuePolicy="on";e.extendCutoffChild=true;
        e.balancedCorrection=true;e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;
        const std::vector<double> x{e.theta[0],e.theta[1],e.theta[2]};
        if(test==5)e.extendCutoffChild=false;
        if(test==6)e.depthSharing=true;
        if(test==7)e.finalAudit=true;
        if(test==8)e.gpus.push_back("1");
        size_t key=0;
        for(unsigned seed:e.seeds)for(int role=1;role<=3;++role){
            if(test==14&&role==2)continue;
            const bool last=seed==e.seeds.back()&&role==1;
            if(last&&test==3)continue;
            const int count=role!=1?64:test==1?1024:test==2?4096:2048;
            Job j;e.SetSampling(j,count,seed,8,role==1?x:std::vector<double>{e.theta[6],e.theta[7]},false);
            j.executionHash=Hash(e.ExecutionHash()+(role==1?" staged-fast-child-v1":
                    role==2?" off-child-v1":" staged-balanced-child-v1"));
            j.identity="prefix"+Number(++key);j.folder=e.root+"/jobs/c"+j.identity;
            j.preparationThreads=8;j.traceSeconds=count*.01;
            j.seconds=j.traceSeconds+.25;
            if(last&&test==4)j.inputAngles.pop_back();
            if(last&&test==9)j.offset=j.count;
            if(last&&test==10)j.phi*=2;
            if(last&&test==11)j.folder=e.root+"/jobs/d"+j.identity;
            if(last&&test==12)j.executionHash=Hash("incompatible setup");
            if(last&&test==15)j.pairedDepth=6;
            e.CacheJob(j);
        }
        AdditionalWork timing(e,e.seeds.data(),false,false,false,test==13?0:8*1024*1024);
        const std::vector<Engine::WorkRequest> req={{4096,0,8,0,x}};
        const auto all=timing.Forecast(req);
        const auto fit=timing.Forecast(req,false,true);
        const auto rate=timing.Forecast(req,true,true);
        const auto again=timing.Forecast(req);
        Require(all.jobs==fit.jobs&&all.seconds==again.seconds&&!again.childJobs&&
                again.childSaving==0&&all.profiled==fit.profiled,"native prefix altered production demand");
        if(test<3||test==14){
            const double fraction=test==1?.2:test==2?.5:.4;
            Require(fit.childJobs==8&&std::abs(fit.childSaving-8*4096*.01*fraction)<1e-8&&
                    std::abs(fit.seconds+fit.childSaving-all.seconds)<1e-8&&
                    fit.seconds==rate.seconds&&fit.seconds>all.seconds*.5,"invalid prefix discount");
            if(test==14)Require(!fit.profiled&&fit.unknownJobs==8,"missing correction became priced");
        }else Require(fit.childJobs==0&&fit.seconds==all.seconds,"incomplete native prefix priced as reusable");
        Require(timing.CoverageIndexBytes()<=timing.CoverageIndexLimit(),"unbounded native prefix index");
    }
    std::cout<<"PASS complete eight-seed native prefixes, bounded pricing and ordinary quotes\n";
}
void ExactGridCoverage(const std::string& root){
    ArgPP a;RunConfig c;c.useGpu=true;Engine e(a,c);Init(e,root);
    e.theta.clear();for(int i=0;i<513;++i)e.theta.push_back(150.+i/64.);
    e.orientationBlock=4096;
    const double theta=e.theta[256],neighbour=std::nextafter(theta,180.);
    int number=0;
    for(unsigned seed:e.seeds)for(int off:{0,4096}){
        auto x=e.theta;
        if(seed==e.seeds.back()&&off==4096)x.erase(x.begin()+256);
        Job j;e.SetSampling(j,4096,seed,6,x,false);j.offset=off;j.assembled=true;
        j.identity="mask"+Number(++number);j.folder=e.root+"/"+j.identity;e.CacheJob(j);
    }
    for(size_t bytes:{size_t(0),size_t(4168),size_t(65536),size_t(1)<<23}){
        AdditionalWork w(e,e.seeds.data(),false,false,false,bytes);
        Require(!w.MissingTraceMask(6,4096,theta)&&w.MissingTraceMask(6,4096,neighbour)==255,
                "grid lookup rounded an absent coordinate");
        if(bytes>4168)Require(w.CoverageIndexBytes()==513*sizeof(double)+65,"shared coverage duplicates equal masks");
        Require(w.CompletePrefix(8192,6,0,theta)==4096&&w.CompletePrefix(8192,6,0,e.theta.back())==8192,
                "last seed or non-byte-aligned end of grid was lost");
        Require(w.CoverageIndexBytes()<=bytes,"coverage exceeded its shared byte ceiling");
    }
    auto other=e.theta;other[256]=neighbour;
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,4096,seed,8,other,false);j.assembled=true;
        j.identity="mask"+Number(++number);j.folder=e.root+"/"+j.identity;e.CacheJob(j);
    }
    AdditionalWork w(e,e.seeds.data());
    Require(!w.MissingTraceMask(8,4096,neighbour)&&w.MissingTraceMask(8,4096,theta)==255,
            "a cached, off-grid angle was rounded or discarded");
    std::cout<<"PASS exact dense coordinates, last seed, mask reuse, off-grid and bounded fallback\n";
}
void ColumnTracePacking(const std::string& root){
    const int n=65536;
    for(int test=0;test<34;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
        e.gpus={"0"};e.target=18;e.maxCount=n*8;e.maxTheta=128;e.dispatchThreads=16;
        e.depthSharing=e.kernel.pipeline=e.coherent=e.packColumnSuffix=e.extendCutoffChild=true;
        e.controls=e.sharedMeans=e.balancedCorrection=true;e.orientationBlock=4096;
        e.workQueuePolicy="on";e.cutoffPolicy="staged";e.selectedCutoff="off";e.phi=32;
        e.executionRound=12;e.roundLimit=64;
        if(test==1)e.packColumnSuffix=false;
        if(test==2)e.nonconvexGeometry=true;
        if(test==3)e.phi=64;
        if(test==4)e.sharedMeans=false;
        if(test>=16){e.depthSharing=false;e.depthVerified=test!=17;}
        if(test==28)e.depthSharing=true;
        std::vector<size_t> ids;
        std::vector<std::pair<double,std::vector<size_t>>> rank;
        for(size_t i=0;i<e.theta.size();++i){ids.push_back(i);rank.push_back({2.-i*.01,{i}});}
        Budgets current(3,std::vector<int>(ids.size(),256)),residual=current;
        current[0].assign(ids.size(),n);
        current[0].back()=residual[0].back()=2*n; // completed longer audit prefix
        if(test==5)residual[0][1]=2*n;
        auto selected=current,required=current;
        selected[0][0]=selected[0][1]=2*n;
        if(test==21)selected[1][3]=required[1][3]=512;
        for(auto& c:required[0])c=2*n;
        required[0][2]=n;
        const bool mixed=test>=22&&test!=29;
        if(mixed){
            required[0][1]=selected[0][1]=4*n;
            required[2][4]=selected[2][4]=512;
            rank.push_back({3.,{0,1}});
        }
        if(test==6)rank.push_back({0.,{3,4}});
        int serial=0;
        auto store=[&](Job& j){
            j.identity="rate"+Number(++serial);j.folder=e.root+"/"+j.identity;e.CacheJob(j);};
        for(unsigned seed:e.seeds)for(int width:{2,8})for(int i=1;i<=4;++i){
            if(width==8&&test!=7&&test!=8&&test!=18&&test!=19)continue;
            std::vector<double> x(e.theta.begin(),e.theta.begin()+width);
            for(int leg=0;leg<4;++leg){
                if(test==9&&seed==e.seeds.back()&&leg==3&&i==4)continue;
                Job j;e.SetSampling(j,leg==0?4096:leg==1?512:64,seed,14,x,false);
                j.offset=4096*i;j.preparationThreads=test==10?8:16;
                j.executionHash=Hash(e.ExecutionHash()+(leg==0?" staged-fast-child-v1":
                    leg==3?" off-child-v1":" staged-balanced-child-v1"));
                j.seconds=j.processingSeconds=(width==8&&test==8)?1.:test==15?.16:
                    test>=18&&test<=20?.15:.125;
                j.traceSeconds=test==11?.01:.10;store(j);
            }
        }
        if(test==12||test==13||test==24){
            Job j;e.SetSampling(j,64,e.seeds.back(),14,{e.theta[test==12?0:3],e.theta.back()},false);
            if(test==24){j.offset=2*n;j.inputAngles={e.theta[1],e.theta.back()};}
            else j.offset=n;
            j.executionHash=Hash(e.ExecutionHash()+" off-child-v1");store(j);
        }
        const auto initial=selected;AdditionalWork work(e,e.seeds.data());
        const auto quote=[&](const Budgets& b){
            WorkForecast q;size_t rows=0;for(size_t i=0;i+1<ids.size();++i)rows+=b[0][i]>n;
            q.jobs=6+(rows?5*8*(n/4096):0)+(test==14&&rows>2)+(test==19&&rows==8);
            q.seconds=10.+rows*40.;
            if(test>=22){
                if(b[0][1]==4*n){q.seconds=810.;q.jobs+=1280;}
                if(test!=32){
                    q.profiled=false;q.firstUnknown=test==23?14:(test==26&&rows>2?16:18);
                    q.unknownJobs=test==25&&rows>2?8:16;
                }
                if(test==30&&rows>2)q.seconds=690.;
                if(test==31&&rows>2)++q.jobs;
                if(test==27&&b[0][1]==2*n)q.jobs+=1280;
            }
            return q;};
        auto fc=quote(selected);auto out=PackColumnTrace(e,work,current,required,required,residual,
            {14,16,18},ids,rank,selected,fc,quote,test==15||(test>=18&&test<=20)||(test>=22&&test<33)?20.:1800.);
        const bool ok=test==0||test==6||test==7||test==13||test==16||test==18||test==21||
                      test==22||test==32;
        Require(out.rows.size()==(ok?(test==7?14u:6u):0u),"invalid column packet gate or width "+Number(test));
        for(size_t id:out.rows)Require(initial[0][id]==n&&selected[0][id]==2*n,
                                       "column schedule log disagrees with work");
        Require(selected[0][2]==n&&selected[0][0]==2*n&&selected[0][1]==(mixed&&!ok?4*n:2*n)&&
                selected[1]==initial[1]&&selected[2]==initial[2]&&fc.jobs==quote(selected).jobs&&
                fc.jobs<=quote(initial).jobs,
                "column fill changed a mandatory row, an upper level, or the number of job groups");
        if(test==6||test==13||test==21)Require(selected[0][3]==n,"coupled or partially started interval was resized");
        if(test==18)Require(out.rows.front()==3&&out.rows.back()==8&&out.predicted<=99.,
                            "measured fallback changed priority order or exceeded the time limit");
        if(test>=16&&test!=28)Require(!e.depthSharing,"base trace packing re-enabled paired depths");
        if(mixed&&ok)Require(out.shortened==1&&fc.jobs<quote(initial).jobs&&
            fc.profiled==(test==32)&&fc.unknownJobs==out.unpriced&&fc.unknownJobs==quote(initial).unknownJobs&&
            selected[0][4]==n,"mixed column changed an upper request or lost an unknown price");
        if(!ok)Require(selected==initial,"rejected packet changed the original selection");
        CheckBounds(mixed?current:initial,required,selected);
    }
    std::cout<<"PASS measured convex column packets, complete stages, active intervals and slower widths\n";
}
void CurrentProducerCost(const std::string& root){
    for(int test=0;test<11;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.dispatchThreads=12;e.gpus={"0"};e.workQueuePolicy="on";e.extendCutoffChild=true;
        e.balancedCorrection=true;e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;
        if(test==1)e.automaticJoinedRosette=false;
        if(test==2)e.productivePadding=false;
        if(test==3)e.gpus.push_back("1");
        size_t k=0;
        for(unsigned seed:e.seeds)for(int leg=0;leg<6;++leg){
            const bool hot=leg>=4;
            if(test==4&&leg==5&&seed==e.seeds[5])continue;
            const int count=(test==5&&hot)?1024:256;
            Job j;e.SetSampling(j,count,seed,8,{25.,26.},false);
            j.identity="team"+Number(++k);j.folder=root+"/"+j.identity;
            j.preparationThreads=hot?12:test==6?16:4;
            j.traceSeconds=hot?4.:20.;
            if(test==7&&hot&&seed==e.seeds[2])j.traceSeconds=19.;
            j.diffractionSeconds=1.;j.seconds=j.processingSeconds=j.traceSeconds+1.;
            j.preparedWaitSeconds=(hot&&test==8)?.1:j.traceSeconds-1.;
            j.pipelineChunks=8;e.CacheJob(j);
        }
        AdditionalWork timing(e,e.seeds.data(),test==9);
        std::vector<double> x={150.,151.};
        if(test==10)for(int i=1;i<=128;++i)x.push_back(151.+i*.01);
        const std::vector<Engine::WorkRequest> req={{256,0,8,0,x}};
        const auto all=timing.Forecast(req);
        const auto current=timing.Forecast(req,false,true);
        const auto again=timing.Forecast(req);
        Require(all.profiled&&all.jobs==8&&all.teamJobs==0&&current.jobs==all.jobs&&
            all.seconds==again.seconds,"team price changed native coverage or the allocation forecast");
        if(!test){
            Require(current.teamJobs==8&&current.seconds<all.seconds*.7&&current.seconds>=.5*all.seconds&&
                std::abs(current.seconds+current.teamSaving-all.seconds)<1e-10,"unbounded or missing producer adjustment");
            auto q=timing.Forecast(req,true,true);
            Require(q.seconds>0&&q.seconds==current.seconds,"overlapping packet and team estimates");
        }else Require(current.teamJobs==0&&all.seconds==current.seconds,"invalid producer calibration");
    }
    WorkForecast fit;fit.seconds=40;fit.packetSaving=12;fit.teamSaving=16;fit.teamAfterPacket=4;
    Require(fit.Quote(true,true).seconds==24&&fit.Quote(true).seconds==28&&fit.Quote(false,true).seconds==24,
            "applied the producer adjustment twice");
    std::cout<<"PASS current producer pricing, replication, CPU-only discount and unchanged coverage\n";
}

void MeasuredPacketCost(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=true;e.balancedCorrection=false;e.gpus={"0"};e.workQueuePolicy="on";
    for(unsigned scramble:{e.seeds[0],e.seeds[1]})for(size_t width:{size_t(2),size_t(32)}){
        std::vector<double> grid(e.theta.begin(),e.theta.begin()+width);
        Job j;e.SetSampling(j,256,scramble,6,grid,false);
        j.identity=Number(scramble)+"_"+Number(width);j.folder=root+"/"+j.identity;
        j.traceSeconds=10;j.diffractionSeconds=width==2?1.:2.;
        j.seconds=j.processingSeconds=j.traceSeconds+j.diffractionSeconds;
        j.preparationThreads=4;e.CacheJob(j);
    }
    AdditionalWork prices(e,e.seeds.data(),true);
    const auto one=prices.Forecast({{256,0,6,0,e.theta}});
    const auto two=prices.Forecast({{512,0,6,0,e.theta}});
    Require(one.profiled&&one.jobs==8&&one.measuredWidthJobs==8&&std::fabs(one.seconds-8*12.3)<1e-9,
            "measured packet estimate lost its margin or eight seeds");
    Require(two.jobs==16&&two.measuredWidthJobs==8&&two.seconds>2*one.seconds,
            "zero-offset timings crossed into a fresh Sobol offset");
    auto wide=e.theta;wide.push_back(179.);
    Require(prices.Forecast({{256,0,6,0,wide}}).measuredWidthJobs==0,
            "packet forecast extrapolated outside measured widths");
    Job prior;e.SetSampling(prior,256,e.seeds[2],6,e.theta,false);
    prior.identity="previous_placement";prior.folder=root+"/"+prior.identity;
    prior.traceSeconds=10;prior.diffractionSeconds=2;prior.processingSeconds=prior.seconds=12;
    prior.preparationThreads=12;e.CacheJob(prior);
    auto calibrated=[&](int threads){
        e.dispatchThreads=threads;AdditionalWork timing(e,e.seeds.data(),true);
        return timing.Forecast({{256,0,6,0,e.theta}}).measuredWidthJobs;
    };
    Require(calibrated(4)==8&&calibrated(0)==0&&calibrated(12)==0&&calibrated(24)==0,
            "a stale placement either calibrated or disabled a different fixed thread count");
    std::cout<<"PASS measured packet costs, two matching seeds, bounded width and offset fallback\n";
}

void IntermediateTrace(const std::string& root){
    // Three 4x targets already require [512,1024). No 2x target is in
    // the plan yet. Admission must retain the leading requests and pay
    // for the entire second estimator, including the correction legs.
    for(int test=0;test<=12;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
        e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=4;
        e.pricedSubround=true;e.phi=64;e.orientationBlock=65536;
        const auto seeds=e.seeds;
        const auto hash=e.ExecutionHash();
        const std::vector<int> depths={14,16};
        std::vector<size_t> ids;
        std::vector<std::pair<double,std::vector<size_t>>> rank{{2.,{0,1,2}}};
        for(size_t id=0;id<32;++id){
            ids.push_back(id);
            if(id>=3)rank.push_back({1./id,{id}});
        }
        std::set<size_t> coupled{0,1,2,4};
        Budgets base(2,std::vector<int>(32,256));base[0].assign(32,512);
        auto wanted=base,required=base,selected=base,residual=base;
        for(size_t id=0;id<3;++id)selected[0][id]=wanted[0][id]=2048;
        for(size_t id=3;id<27;++id){
            wanted[0][id]=1024;
            if(id!=3&&test!=1)required[0][id]=1024;
        }
        selected[1][5]=wanted[1][5]=512;
        if(test==2)selected[0][7]=1024;
        if(test==3)e.maxTheta=9;
        if(test==4)e.extendCutoffChild=false;
        if(test==5)residual[0][1]=128;
        if(test==6)coupled.erase(1);
        size_t serial=0;
        auto add=[&](Job j,bool child=false){
            j.identity="mid"+Number(++serial);j.folder=e.root+"/jobs/"+(child?"c":"j")+j.identity;
            e.CacheJob(j);
        };
        for(unsigned seed:seeds){
            Job prior;e.SetSampling(prior,512,seed,14,e.theta,false);prior.assembled=true;add(prior);
            prior.executionHash=Hash(hash+" staged-fast-child-v1");
            if(test!=7||seed!=seeds.back())add(prior,true);
            if(test==8&&seed==seeds.front()){
                Job started;e.SetSampling(started,1024,seed,14,{e.theta[0],e.theta[1]},false);
                started.executionHash=prior.executionHash;started.assembled=true;add(started,true);
            }
            for(int n:{1024,128}){
                Job j;e.SetSampling(j,n,seed,14,{e.theta[28],e.theta[29],e.theta[30],e.theta[31]},false);
                j.executionHash=Hash(hash+(n==1024?" staged-fast-child-v1":" staged-balanced-child-v1"));
                j.seconds=j.traceSeconds=j.processingSeconds=.05*n;
                j.preparedWaitSeconds=(test==9?.1:.9)*j.seconds;j.diffractionSeconds=.1*j.seconds;
                j.preparationThreads=4;j.pipelineChunks=8;add(j,true);
            }
        }
        AdditionalWork timing(e,e.seeds.data());
        WorkForecast price;price.childQuote=test!=10;price.jobs=80;price.seconds=1400.;
        const auto orig=selected;
        auto quote=[&](const Budgets& b){
            CheckBounds(base,wanted,b);WorkForecast v=price;
            v.jobs+=40;v.seconds=test==11?1850.:1620.;v.profiled=test!=12;
            return v;
        };
        const auto m=FillIntermediateTrace(e,timing,base,wanted,required,residual,depths,ids,
                                          rank,coupled,selected,price,quote,1800.);
        Require(e.seeds==seeds&&selected[1]==orig[1],"changed upper level or scramble set");
        if(test){
            Require(!m.rows&&selected==orig&&price.jobs==80&&price.seconds==1400.,
                    "invalid intermediate trace admitted "+Number(test));
        }else{
            Require(m.anchors==3&&m.rows>=8&&m.rows<=13&&m.start==512&&price.jobs==120&&
                    price.seconds==1620.,"missing shared quarter");
            for(size_t i=0;i<32;++i)Require(selected[0][i]==(i>=6&&i<6+m.rows?1024:orig[0][i]),
                "reordered a required 2x row or changed a 4x request");
        }
    }
    std::cout<<"PASS shared intermediate quarter under full correction budget\n";
}
void CorrectionProbePair(const std::string& root){
    for(int test=0;test<=20;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.extendCutoffChild=e.pricedSubround=true;
        e.dispatchThreads=4;e.gpus={"0"};e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;e.target=18;
        if(test==14)e.depthSharing=true;
        if(test==15)e.extendCutoffChild=false;
        if(test==16)e.gpus={"0","1"};
        const auto h=e.ExecutionHash();
        const auto fast=Hash(h+" staged-fast-child-v1"),off=Hash(h+" off-child-v1");
        const auto balanced=Hash(h+" staged-balanced-child-v1");
        size_t serial=0;
        for(unsigned seed:e.seeds){
            auto store=[&](int n,int depth,const std::string& hash,const std::vector<double>& x,bool timed=false){
                Job j;e.SetSampling(j,n,seed,depth,x,false);j.executionHash=hash;
                j.identity="probe"+Number(++serial);j.folder=e.root+"/jobs/"+(hash==h?"j":"c")+j.identity;
                j.assembled=!timed;
                if(timed){
                    j.seconds=j.traceSeconds=j.processingSeconds=.05*n;
                    j.preparedWaitSeconds=.65*j.seconds;j.diffractionSeconds=.1*j.seconds;
                    j.preparationThreads=4;j.pipelineChunks=8;
                }
                e.CacheJob(j);
            };
            const std::vector<double> extra{e.theta[2],e.theta[3]},reference{160.,161.};
            auto low=e.theta;
            if(test==3&&seed==e.seeds.back())low.erase(low.begin()+2);
            store(1024,14,h,low);
            for(int depth:{14,16})store(256,depth,h,e.theta);
            for(int n:{128,1024})store(n,16,fast,reference,true);
            for(int n:{64,128})store(n,16,balanced,reference,true);
            if(test!=9)store(64,16,off,reference,true);
            if(seed==e.seeds.back()){
                if(test==4||test==18)store(1024,16,h,extra);
                if(test==5)store(512,16,h,extra);
                if(test==6)store(128,16,fast,extra);
                if(test==7)store(64,16,off,extra);
                if(test==8)store(128,16,balanced,extra);
                if(test==19)store(64,16,balanced,extra);
                if(test==20)store(1024,16,fast,{e.theta[12],e.theta[13]});
            }
        }
        AdditionalWork timing(e,e.seeds.data());
        std::vector<size_t> ids;for(size_t i=0;i<32;++i)ids.push_back(i);
        const std::vector<int> depths{14,16,18};
        AdaptiveState state;state.counts=Budgets(3,std::vector<int>(32,256));
        state.interpolationCounts=state.counts;state.counts[0].assign(32,4096);state.round=5;
        auto wanted=state.counts;wanted[1][12]=wanted[1][2]=1024;
        CorrectionProbeReceipt proposal;proposal.attempt=1;proposal.sources="fixture";
        proposal.rows.push_back({12,1,256,1024});
        std::vector<RoundOutputPriority> groups{{.09,{2}},{.10,{12,5}}};
        if(test==1)proposal.complete=true;
        if(test==2)wanted[1][2]=512;
        if(test==10)state.interpolationCounts[1][2]=128;
        if(test==11)groups[0].nodes.push_back(4);
        if(test==12)state.counts[1][2]=512;
        if(test==17)groups[0].error=std::numeric_limits<double>::quiet_NaN();
        if(test==18){groups.push_back({.08,{20}});wanted[1][20]=1024;}
        const auto prior=state.counts;
        const auto original=CorrectionProbeRequests(e,depths,proposal);
        auto q=timing.Forecast(original);const auto cost=q;
        auto fill=PairCorrectionProbe(e,timing,state,depths,ids,wanted,groups,
                                     test==13?q.seconds*.95:q.seconds,proposal,q);
        Require(state.counts==prior,"pair applied before completion");
        if(test==0||test==18){
            const size_t other=test==18?20:2;
            const auto joined=CorrectionProbeRequests(e,depths,proposal);
            Require(fill.rows==std::vector<size_t>{other}&&proposal.rows.size()==2&&
                    fill.before>=fill.after&&cost.profiled&&q.jobs==cost.jobs&&q.seconds<=cost.seconds&&
                    original.size()==2&&joined.size()==2,"missed equal-cost probe "+Number(test));
            const std::vector<double> grid{e.theta[std::min(other,size_t(12))],e.theta[std::max(other,size_t(12))]};
            for(size_t i=0;i<2;++i)Require(original[i].angles.size()==2&&joined[i].angles==grid&&
                joined[i].count==1024&&joined[i].depth==original[i].depth,"incorrect two-row probe");
            SaveCorrectionProbe(e,state,proposal);
            const auto restored=ReadCorrectionProbe(e,state);
            Require(!restored.complete&&restored.sources=="fixture"&&restored.rows.size()==2&&
                CorrectionProbeRequests(e,depths,restored)[0].angles==grid,"pair lost on restart");
        }else Require(fill.rows.empty()&&proposal.rows.size()==1&&q.seconds==cost.seconds,
                      "unsafe correction pair "+Number(test));
    }
}
void CorrectionTracePacking(const std::string& root){
    for(int test=0;test<=14;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.extendCutoffChild=e.pricedSubround=true;
        e.dispatchThreads=4;e.gpus={"0"};e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;
        const auto h=e.ExecutionHash();
        const auto fast=Hash(h+" staged-fast-child-v1"),off=Hash(h+" off-child-v1");
        size_t serial=0;
        for(unsigned seed:e.seeds){
            auto store=[&](int n,int depth,const std::string& recipe,const std::vector<double>& x,double wait=0.){
                Job j;e.SetSampling(j,n,seed,depth,x,false);j.executionHash=recipe;
                j.identity="level"+Number(++serial);j.folder=e.root+"/jobs/"+(recipe==h?"j":"c")+j.identity;
                j.assembled=wait==0.;
                if(wait){
                    j.seconds=j.traceSeconds=j.processingSeconds=.05*n;
                    j.preparedWaitSeconds=wait*j.seconds;j.diffractionSeconds=.1*j.seconds;
                    j.preparationThreads=4;j.pipelineChunks=8;
                }
                e.CacheJob(j);
            };
            for(int depth:{14,16})store(256,depth,h,e.theta);
            std::vector<double> low=e.theta;
            if(test==1&&seed==e.seeds.back())low.erase(low.begin()+3);
            store(512,14,h,low);
            if(test==2&&seed==e.seeds.front())store(64,16,off,{e.theta[0],e.theta[1]});
            if(test==3&&seed==e.seeds.front())store(512,16,h,{e.theta[2],e.theta[3]});
            if(test==4&&seed==e.seeds.back())store(64,16,fast,{e.theta[2],e.theta[3]});
            for(size_t width:{2u,8u}){
                std::vector<double> x;
                for(size_t i=0;i<width;++i)x.push_back(160.+i*.1);
                store(512,16,fast,x,.75);store(64,16,fast,x,.65);
                if(test!=6||width<8||seed==e.seeds.front())
                    store(64,16,off,x,test==5?.05:.70);
            }
        }
        AdditionalWork timing(e,e.seeds.data());
        std::vector<size_t> ids;for(size_t i=0;i<32;++i)ids.push_back(i);
        std::vector<RoundOutputPriority> groups{{.09,{0,2,3}},{.08,{2,3,4,5}},{.04,{2,3,6,7,8}}};
        std::set<size_t> blocked{0,1};if(test==7)blocked.insert(3);
        Budgets current(3,std::vector<int>(32,256));current[0].assign(32,1024);
        auto residual=current,wanted=current,selected=current;
        for(size_t i=0;i<9;++i)wanted[1][i]=512;
        selected[1][0]=selected[1][1]=512;
        if(test==8)residual[1][2]=128;
        if(test==9)wanted[1][3]=1024;
        if(test==10)selected[0][3]=2048;
        if(test==13)e.coherent=false;
        if(test==14)selected[1][1]=256;
        const auto prior=selected;
        WorkForecast price;price.childQuote=true;price.jobs=64;price.seconds=1300.;
        auto quote=[&](const Budgets& b){
            WorkForecast q=price;
            q.seconds+=2*std::count(b[1].begin(),b[1].end(),512);
            if(test==11)++q.jobs;
            return q;
        };
        const auto result=FillCorrectionTraces(e,timing,current,wanted,residual,{14,16,18},ids,
            groups,blocked,selected,price,quote,test==12?1305.:1800.);
        if(!test||test==14){
            const std::vector<size_t> rows=test==14?std::vector<size_t>{2,3,4,5,6,7,8}:std::vector<size_t>{2,3,4,5};
            Require(result.rows==rows&&result.capacity==8&&result.anchors==(test==14?1u:2u)&&
                    result.cohorts==(test==14?3u:2u)&&result.after==price.seconds&&result.apart>0.,
                    "missing correction fill "+Number(test));
            auto expected=prior;for(size_t id:result.rows)expected[1][id]=512;
            Require(selected==expected,"unrequested depth or split correction support");
            const std::vector<int> depths{14,16,18};
            AdaptiveState state;state.counts=current;state.interpolationCounts=residual;state.round=5;
            CorrectionProbeReceipt templateProbe;templateProbe.attempt=1;templateProbe.sources="fixture";
            for(size_t id:ids)if(prior[1][id]>current[1][id])templateProbe.rows.push_back({id,1,256,512});
            for(int trial=0;trial<5;++trial){
                auto receipt=templateProbe;
                if(trial==1)receipt.complete=true;
                if(trial==2)receipt.rows.front().after=1024;
                auto inputs=state;
                if(trial==3)inputs.interpolationCounts.clear();
                auto cost=timing.Forecast(CorrectionProbeRequests(e,depths,receipt));
                const double cap=cost.seconds*(trial==4?1.:2.);
                auto added=PackCorrectionProbe(e,timing,inputs,depths,ids,wanted,groups,cap,receipt,cost);
                if(trial){
                    Require(added.rows.empty()&&receipt.rows.size()==templateProbe.rows.size(),
                            "changed an ineligible probe "+Number(trial));
                    continue;
                }
                Require(added.rows==rows&&receipt.rows.size()==added.anchors+added.rows.size()&&
                        cost.profiled&&cost.seconds<=cap&&inputs.counts==current,
                        "missed probe fill "+Number(test)+" seconds "+Number(cost.seconds)+
                        " rows "+Number(added.rows.size()));
                SaveCorrectionProbe(e,inputs,receipt);
                const auto saved=ReadCorrectionProbe(e,inputs);
                Require(!saved.complete&&saved.sources=="fixture"&&saved.rows.size()==receipt.rows.size(),
                        "lost expanded probe on restart");
                auto recovered=current;
                for(const auto& row:saved.rows){
                    Require(row.level==1&&row.before==256&&row.after==512&&recovered[1][row.id]==256,
                            "invalid correction receipt");
                    recovered[1][row.id]=row.after;
                }
                Require(recovered==expected,"changed probe at checkpoint");
            }
        }else Require(result.rows.empty()&&selected==prior&&price.seconds==1300.,
                      "unsafe correction fill "+Number(test));
    }
}
void SuffixEnvelopePacking(const std::string& root){
    for(size_t capacity=0;capacity<=64;++capacity){
        for(size_t limit=0;limit<=64;++limit){
            std::set<size_t> seen;
            size_t quoted=0;
            const size_t accepted=FittingSuffixRows(capacity,[&](size_t k){
                Require(k>=4 && k<=capacity && (!seen.empty()||k==capacity) &&
                        seen.insert(k).second,"invalid or duplicate suffix quote");
                if(k>limit)return false;
                quoted=k;
                return true;
            });
            const size_t expected=std::min(capacity,limit);
            Require(accepted==(expected<4?0:expected)&&accepted==quoted&&seen.size()<=7,
                    "lost a smaller admissible suffix after a rejected full-width quote");
        }
    }
    for(int test=0;test<=32;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.extendCutoffChild=e.pricedSubround=true;
        e.dispatchThreads=4;e.gpus={"0"};e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;
        const auto h=e.ExecutionHash(),f=Hash(h+" staged-fast-child-v1"),
                   b=Hash(h+" staged-balanced-child-v1"),o=Hash(h+" off-child-v1");
        size_t serial=0;
        for(unsigned seed:e.seeds){
            auto store=[&](int n,const std::string& recipe,const std::vector<double>& x,int offset=0){
                Job j;e.SetSampling(j,n,seed,14,x,false);j.executionHash=recipe;j.offset=offset;
                j.identity="suffix"+Number(++serial);j.folder=e.root+"/jobs/"+(offset?"h":recipe==h?"j":"c")+j.identity;
                j.assembled=offset==0;
                if(offset){
                    const bool large=x.size()>2;
                    j.seconds=j.traceSeconds=j.processingSeconds=.05*n*(test==5&&large?1.5:
                        test==30&&large&&recipe==o?1.8:test==31&&large&&recipe==o?2.1:
                        test==22&&recipe==o?20.:1.);
                    j.preparedWaitSeconds=((test==6&&!large)||(test==7&&large&&recipe==b)||
                                           (test>=21&&large&&recipe==o)?.01:.90)*j.seconds;
                    j.diffractionSeconds=.01*j.seconds;
                    j.preparationThreads=(test==8&&large?8:4);j.pipelineChunks=8;
                }
                e.CacheJob(j);
            };
            const bool last=seed==e.seeds.back();
            store(4096,h,e.theta);store(4096,f,e.theta);
            if(test>=25&&(test!=26||!last))store(512,h,e.theta);
            if(test!=1||!last)store(512,b,e.theta);
            if(test!=2||!last)store(64,o,e.theta);
            if(test!=3||!last)store(1024,f,e.theta);
            if(test!=4||!last)store(128,b,e.theta);
            for(size_t width:{2u,12u}){
                std::vector<double> x;
                for(size_t k=0;k<width;++k)x.push_back(160.+.01*k);
                store(4096,f,x,4096);store(512,b,x,512);
                if(test!=9||!last||width==2)store(64,o,x,64);
            }
            if(test==10&&last)store(512,b,{e.theta[0],176.},512);
            if(test==11&&last)store(8192,h,{e.theta[1],177.});
            if(test==19&&last)store(4096,f,{e.theta[3],178.},4096);
        }
        if(test==12)e.gpus.push_back("1");
        if(test==13)e.productivePadding=false;
        if(test==14)e.extendCutoffChild=false;
        if(test==23)e.maxTheta=5;
        if(test==24)e.maxTheta=7;
        if(test==29)e.depthSharing=true;
        AdditionalWork timing(e,e.seeds.data());
        std::vector<size_t> ids;
        std::vector<std::pair<double,std::vector<size_t>>> rank;
        Budgets current(2,std::vector<int>(32,256));current[0].assign(32,4096);
        auto required=current,initial=current;
        for(size_t i=0;i<32;++i){
            ids.push_back(i);required[0][i]=8192;
            if(i<2)initial[0][i]=8192;
            else rank.push_back({1./i,{i}});
        }
        initial[1][5]=512;
        if(test>=25&&test<=29)initial[1][0]=test==27?8192:test==28?128:512;
        if(test==32)initial[1][0]=initial[1][1]=512;
        const std::set<size_t> coupled={2};
        auto quote=[&](const Budgets& counts){
            std::vector<double> x;for(size_t i:ids)if(counts[0][i]==8192)x.push_back(e.theta[i]);
            auto q=timing.Forecast({Engine::WorkRequest{8192,0,14,0,x}},false,true);
            if(x.size()>2){
                if(test==15)++q.jobs;
                if(test==16)q.seconds+=1.;
                if(test==17)q.profiled=false;
                if(test==18)--q.childJobs;
            }
            return q;
        };
        auto selected=initial;
        auto price=quote(initial);
        if(test==20)price.seconds*=.50;
        const auto out=FillMeasuredSuffix(e,timing,current,required,required,current,{14,16},ids,rank,
            coupled,selected,price,quote);
        if(!test||test==19||test==21||test==24||test==25||test==30||test==32){
            Require(out.count==8192&&out.anchors==2&&out.rows.size()==(test==24?5u:10u)&&out.envelope>0.&&
                    out.attemptedRows==out.rows.size()&&
                    out.envelope<=out.reserved&&out.ordinary>0.,"suffix not bounded by the reserved cost");
            Require(out.unchangedUpperAnchors==(test==32?2u:test==25?1u:0u),
                    "lost track of independently scheduled depth checks");
            Require(selected[0][2]==4096&&selected[0][5]==4096&&selected[1]==initial[1]&&
                    (test!=19||selected[0][3]==4096),"replaced a coupled, partial or upper suffix");
            CheckBounds(current,required, Budgets{selected.front(),current.back()});
        }else Require(out.rows.empty()&&selected==initial,"unexpected suffix extension "+Number(test));
    }
    std::cout<<"PASS measured suffixes require complete controls, native inputs, scrambles and unchanged job set\n";
}
void LongTracePacking(const std::string& root){
    for(int test=0;test<=8;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.coherent=e.automaticJoinedRosette=e.productivePadding=e.kernel.pipeline=e.nonconvexGeometry=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.extendCutoffChild=e.pricedSubround=true;
        e.dispatchThreads=4;e.gpus={"0"};e.cutoffPolicy="staged-trace";e.selectedCutoff="off";
        e.orientationBlock=65536;e.phi=64;
        const auto seeds=e.seeds;
        const auto h=e.ExecutionHash();
        const auto fast=Hash(h+" staged-fast-child-v1"),balanced=Hash(h+" staged-balanced-child-v1");
        const auto off=Hash(h+" off-child-v1");
        size_t serial=0;
        for(unsigned seed:seeds){
            auto store=[&](int n,const std::string& recipe,const std::vector<double>& x,bool profile=false){
                Job j;e.SetSampling(j,n,seed,14,x,false);j.executionHash=recipe;
                j.identity="plan"+Number(++serial);j.folder=e.root+"/jobs/"+(recipe==h?"j":"c")+j.identity;
                j.assembled=!profile;
                if(profile){
                    j.seconds=j.traceSeconds=j.processingSeconds=.05*n;
                    j.preparedWaitSeconds=(test==4?.1:.9)*j.seconds;j.diffractionSeconds=.1*j.seconds;
                    j.preparationThreads=4;j.pipelineChunks=8;
                }
                e.CacheJob(j);
            };
            store(2048,h,e.theta);store(2048,fast,e.theta);store(256,balanced,e.theta);
            if(test!=1||seed!=seeds.back())store(64,off,e.theta);
            if(test!=2)store(512,fast,e.theta);
            if(test!=3)store(64,balanced,e.theta);
            for(size_t width:{4u,16u}){
                std::vector<double> x;
                for(size_t i=0;i<width;++i)x.push_back(160.+i*.1);
                store(4096,fast,x,true);store(512,balanced,x,true);
            }
        }
        AdditionalWork timing(e,seeds.data());
        const std::vector<int> depths={14,16};
        std::vector<size_t> ids;
        std::vector<std::pair<double,std::vector<size_t>>> rank{{2.,{0,1}}};
        std::set<size_t> coupled{0,1,7};
        Budgets base(2,std::vector<int>(32,256));base[0].assign(32,2048);
        auto required=base,wanted=base,initial=base;
        for(size_t i=0;i<32;++i){
            ids.push_back(i);if(i>1)rank.push_back({1./i,{i}});
            if(i<26)required[0][i]=wanted[0][i]=4096;
        }
        initial[0][0]=initial[0][1]=4096;
        initial[1][6]=wanted[1][6]=512;
        WorkForecast price;price.childQuote=true;price.jobs=64;price.seconds=2250.;
        auto measured=[&](const Budgets& b){
            WorkForecast q=price;q.packetRates=true;q.packetRateJobs=8;
            const auto rows=std::count(b[0].begin(),b[0].end(),4096);
            q.seconds=b[0][0]>2048?1100.+10*rows:(test==5?30.:800.);
            if(test==6&&rows>2)++q.jobs;
            if(test==7&&rows>2)q.profiled=false;
            return q;
        };
        auto selected=initial;BaseTraceFill fill;
        if(test==8)selected[0][31]=4096;
        const auto before=selected;
        const auto refit=RefitBaseTraces(e,timing,base,wanted,required,base,depths,ids,rank,
            coupled,initial,selected,fill,price,measured,1800.);
        if(!test){
            Require(refit.rows==22&&price.packetRates&&price.jobs==64&&selected[0][7]==2048&&
                selected[0][6]==2048&&selected[1]==initial[1],"measured fill changed a coupled or upper row");
        }else Require(!refit.rows&&before==selected&&price.seconds==2250.,"invalid refit "+Number(test));
        selected=initial;selected[0][0]=selected[0][1]=wanted[0][0]=wanted[0][1]=8192;
        const auto prior=selected;
        price.seconds=1200.;
        auto quote=[&](const Budgets& b){
            WorkForecast q=price;q.jobs+=40;q.seconds=test==5?1850.:1660.;
            if(test==6)++q.jobs;
            if(test==7)q.profiled=false;
            if(test==8&&std::count(b[0].begin(),b[0].end(),4096)>16)q.seconds=1900.;
            return q;
        };
        const auto m=FillIntermediateTrace(e,timing,base,wanted,required,base,depths,ids,rank,
            coupled,selected,price,quote,1800.,2048);
        if(!test||test==8){
            Require(m.anchors==2&&m.rows==(test?14u:22u)&&m.start==2048&&selected[0][0]==8192&&
                selected[0][1]==8192&&selected[0][6]==2048&&selected[0][7]==2048&&
                selected[1]==prior[1]&&price.seconds==1660.,"incorrect shared 2048 window");
        }else Require(!m.rows&&selected==prior,"invalid long shared window "+Number(test));
        Require(e.seeds==seeds,"seed set changed");
    }
    std::cout<<"PASS measured base windows and dual fast/balanced quarter sharing\n";
}
void PricedStencil(const std::string& root){
    // Future level 16 has no timings. Only the leading stencil on level
    // 14 is priced. Rows 2..29 need 2048, not the full 4096 of that stencil.
    for(int test=0;test<7;++test){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(test));
        e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
        e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=true;
        e.extendCutoffChild=test!=2;e.pricedSubround=test!=1;e.unknownRoundFeedback=true;
        e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=4;
        e.phi=64;e.orientationBlock=65536;e.executionRound=test==3?510:40;e.roundLimit=512;
        const std::vector<int> depths={14,16};
        std::vector<size_t> ids;Statistics stats;
        stats.interval.resize(32);stats.ratioInterval.resize(32);
        for(size_t i=0;i<32;++i){ids.push_back(i);stats.interval[i][0]=.1-.001*i;}
        Budgets base(2,std::vector<int>(32,256));base[0].assign(32,1024);
        auto wanted=base,required=base;
        wanted[0][0]=wanted[0][1]=4096;wanted[1][31]=512;
        for(size_t i=2;i<30;++i){
            wanted[0][i]=2048;
            if(test!=4)required[0][i]=2048;
        }
        size_t serial=0;
        auto add=[&](Job j,bool child=false){
            j.identity="stencil"+Number(++serial);j.folder=e.root+"/jobs/"+(child?"c":"j")+j.identity;
            e.CacheJob(j);
        };
        for(const auto& req:BudgetRequests(e,depths,base,ids))for(auto seed:e.seeds){
            Job j;e.SetSampling(j,req.count,seed,req.depth,req.angles,false);j.assembled=true;add(j);
        }
        const auto recipe=e.ExecutionHash();
        for(unsigned seed:e.seeds){
            Job prefix;e.SetSampling(prefix,1024,seed,14,e.theta,false);
            prefix.executionHash=Hash(recipe+" staged-fast-child-v1");prefix.assembled=true;add(prefix,true);
            for(const auto role:{std::string(" staged-fast-child-v1"),std::string(" staged-balanced-child-v1"),std::string(" off-child-v1")}){
                if(test==5&&role[1]=='o')continue;
                Job j;const int n=role[1]=='o'?64:role.find("fast")!=std::string::npos?2048:256;
                e.SetSampling(j,n,seed,14,{e.theta[0],e.theta[1]},false);
                j.executionHash=Hash(recipe+role);j.seconds=j.traceSeconds=j.processingSeconds=.12*n;
                j.preparedWaitSeconds=.9*j.seconds;j.diffractionSeconds=.1*j.seconds;
                j.preparationThreads=4;j.pipelineChunks=8;add(j,true);
            }
        }
        const auto seeds=e.seeds;
        auto selected=wanted;AdditionalWork timing(e,e.seeds.data());
        BoundRoundWork(e,timing,base,selected,depths,ids,stats,{}, {},nullptr,
                       {{10.,{0,1}}},test==6?nullptr:&required);
        const auto receipt=Read(e.root+"/round_work_limit.json");
        const bool changed=receipt.find("\"priced_stencil_shortened\":true")!=std::string::npos;
        Require(changed==(test==0),"priced stencil guard "+Number(test));
        CheckBounds(base,wanted,selected);
        Require(e.seeds==seeds&&selected[1]==base[1]&&selected[0][0]==selected[0][1]&&
                selected[0][0]==(changed?2048:4096),"stencil, seeds or unpriced level changed");
        if(changed){
            auto left=base;left[0][0]=left[0][1]=4096;
            const auto prior=timing.Forecast(BudgetRequests(e,depths,left,ids));
            const auto next=timing.Forecast(BudgetRequests(e,depths,selected,ids));
            Require(prior.profiled&&next.profiled&&next.seconds<=.80*prior.seconds&&next.jobs<=prior.jobs&&
                    std::count(selected[0].begin(),selected[0].end(),2048)>2,
                    "unprofitable or empty shortened trace packet");
        }
        if(test!=0)continue;
        // A fourfold request on the base level may coexist with a
        // separate 2x request and a correction on a higher depth.
        for(int variant=0;variant<=9;++variant){
            auto prior=base,goal=base,mandatory=base;
            prior[0][20]=prior[0][21]=4096;
            prior[0][19]=2048;
            prior[1][21]=512;
            goal=prior;
            for(size_t id=3;id<18;++id)goal[0][id]=mandatory[0][id]=2048;
            std::vector<std::pair<double,std::vector<size_t>>> order={{1.,{20,21}}};
            for(size_t id=3;id<18;++id)order.push_back({.1,{id}});
            std::set<size_t> paired={20,21};
            if(variant==1)mandatory[0][20]=4096;
            if(variant==2)paired.erase(21);
            if(variant==3)prior[0][20]=goal[0][20]=8192;
            if(variant==4)prior[0][21]=goal[0][21]=2048;
            if(variant==5)std::fill(mandatory[0].begin(),mandatory[0].end(),1024);
            if(variant==6){
                prior[0][0]=goal[0][0]=4096;
                paired.insert(0); // a cached fast child already exists
            }
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.jobs=80;w.seconds=500.;
                if(b[0][20]==2048){
                    w.seconds=300.+10.*(std::count(b[0].begin(),b[0].end(),2048)-3);
                    if(variant==7)++w.jobs;
                    if(variant==8)w.profiled=false;
                    if(variant==9)w.seconds=405.;
                }
                return w;
            };
            auto prices=cost(prior);auto result=prior;size_t probes=0;
            BaseTraceFill fill;fill.rows=1;fill.groups=1;fill.before=490.;fill.after=500.;
            fill.windows="[{\"count\":2048}]";
            const auto count=RepriceBaseStencil(e,timing,base,goal,mandatory,nullptr,depths,ids,
                order,paired,result,prices,cost,1800.,fill,probes);
            if(!variant){
                Require(count==2&&probes==1&&result[1]==prior[1]&&result[0][19]==2048&&
                        result[0][20]==2048&&result[0][21]==2048&&prices.seconds<=392.&&
                        fill.rows>=3&&fill.groups==2&&fill.windows.find("},{")!=std::string::npos,
                        "missing complete base step, prior trace or correction");
            }else Require(!count&&result==prior&&prices.seconds==500.&&fill.rows==1,
                          "invalid shorter base step "+Number(variant));
        }
        // A 1024->4096 window already shares the 2048->4096 trace.
        // Splitting that shared packet would cost a third set of launches.
        for(unsigned seed:e.seeds){
            {
                std::vector<double> grid;
                for(size_t id:ids)if(id<19||id>21)grid.push_back(e.theta[id]);
                Job j;e.SetSampling(j,4096,seed,14,grid,false);j.assembled=true;add(j);
                j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
            }
            for(const auto role:{std::string(" staged-fast-child-v1"),std::string(" staged-balanced-child-v1")}){
                Job j;const int n=role.find("fast")!=std::string::npos?8192:1024;
                e.SetSampling(j,n,seed,14,{e.theta[0],e.theta[1]},false);
                j.executionHash=Hash(recipe+role);j.seconds=j.traceSeconds=j.processingSeconds=.12*n;
                j.preparedWaitSeconds=.9*j.seconds;j.diffractionSeconds=.1*j.seconds;
                j.preparationThreads=4;j.pipelineChunks=8;add(j,true);
            }
        }
        AdditionalWork mix(e,e.seeds.data());
        for(int variant=0;variant<=8;++variant){
            auto start=base;start[0].assign(32,4096);
            start[0][20]=start[0][21]=1024;start[0][19]=2048;
            auto prior=start,mandatory=start;
            prior[0][20]=prior[0][21]=4096;
            if(variant!=1)prior[0][19]=4096;
            prior[0][22]=prior[0][23]=16384;prior[1][22]=512;
            auto goal=prior;
            std::vector<std::pair<double,std::vector<size_t>>> order={{1.,{20,21,22,23}}};
            for(size_t id=3;id<14;++id){
                goal[0][id]=8192;order.push_back({.1,{id}});
                if(variant!=2||id==3)mandatory[0][id]=8192;
            }
            if(variant==3)mandatory[0][23]=16384;
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.jobs=80;w.seconds=500.;
                if(b[0][22]==8192){
                    w.seconds=300.+4.*std::count(b[0].begin(),b[0].end(),8192);
                    if(b[0][20]==2048){w.jobs=120;if(variant==4)w.profiled=false;}
                    else if(variant==5)w.seconds=410.;
                    else if(variant==6)++w.jobs;
                    else if(variant==7)w.profiled=false;
                    else if(variant==8&&std::count(b[0].begin(),b[0].end(),8192)>2)++w.jobs;
                }
                return w;
            };
            auto prices=cost(prior);auto result=prior;size_t probes=0,held=0;
            BaseTraceFill fill;
            const auto count=RepriceBaseStencil(e,mix,start,goal,mandatory,nullptr,depths,ids,
                order,{20,21,22,23},result,prices,cost,1800.,fill,probes,&held);
            if(!variant){
                Require(count==2&&held==2&&probes==2&&result[1]==prior[1]&&
                    result[0][19]==4096&&result[0][20]==4096&&result[0][21]==4096&&
                    result[0][22]==8192&&result[0][23]==8192&&fill.rows>=2&&
                    prices.jobs==80&&prices.seconds<=400.,"mixed endpoint split a working packet");
            }else Require(!count&&!held&&result==prior&&prices.seconds==500.&&!fill.rows,
                          "invalid mixed base step "+Number(variant));
        }
    }
}
void PairedTraceWidths(const std::string& root){
    for(int variant=0;variant<=12;++variant){
        ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root+"/"+Number(variant));
        e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
        e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
        e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=20;
        e.phi=64;e.orientationBlock=65536;
        const auto recipe=e.ExecutionHash();size_t serial=0;
        auto observe=[&](size_t k,bool bal,int n,bool second,int w,double wait,double cost,int cpu){
            Job j;e.SetSampling(j,n,e.seeds[k],14,std::vector<double>(e.theta.begin(),e.theta.begin()+w),false);
            j.executionHash=Hash(recipe+(bal?" staged-balanced-child-v1":" staged-fast-child-v1"));
            j.offset=second?n:0;j.processingSeconds=j.seconds=j.traceSeconds=cost*n;
            j.diffractionSeconds=(1.-wait)*j.seconds;j.preparedWaitSeconds=wait*j.seconds;
            j.pipelineChunks=8;j.preparationThreads=cpu;
            j.identity="coupled_width_"+Number(++serial);j.folder=e.root+"/jobs/c"+j.identity;
            e.CacheJob(j);
        };
        for(size_t k=0;k<4;++k){
            observe(k,false,4096,true,2,variant==1?.51:.66,.008,20);
            observe(k,true,512,true,2,.75,.035,20);
            const int wide=variant==2?10:25;
            observe(k,false,512,true,wide,variant==3?.10:.20,variant==4?.012:.009,20);
            if(variant!=5)observe(variant==6?k+4:k,true,64,variant==12,wide,
                                 .36,.037,variant==7&&k==3?16:20);
            if(variant==8)observe(k,false,8192,true,2,.40,.008,20);
            if(variant==9)observe(k,true,1024,true,20,.06,.040,20);
        }
        e.extendCutoffChild=variant!=10;
        if(variant==11)e.dispatchThreads=16;
        AdditionalWork timing(e,e.seeds.data());
        const size_t expected=variant==0||variant==12?16:variant==9?10:0;
        Require(timing.PairedTraceWidth(14,16384,2)==expected&&
                !timing.PairedTraceWidth(16,16384,2)&&!timing.PairedTraceWidth(14,16384,7)&&
                !timing.PairedTraceWidth(14,8193,2)&&!timing.PairedTraceWidth(14,65536,2),
                "mismatched suffix capacity "+Number(variant));
        if(variant>1)continue;
        // All five supports have their previous fast and composite prefix.
        // A paired estimate can fill a whole failing interpolation stencil
        // before there are narrow timings at exactly this new length.
        const std::vector<size_t> ids{25,26,27,28,29};
        Budgets base(1,std::vector<int>(32,8192)),requested=base;
        const std::vector<int> depths{14};
        for(size_t id:ids)requested[0][id]=16384;
        auto save=[&](Job j){
            j.identity="failed_output_"+Number(++serial);j.folder=e.root+"/jobs/c"+j.identity;
            e.CacheJob(j);
        };
        for(auto seed:e.seeds){
            Job j;e.SetSampling(j,8192,seed,14,std::vector<double>(e.theta.begin()+25,e.theta.begin()+30),false);
            j.assembled=true;save(j);
            j.assembled=false;j.executionHash=Hash(recipe+" staged-fast-child-v1");save(j);
        }
        for(int test=0;test<=4;++test){
            if(test==4){
                Job j;e.SetSampling(j,8192,e.seeds.back(),14,{e.theta[25],e.theta[30]},false);
                j.offset=8192;j.executionHash=Hash(recipe+" staged-fast-child-v1");save(j);
            }
            AdditionalWork trace(e,e.seeds.data());
            auto selected=base;selected[0][25]=selected[0][26]=16384;
            const auto prior=selected;
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.profiled=true;w.jobs=40;w.seconds=5000.;
                if(b[0][25]>8192&&b[0][27]>8192){
                    w.seconds=test==1?6001.:5400.;
                    if(test==2)++w.jobs;
                }
                return w;
            };
            const auto guard=base;
            auto p=cost(selected);
            const std::set<size_t> coupled=test==3?std::set<size_t>{29}:std::set<size_t>{};
            const auto r=FillFailedOutputTraces(e,trace,base,requested,&guard,depths,ids,{{.08,ids}},
                coupled,selected,p,cost,1800.,BaseTraceFill{},TracePackDecision{});
            if(!test&&!variant){
                Require(selected==requested&&r.Ids()=="[27,28,29]"&&r.measuredRows==3&&
                        r.cohorts==1&&p.seconds==5400.,"missing paired output group");
            }else Require(selected==prior&&r.ids.empty()&&!r.measuredRows&&p.seconds==5000.,
                          "unsafe paired output group "+Number(variant)+"/"+Number(test));
        }
    }
}
void PartialSeedTraces(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
    e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
    e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=4;
    e.target=18;e.phi=64;e.orientationBlock=65536;e.executionRound=40;e.roundLimit=512;
    const std::vector<int> depths={14};
    const std::vector<size_t> ids={0,1,2,3,4,5,6};
    const Budgets base(1,std::vector<int>(ids.size(),1024)),wanted(1,std::vector<int>(ids.size(),2048));
    auto active=base;active[0][0]=active[0][1]=2048;
    auto residual=base;
    const auto recipe=e.ExecutionHash();
    size_t serial=0;
    auto add=[&](Job j,const std::string& kind){
        j.identity="mask"+Number(++serial);j.folder=e.root+"/jobs/"+kind+j.identity;
        e.CacheJob(j);
    };
    const std::vector<double> all(e.theta.begin(),e.theta.begin()+ids.size());
    for(size_t i=0;i<8;++i){
        Job j;e.SetSampling(j,1024,e.seeds[i],14,all,false);j.assembled=true;add(j,"j");
        j.assembled=false;j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,"c");
        if(i<6){
            // Row 5 needs two scrambles, but a different pair from 0..4.
            auto x=all;if(!i)x.erase(x.begin()+5);
            Job old;e.SetSampling(old,2048,e.seeds[i],14,x,false);old.assembled=true;add(old,"j");
        }else if(i==6){
            Job other;e.SetSampling(other,2048,e.seeds[i],14,{all[5],all[6]},false);other.assembled=true;add(other,"j");
        }
        if(i>=4)continue;
        for(const auto role:{" staged-fast-child-v1"," staged-balanced-child-v1"," off-child-v1"}){
            const int count=std::string(role)==" off-child-v1"?64:std::string(role)==" staged-fast-child-v1"?2048:256;
            Job t;e.SetSampling(t,count,e.seeds[i],14,{e.theta[8],e.theta[9]},false);
            t.executionHash=Hash(recipe+role);t.seconds=t.traceSeconds=t.processingSeconds=.12*count;
            t.preparedWaitSeconds=.9*t.seconds;t.diffractionSeconds=.1*t.seconds;
            t.preparationThreads=4;t.pipelineChunks=8;add(t,"c");
        }
    }
    Job tail;e.SetSampling(tail,1024,e.seeds[6],14,{all[0],all[1],all[2],all[3]},false);
    tail.offset=1024;tail.executionHash=Hash(recipe+" staged-fast-child-v1");add(tail,"h");
    AdditionalWork work(e,e.seeds.data());
    Require(work.MissingTraceMask(14,2048,all[0])==192&&work.MissingTraceMask(14,2048,all[5])==129,
            "wrong per-row missing seed masks");
    auto quote=[&](const Budgets& b){return work.Forecast(BudgetRequests(e,depths,b,ids));};
    const auto before=quote(active);
    AdditionalWork blind(e,e.seeds.data(),true);
    const std::vector<Engine::WorkRequest> pair={{2048,0,14,0,{all[0],all[1]}}};
    const auto full=blind.Forecast(pair);
    Require(before.profiled&&before.coveredScrambles==6&&full.coveredScrambles==0&&before.jobs>0&&
            4*before.jobs==full.jobs&&std::abs(4*before.seconds-full.seconds)<1.e-8,
            "fully covered scrambles still priced as native work");
    for(int test=0;test<=4;++test){
        auto plan=active;
        if(test==1)plan[0][5]=2048;
        const auto first=plan;
        auto price=quote(plan);
        const std::vector<std::pair<double,std::vector<size_t>>> order={{1.,{5}},{.9,{4}},{.8,{2}},{.7,{3}}};
        const std::set<size_t> blocked=test==2?std::set<size_t>{2,3}:std::set<size_t>{};
        const auto fill=FillRequiredBaseTraces(e,work,base,wanted,wanted,test==3?nullptr:&residual,
            depths,ids,order,blocked,plan,price,quote,1800.,test==4);
        if(test)Require(!fill.rows&&plan==first,"unsafe masked packet growth "+Number(test));
        else Require(fill.rows==2&&plan[0][2]==2048&&plan[0][3]==2048&&plan[0][4]==1024&&
            plan[0][5]==1024&&price.jobs==before.jobs&&price.coveredScrambles==6&&
            fill.windows.find("\"shared_missing_seed_mask\":192,\"shared_suffix_sources\":1")!=std::string::npos,
            "missing matched seed packet or changed shared tail");
    }
}
void LookaheadTraces(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
    e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
    e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=8;
    e.phi=64;e.orientationBlock=65536;e.executionRound=40;e.roundLimit=512;e.executionPhase="active";
    e.nativeProfiledBlocks=80;e.nativeProcessingSeconds=1000;e.nativePreparedWaitSeconds=900;
    const std::vector<int> depths={14,16}; const auto recipe=e.ExecutionHash();
    std::vector<size_t> ids;for(size_t i=0;i<32;++i)ids.push_back(i);
    Budgets base(2,std::vector<int>(ids.size(),256));base[0].assign(ids.size(),2048);
    auto selected=base;selected[0][12]=selected[0][13]=4096;
    auto requested=selected;requested[0][3]=requested[0][4]=requested[0][5]=4096;
    requested[0][6]=8192;
    size_t serial=0;
    auto add=[&](Job j,bool child=false){
        j.identity="future"+Number(++serial);j.folder=e.root+"/jobs/"+(child?"c":"j")+j.identity;
        e.CacheJob(j);
    };
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,2048,seed,14,e.theta,false);j.assembled=true;add(j);
        j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
        for(bool fast:{true,false}){
            Job t;e.SetSampling(t,fast?2048:256,seed,14,{e.theta[0],e.theta[1]},false);
            t.executionHash=Hash(recipe+(fast?" staged-fast-child-v1":" staged-balanced-child-v1"));
            t.offset=t.count;t.seconds=t.traceSeconds=t.processingSeconds=.12*t.count;
            t.preparedWaitSeconds=.9*t.seconds;t.diffractionSeconds=.1*t.seconds;
            t.preparationThreads=8;t.pipelineChunks=8;add(t,true);
        }
    }
    const auto prior=selected;
    for(int test=0;test<=11;++test){
        e.executionPhase=test==2?"validating":"active";
        e.traceLookahead=Engine::TraceLookahead{};e.executionRound=40;
        if(test==11){
            Job t;e.SetSampling(t,2048,e.seeds.front(),14,{e.theta[12],e.theta[13]},false);
            t.executionHash=Hash(recipe+" staged-fast-child-v1");t.offset=2048;add(t,true);
        }
        AdditionalWork timing(e,e.seeds.data());
        auto cost=[&](const Budgets& b){
            WorkForecast f;f.profiled=true;f.jobs=40;f.seconds=5000.;
            if(b[0][12]==2048)f.seconds=b[0][4]==4096?2600.:200.;
            else if(b[0][3]==4096){
                f.seconds=b[0][4]==4096?5190.:5250.;
                if(test==3)++f.jobs;
                if(test==4)f.profiled=false;
                if(test==5)f.seconds=5600.;
            }
            return f;
        };
        // One complete group fails pricing. Its tentative width should
        // not block the cheaper, mixed-stencil option.
        auto failed=std::vector<RoundOutputPriority>{{.074,{3,13}},{.070,{4,5,6}}};
        if(test==1)failed.erase(failed.begin());
        std::set<size_t> coupled;
        if(test==6)coupled={4,5};
        auto p=cost(selected);
        const auto result=FillFailedOutputTraces(e,timing,base,requested,&base,depths,ids,
            failed,coupled,selected,p,cost,1800.,BaseTraceFill{},TracePackDecision{});
        Require(selected==prior&&result.ids.empty(),"cache-only rows changed production counts");
        if((test>=2&&test<=6)||test==11){
            Require(e.traceLookahead.round<0&&result.cached.empty()&&p.seconds==5000.,
                    "unsafe lookahead accepted "+Number(test));
            continue;
        }
        Require(result.CacheIds()==(test==1?"[4,5]":"[3,4,5]")&&e.traceLookahead.round==41&&
                p.seconds==(test==1?5000.:5190.),"bad lookahead grid "+Number(test));
        std::vector<Engine::WorkRequest> requests={{4096,0,14,0,{e.theta[12],e.theta[13]}}};
        e.executionPhase="evaluating";e.executionRound=41;
        auto independent=e.seeds;
        e.AttachLookahead(requests,independent.data());
        Require(requests.front().angles.size()==2&&e.traceLookahead.round==41,"modified holdout");
        if(test==7)e.executionRound=42;
        if(test==8)requests.front().pairedDepth=12;
        if(test==9)requests.front().offset=4096;
        if(test==10)requests.front().angles.front()=e.theta[11];
        e.AttachLookahead(requests,e.seeds.data());const auto& a=requests.front().angles;
        Require(a.size()==(test>6?2:2+result.cached.size())&&std::is_sorted(a.begin(),a.end())&&
                e.traceLookahead.round<0,"bad lookahead attachment "+Number(test));
    }
}
void QuarterBaseTraces(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
    e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
    e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=8;
    e.phi=64;e.orientationBlock=65536;e.executionRound=40;e.roundLimit=512;e.executionPhase="active";
    e.nativeProfiledBlocks=80;e.nativeProcessingSeconds=1000;e.nativePreparedWaitSeconds=900;
    const std::vector<int> depths={14,16}; const auto recipe=e.ExecutionHash();
    const std::vector<size_t> ids={0,1,2,3,4,5,6,7,8,9};
    std::vector<std::pair<double,std::vector<size_t>>> rank;
    for(size_t i:ids)rank.push_back({1.,{i}});
    size_t serial=0;
    auto add=[&](Job j,bool child=false){
        j.identity="quarter"+Number(++serial);j.folder=e.root+"/jobs/"+(child?"c":"j")+j.identity;
        e.CacheJob(j);
    };
    for(auto seed:e.seeds){
        Job j;e.SetSampling(j,512,seed,14,e.theta,false);j.assembled=true;add(j);
        j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
        for(const auto role:{std::string(" staged-fast-child-v1"),std::string(" staged-balanced-child-v1"),std::string(" off-child-v1")}){
            const int count=role[1]=='o'?64:role.find("fast")!=std::string::npos?2048:256;
            Job t;e.SetSampling(t,count,seed,14,{e.theta[12],e.theta[13]},false);
            t.executionHash=Hash(recipe+role);t.seconds=t.traceSeconds=t.processingSeconds=.12*count;
            t.preparedWaitSeconds=.9*t.seconds;t.diffractionSeconds=.1*t.seconds;
            t.preparationThreads=8;t.pipelineChunks=8;add(t,true);
        }
    }
    for(int test=0;test<=11;++test){
        Budgets base(2,std::vector<int>(ids.size(),512));
        auto selected=base,goal=base,required=base,residual=base;
        selected[0][0]=selected[0][1]=2048;
        goal[0].assign(ids.size(),test==1?1024:2048);
        goal[0][0]=goal[0][1]=2048;
        required[0].assign(ids.size(),test==2?512:1024);
        // Never grow a coupled row, a single-step request, a different
        // residual, or a row with an independently changing upper level.
        goal[0][3]=1024;residual[0][4]=256;goal[1][5]=selected[1][5]=1024;
        if(test==8)goal[0][7]=goal[0][8]=goal[0][9]=1024;
        if(test==9)residual[0][0]=residual[0][1]=256;
        if(test==11){
            Job part;e.SetSampling(part,512,e.seeds.front(),14,{e.theta[0],e.theta[1]},false);
            part.offset=512;part.executionHash=Hash(recipe+" staged-fast-child-v1");add(part,true);
        }
        AdditionalWork timing(e,e.seeds.data());
        const auto initial=selected;
        auto quote=[&](const Budgets& b){
            WorkForecast f;f.profiled=true;f.jobs=40;f.seconds=1000.;
            if(b[0][0]==512)f.seconds=test==7?100.:600.;
            else if(b[0][6]==2048){
                f.seconds=test==5?1850.:1100.;
                if(test==4)++f.jobs;
                if(test==6)f.profiled=false;
            }
            return f;
        };
        auto cost=quote(selected);
        const auto fill=FillRequiredBaseTraces(e,timing,base,goal,required,test==10?nullptr:&residual,
            depths,ids,rank,{0,1,2},selected,cost,quote,1800.,test==3);
        if(test==0){
            auto expected=initial;
            for(size_t i=6;i<10;++i)expected[0][i]=2048;
            Require(selected==expected&&fill.rows==4&&cost.jobs==40&&cost.seconds==1100.&&
                    fill.windows.find("\"quarter_prefix_rows\":4")!=std::string::npos,
                    "failed to pack requested growth from the same quarter");
        }else Require(selected==initial&&!fill.rows&&cost.seconds==1000.,"invalid quarter packing "+Number(test));
    }
}
void RequiredBaseTraces(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
    e.controls=e.sharedMeans=e.balancedCorrection=e.kernel.pipeline=e.extendCutoffChild=true;
    e.cutoffPolicy="staged-trace";e.selectedCutoff="off";e.gpus={"0"};e.dispatchThreads=4;
    e.phi=64;e.orientationBlock=65536;e.executionRound=40;e.roundLimit=512;
    e.nativeProfiledBlocks=80;e.nativeProcessingSeconds=1000;e.nativePreparedWaitSeconds=900;
    e.unknownRoundFeedback=e.pricedSubround=true;
    const std::vector<int> depths={14,16};
    std::vector<size_t> ids;Statistics stats;
    stats.interval.resize(32);stats.ratioInterval.resize(32);
    for(size_t i=0;i<32;++i){ids.push_back(i);stats.interval[i][0]=.1-.001*i;}
    Budgets base(2,std::vector<int>(32,256));base[0].assign(32,1024);
    base[0][0]=base[0][1]=512;
    auto wanted=base,required=base;
    wanted[0].assign(32,2048);
    for(size_t i=3;i<31;++i)required[0][i]=2048;
    // Future high-level work has no profile. The leading 4x stencil alone
    // already exceeds the budget. Its selected jobs and the 2x extras have
    // complete profiles, including all three distinct cutoff recipes.
    wanted[1][31]=512;
    size_t serial=0;
    auto add=[&](Job j,bool child=false){
        j.identity="fill"+Number(++serial);j.folder=e.root+"/jobs/"+(child?"c":"j")+j.identity;
        e.CacheJob(j);
    };
    for(const auto& req:BudgetRequests(e,depths,base,ids))for(auto seed:e.seeds){
        Job j;e.SetSampling(j,req.count,seed,req.depth,req.angles,false);j.assembled=true;add(j);
    }
    // Target row 3 already exists for one scramble. Do not disturb it.
    Job partial;e.SetSampling(partial,2048,e.seeds.front(),14,{e.theta[3]},false);partial.assembled=true;add(partial);
    const auto recipe=e.ExecutionHash();
    auto measure=[&](size_t k,int offset,int threads){
        for(const auto role:{std::string(" staged-fast-child-v1"),std::string(" staged-balanced-child-v1"),std::string(" off-child-v1")}){
            const int count=(role[1]=='o'?64:role.find("fast")!=std::string::npos?2048:256);
            Job j;e.SetSampling(j,offset?count/2:count,e.seeds[k],14,{e.theta[0],e.theta[1]},false);
            j.executionHash=Hash(recipe+role);j.offset=offset?j.count:0;
            j.seconds=j.traceSeconds=j.processingSeconds=.12*j.count;
            j.preparedWaitSeconds=.9*j.seconds;j.diffractionSeconds=.1*j.seconds;
            j.preparationThreads=threads;j.pipelineChunks=8;add(j,true);
        }
    };
    for(size_t s=0;s<3;++s)measure(s,0,4);
    measure(3,0,6);
    Require(!AdditionalWork(e,e.seeds.data()).SpareTraceWidth(14,2048,2),
        "mixed placements or fewer than four distinct seeds enabled a wider packet");
    measure(3,0,4);
    AdditionalWork work(e,e.seeds.data());
    Require(work.SpareTraceWidth(14,2048,2)==8,"narrow fast and balanced capacities not intersected");
    const auto first=std::vector<RoundOutputPriority>{{10.,{0,1}}};
    auto selected=wanted;
    BoundRoundWork(e,work,base,selected,depths,ids,stats,{}, {},nullptr,first,&required);
    const auto receipt=Read(root+"/round_work_limit.json");
    Require(receipt.find("\"original_forecast_profiled\":false")!=std::string::npos&&
            receipt.find("\"required_base_trace_rows\":6")!=std::string::npos,
            "unknown future level serialized a fully priced required trace");
    Require(selected[0][0]==2048&&selected[0][1]==2048&&selected[0][2]==1024&&selected[0][3]==1024&&
            selected[1]==base[1]&&std::count(selected[0].begin(),selected[0].end(),2048)==8,
            "changed coupled stencil, optional row, partially cached seed or another depth");
    auto initial=base;initial[0][0]=initial[0][1]=2048;
    auto quote=[&](const Budgets& b){return work.Forecast(BudgetRequests(e,depths,b,ids));};
    const auto start=quote(initial),end=quote(selected);
    Require(start.profiled&&start.seconds>1800&&end.profiled&&start.jobs==end.jobs&&end.seconds<=1.2*start.seconds,
            "extra trace launched or indivisible cost allowance exceeded");
    std::vector<std::pair<double,std::vector<size_t>>> rank;
    for(size_t i=2;i<32;++i)rank.push_back({1.,{i}});
    // Two short, wide packets are independent of the two-row 2048 trace.
    // Keep the 128-row native bound while permitting 128 rows in total.
    {
        const auto oldTheta=e.theta;
        auto many=ids;
        while(many.size()<286){
            many.push_back(many.size());
            e.theta.push_back(150+.1*e.theta.size());
        }
        for(int test=0;test<8;++test){
            const size_t total=test==1?256:test==2?255:128;
            auto prior=base,goal=wanted,need=required,plan=initial;
            for(auto* grid:{&prior,&goal,&need,&plan})
                for(auto& row:*grid)row.resize(many.size(),256);
            for(size_t i=0;i<total-2;++i){
                const int n=i%2?512:1024;
                prior[0][i+32]=n/2;
                plan[0][i+32]=need[0][i+32]=goal[0][i+32]=n;
            }
            if(test==3)plan[0][3]=2048; // A scramble already exists.
            const auto saved=plan;
            auto p=start;
            if(test==4)p.profiled=false;
            auto guarded=[&](const Budgets& b){
                auto v=start;
                if(b[0][0]==prior[0][0]){
                    v.seconds=test==5?1.:100.;
                    if(test==6)v.profiled=false;
                }else if(b!=saved){
                    v.seconds+=10.;
                    if(test==7)++v.jobs;
                }
                return v;
            };
            const auto fill=FillRequiredBaseTraces(e,work,prior,goal,need,nullptr,depths,many,
                rank,{0,1,4},plan,p,guarded,1800.);
            if(test==0||test==2){
                Require(fill.rows==(test?1:6)&&p.jobs==start.jobs&&plan[1]==prior[1]&&
                    plan[0][4]==1024&&std::equal(plan[0].begin()+32,plan[0].end(),saved[0].begin()+32)&&
                    fill.windows.find("\"large_round\":true")!=std::string::npos,
                    "unrelated short windows crowded out a narrow trace");
            }else Require(!fill.rows&&plan==saved,"unsafe large-round fill");
        }
        e.theta=oldTheta;
    }
    auto verify=[&](int test){
        auto proposal=initial;auto price=start;
        e.productivePadding=test!=1;e.sharedMeans=test!=2;e.depthSharing=test==3;
        e.automaticJoinedRosette=test!=4;e.dispatchThreads=test==5?0:4;
        e.cutoffPolicy=test==6?"staged":"staged-trace";e.coherent=test!=7;
        Budgets res(2,std::vector<int>(32,256));
        if(test==8)res[0][0]=res[0][1]=128;  // Uncached on the selected rows.
        if(test==13)res[0][0]=res[0][1]=512; // Both exact residual prefixes exist.
        if(test==14)for(size_t i=2;i<32;++i)res[0][i]=128;
        if(test==15){
            res[0][0]=res[0][1]=512;
            res[0][5]=128;
            res[0][6]=2048;
        }
        const auto frozen=res;
        auto guarded=[&](const Budgets& b){
            WorkForecast q=quote(b);
            if(b!=initial){
                if(test==9)++q.jobs;
                if(test==10)q.profiled=false;
                if(test==11)q.seconds=1.21*start.seconds;
                if(test==12)q.seconds=start.seconds+2.;
            }
            return q;
        };
        auto decision=FillRequiredBaseTraces(e,work,base,wanted,required,&res,depths,ids,
            rank,{0,1,4},proposal,price,guarded,test==12?start.seconds+1.:1800.);
        Require(res==frozen&&proposal[1]==initial[1],"changed residual counts or higher depth");
        if(test==13||test==15){
            Require(decision.rows==6&&decision.windows.find("\"different_cached_residual_rows\":6")!=std::string::npos,
                "missed independent, already stored angular residuals");
            Require(proposal[0][4]==base[0][4]&&proposal[0][3]==base[0][3],"disturbed coupled or partial trace");
            if(test==15)Require(proposal[0][5]==base[0][5]&&proposal[0][6]==base[0][6],
                "used uncached or growing residuals to widen a trace");
        }else if(test)Require(!decision.rows&&proposal==initial,"unsafe base trace widening");
        else Require(decision.rows==6&&proposal[0][4]==base[0][4],"split another output stencil");
    };
    for(int test=1;test<=15;++test)verify(test);
    verify(0);
    {
        const int oldTarget=e.target;e.target=18;
        // Two new base rows, an incomplete row with three remaining
        // scrambles and a fully cached row. All use the same second half.
        for(size_t s=0;s<8;++s){
            Job j;e.SetSampling(j,1024,e.seeds[s],14,{e.theta[3],e.theta[17],e.theta[18]},false);
            j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
            Job p;e.SetSampling(p,2048,e.seeds[s],14,s<5?
                std::vector<double>{e.theta[17],e.theta[18]}:std::vector<double>{e.theta[18]},false);
            p.assembled=true;add(p);
        }
        AdditionalWork trial(e,e.seeds.data());
        Require(trial.MissingTraceSeeds(14,2048,e.theta[17])==3&&
                trial.MissingTraceSeeds(14,2048,e.theta[18])==0,"incorrect seed coverage");
        const std::vector<std::pair<double,std::vector<size_t>>> order={{1.,{18}},{.5,{17}}};
        for(int test=0;test<=5;++test){
            auto prior=base;prior[0][0]=prior[0][1]=1024;
            auto plan=prior;plan[0][0]=plan[0][1]=2048;
            if(test==1)plan[0][1]=1024;
            const auto first=plan;
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.profiled=true;w.jobs=40;w.seconds=5000.;
                if(b[0][17]==2048&&b[0][0]==2048){
                    if(test==2)++w.jobs;
                    w.seconds+=test==3?400.:100.;
                }else if(b[0][17]==2048)w.seconds=1000.;
                return w;
            };
            const std::set<size_t> locked=test==4?std::set<size_t>{17}:std::set<size_t>{};
            auto price=cost(plan);
            const auto d=FillRequiredBaseTraces(e,trial,prior,wanted,required,nullptr,depths,ids,order,
                                                  locked,plan,price,cost,1800.,test==5);
            if(test)Require(!d.rows&&plan==first,"unsafe seed subset enlargement");
            else Require(d.rows==1&&plan[0][17]==2048&&plan[0][18]==1024&&
                d.windows.find("\"partial_rows_added\":1,\"missing_row_seeds\":3")!=std::string::npos,
                "failed to pack the three missing seeds only");
        }
        // One fresh anchor plus a row with five cached scrambles. The
        // remaining partial row fits the same eight launches. Do not copy
        // this rule to a 4x window or to a round already being restored.
        for(int test=0;test<=4;++test){
            auto prior=base;prior[0][0]=test==1?512:1024;
            auto plan=prior;plan[0][0]=plan[0][17]=2048;
            const auto first=plan;
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.profiled=true;w.jobs=40;w.seconds=5000.;
                if(b[0][3]==2048&&b[0][0]==2048){
                    if(test==3)++w.jobs;
                    w.seconds+=test==4?800.:100.;
                }else if(b[0][3]==2048)w.seconds=1000.;
                return w;
            };
            const std::vector<std::pair<double,std::vector<size_t>>> order2={{1.,{3}}};
            auto price=cost(plan);
            const auto d=FillRequiredBaseTraces(e,trial,prior,wanted,required,nullptr,depths,ids,order2,
                                                  {},plan,price,cost,1800.,test==2);
            if(test)Require(!d.rows&&plan==first,"unsafe single-anchor extension "+Number(test));
            else Require(d.rows==1&&plan[0][3]==2048&&price.jobs==40&&
                d.windows.find("\"single_anchor_partial_rows\":1")!=std::string::npos,
                "failed to fill the missing rows alongside one fresh anchor");
        }
        e.target=oldTarget;
    }
    // Row 3 is already priced for one seed. Rows 0 and 1 still need all
    // seeds. Only add whole fresh rows, and never widen this on recovery.
    for(int test=0;test<4;++test){
        auto prior=base;
        prior[0][3]=512;
        auto proposal=test==2?prior:initial;
        proposal[0][3]=2048;
        const auto original=proposal;
        auto cost=quote(original);
        const auto jobs=cost.jobs;
        auto guarded=[&](const Budgets& b){
            auto v=quote(b);
            if(test==3&&b!=original)++v.jobs;
            return v;
        };
        auto d=FillRequiredBaseTraces(e,work,prior,wanted,required,nullptr,depths,ids,
            rank,{0,1,3,4},proposal,cost,guarded,1800.,test==1);
        if(test){
            Require(!d.rows&&proposal==original,"extended a started trace, missing seed set or worker count");
        }else{
            Require(d.rows==5&&jobs==cost.jobs&&proposal[0][3]==2048&&proposal[0][4]==1024&&
                    d.windows.find("\"partial_coverage\":true")!=std::string::npos,
                    "lost spare capacity next to a partially cached stencil");
        }
    }
    // The first higher-depth measurement need not serialize an unrelated,
    // already profiled base trace. Never infer the missing upper cost from
    // the lower worker or charge it as zero in the estimate of the round.
    {
        auto unpriced=initial;
        unpriced[1][0]=unpriced[1][1]=512;
        const auto firstPrice=quote(unpriced);
        Require(!firstPrice.profiled&&firstPrice.unknownJobs&&firstPrice.firstUnknown==16&&
                firstPrice.CoversBase(14)&&!firstPrice.CoversBase(16),"lost missing profile depth");
        auto fillUnknown=[&](int test,AdditionalWork& model){
            auto proposal=unpriced;
            auto cost=[&](const Budgets& b){
                auto q=quote(b);
                if(test==1)q.firstUnknown=14;
                if(b!=unpriced){
                    if(test==2)++q.unknownJobs;
                    if(test==3)q.seconds=firstPrice.seconds*1.051;
                    if(test==4)q.seconds=firstPrice.seconds+181.;
                    if(test==5)q.profiled=true;
                }
                return q;
            };
            auto price=cost(proposal);
            const auto d=FillRequiredBaseTraces(e,model,base,wanted,required,nullptr,depths,ids,
                rank,{0,1,4},proposal,price,cost,1800.);
            if(test)Require(!d.rows&&proposal==unpriced,"unsafe partially priced fill");
            else Require(d.rows>0&&proposal[1]==unpriced[1]&&!price.profiled&&
                d.unchangedUnpricedJobs==firstPrice.unknownJobs&&price.jobs==firstPrice.jobs&&
                price.seconds<=firstPrice.seconds*1.05&&price.seconds<=firstPrice.seconds+180.,
                "partial estimate changed a higher request or promoted the forecast");
        };
        fillUnknown(6,work); // No signed quarter for any candidate yet.
        for(unsigned seed:e.seeds){
            Job j;e.SetSampling(j,512,seed,14,e.theta,false);
            j.assembled=true;add(j);
            j.assembled=false;j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
        }
        AdditionalWork quarter(e,e.seeds.data());
        for(int test=0;test<=5;++test)fillUnknown(test,quarter);
    }
    {
        auto proposal=initial;auto price=start;
        auto cost=[&](const Budgets& b){
            auto q=quote(b);
            const auto grown=std::count(b[0].begin(),b[0].end(),2048)-2;
            q.seconds=start.seconds*(1.+.039*grown);return q;
        };
        const auto d=FillRequiredBaseTraces(e,work,base,wanted,required,nullptr,depths,ids,
            rank,{0,1,4},proposal,price,cost,1800.);
        Require(d.rows==5&&price.seconds<=1.2*start.seconds&&proposal[0][9]==2048&&proposal[0][10]==1024,
                "did not preserve the largest affordable ranked prefix");
    }
    // Replay the saved stability table against the retained allocation.
    // A worker which finished a leg before the interruption must keep its
    // exact request. Unrelated pilot timings do not block an untouched one.
    {
        const auto folder=root+"/snapshot";Directory(folder);
        WriteGrid(folder+"/theta_support.csv",e.theta);
        Atomic(root+"/intermediate_current.json","{\"interpolation_policy\":"+
               Quoted(POOutputInterpolationPolicy(e.go,e.coherent))+",\"angular_sampling_policy\":"+
               Quoted(AngularSamplingPolicy())+"}");
        auto prior=base;prior[0][22]=prior[0][23]=512;
        for(unsigned seed:e.seeds){
            Job j;e.SetSampling(j,512,seed,14,e.theta,false);
            j.assembled=true;add(j);
        }
        std::ostringstream csv;
        csv<<"theta_deg,level,depth,count_per_seed,reference_count_per_seed,minimum_stable_count,paired_change95,budget,passed,required_count,phi_points,comparison_source\n";
        for(size_t id:ids){
            const int n=prior[0][id];
            csv<<Number(e.theta[id])<<",0,14,"<<n<<","<<n/2<<",1024,8,"<<Number(NumericalBudget(e))
               <<",0,"<<2*n<<",64,cached_half\n";
        }
        Atomic(folder+"/level_prefix_stability.csv",csv.str());
        AdaptiveState state;state.knots=ids;state.round=41;
        state.interpolationCounts=prior;state.interpolationCounts[0].assign(ids.size(),512);
        state.counts=prior;
        state.counts[0][22]=state.counts[0][23]=2048;
        const std::vector<RoundOutputPriority> forced={{1.,{22,23}}};
        auto proposal=state.counts;
        AdditionalWork untouched(e,e.seeds.data());
        FillResumedBaseTraces(e,untouched,state,depths,ids,folder,prior,forced,stats,proposal);
        Require(std::count(proposal[0].begin(),proposal[0].end(),2048)==8&&
                proposal[0][3]==1024&&proposal[1]==prior[1],"resume lost eligible prefix work");
        Job child;e.SetSampling(child,128,e.seeds[3],14,{e.theta[22],e.theta[23]},false);
        child.offset=128;child.executionHash=Hash(recipe+" staged-balanced-child-v1");add(child,true);
        AdditionalWork interrupted(e,e.seeds.data());proposal=state.counts;
        FillResumedBaseTraces(e,interrupted,state,depths,ids,folder,prior,forced,stats,proposal);
        Require(proposal==state.counts,"resized an interrupted correction window");
    }
    // Only a second-half profile is available on this placement.
    for(size_t k=0;k<4;++k)measure(k,1,8);
    e.dispatchThreads=8;
    AdditionalWork suffix(e,e.seeds.data());
    Require(suffix.HasStartedTrace(14,2048,e.theta[0])&&
            !suffix.HasStartedTrace(14,2048,e.theta[8])&&
            !suffix.HasStartedTrace(16,2048,e.theta[0]),"partial trace protection ignored grid or depth");
    for(bool balanced:{true,false}){
        Job j;e.SetSampling(j,balanced?256:64,e.seeds[5],14,{e.theta[balanced?10:11]},false);
        j.executionHash=Hash(recipe+(balanced?" staged-balanced-child-v1":" off-child-v1"));
        if(!balanced)j.offset=64;
        add(j,true);
    }
    Require(suffix.HasStartedTrace(14,2048,e.theta[10])&&suffix.HasStartedTrace(14,8192,e.theta[11])&&
            !suffix.HasStartedTrace(14,2048,e.theta[11]),"failed to distinguish staged child intervals");
    Require(suffix.SpareTraceWidth(14,2048,2)==8&&suffix.SpareTraceWidth(14,4096,2)==0,
            "second-half timing ignored or used at the wrong count");
    Require(!suffix.HasBasePrefix(14,1024,e.theta[5],true),"missing fast prefix promoted");
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,1024,seed,14,{e.theta[5],e.theta[6]},false);
        j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
    }
    Require(suffix.HasBasePrefix(14,1024,e.theta[5],true),"complete fast prefix rejected");
    // A statistical interpolation failure can use an existing interval
    // even when its own direct prefix test passed. Preserve its whole group.
    {
        for(auto seed:e.seeds){
            Job j;e.SetSampling(j,1024,seed,14,{e.theta[6],e.theta[7],e.theta[9]},false);
            j.executionHash=Hash(recipe+" staged-fast-child-v1");add(j,true);
        }
        AdditionalWork timing(e,e.seeds.data());
        for(int test=0;test<=11;++test){
            auto selected=base;
            selected[0][12]=selected[0][13]=2048;
            auto requested=selected,guard=base;
            requested[0][5]=requested[0][6]=requested[0][7]=requested[0][9]=2048;
            auto failed=std::vector<RoundOutputPriority>{{.074,{5,6,12}},{.070,{6,7}}};
            if(test==1)failed.clear();
            if(test==2)guard[0][6]=128;
            if(test==3)requested[1][6]=512;
            if(test==4)requested[0][6]=4096;
            if(test==5)failed={{.074,{5,3}}};
            if(test==6)failed={{.074,{5,11}}};
            const auto prior=selected;
            auto cost=[&](const Budgets& b){
                WorkForecast w;w.profiled=true;w.jobs=40;w.seconds=5000.;
                if(b[0][12]==2048&&b[0][5]==2048){
                    w.seconds=5400.;
                    if(test==7)++w.jobs;
                    if(test==8)w.profiled=false;
                    if(test==9)w.seconds=6001.;
                }
                if(test==10&&b[0][12]==1024)w.seconds=200.;
                return w;
            };
            auto p=cost(selected);BaseTraceFill earlier;
            if(test==11){earlier.rows=2;earlier.before=4400.;}
            auto result=FillFailedOutputTraces(e,timing,base,requested,&guard,depths,ids,
                failed,{},selected,p,cost,1800.,earlier,TracePackDecision{});
            if(!test){
                auto expected=prior;expected[0][5]=expected[0][6]=expected[0][7]=2048;
                Require(selected==expected&&result.Ids()=="[5,6,7]"&&result.cohorts==2&&
                        p.seconds==5400.,"missing, repeated or unrequested output trace rows");
            }else Require(selected==prior&&result.ids.empty()&&p.seconds==5000.,
                          "unsafe output trace admission "+Number(test));
        }
    }
    {
        Job q;e.SetSampling(q,512,e.seeds[5],14,{e.theta[5],e.theta[8]},false);
        q.executionHash=Hash(recipe+" staged-fast-child-v1");q.offset=512;add(q,true);
        Require(suffix.HasStartedTrace(14,2048,e.theta[8])&&!suffix.HasStartedTrace(14,2048,e.theta[5]),
                "second quarter was lost or a completed half prevented packing");
    }
    // Narrow full runs can be the only narrow observations. A wider 2x
    // suffix which ends at the identical count has to match on both legs.
    auto wide=[&](size_t k,int threads,bool slow,bool balanced){
        const int half=balanced?128:1024;
        Job j;e.SetSampling(j,half,e.seeds[k],14,
                           std::vector<double>(e.theta.begin(),e.theta.begin()+16),false);
        j.executionHash=Hash(recipe+(balanced?" staged-balanced-child-v1":" staged-fast-child-v1"));
        j.offset=half;j.seconds=j.traceSeconds=j.processingSeconds=(slow?.40:.12)*half;
        j.preparedWaitSeconds=.85*j.seconds;j.diffractionSeconds=.15*j.seconds;
        j.preparationThreads=threads;j.pipelineChunks=8;add(j,true);
    };
    auto capacity=[&](){return AdditionalWork(e,e.seeds.data()).SpareTraceWidth(14,2048,2);};
    {
        e.dispatchThreads=16;
        auto observed=[&](){return AdditionalWork(e,e.seeds.data()).ObservedSuffixWidth(14,2048,3);};
        for(size_t k=0;k<4;++k){wide(k,16,false,false);wide(k+4,16,false,true);}
        Require(!observed(),"disjoint suffix scrambles provided a width");
        for(size_t k=0;k<3;++k)wide(k,16,false,true);
        wide(3,15,false,true);
        Require(!observed(),"three common seeds and a different producer count gave a width");
        wide(3,16,false,true);
        Require(observed()==12,"lost the measured wide suffix on the new CPU placement");
        AdditionalWork timing(e,e.seeds.data());
        Require(!timing.ObservedSuffixWidth(14,4096,3)&&!timing.ObservedSuffixWidth(16,2048,3)&&
                !timing.ObservedSuffixWidth(14,2048,12),"different suffix length, depth or full width accepted");
        e.extendCutoffChild=false;
        Require(!observed(),"used suffix samples with cutoff extension disabled");
        e.extendCutoffChild=true;
        for(size_t k=0;k<4;++k){
            Job j;e.SetSampling(j,1024,e.seeds[k],14,{e.theta[0],e.theta[2]},false);
            j.executionHash=Hash(recipe+" staged-fast-child-v1");j.offset=j.count;
            j.seconds=j.traceSeconds=j.processingSeconds=120.;j.preparedWaitSeconds=8.;
            j.diffractionSeconds=112.;j.preparationThreads=16;j.pipelineChunks=8;add(j,true);
        }
        Require(!observed(),"saturated narrow packet did not veto wider packets");
    }
    e.dispatchThreads=4;
    for(size_t k=0;k<4;++k){wide(k,4,false,false);wide(k+4,4,false,true);}
    Require(capacity()==8,"mixed disjoint scrambles across windows");
    for(size_t k=0;k<3;++k)wide(k,4,false,true);
    Require(capacity()==8,"three common scrambles accepted");
    wide(3,4,false,true);
    Require(capacity()==64,"matching full and half windows not recognized");
    e.dispatchThreads=12;
    for(size_t k=0;k<4;++k){measure(k,0,12);wide(k,12,true,false);wide(k,12,false,true);}
    Require(capacity()==8,"unrelated producer rates pooled across windows");
    e.dispatchThreads=17;
    for(size_t k=0;k<4;++k){wide(k,17,false,false);wide(k,17,false,true);}
    Require(capacity()==16,"did not use a demonstrated wider packet on a fresh placement");
    e.dispatchThreads=18;
    auto nearby=[&](size_t k,int n,int threads){
        for(bool fast:{true,false}){
            Job j;e.SetSampling(j,fast?n:n/8,e.seeds[k],14,
                std::vector<double>(e.theta.begin(),e.theta.begin()+10),false);
            j.executionHash=Hash(recipe+(fast?" staged-fast-child-v1":" staged-balanced-child-v1"));
            j.seconds=j.traceSeconds=j.processingSeconds=.12*j.count;
            j.preparedWaitSeconds=.65*j.seconds;j.diffractionSeconds=.35*j.seconds;
            j.preparationThreads=threads;j.pipelineChunks=8;add(j,true);
        }
    };
    for(size_t k=0;k<4;++k){nearby(k,1024,18);nearby(k,4096,19);}
    Require(!capacity(),"combined measurements from different CPU placements");
    auto estimateWidth=[&](){return AdditionalWork(e,e.seeds.data()).NearbyTraceWidth(14,2048,2);};
    Require(!estimateWidth(),"extrapolated across CPU placements");
    for(size_t k=0;k<3;++k)nearby(k,4096,18);
    Require(!capacity(),"three nearby observations are insufficient");
    Require(!estimateWidth(),"three common seeds allowed extrapolation");
    nearby(3,4096,18);
    Require(capacity()==10,"ignored four shared seeds at two nearby counts");
    Require(estimateWidth()==20,"expected at most twice the measured width");
    {
        AdditionalWork timing(e,e.seeds.data());
        Require(!timing.NearbyTraceWidth(16,2048,2)&&!timing.NearbyTraceWidth(14,2048,65)&&
                !timing.NearbyTraceWidth(14,131072,2),"invalid widening by depth, width or count");
        auto prior=base;
        prior[0][27]=prior[0][28]=512;
        Budgets direct;
        // The first eight requests fit the measured width. The next ten
        // must never displace them, even if the full proposal fails pricing.
        for(int test:{0,6,1,2,3,4,5,7,8,9}){
            auto proposal=prior;
            proposal[0][27]=proposal[0][28]=2048;
            auto forecast=[&](const Budgets& b){
                WorkForecast q;
                const auto n=std::count(b[0].begin(),b[0].end(),2048);
                const bool attached=b[0][27]==2048;
                q.jobs=8;
                q.seconds=attached?1100.+n*5.:400.+n*(test==2||test>=6?5.:20.);
                // With a large common setup (case 2), subtracting two
                // standalone prices leaves only the per-angle cost. The
                // last ten rows alone must still pay that setup again.
                if(!attached&&test==6)q.seconds=n*5.;
                if(!attached&&test==7&&n==10)q.seconds=60.;
                if(!attached&&test==8&&n==18)q.seconds=110.;
                if(!attached&&test==9&&n==10)q.profiled=false;
                if(test==3&&n>10)++q.jobs;
                if(test==4&&!attached)q.profiled=false;
                if(test==5&&n>10)q.seconds=2000.;
                return q;
            };
            auto price=forecast(proposal);
            const auto result=FillRequiredBaseTraces(e,timing,prior,wanted,required,nullptr,depths,ids,
                rank,{0,1,3,4,27,28},proposal,price,forecast,1800.,test==0);
            // Recovery additionally filters in-progress children on this
            // fixture. Compare the row IDs only between fresh forecasts.
            if(test==6)direct=proposal;
            if(test!=1&&test!=2)Require(result.rows==8&&(!test||proposal==direct),"invalid neighboring fill case "+
                Number(test)+" rows "+Number(result.rows));
            else{
                Require(result.rows==18&&result.windows.find("\"nearby_count_rows\":10")!=std::string::npos,
                        "missed a profitable neighboring count");
                for(size_t id:ids)Require(proposal[0][id]>=direct[0][id],"lost directly priced row");
            }
        }
    }
    // At 95% wait two local widths support extending beyond the 4x
    // startup cap. Both the main and correction windows need evidence.
    e.dispatchThreads=21;
    for(size_t k=0;k<4;++k)measure(k,0,21);
    auto packet=[&](size_t k,bool fast,double scale,size_t width,double wait){
        Job j;e.SetSampling(j,fast?2048:256,e.seeds[k],14,
                           std::vector<double>(e.theta.begin(),e.theta.begin()+width),false);
        j.executionHash=Hash(recipe+(fast?" staged-fast-child-v1":" staged-balanced-child-v1"));
        j.seconds=j.traceSeconds=j.processingSeconds=scale*j.count;
        j.preparedWaitSeconds=wait*j.seconds;j.diffractionSeconds=(1.-wait)*j.seconds;
        j.preparationThreads=e.dispatchThreads;j.pipelineChunks=8;add(j,true);
    };
    auto five=[&](size_t k,bool fast,double scale){packet(k,fast,scale,5,.95);};
    for(size_t k=0;k<4;++k){five(k,true,.12);five(k+4,false,.12);}
    Require(capacity()==8,"widened a packet across disjoint correction scrambles");
    for(size_t k=0;k<4;++k)five(k,false,.12);
    Require(capacity()==60,"failed to fill the replicated, producer-limited window");
    e.dispatchThreads=22;
    for(size_t k=0;k<4;++k){measure(k,0,22);five(k,true,.12);five(k,false,.40);}
    Require(capacity()<=20,"lifted the width cap despite a slow correction");
    e.dispatchThreads=23;
    for(size_t k=0;k<4;++k){measure(k,0,23);packet(k,true,.12,20,.95);packet(k,false,.12,5,.95);}
    Require(capacity()==60,"failed to intersect correction capacity");
    for(size_t k=0;k<4;++k)packet(k,false,.12,20,.95);
    Require(capacity()==128,"failed to use spare capacity after a measured 20-row packet");
    for(size_t k=0;k<4;++k)packet(k,true,.12,32,.05);
    Require(capacity()<=27,"extrapolation ignored a measured GPU-limited packet");
    std::cout<<"PASS required 2x rows on an indivisible 4x stencil, all seed, placement and timing guards\n";
}

void ResumeDemand(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.phi=64;e.orientationBlock=65536;e.statistical=.03125;e.interpolation=.015625;
    const std::string table="theta_deg,level,depth,count_per_seed,reference_count_per_seed,minimum_stable_count,paired_change95,budget,passed,required_count,phi_points,comparison_source\n"
        "150,0,14,1024,512,1024,0.12,0.046875,0,2048,64,cached_half\n"
        "150.1,0,14,1024,0,1024,1e100,0.046875,0,1024,64,half_deferred\n"
        "150.2,0,14,1024,512,1024,0.02,0.046875,1,1024,64,cached_half\n"
        "150.3,0,14,1024,512,1024,0.08,0.046875,0,2048,64,requested_half_before_growth\n";
    const std::vector<int> original={1024,1024,1024,2048};std::vector<int> proposal;
    auto tryRead=[&](const std::string& text){return PublishedBaseDemand(e,{0,1,2,3},14,text,original,proposal);};
    Require(tryRead(table)&&proposal==std::vector<int>({2048,1024,1024,2048}),
        "restored a deferred, completed or passing prefix as new demand");
    proposal.clear();
    Require(!tryRead(table.substr(0,table.rfind("150.3")))&&proposal.empty(),"used a truncated table");
    e.phi=32;Require(!tryRead(table)&&proposal.empty(),"used a different phi grid");
    e.phi=64;e.interpolation=.01;Require(!tryRead(table)&&proposal.empty(),"used a different numerical tolerance");
    e.interpolation=.015625;e.theta[3]=151;
    Require(!tryRead(table)&&proposal.empty(),"used a different theta grid");
}

void RequiredPacketRates(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.productivePadding=e.kernel.pipeline=true;
    e.sharedMeans=e.controls=true;e.gpus={"0"};e.dispatchThreads=24;e.orientationBlock=65536;
    e.phi=64;e.executionRound=50;e.roundLimit=512;e.balancedCorrection=false;
    e.theta.clear();std::vector<size_t> ids;
    for(size_t id=0;id<130;++id){e.theta.push_back(.1*id);ids.push_back(id);}
    const std::vector<int> depths={8};
    // Frozen scheduler inputs, not an optical accuracy or throughput test.
    // Startup work is counted once per packet. Measured consumer time at
    // width 32 is 12 s. At width 83 the projection is (20+51*12/32)*1.15.
    size_t serial=0;
    auto add=[&](size_t index,size_t width,int threads,double wait){
        Job j;e.SetSampling(j,4096,e.seeds.at(index),8,{e.theta.begin(),e.theta.begin()+width},false);
        j.identity="packet"+Number(++serial);j.folder=root+"/"+j.identity;
        j.seconds=j.processingSeconds=20;j.traceSeconds=19;
        j.diffractionSeconds=width==3?6.5:11.;j.preparationThreads=threads;
        j.preparedWaitSeconds=wait;j.pipelineChunks=8;e.CacheJob(j);
    };
    auto probe=[&](bool calibrated,int count=8192,size_t width=83){
        AdditionalWork timing(e,e.seeds.data(),true);
        return timing.Forecast({{count,0,8,0,{e.theta.begin(),e.theta.begin()+width}}},calibrated);
    };
    for(size_t k=0;k<8;++k)add(k,3,24,13);
    for(size_t k=0;k<3;++k)add(k,32,24,8);
    add(3,32,4,8);
    Require(probe(true).packetRateJobs==0,"calibration combined too few matching scrambles or mixed placements");
    add(3,32,24,8);
    const auto full=probe(true);
    Require(full.packetRateJobs==8&&full.jobs==8&&std::fabs(full.seconds-8*2*1.15*(20.+51.*12/32))<1e-8,
            "wide packet cost, safety factor or all eight physical jobs lost");
    Require(probe(false).seconds>full.seconds&&probe(true,8192,129).packetRateJobs==0&&
            probe(true,65536).packetRateJobs==0,"rate used outside bounded counts, size or opt-in");
    e.productivePadding=false;Require(!probe(true).packetRateJobs,"calibration bypassed opt-in");e.productivePadding=true;
    e.nativeProfiledBlocks=16;e.nativeProcessingSeconds=100;e.nativePreparedWaitSeconds=80;
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,4096,seed,8,e.theta,false);j.assembled=true;
        j.identity="available"+Number(seed);j.folder=root+"/"+j.identity;e.CacheJob(j);
    }
    Statistics stats;stats.interval.resize(ids.size());stats.ratioInterval.resize(ids.size());
    Budgets base(1,std::vector<int>(ids.size(),4096)),goal=base,required=base;
    for(size_t i=0;i<83;++i){goal[0][i]=8192;if(i)required[0][i]=8192;}
    AdditionalWork work(e,e.seeds.data());
    for(size_t width:{size_t(3),size_t(20)}){
        std::vector<size_t> anchor(ids.begin(),ids.begin()+width);
        auto selected=goal;
        BoundRoundWork(e,work,base,selected,depths,ids,stats,{}, {},nullptr,{{1.,anchor}},&required);
        Require(selected==goal,"failed to finish the complete already requested prefix");
        const auto report=Read(root+"/round_work_limit.json");
        Require(report.find("\"trace_pack_required_only\":true")!=std::string::npos&&
                report.find("\"native_jobs_priced_from_packet_rates\":8")!=std::string::npos,
                "missing calibrated pricing receipt");
    }
    // A non-mandatory member prevents the whole coupled stencil from
    // entering the wider rule. The other coupled group differs in phi.
    auto selected=base;
    for(size_t i=0;i<3;++i)selected[0][i]=8192;
    required[0][4]=4096;
    std::vector<std::pair<double,std::vector<size_t>>> rank={{1.,{0,1,2}},{.9,{3,4}},{.8,{7,8}}};
    auto quote=[&](const Budgets& b){return work.Forecast(BudgetRequests(e,depths,b,ids),true);};
    auto cost=quote(selected);const auto previous=selected,originalGoal=goal;
    const auto original=quote(originalGoal);e.thetaPhi[8]=16;
    auto rejected=PackWaitingTraceRows(e,base,goal,ids,rank,nullptr,selected,cost,original,
                                      1800.,quote,&depths,false,&required);
    Require(!rejected.trials&&!rejected.added&&selected==previous,"admitted a partially required or different-phi stencil");
    // A single highest-error direct row and an already selected output
    // stencil compete for a round. A cheap third prefix can be deferred.
    // Do not discard the stencil or fill its packet instead of the leader.
    e.thetaPhi.clear();
    Budgets start=base;
    start[0][1]=start[0][2]=start[0][4]=1024;
    start[0][3]=2048;
    auto next=start,admitted=start;
    rank={{1.,{0}},{.99,{1,2}},{.98,{3}},{.97,{4}}};
    for(size_t id=0;id<85;++id){
        next[0][id]*=2;
        if(id<4)admitted[0][id]=next[0][id];
        if(id>=5)rank.push_back({.9,{id}});
    }
    auto model=[&](const Budgets& b){
        WorkForecast v;v.packetRates=true;std::set<int> windows;
        for(size_t id:ids)if(b[0][id]>start[0][id]){
            windows.insert(start[0][id]);v.seconds+=2;
        }
        v.jobs=8*windows.size();v.packetRateJobs=v.jobs;
        v.seconds+=300*windows.size();return v;
    };
    const auto fixed=admitted;auto quoted=model(admitted);
    auto preserved=PackRequiredTraceRows(e,start,next,ids,rank,nullptr,admitted,quoted,
                                        model(next),850.,model,depths,next,{1,2});
    Require(preserved.leading&&preserved.retainedCohorts==1&&preserved.added==80
            &&admitted[0][1]==2048&&admitted[0][2]==2048&&admitted[0][3]==2048
            &&admitted[0][4]==1024&&admitted[0][84]==8192&&quoted.seconds==766,
            "leading trace failed to preserve the admitted output while filling compatible direct rows");
    admitted=fixed;quoted=model(admitted);
    const auto capped=PackRequiredTraceRows(e,start,next,ids,rank,nullptr,admitted,quoted,
                                           model(next),600.,model,depths,next,{1,2});
    Require(!capped.added&&admitted==fixed,"retained output bypassed the measured time limit");
    std::cout<<"PASS measured throughput, fixed placement, mandatory packets and coupled rows\n";
}

void ShortPacketPressure(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=true;e.coherent=true;e.productivePadding=true;e.phi=64;
    e.nativeProfiledBlocks=16;e.nativeProcessingSeconds=5000;e.nativePreparedWaitSeconds=250;
    const auto n=e.theta.size();const std::vector<int> depths={8};
    std::vector<size_t> ids(n);std::iota(ids.begin(),ids.end(),0);
    Budgets base(1,std::vector<int>(n,4096)),goal=base,work=base;
    for(size_t id=0;id<23;++id)goal[0][id]=8192;
    for(size_t id=0;id<3;++id)work[0][id]=8192;
    std::vector<std::pair<double,std::vector<size_t>>> rank;
    for(size_t id=0;id<23;++id)rank.push_back({1./(1+id),{id}});
    WorkForecast original,price;original.seconds=8000;original.jobs=96;price.seconds=335;price.jobs=8;
    const auto initial=work;const auto initialPrice=price;
    Job j;j.phi=64;j.depth=8;j.inputAngles={17.,21.,22.};
    j.pipeline=true;j.pipelineChunks=60;j.preparationThreads=24;
    j.processingSeconds=40.;j.preparedWaitSeconds=25.;
    auto observe=[&](unsigned seed){j.seed=seed;++e.nativeCommitted;e.ObserveTraceWait(j);};
    for(int i=0;i<5;++i)observe(23);
    Require(e.MatchingTraceWait(8,64,3)<0,"a single scramble supplied the packet evidence");
    observe(37);observe(53);
    Require(e.MatchingTraceWait(8,64,3)==.625&&e.MatchingTraceWait(8,32,3)<0
            &&e.MatchingTraceWait(10,64,3)<0&&e.MatchingTraceWait(8,64,7)<0,
            "narrow timings mixed depths, phi or packet widths");
    // A dense request dominated the aggregate. Recover a narrow group without
    // changing any of its orientation intervals, correction legs, or seeds.
    auto model=[&](const Budgets& b){
        WorkForecast q;q.jobs=8;
        const auto count=std::count(b[0].begin(),b[0].end(),8192);
        q.seconds=250.+4.*count;return q;
    };
    auto pack=PackWaitingTraceRows(e,base,goal,ids,rank,nullptr,work,price,original,1800.,model,&depths,true);
    Require(pack.added==20&&pack.recent==.625&&pack.aggregate==.05&&work==goal&&price.jobs==8,
            "dense pass hid a compatible short packet after dyadic shortening");
    original.profiled=false;original.seconds=0;
    for(int test=0;test<6;++test){
        e.unknownRoundFeedback=true;e.pricedSubround=test!=0;e.executionRound=test==1?-1:12;
        work=initial;price=initialPrice;price.profiled=test!=2;
        auto partiallyPriced=[&](const Budgets& b){
            auto q=model(b);const bool joint=b[0][0]==8192;
            if((test==3&&joint)||(test==4&&!joint))q.profiled=false;
            return q;
        };
        pack=PackWaitingTraceRows(e,base,goal,ids,rank,nullptr,work,price,original,1800.,partiallyPriced,&depths);
        Require((test==5?work==goal:work==initial),"unpriced work leaked into the measured subset or froze it");
    }
    original.profiled=true;original.seconds=8000;
    // A full packet is too expensive. Admit the 17 groups which actually fit,
    // not the ten groups from the first successful bisection.
    work=initial;price=initialPrice;
    auto capped=[&](const Budgets& b){
        auto q=model(b);
        if(std::count(b[0].begin(),b[0].end(),8192)>20)q.seconds=2200;
        return q;
    };
    pack=PackWaitingTraceRows(e,base,goal,ids,rank,nullptr,work,price,original,1800.,capped,&depths,true);
    Require(pack.added==17&&pack.trials<=9&&work[0][19]==8192&&work[0][20]==4096&&price.seconds==330.,
            "failed to refine a feasible price or changed the winning forecast");
    work=initial;price.seconds=2100.;
    const auto more=[](const Budgets&){WorkForecast q;q.jobs=8;q.seconds=2100.1;return q;};
    pack=PackWaitingTraceRows(e,base,goal,ids,rank,nullptr,work,price,original,1800.,more,&depths,true);
    Require(!pack.added&&work==initial&&price.seconds==2100.,"delayed an over-budget shortened prefix");
    // Two distinct intervals each have their own 24-row admission limit.
    // Count only the new nodes of a stencil when priority lists overlap.
    e.nativeProcessingSeconds=100;e.nativePreparedWaitSeconds=40;
    for(size_t id=0;id<n;++id){
        base[0][id]=id<16?1024:2048;
        goal[0][id]=base[0][id]*2;
        work[0][id]=(id%16)<12?goal[0][id]:base[0][id];
    }
    const auto separated=work;price=initialPrice;
    const std::vector<std::pair<double,std::vector<size_t>>> overlap={
        {1.,{12,13,28}}, {.9,{13,14,29}}, {.8,{14,15,30,31}}};
    pack=PackWaitingTraceRows(e,base,goal,ids,overlap,nullptr,work,price,original,1800.,model,&depths,true);
    Require(pack.added==8&&work==goal,"unrelated intervals consumed one another's row allowance");
    work=separated;price=initialPrice;
    goal[0][28]=16384;
    pack=PackWaitingTraceRows(e,base,goal,ids,overlap,nullptr,work,price,original,1800.,model,&depths,true);
    Require(work[0][12]==base[0][12]&&work[0][28]==base[0][28]&&pack.added==6,
            "a rejected stencil leaked an interval or a partial row");
    j.preparationThreads=8;observe(71);
    Require(e.MatchingTraceWait(8,64,3)<0,"mixed thread counts supplied the packet evidence");
    e.nativeCommitted+=e.traceWaitSamples.size();
    Require(e.MatchingTraceWait(8,64,3)<0,"obsolete packet evidence survived");
    std::cout<<"PASS narrow packet pressure, price refinement, guarded shortened prefixes\n";
}

void WaitDrivenCohorts(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=true;e.coherent=true;e.productivePadding=true;
    e.nativeProfiledBlocks=16;e.nativeProcessingSeconds=100;e.nativePreparedWaitSeconds=81;
    const size_t n=e.theta.size();
    std::vector<size_t> ids(n);std::iota(ids.begin(),ids.end(),0);
    Budgets base(2,std::vector<int>(n,256)),wanted=base,selected=base;
    for(size_t id=0;id<12;++id)wanted[1][id]=512;
    for(size_t id=0;id<5;++id)selected[1][id]=512;
    // The highest-priority interpolation stencil already exceeds the
    // advisory time. Other stencils cannot be partially admitted.
    const std::vector<std::pair<double,std::vector<size_t>>> rank={
        {1.,{0,1,2,3,4}}, {.95,{3,4,5,6,7}}, {.90,{8,9}}, {.87,{10,11}}};
    WorkForecast original,price;original.seconds=32000;original.jobs=96;price.seconds=2998;price.jobs=8;
    auto model=[&](const Budgets& b){
        WorkForecast r;r.jobs=8;
        r.seconds=2950+std::count(b[1].begin(),b[1].end(),512)*9.;
        return r;
    };
    const Budgets initial=selected;const WorkForecast initialPrice=price;
    const auto decision=PackWaitingTraceRows(e,base,wanted,ids,rank,nullptr,selected,price,original,1800.,model);
    Require(decision.added==7&&decision.cohorts==3&&selected==wanted&&price.jobs==8,
        "queue failed to fill waiting trace with eligible stencils");
    // Disqualify the complete second group by changing only one node's
    // upper interval. Disqualify the fourth using its residual budget.
    selected=initial;price=initialPrice;
    wanted[1][6]=1024;
    Budgets residual=base;residual[1][11]=512;
    auto subset=PackWaitingTraceRows(e,base,wanted,ids,rank,&residual,selected,price,original,1800.,model);
    Require(subset.added==2&&selected[1][8]==512&&selected[1][9]==512&&selected[1][5]==256
        &&selected[1][6]==256&&selected[1][7]==256&&selected[1][10]==256&&selected[1][11]==256,
        "crossed Sobol/residual cohorts");
    selected=initial;price=initialPrice;wanted[1][6]=512;
    for(int test=0;test<8;++test){
        e.nativePreparedWaitSeconds=test==0?4:82;e.nativeProfiledBlocks=test==1?3:12;
        e.productivePadding=test!=2;e.controls=test==3;e.sharedMeans=false;
        e.nonconvexGeometry=test!=7;
        auto invalid=[&](const Budgets& b){auto value=model(b);
            if(test==4)value.profiled=false;
            if(test==5)value.jobs+=1;
            if(test==6)value.seconds=3300.;
            return value;};
        auto noop=PackWaitingTraceRows(e,base,wanted,ids,rank,nullptr,selected,price,original,1800.,invalid);
        Require(!noop.added&&selected==initial&&price.seconds==initialPrice.seconds,
            "unsafe trace cohort accepted");
    }
    std::cout<<"PASS whole overlapping trace stencils, prefix and residual boundaries, measured wait and guard rails\n";
}

void IndivisibleTraceBatch(const std::string& root,bool traceLimited=false){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    const size_t rows=2048;e.theta.clear();e.nonconvexGeometry=true;e.coherent=true;
    Statistics stats;stats.interval.resize(rows);stats.ratioInterval.resize(rows);
    std::vector<size_t> ids;
    for(size_t i=0;i<rows;++i){
        e.theta.push_back(.01*i);ids.push_back(i);stats.interval[i][0]=1.+double(rows-i)/rows;
    }
    for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,256,seed,6,e.theta,false);j.identity=Number(seed);j.folder=root+"/"+j.identity;
        j.traceSeconds=300;j.diffractionSeconds=(traceLimited?.005:.5)*rows;j.seconds=j.traceSeconds+j.diffractionSeconds;e.CacheJob(j);
    }
    Budgets current(1,std::vector<int>(rows,256)),wanted(1,std::vector<int>(rows,512)),base=current;
    base[0][0]=base[0][1]=512;
    if(traceLimited){
        // A lower-priority group needs a different Sobol window.
        // Its cost forces a partition even when diffraction is inexpensive.
        std::vector<double> other;
        for(size_t id=rows/2;id<rows;++id){
            current[0][id]=base[0][id]=2048;wanted[0][id]=4096;
            other.push_back(e.theta[id]);
        }
        for(int offset=256;offset<2048;offset+=256)for(unsigned seed:e.seeds){
            Job j;e.SetSampling(j,256,seed,6,other,false);j.offset=offset;j.assembled=true;
            j.identity="covered_"+Number(seed)+"_"+Number(offset);j.folder=root+"/"+j.identity;e.CacheJob(j);
        }
    }
    AdditionalWork work(e,e.seeds.data());
    const auto mandatory=work.Forecast(BudgetRequests(e,{6},base,ids));
    auto selected=wanted;
    BoundRoundWork(e,work,current,selected,{6},ids,stats);
    auto grown=std::count(selected[0].begin(),selected[0].end(),512);
    const auto joint=work.Forecast(BudgetRequests(e,{6},selected,ids));
    Require(mandatory.profiled&&joint.profiled&&mandatory.seconds>1800&&(traceLimited?grown==64:(grown>2&&grown<=16)),
        "trace-dominated indivisible round failed to share additional directions");
    Require(joint.jobs==mandatory.jobs&&joint.seconds<=mandatory.seconds+std::min(45.,.02*mandatory.seconds),
        "trace-sharing expansion exceeded the indivisible request allowance");
    CheckBounds(current,wanted,selected);
    if(traceLimited){
        auto packet=wanted;
        BoundRoundWork(e,work,current,packet,{6},ids,stats,{}, {},nullptr,{},&wanted);
        CheckBounds(current,wanted,packet);
        // The 64-direction plan already exceeds the advisory limit. Additional
        // directions in the same costly trace may not increase that latency.
        Require(work.Forecast(BudgetRequests(e,{6},packet,ids)).seconds<=joint.seconds,
                "mandatory packet extended an already over-budget round");
        // When time is available, a packet can cover a larger compatible group.
        packet=base;
        auto requirement=current;
        for(size_t id=0;id<rows/2;++id)requirement[0][id]=wanted[0][id];
        Require(SelectMandatoryPacket(e,work,current,wanted,requirement,{6},ids,stats,{},nullptr,packet,3600.),
                "compatible mandatory rows did not share the trace");
        CheckBounds(current,requirement,packet);
        Require(std::count(packet[0].begin(),packet[0].end(),512)==256,"incorrect compatible packet width");
        // With 196 eligible rows the wide trial is too expensive. Preserve the
        // 128-row candidate even though 196/2 would leave only 98 rows.
        auto partial=current;
        for(size_t id=0;id<196;++id)partial[0][id]=wanted[0][id];
        auto first128=base;
        for(size_t id=0;id<128;++id)first128[0][id]=wanted[0][id];
        const double limit128=work.Forecast(BudgetRequests(e,{6},first128,ids)).seconds;
        packet=base;
        Require(SelectMandatoryPacket(e,work,current,wanted,partial,{6},ids,stats,{},nullptr,packet,limit128),
                "affordable narrower packet missing");
        Require(packet==first128,"oversized candidate displaced the affordable 128-row packet");
        for(const auto& requirements:{current,Budgets(1,std::vector<int>(rows,255))}){
            auto other=wanted;
            BoundRoundWork(e,work,current,other,{6},ids,stats,{}, {},nullptr,{},&requirements);
            Require(other==selected,"an unrequested prefix entered the packet");
        }
        auto normalStencil=wanted,requiredStencil=wanted;
        BoundRoundWork(e,work,current,normalStencil,{6},ids,stats,{},{{0,17}});
        BoundRoundWork(e,work,current,requiredStencil,{6},ids,stats,{},{{0,17}},nullptr,{},&wanted);
        Require(normalStencil==requiredStencil,"mandatory planning changed a coupled stencil");
    }
    // A singleton belonging to a coupled stencil cannot enter through this path.
    auto guarded=wanted;
    BoundRoundWork(e,work,current,guarded,{6},ids,stats,{},{{0,17}});
    const auto receipt=Read(root+"/round_work_limit.json");
    Require(receipt.find("\"indivisible_extra_rows\":0")!=std::string::npos&&guarded[0][0]==guarded[0][17],
        "a coupled stencil entered the singleton latency allowance");
    std::cout<<"PASS indivisible nonconvex trace: "<<grown<<" useful rows at "<<joint.seconds
        <<" seconds, mandatory two rows "<<mandatory.seconds<<", same "<<joint.jobs<<" native jobs\n";
}

void MeasuredCutoffPartition(const std::string& root,const std::string& path){
    ArgPP args;RunConfig cfg;cfg.useGpu=true;Engine e(args,cfg);Init(e,root);
    e.nonconvexGeometry=true;e.coherent=true;e.controls=false;e.mirror=false;
    e.balancedCorrection=true;e.cutoffPolicy="staged";e.selectedCutoff="off";
    e.phi=8;e.target=8;e.orientationBlock=65536;e.kernel.pipeline=true;
    e.theta.clear();std::vector<size_t> ids;
    for(size_t i=0;i<331;++i){ids.push_back(i);e.theta.push_back(.5*i);}
    const std::vector<int> depths={8,10,12};
    std::ifstream input(path);std::string line;size_t serial=0;
    while(std::getline(input,line)){
        if(line.empty()||line.front()=='#')continue;
        std::istringstream row(line);unsigned seed;int depth,count,role;Job j;
        Require(bool(row>>depth>>seed>>count>>role>>j.seconds>>j.traceSeconds>>j.diffractionSeconds>>j.processingSeconds),"invalid native timing");
        e.SetSampling(j,count,seed,depth,{e.theta.front(),e.theta.back()},false);
        j.executionHash=Hash(e.ExecutionHash()+(role==1?" staged-fast-child-v1":role==2?" off-child-v1":" staged-balanced-child-v1"));
        j.identity="timed"+Number(++serial);j.folder=root+"/"+j.identity;e.CacheJob(j);
    }
    Require(serial==11,"missing measured cutoff timings");
    Budgets current(3,std::vector<int>(ids.size(),256));current.front().assign(ids.size(),512);
    for(const auto& r:BudgetRequests(e,depths,current,ids))for(unsigned seed:e.seeds){
        Job j;e.SetSampling(j,r.count,seed,r.depth,e.theta,false);j.assembled=true;
        j.identity="existing"+Number(++serial);j.folder=root+"/"+j.identity;e.CacheJob(j);
    }
    auto wanted=current;for(auto& level:wanted)for(int& n:level)n*=2;
    Statistics stats;stats.interval.resize(ids.size());stats.ratioInterval.resize(ids.size());
    auto selected=wanted;AdditionalWork model(e,e.seeds.data());
    BoundRoundWork(e,model,current,selected,depths,ids,stats);
    const auto picked=model.Forecast(BudgetRequests(e,depths,selected,ids));
    const size_t width=std::count(selected[0].begin(),selected[0].end(),1024);
    auto pair=current;for(size_t level=0;level<depths.size();++level)pair[level][0]=pair[level][1]=wanted[level][0];
    const auto base=model.Forecast(BudgetRequests(e,depths,pair,ids));
    Require(width>=4&&picked.jobs==base.jobs&&picked.profiled&&base.profiled,"failed to amortize measured multilevel trace");
    Require(picked.seconds<=base.seconds+std::min(.05*base.seconds,225.),"excessive delay to publication");
    const auto receipt=Read(root+"/round_work_limit.json");
    Require(receipt.find("\"partition_packing_extra_rows\":0")==std::string::npos,"complementary allocation was not priced");
    CheckBounds(current,wanted,selected);
    std::cout<<"PASS measured multilevel packing: "<<width<<" rows and "<<picked.jobs<<" native jobs\n";
}

}
#include "fullauto_matched_slopes_probe.inc"
#include "fullauto_uniform_slopes_probe.inc"
#include "fullauto_output_checks_probe.inc"
// A high pair has already supplied D1, so the two scalar D0/D1
// prefixes exist but there is no native timing for a D1-D0 command.
static void DenseCachedMiddle(const std::string& root,bool intact){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.go=false;e.coherent=true;e.depthSharing=true;e.forbidNativeWork=true;
    e.target=18;e.executionRound=4;e.sharedMeans=e.controls=true;
    e.initial=128;e.orientationBlock=256;
    std::vector<size_t> ids;Statistics stats;
    stats.interval.resize(e.theta.size());stats.ratioInterval.resize(e.theta.size());
    for(size_t i=0;i<e.theta.size();++i){ids.push_back(i);stats.interval[i][0]=.11;}
    int serial=0;
    for(unsigned seed:e.seeds)for(int depth:{14,16,18}){
        if(!intact&&depth==16&&seed==e.seeds.back())continue;
        Job j;e.SetSampling(j,256,seed,depth,e.theta,false);
        j.identity="index"+Number(++serial);j.folder=root+"/"+j.identity;
        j.seconds=.15;j.traceSeconds=.1;j.diffractionSeconds=.05;
        e.CacheJob(j);
    }
    const Budgets before(3,std::vector<int>(ids.size(),256));
    Budgets wanted=before;std::fill(wanted[0].begin(),wanted[0].end(),512);
    auto selected=wanted;
    AdditionalWork work(e,e.seeds.data());
    BoundRoundWork(e,work,before,selected,{14,16,18},ids,stats,ids);
    const auto receipt=Read(root+"/round_work_limit.json");
    if(intact){
        Require(selected==wanted&&receipt.find("\"production_depth_pairs_cached\":2")!=std::string::npos,
                "cached D0/D1 and D1/D2 were charged on a fully direct grid");
    }else{
        Require(selected!=wanted&&receipt.find("\"unknown_cost_fallback\":true")!=std::string::npos,
                "missing cached middle scramble was skipped");
    }
    CheckBounds(before,wanted,selected);
}
static void CachedProductionPairs(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.go=false;e.coherent=true;e.depthSharing=true;e.forbidNativeWork=true;
    const std::vector<size_t> ids{0,1,2,3,4,5};
    const auto x=Angles(e.theta,ids);
    const Budgets b(2,std::vector<int>(e.theta.size(),256));
    int serial=0;
    auto add=[&](int depth,unsigned seed,const std::vector<double>& rows,int offset){
        Job j;e.SetSampling(j,256,seed,depth,rows,false);j.offset=offset;
        j.identity="index"+Number(++serial);j.folder=root+"/"+j.identity;
        e.CacheJob(j);
    };
    for(unsigned seed:e.seeds)for(int depth:{12,14}){
        add(depth,seed,{x[0],x[1],x[2]},0);
        add(depth,seed,{x[3],x[4],x[5]},depth==12&&seed==e.seeds.back()?256:0);
    }
    auto test=[&](bool ready,bool ignore=false){
        auto requests=BudgetRequests(e,{12,14},b,ids);
        Require(requests.size()==2&&requests.back().pairedDepth==12,"bad paired fixture");
        for(size_t budget:{size_t(0),size_t(8192)}){
            auto copy=requests;AdditionalWork work(e,e.seeds.data(),ignore,false,false,budget);
            Require(work.RemoveCachedProductionPairs(copy)==size_t(ready)&&
                    copy.size()==2-size_t(ready)&&!copy.front().pairedDepth,"wrong depth reuse");
            auto pair=requests.back();
            if(ready){
                auto tail=pair;tail.offset=256;auto shortPair=pair;shortPair.angles.resize(2);
                std::vector<Engine::WorkRequest> defer{tail,shortPair};
                Require(!work.RemoveCachedProductionPairs(defer),"offset or padded pair erased");
                Require(work.Forecast(copy).jobs==0,"cached levels priced twice");
            }
        }
    };
    test(false);
    add(12,e.seeds.back(),{x[3],x[4]},0);
    test(false);
    add(12,e.seeds.back(),{x[4],x[5]},0);
    test(true);test(false,true);
    e.thetaPhi[3]=16;test(false);e.thetaPhi.clear();
    e.controls=true;e.sharedMeans=false;test(false);e.controls=false;
    e.phi=2;test(false);e.phi=1;
    e.workQueuePolicy="off";test(false);
}
void CheckColumnLimit(const std::string& root,double timing){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=false;e.executionRound=12;e.roundLimit=512;e.coherent=true;
    Coverage(e,timing);
    std::vector<size_t> ids;Statistics stats;
    stats.interval.resize(32);stats.ratioInterval.resize(32);
    for(size_t i=0;i<32;++i){ids.push_back(i);stats.interval[i][0]=.1-.001*i;}
    Budgets base(1,std::vector<int>(32,2048)),wanted(1,std::vector<int>(32,4096)),chosen=wanted;
    AdditionalWork work(e,e.seeds.data());
    BoundRoundWork(e,work,base,chosen,{6},ids,stats);
    CheckBounds(base,wanted,chosen);
    auto one=base;one[0][0]=4096;
    const auto minimum=work.Forecast(BudgetRequests(e,{6},one,ids));
    const auto actual=work.Forecast(BudgetRequests(e,{6},chosen,ids));
    Require(chosen[0][0]==4096&&minimum.profiled&&actual.profiled&&
        actual.seconds<=std::max(1800.,minimum.seconds),"column work exceeded the priced prefix cap");
}
int main(int argc,char** argv){try{
    Require(argc==2||argc==3,"OUTPUT [rosette timings]");const std::string root=argv[1];
    Directory(root);CheckColumnLimit(root+"/column",280);CheckColumnLimit(root+"/column_large",840);
    CheckMatchedSlopes(root+"/paired_slopes");
    CheckUniformSlopes(root+"/uniform_slopes");
    CachedProductionPairs(root+"/cached_production_pairs");
    DenseCachedMiddle(root+"/dense_cached_all",true);
    DenseCachedMiddle(root+"/dense_incomplete",false);
    QuarterBaseTraces(root+"/quarter_base");
    CheckOutputAngles(root+"/output_checks");
    Run(root+"/wide",280,false,true);Run(root+"/paired",280,true,true);
    Run(root+"/irreducible",840,false,false);Run(root+"/unknown",0,true,false);
    LastFloorEvaluation(root+"/last_floor");
    UnchangedCases(root+"/nonlocal",false);UnchangedCases(root+"/already2x",true);
    ShortPacketPressure(root+"/short_pressure");
    WaitDrivenCohorts(root+"/wait_cohorts");
    NativePrefixCost(root+"/native-cost");
    ExactGridCoverage(root+"/grid-coverage");
    ColumnTracePacking(root+"/column-packets");
    CurrentProducerCost(root+"/team");
    MeasuredPacketCost(root+"/measured_packets");
    RequiredPacketRates(root+"/required_packets");
    IntermediateTrace(root+"/intermediate");
    LongTracePacking(root+"/long_trace_packing");
    SuffixEnvelopePacking(root+"/suffix_envelope");
    CorrectionProbePair(root+"/correction_probe_pair");
    CorrectionTracePacking(root+"/correction_trace_packing");
    PricedStencil(root+"/priced_stencil");
    PairedTraceWidths(root+"/paired_trace_widths");
    LookaheadTraces(root+"/lookahead");
    PartialSeedTraces(root+"/partial_seed_traces");
    RequiredBaseTraces(root+"/required_base");
    ResumeDemand(root+"/restored_demand");
    if(argc==3)MeasuredCutoffPartition(root+"/measured_partition",argv[2]);
    CompatibleBackfill(root+"/compatible_backfill");
    TraceSharingBatch(root+"/trace_sharing_batch");
    IndivisibleTraceBatch(root+"/indivisible_trace_batch");
    IndivisibleTraceBatch(root+"/wide_indivisible_trace_batch",true);
    std::cout<<"PASS: oversized 4x cohort becomes bounded 2x; measured breadth; whole cohorts; eight seeds; no rollback; deterministic; unknown/irreducible costs honest\n";
    return 0;
}catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}}

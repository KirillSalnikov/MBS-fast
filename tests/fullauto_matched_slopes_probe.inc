// Included by fullauto_round_step_probe.cpp. Synthetic, deterministic
// regression checks of the estimator, not a physical convergence test.
static void CheckMatchedSlopes(const std::string& root){
    ArgPP args;RunConfig config;Engine e(args,config);Init(e,root);
    e.coherent=true;e.go=false;e.nonconvexGeometry=e.balancedCorrection=true;
    e.automaticJoinedRosette=e.productivePadding=true;e.cutoffPolicy="staged-trace";
    e.hostBudgetMb=2048;e.dispatchThreads=8;e.controls=true;e.sharedMeans=true;
    e.weightTheta={0.,180.};e.weights={{{.5,.1}},{{.1,.2}}};e.polarWeights.resize(2);
    for(auto& row:e.polarWeights)row[0].fill(.25);
    e.forbidNativeWork=true;
    const std::vector<size_t> knots{0,5,10,15,16,17,22,27,31};
    std::vector<int> counts(e.theta.size(),2048);
    Require(PlanMatchedSlopes(e.theta,knots,counts).empty(),"matched equal budgets");
    counts[16]=8192;
    auto plans=PlanMatchedSlopes(e.theta,knots,counts);
    Require(!plans.empty()&&plans.front().index==3&&plans.front().more==16&&
        plans.front().less==15&&plans.front().common==2048,"wrong signed slope pair");
    Require(PlanMatchedSlopes(e.theta,{0,4,8,12,16,20,24,28},counts).empty(),"changed regular grid");
    auto small=counts;small[15]=small[17]=512;
    Require(PlanMatchedSlopes(e.theta,knots,small).empty(),"tiny prefix selected");
    Require(MatchedSlopePolicy(e),"matched slope policy not selected");
    Require(!SameSlopeSampling(e,"{}")&&SameSlopeSampling(e,"{\"ok\":true"+SlopeSamplingField(e)+"}"),
            "wrong slope sampling resume policy");
    e.finalAudit=true;Require(!MatchedSlopePolicy(e),"audit changed");e.finalAudit=false;
    e.coherent=false;Require(!MatchedSlopePolicy(e),"incoherent spline changed");e.coherent=true;
    e.thetaPhi[3]=16;Require(!MatchedSlopePolicy(e),"mixed phi accepted");e.thetaPhi.clear();
    e.automaticJoinedRosette=false;Require(!MatchedSlopePolicy(e),"unverified shape accepted");e.automaticJoinedRosette=true;
    Require(MatchedSlopePolicy(e),"valid policy not restored");
    AdaptiveData direct;direct.levels.assign(1,Samples(8,Matrix(knots.size())));
    for(size_t s=0;s<8;++s)for(size_t r=0;r<knots.size();++r)
        for(int j=0;j<16;++j)direct.levels[0][s][r][j]=(j?1.:200.)+knots[r]*.125;
    const auto source=direct.levels;
    Samples raw(8);
    for(size_t s=0;s<8;++s)raw[s]=LocalCubicInterpolate(Angles(e.theta,knots),direct.levels[0][s],e.theta);
    auto insert=[&](size_t s,int mode){
        Job j;e.SetSampling(j,2048,e.seeds[s],14,{e.theta[15],e.theta[16]},false);
        j.identity="slope"+Number(s)+"_"+Number(mode);j.folder=root+"/"+j.identity;
        j.angles=j.inputAngles;j.weightHash=Hash(e.EncodedWeights(j.inputAngles));
        j.matrix.resize(2);j.controls.resize(2);
        j.matrix[1]=direct.levels[0][s][4];j.matrix[1][0]+=s+1;
        j.controls[1][1]=4.*(s+1);
        if(mode==1)++j.phi;
        if(mode==2)j.weightHash=Hash("wrong");
        if(mode==3)j.offset=j.count;
        if(mode==4)j.pairedDepth=12;
        if(mode==5)j.executionHash="pilot";
        e.CacheJob(j);
    };
    for(size_t s=0;s<7;++s)insert(s,0);
    auto out=raw;
    const auto legacyIdentity=SlopeSourceIdentity(direct);
    for(int mode=1;mode<=5;++mode){
        insert(7,mode);
        MatchProductionSlopes(e,knots,knots,counts,14,direct,out);
        Require(direct.slopeDelta.empty()&&direct.slopeReceipt.empty()&&out==raw,
                "incomplete or incompatible replicate changed interpolation");
    }
    insert(7,0);const auto cached=e.cache.size();
    e.hostBudgetMb=1;
    MatchProductionSlopes(e,knots,knots,counts,14,direct,out);
    Require(direct.slopeDelta.empty()&&out==raw,"ignored memory limit");
    e.hostBudgetMb=2048;
    MatchProductionSlopes(e,knots,knots,counts,14,direct,out);
    Require(e.cache.size()==cached&&direct.levels==source,"modified direct estimates or ran worker");
    Require(!direct.slopeDelta.empty()&&!direct.slopeReceipt.empty(),"matched prefix not applied");
    Require(legacyIdentity.empty()&&!SlopeSourceIdentity(direct).empty(),"reused legacy output identity");
    Atomic(root+"/matched_slope_sources.tsv",direct.slopeReceipt);
    WriteOutputGuide(e,root,e.theta.size(),knots.size(),knots.size(),true);
    Require(Read(root+"/matrix_output_schema.json").find("\"matched_slope_sources\":\"matched_slope_sources.tsv\"")!=std::string::npos,
            "missing matched source in output guide");
    for(size_t s=0;s<8;++s){
        for(size_t id:knots)Require(raw[s][id]==out[s][id],"support moved");
        for(int j=0;j<16;++j){
            // Positive coefficient at x16. The interval ends at x15.
            const double h=e.theta[15]-e.theta[10],u=(e.theta[14]-e.theta[10])/h;
            const double want=raw[s][14][j]+h*u*u*(u-1)*plans.front().coefficient*(s+1.);
            Require(std::abs(want-out[s][14][j])<1e-11,"Hermite slope or polar control differs");
        }
    }
    auto rerun=direct;rerun.slopeDelta.clear();rerun.slopeReceipt.clear();auto again=raw;
    MatchProductionSlopes(e,knots,knots,counts,14,rerun,again);
    Require(again==out&&rerun.slopeReceipt==direct.slopeReceipt,"nonreproducible slope receipt");
    // Both sides of an internal knot use the same slope coefficient. Check
    // the signs when the negative member, rather than the positive one, grows.
    counts[16]=2048;counts[15]=8192;
    const auto reverse=PlanMatchedSlopes(e.theta,knots,counts);
    const auto at=std::find_if(reverse.begin(),reverse.end(),[](const MatchedSlopePlan& p){return p.index==3;});
    Require(at!=reverse.end()&&at->more==15&&at->less==16&&at->coefficient==-plans.front().coefficient,
            "negative derivative term has wrong sign");
    std::map<double,SlopeSamples> delta;SlopeSamples one{};
    one[0][0]=1.;
    AddMatchedSlope(e.theta,{1,5,9,13},2,one,delta);
    Require(delta.size()==6&&std::abs(delta.at(e.theta[7])[0][0]+.05)<1e-12
            &&std::abs(delta.at(e.theta[11])[0][0]-.05)<1e-12,"asymmetric Hermite control");
    std::cout<<"checked matched base slopes with 8 scrambles and 16 elements\n";
}

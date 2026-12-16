// Deterministic controller regression. Supply real in-memory Job parents so
// the controller can exercise reuse and validation without a CUDA runtime.
static void CheckOutputAngles(const std::string& root){
    namespace C=OutputChecks;
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.nonconvexGeometry=e.coherent=e.automaticJoinedRosette=e.productivePadding=true;
    e.kernel.pipeline=e.balancedCorrection=e.ratios=true;
    e.selectedCutoff="off";e.cutoffPolicy="staged-trace";e.dispatchThreads=8;
    e.statistical=.02853515625;e.interpolation=.015;e.eps=.06;e.phi=64;e.target=14;
    const auto depths=AdaptiveDepths(e);
    AdaptiveState state;state.round=7;state.knots={0,4,8,12,16,20,24,28,31};
    state.counts=Budgets(depths.size(),std::vector<int>(e.theta.size(),256));
    state.interpolationCounts=state.counts;state.interpolationPhi=e.phi;
    state.counts[0][12]=8192;
    const auto ids=AdaptiveGuards(state.knots,e.theta.size());
    auto stats=[](size_t n){Statistics s;s.mean.resize(n);s.interval.resize(n);s.ratioInterval.resize(n);
        for(auto& row:s.mean)row[0]=1.;
        return s;};
    auto direct=stats(ids.size()),output=stats(e.theta.size());
    output.interval[9][15]=.032;output.ratioInterval[11][14]=.036;
    InterpolationResult interp;
    interp.matrixErrors.resize(ids.size());interp.ratioErrors.resize(ids.size());
    Require(C::Eligible(e,state,depths),"valid output check excluded");
    const auto legacy="{\"combined_direct95\":0.0598,\"combined_output95\":0.0646,"
        "\"output_statistical95\":0.04,\"interpolation_residual95\":0.014"+SlopeSamplingField(e);
    Require(LegacyOutputProbeHint(e,legacy+"}")&&!LegacyOutputProbeHint(e,legacy+",\"paired_output_rows\":0}")&&
        !LegacyOutputProbeHint(e,"{}"),"repeated or invalid upgrade probe");
    e.finalAudit=true;Require(!C::Eligible(e,state,depths),"independent check changed");e.finalAudit=false;
    e.thetaPhi[3]=16;Require(!C::Eligible(e,state,depths),"mixed phi accepted");e.thetaPhi.clear();
    state.interpolationPhi=32;Require(!C::Eligible(e,state,depths),"residual phi mismatch");state.interpolationPhi=64;
    e.selectedCutoff="balanced";Require(!C::Eligible(e,state,depths),"unmatched cutoff accepted");e.selectedCutoff="off";
    e.automaticJoinedRosette=false;Require(!C::Eligible(e,state,depths),"unrelated geometry selected");e.automaticJoinedRosette=true;
    const auto plan=C::Select(e,state,ids,direct,output,interp);
    Require(plan.queries==std::vector<size_t>{9,11}&&plan.support.size()==5,"incorrect output check plan");
    output.interval[11][1]=.055;
    Require(C::Select(e,state,ids,direct,output,interp).queries.empty(),"cannot cure statistical failure");
    output.interval[11][1]=0;direct.ratioInterval[1][10]=.08;
    Require(C::Select(e,state,ids,direct,output,interp).queries.empty(),"ignored direct failure");
    direct.ratioInterval[1][10]=0;
    const auto counts=state.counts;
    AdaptiveData stage;
    Require(!ProbeOutputAngles(e,state,depths,ids,direct,output,interp,stage)&&
        stage.probeReceipt.empty()&&interp.outputChecks.empty(),"missing support charged as measured");
    auto insert=[&](size_t s,int mode){
        Job j;e.SetSampling(j,256,e.seeds[s],e.target,e.theta,false);
        j.identity="probe"+Number(s)+"_"+Number(mode);j.folder=root+"/"+j.identity;
        j.angles=j.inputAngles;j.weightHash=Hash(e.EncodedWeights(j.inputAngles));
        j.matrix.resize(j.angles.size());
        for(size_t i=0;i<j.matrix.size();++i){
            j.matrix[i][0]=200.+3*s+.2*i;
            for(int k=1;k<16;++k)j.matrix[i][k]=.01*k*j.matrix[i][0];
        }
        j.matrix[9][15]+=.14;
        j.matrix[11][14]+=.001*j.matrix[11][0];
        if(mode==1)j.weightHash=Hash("different");
        if(mode==2)j.pairedDepth=12;
        if(mode==3)j.executionHash="pilot";
        if(mode==4)++j.phi;
        e.CacheJob(j);
    };
    for(size_t s=0;s<7;++s)insert(s,0);
    for(int mode=1;mode<=4;++mode)insert(7,mode);
    Require(!ProbeOutputAngles(e,state,depths,ids,direct,output,interp,stage)&&
        stage.probeReceipt.empty(),"incompatible final seed accepted");
    insert(7,0);
    auto before=CheckPointwiseBudget(e,direct,output,interp,ids,"before");
    Require(before.directPass&&!before.outputPass,"weak unmeasured allowance");
    const auto identity=SlopeSourceIdentity(stage);
    Require(!ProbeOutputAngles(e,state,depths,ids,direct,output,interp,stage)&&
        !stage.probeReceipt.empty()&&identity!=SlopeSourceIdentity(stage),"output checks not committed");
    Require(state.counts==counts&&interp.outputChecks.size()==2,"production budgets changed");
    const auto c=ResidualAt(e,interp,ids,11);
    Require(c.measured&&c.outputOnly&&std::abs(c.ratio[14]-.001)<1.e-12,"ratio residual changed");
    Require(!ResidualAt(e,interp,ids,13).measured&&!ResidualAt(e,interp,ids,10).outputOnly,"measured neighbours");
    auto after=CheckPointwiseBudget(e,direct,output,interp,ids,"after");
    Require(after.directPass&&after.outputPass&&before.direct==after.direct,"wrong direct or output decision");
    auto row=Read(root+"/pointwise_budget_after.csv");
    Require(row.find(Number(e.theta[11])+",1,,")!=std::string::npos,"check reported as a direct estimate");
    auto large=output;large.ratioInterval[11][14]=NumericalBudget(e)-.0002;
    Require(!CheckPointwiseBudget(e,direct,large,interp,ids,"large").outputPass,"ignored measured residual");
    C::Rows rows;std::map<std::string,bool> valid;
    Require(C::Gather(e,plan.support,rows,valid)&&C::Gather(e,{9,11},rows,valid),"gather failed");
    for(auto& v:rows[11].samples)v[11]+=.025*v[0];
    Require(C::Measure(e,state,plan,rows).failed==std::vector<size_t>{11},"large paired residual accepted");
    for(auto& v:rows[9].samples)v[0]=-1;
    Require(C::Measure(e,state,plan,rows).failed.size()==2,"nonpositive M11 accepted");
    std::cout<<"checked paired output residuals and all eight sampling identities"<<std::endl;
}

// Deterministic check of the coupled derivative, not an optical accuracy test.
static void CheckUniformSlopes(const std::string& root){
    ArgPP args;RunConfig config;config.useGpu=true;Engine e(args,config);Init(e,root);
    e.go=false;e.coherent=true;e.balancedCorrection=true;e.nonconvexGeometry=false;
    e.selectedCutoff="off";e.cutoffPolicy="staged-trace";e.hostBudgetMb=1024;
    e.forbidNativeWork=true;e.finalAudit=false;e.phi=64;
    const std::vector<size_t> knots{0,5,10,15,16,17,22,27,31};
    const auto ids=AdaptiveGuards(knots,e.theta.size());
    const std::vector<int> depths{12,14,16};
    Budgets common(3,std::vector<int>(e.theta.size(),256)),counts=common;
    counts[0][15]=4096;counts[1][16]=1024;counts[2][15]=512;
    auto can=[&](){UniformSlopePrefix p;return p.Prepare(e,ids,counts,common,e.phi);};
    Require(can()&&!SameSlopeSampling(e,"{}")&&
            SameSlopeSampling(e,"{\"ok\":true"+SlopeSamplingField(e)+"}"),"uniform policy missing");
    e.cutoffPolicy="balanced";Require(!can(),"non-staged cutoff accepted");
    e.cutoffPolicy="staged";Require(can(),"standard staged correction excluded");
    e.coherent=false;Require(!can(),"incoherent accepted");e.coherent=true;
    e.finalAudit=true;Require(!can(),"final audit accepted");e.finalAudit=false;
    e.go=true;Require(!can(),"GO accepted");e.go=false;
    e.nonconvexGeometry=true;Require(!can(),"nonconvex accepted");e.nonconvexGeometry=false;
    e.controls=true;Require(!can(),"analytic controls accepted");e.controls=false;
    e.thetaPhi[3]=16;Require(!can(),"variable phi accepted");e.thetaPhi.clear();
    e.hostBudgetMb=1;Require(!can(),"memory cap ignored");e.hostBudgetMb=1024;
    common[2][15]=512;Require(!can(),"mixed residual sizes accepted");common[2][15]=256;
    UniformSlopePrefix control;
    Require(!control.Prepare(e,ids,counts,common,e.phi/2),"mismatched residual phi accepted");
    Require(control.Prepare(e,ids,counts,common,e.phi),"common prefix not accepted");
    control.sources="fixture";
    AdaptiveData production;
    control.levels.assign(3,Samples(8,Matrix(ids.size())));
    production.levels=control.levels;
    for(size_t l=0;l<3;++l)for(int s=0;s<8;++s)for(size_t r=0;r<ids.size();++r)
        for(int j=0;j<16;++j){
            double& v=production.levels[l][s][r][j];
            v=(j+1)*.01+1+l+ids[r]*.001;
            control.levels[l][s][r][j]=v;
            // Same mean and a zero-mean fluctuation in the long estimates.
            if(counts[l][ids[r]]>256)v+=(s-3.5)*.0001*(l+1)*(j+1);
        }
    const auto original=Combine(production.levels);
    const auto residual=Combine(control.levels);
    auto plain=InterpolateBudget(e,knots,ids,original).output;
    auto adjusted=plain;
    control.Apply(e,knots,ids,counts,depths,production,adjusted);
    Require(!production.slopeReceipt.empty()&&!production.slopeDelta.empty()&&
        production.slopeLevels.size()==3&&e.cache.empty(),"slope adjustment did not reuse sampled levels");
    const auto plainMean=Mean(plain),correctedMean=Mean(adjusted);
    bool changed=false;
    for(size_t i=0;i<e.theta.size();++i){
        const bool knot=std::binary_search(knots.begin(),knots.end(),i);
        const auto delta=production.slopeDelta.find(e.theta[i]);
        for(int s=0;s<8;++s){
            if(knot)Require(plain[s][i]==adjusted[s][i],"support value changed");
            changed=changed||plain[s][i]!=adjusted[s][i];
            for(int j=0;j<16;++j){
                double sum=0;
                for(const auto& level:production.slopeLevels){
                    const auto it=level.find(e.theta[i]);if(it!=level.end())sum+=it->second[s][j];
                }
                Require(std::abs(adjusted[s][i][j]-plain[s][i][j]-sum)<1.e-12,"depth attribution changed");
                Require(std::abs(plainMean[i][j]-correctedMean[i][j])<1.e-12,"mean of cancelling slopes changed");
                if(delta==production.slopeDelta.end())Require(sum==0.,"missing slope row");
            }
        }
    }
    Require(changed&&original==Combine(production.levels),"production arrays altered or unused");
    // At the left end of [15,16] the derivative also enters [10,15].
    // Check both Hermite functions independently at a non-knot angle.
    const auto px=Angles(e.theta,knots);
    const size_t q=14;
    const double h=px[3]-px[2],u=(e.theta[q]-px[2])/h;
    auto row=[&](size_t i){return size_t(std::lower_bound(ids.begin(),ids.end(),knots[i])-ids.begin());};
    for(int s=0;s<8;++s)for(int j=0;j<16;++j){
        auto diff=[&](size_t i){return residual[s][row(i)][j]-original[s][row(i)][j];};
        auto derivative=[&](size_t k){
            double change=-(diff(k+1)-diff(k-1))/(px[k+1]-px[k-1]),norm=0.;
            for(size_t i=k-1;i<k+3;++i){
                const double coeff=LocalDerivativeWeight(px,k-1,4,k,i);
                change+=coeff*diff(i);norm+=std::abs(coeff);
            }
            return norm*std::max(px[k]-px[k-1],px[k+1]-px[k])>3.+1.e-10?change:0.;
        };
        const double correction=h*(u*u*(u-1)*derivative(3)+u*(1-u)*(1-u)*derivative(2));
        Require(std::abs(adjusted[s][q][j]-plain[s][q][j]-correction)<1.e-12,
                "wrong paired derivative or Hermite basis");
    }
    std::cout<<"PASS: coherent uniform-prefix curvature, unchanged direct samples and per-depth corrections\n";
}

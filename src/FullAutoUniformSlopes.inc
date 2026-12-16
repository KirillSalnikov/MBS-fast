// Included in FullAutoAdaptive.inc. Only use residuals already requested on
// one common grid, with the same depth, azimuth and seed rules as production.
// The curve remains a single C1 Hermite curve for every replica.
struct UniformSlopePrefix {
    std::vector<Samples> levels;
    std::string sources;
    int common=0;
    bool Prepare(const Engine& e,const std::vector<size_t>& ids,const Budgets& production,
                 const Budgets& residual,int phi){
        common=0;
        levels.clear();
        sources.clear();
        if(!UniformSlopePolicy(e)||phi!=e.phi||ids.size()<4||ids.size()>=e.theta.size()||
           residual.empty()||production.size()!=residual.size()||residual.size()>3)return false;
        // Bound extra storage, including the per-level corrections, the
        // aggregate, map nodes and diagnostic text. No job is scheduled here.
        const auto limit=size_t(std::min(128LL,std::max(0LL,e.hostBudgetMb/16)))*1024*1024;
        const size_t perRow=(residual.size()*2+1)*(sizeof(SlopeSamples)+128)+4096;
        if(e.theta.size()>limit/perRow)return false;
        int nCommon=0;
        for(size_t l=0;l<residual.size();++l){
            if(residual[l].size()!=e.theta.size()||production[l].size()!=e.theta.size())return false;
            for(size_t id:ids){
                if(id>=e.theta.size())return false;
                const int n=residual[l][id];
                if(n<256||n>production[l][id]||(nCommon&&n!=nCommon))return false;
                nCommon=n;
            }
        }
        common=nCommon;
        return true;
    }

    // Let D be the ordinary four-point derivative, S the broad secant,
    // P the production estimates and R the common short prefix. Use
    // S(P) + (D-S)(R) = D(P) + (D-S)(R-P). The correction has zero
    // expectation at fixed counts. Neither the absolute matrix nor any
    // ratio is used to decide where to apply it.
    void Apply(Engine& e,const std::vector<size_t>& knots,const std::vector<size_t>& ids,
               const Budgets& counts,const std::vector<int>& depths,
               AdaptiveData& data,Samples& output){
        if(!UniformSlopePolicy(e)||!common||knots.size()<4||levels.empty())return;
        Require(data.slopeReceipt.empty()&&data.slopeDelta.empty()&&data.slopeLevels.empty(),
                "duplicate common slope correction");
        Require(levels.size()==depths.size()&&depths.size()==counts.size()&&
                data.levels.size()==depths.size()&&!sources.empty(),"missing common slope sources");
        const auto x=Angles(e.theta,knots);
        std::vector<size_t> rows;
        for(auto id:knots){
            const auto it=std::lower_bound(ids.begin(),ids.end(),id);
            Require(it!=ids.end()&&*it==id,"missing common support row");
            rows.push_back(size_t(it-ids.begin()));
        }
        size_t used=0;
        std::ostringstream table;
        table<<"knot_deg\tN_common\tprefix_sources_fnv1a64\tseed";
        for(int j=0;j<16;++j)table<<"\td_slope_M"<<j/4+1<<j%4+1;
        table<<'\n';
        for(size_t i=1;i+1<x.size();++i){
            if(knots[i+1]-knots[i-1]<=2)continue;
            const size_t first=std::min(i-1,x.size()-4);
            const double span=std::max(x[i+1]-x[i],x[i]-x[i-1]);
            double norm=0,coeff[4];
            bool mixed=false;
            for(size_t j=first;j<first+4;++j){
                const double c=LocalDerivativeWeight(x,first,4,i,j);
                norm+=std::abs(c);
                const double secant=(j==i+1?1.:j==i-1?-1.:0.)/(x[i+1]-x[i-1]);
                coeff[j-first]=c-secant;
                for(const auto& level:counts)mixed=mixed||level[knots[j]]!=level[knots[i]];
            }
            // On a uniform interior stencil the dimensionless L1 norm is 2.
            if(!mixed||norm*span<=3.+1.e-10)continue;
            if(!used)data.slopeLevels.resize(levels.size());
            SlopeSamples all{};
            for(size_t l=0;l<levels.size();++l){
                SlopeSamples part{};
                for(size_t s=0;s<8;++s)for(size_t j=first;j<first+4;++j){
                    const auto& a=levels[l][s][rows[j]];
                    const auto& b=data.levels[l][s][rows[j]];
                    for(int k=0;k<16;++k)part[s][k]+=coeff[j-first]*(a[k]-b[k]);
                }
                for(size_t s=0;s<8;++s)for(int k=0;k<16;++k)all[s][k]+=part[s][k];
                AddMatchedSlope(e.theta,knots,i,part,data.slopeLevels[l]);
            }
            for(size_t s=0;s<8;++s){
                table<<Number(x[i])<<'\t'<<common<<'\t'<<sources<<'\t'<<e.seeds[s];
                for(double v:all[s])table<<'\t'<<Number(v);
                table<<'\n';
            }
            AddMatchedSlope(e.theta,knots,i,all,data.slopeDelta);
            ++used;
        }
        levels.clear();
        if(!used)return;
        data.slopeReceipt=table.str();
        for(const auto& item:data.slopeDelta){
            const size_t r=std::lower_bound(e.theta.begin(),e.theta.end(),item.first)-e.theta.begin();
            for(size_t s=0;s<8;++s)for(int j=0;j<16;++j)output[s][r][j]+=item.second[s][j];
        }
        e.Log("paired_curvature","{\"knots\":"+Number(used)+",\"prefix\":"+Number(common)
              +",\"output_rows\":"+Number(data.slopeDelta.size())+",\"new_native_jobs\":0"
               ",\"direct_measurements_preserved\":true,\"residual_checks_preserved\":true}");
    }
};

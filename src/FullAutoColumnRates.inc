// For long column prefixes the unit of work is the same 4096 Sobol points
// at many offsets. A width extrapolated from seconds per *direction* counts
// most of the cost of preparing/uploading the beams once per direction.
// Measure an entire staged transaction at a time, separately by width.
struct ColumnRates {
    static int Team(const Engine& e){
        return e.dispatchThreads?e.dispatchThreads:
            e.args.IsCatched("po_prepare_threads")?e.args.GetIntValue("po_prepare_threads"):e.workerThreads;
    }
    static bool Eligible(const Engine& e){
        return e.packColumnSuffix&&e.config.useGpu&&!e.nonconvexGeometry&&e.coherent&&!e.go&&
            e.kernel.pipeline&&e.local&&e.incremental&&e.angularCache&&e.QueueEnabled()&&
            // A failed depth-pair check forces independent corrections.
            // The base trace is still a single-depth job. Require a known
            // decision and keep every correction request unchanged.
            e.extendCutoffChild&&(e.depthSharing||e.depthVerified)&&
            e.balancedCorrection&&e.selectedCutoff=="off"&&
            e.cutoffPolicy=="staged"&&!e.phiCutoffPilot&&e.target>=10&&e.target<=18&&
            e.orientationBlock==4096&&e.thetaPhi.empty()&&e.phi>0&&e.phi<=32&&
            e.WorkerGpus().size()==1&&Team(e)>0&&e.seeds.size()==8&&
            (!e.controls||(e.sharedMeans&&AnalyticFacetAverage::IndependentRefinementRows()));
    }
    // F4096 contains its F512 prefix. The remaining requests are B512,
    // B64 and O64. Reject unrelated roles, pairings and pilot samples.
    struct Measurement {double seconds=0.,prepare=0.;size_t jobs=0;};
    using Stage=std::array<std::array<Measurement,4>,8>;
    std::map<size_t,Stage> byWidth;
    void Observe(const Job& j,int role,int workerThreads,int team,size_t seed){
        const auto w=j.inputAngles.size();
        if(seed>=8||j.pairedDepth||w<2||w>24||j.offset<4096||j.offset%4096||
           (j.preparationThreads?j.preparationThreads:workerThreads)!=team||
           !(j.processingSeconds>0.)||!(j.traceSeconds>0.)||
           !std::isfinite(j.processingSeconds)||!std::isfinite(j.traceSeconds))return;
        const int leg=role==1&&j.count==4096?0:role==3&&j.count==512?1:
                      role==3&&j.count==64?2:role==2&&j.count==64?3:-1;
        if(leg<0)return;
        auto& m=byWidth[w][seed][leg];
        m.seconds+=std::max(j.seconds,j.processingSeconds);
        m.prepare+=j.traceSeconds;++m.jobs;
    }
    struct Rate {double seconds=0.,prepare=0.;};
    Rate At(size_t width)const{
        const auto at=byWidth.find(width);
        if(at==byWidth.end())return {};
        Rate result;
        for(const auto& seed:at->second){
            double sec=0.,prep=0.;
            for(const auto& m:seed){
                if(m.jobs<4)return {};
                sec+=m.seconds/m.jobs;prep+=m.prepare/m.jobs;
            }
            if(!(sec>0.)||!std::isfinite(sec)||!std::isfinite(prep))return {};
            result.seconds=std::max(result.seconds,sec);
            result.prepare+=prep/8;
        }
        return result;
    }
    struct Limit {
        size_t measured=0,cap=0;
        double narrow=0.,seconds=0.;
    };
    Limit Offer()const{
        Limit r;
        for(const auto& item:byWidth){
            const auto v=At(item.first);if(!v.seconds)continue;
            if(!r.narrow){
                if(item.first>4||v.prepare<.35*v.seconds)return {};
                r.narrow=v.seconds;
            }
            // Stop increasing the width if a previous wider run slowed
            // down appreciably. Reuse a proven smaller width if possible.
            if(v.seconds>1.25*r.narrow){
                if(r.measured<=4)return {};
                r.cap=r.measured;break;
            }
            r.measured=item.first;
            r.seconds=std::max(r.seconds,v.seconds);
            r.cap=std::min(size_t(24),std::max(size_t(8),2*r.measured));
        }
        return r;
    }
};

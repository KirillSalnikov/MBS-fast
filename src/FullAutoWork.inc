// Included inside FullAutoAdaptive.inc. Scheduling forecasts only: never an
// accuracy criterion. Times are summed native worker seconds, not elapsed time.
struct WorkForecast {
    double seconds=0,packetSaving=0;
    double teamSaving=0,teamAfterPacket=0;
    double childSaving=0,childAfterPacket=0;
    size_t childJobs=0;
    bool childQuote=false;
    size_t teamJobs=0,teamPacketJobs=0,reusedDepthPairs=0;
    size_t jobs=0,measuredWidthJobs=0,packetRateJobs=0,coveredScrambles=0;
    bool profiled=true,packetRates=false;
    // Unknown work still prevents a whole-round time estimate. Retain
    // the lowest affected depth for changes confined to a lower level.
    int firstUnknown=INT_MAX;
    size_t unknownJobs=0;
    bool CoversBase(int depth)const{
        return profiled||(unknownJobs&&firstUnknown>depth);
    }
    WorkForecast Quote(bool useRates,bool matchTeam=false)const{
        WorkForecast out=*this;
        out.packetRates=useRates;
        if(useRates)out.seconds-=packetSaving;
        else out.packetRateJobs=0;
        out.teamSaving=!matchTeam?0.:useRates?teamAfterPacket:teamSaving;
        out.teamJobs=!matchTeam?0:useRates?teamPacketJobs:teamJobs;
        out.childSaving=!matchTeam?0.:useRates?childAfterPacket:childSaving;
        if(!matchTeam)out.childJobs=0;
        out.seconds-=out.teamSaving+out.childSaving;
        return out;
    }
};
#include "FullAutoColumnRates.inc"
class AdditionalWork {
    Engine& e;std::array<unsigned,8> seeds;bool ignoreCoverage,productionOnly,uniformPhi;
    // Repeated physical commands at two packet widths can bound the GPU
    // cost of intermediate widths without multiplying packing by every theta.
    struct CountTimings {
        int threads=0;
        size_t narrow=0,wide=0;
        unsigned narrowSeeds=0,wideSeeds=0;
        double maxDiffraction=0;
        void Observe(const Job& j,unsigned seedBit){
            if(!threads)threads=j.preparationThreads;
            if(threads!=j.preparationThreads)threads=-1;
            const size_t width=j.inputAngles.size();
            if(!narrow||width<narrow){narrow=width;narrowSeeds=0;}
            if(width>wide){wide=width;wideSeeds=0;}
            if(width==narrow)narrowSeeds|=seedBit;
            if(width==wide)wideSeeds|=seedBit;
            maxDiffraction=std::max(maxDiffraction,j.diffractionSeconds);
        }
        double Diffraction(size_t rows,double linearPerRow)const{
            const unsigned common=narrowSeeds&wideSeeds;
            if(threads<=0||rows<=narrow||rows>wide||!(common&(common-1)))return rows*linearPerRow;
            // Cover the costliest observed packet, with headroom. Keep the
            // forecast monotone at both edges and never extrapolate a saving.
            return std::min(rows*linearPerRow,std::max(narrow*linearPerRow,1.15*maxDiffraction));
        }
    };
    // A worker's measured wall clock already includes simultaneous preparation
    // and diffraction. Price a wider packet at the slowest observed mean per
    // orientation, then scale only the non-waiting consumer time beyond the
    // widest supported width. Producers trace the same orientations once.
    // Do not mix placements or infer the throughput of a new cutoff profile.
    struct PacketRate {
        struct Sample {
            double orientations=0,seconds=0,waiting=0;
            unsigned seeds=0;
            void Add(double n,double t,double w,unsigned mask){
                orientations+=n;seconds+=t;waiting+=w;seeds|=mask;
            }
        };
        struct Fit {size_t width=0;double seconds=0,consumer=0;};
        std::map<int,std::map<size_t,Sample>> samples;
        mutable std::map<int,Fit> fits;
        void Observe(const Job& j,unsigned seed){
            if(j.count<64||!j.pipeline||j.pairedDepth||
               !(j.preparedWaitSeconds>=0.&&j.preparedWaitSeconds<=j.processingSeconds)||
               !std::isfinite(j.processingSeconds))return;
            samples[j.count][j.inputAngles.size()].Add(j.count,j.processingSeconds,j.preparedWaitSeconds,seed);
        }
        static bool Replicated(unsigned bits){
            for(int i=0;i<3&&bits;++i)bits&=bits-1;
            return bits!=0;
        }
        Fit Calibrate(int count)const{
            std::map<size_t,Sample> widths;
            for(const auto& group:samples){
                if(8LL*group.first<count||group.first>8LL*count)continue;
                for(const auto& w:group.second){
                    const auto& s=w.second;
                    widths[w.first].Add(s.orientations,s.seconds,s.waiting,s.seeds);
                }
            }
            Fit fit;
            for(const auto& w:widths){
                const auto& s=w.second;
                if(!Replicated(s.seeds))continue;
                fit.seconds=std::max(fit.seconds,s.seconds/s.orientations);
                if(w.first<12)continue;
                for(const auto& narrow:widths){
                    if(2*narrow.first>w.first)break;
                    const auto& small=narrow.second;
                    if(Replicated(s.seeds&small.seeds)&&small.waiting>=.5*small.seconds){
                        fit.width=w.first;
                        fit.consumer=(s.seconds-s.waiting)/s.orientations;
                        break;
                    }
                }
            }
            return fit;
        }
        double Cost(int count,size_t rows)const{
            if(count<64||rows>128||samples.empty())return 0.;
            auto found=fits.find(count);
            if(found==fits.end())found=fits.emplace(count,Calibrate(count)).first;
            const auto& fit=found->second;
            if(!fit.width||rows>4*fit.width||!(fit.consumer>0.))return 0.;
            return 1.15*count*(fit.seconds+std::max(0.,double(rows)/fit.width-1.)*fit.consumer);
        }
    };
    // A resumed job may have several times more producers than its original
    // placement. Estimate only the CPU term using the current team's native
    // traces. Require independent replication on all eight production seeds
    // near the requested count; a single lucky fast pilot cannot set the rate.
    struct ProducerTimings {
        struct Sample {
            double trace=0.,wall=0.,wait=0.,n=0.;
            size_t jobs=0;
        };
        bool smallerTeam=false;
        std::map<int,std::array<Sample,8>> counts;
        mutable std::map<int,double> estimates;
        void Observe(const Job& j,int threads,size_t seed){
            if(j.count<64||j.pairedDepth||!j.pipeline||j.preparationThreads<=0||
               j.inputAngles.size()>128||seed>=8||!(j.traceSeconds>0.)||
               !std::isfinite(j.traceSeconds)||!(j.processingSeconds>0.)||
               !std::isfinite(j.processingSeconds)||
               !(j.preparedWaitSeconds>=0.&&j.preparedWaitSeconds<=j.processingSeconds))return;
            if(j.preparationThreads<threads){smallerTeam=true;return;}
            if(j.preparationThreads!=threads)return;
            auto& s=counts[j.count][seed];
            s.trace+=j.traceSeconds;s.n+=j.count;++s.jobs;
            s.wall+=j.processingSeconds;s.wait+=j.preparedWaitSeconds;
        }
        double Estimate(int count)const{
            if(!smallerTeam||counts.empty()||count<64)return 0.;
            auto saved=estimates.find(count);if(saved!=estimates.end())return saved->second;
            std::array<Sample,8> seeds{};
            for(const auto& item:counts){
                if(2LL*item.first<count||item.first>2LL*count)continue;
                for(size_t i=0;i<8;++i){
                    const auto& a=item.second[i];auto& b=seeds[i];
                    b.jobs+=a.jobs;b.trace+=a.trace;b.n+=a.n;b.wall+=a.wall;b.wait+=a.wait;
                }
            }
            double rate=0.,wall=0.,wait=0.;
            for(const auto& s:seeds){
                if(s.jobs<2)return estimates.emplace(count,0.).first->second;
                rate=std::max(rate,s.trace/s.n);wall+=s.wall;wait+=s.wait;
            }
            return estimates.emplace(count,wait>=.4*wall?1.15*rate:0.).first->second;
        }
    };
    struct Profile {
        double trace=0,diffraction=0,setup=0,overlap=0;
        size_t observations=0;
        std::map<int,CountTimings> measuredPackets;
        PacketRate rate;
        // Keep suffix timings out of the original zero-offset forecaster.
        // Only a second half of an exact doubled prefix can use this table.
        PacketRate secondHalf;
        ProducerTimings team;
    };
    // Keep native timing recipes separate from physical cache identities.
    // Corrected parents are assembled; their actual workers have child hashes.
    // role: 0 physical/off command, 1 balanced child, 2 off correction child.
    using Depth=std::tuple<int,int,int>;
    using Slot=std::array<uint64_t,5>; // N, offset, depth, paired depth, seed
    std::map<Depth,Profile> profiles;
    ColumnRates columnRates;
    struct Coverage {
        std::vector<const Job*> candidates;
        std::unique_ptr<double[]> angles;
        size_t size=0;bool indexed=false;
        std::unique_ptr<unsigned char[]> owner;
        const unsigned char* bits=nullptr;
    };
    struct CoverageBudget {size_t bytes=0,limit;explicit CoverageBudget(size_t maximum):limit(maximum){}};
    std::shared_ptr<CoverageBudget> coverageBudget;
    std::map<Slot,Coverage> coverage;
    // A long convex run can have thousands of identical, dense sampling
    // grids. Keep one exact coordinate dictionary and reuse byte-identical
    // masks across the eight seeds. No approximate grid lookup is permitted.
    std::unique_ptr<double[]> coverageCoordinates;
    size_t coordinateCount=0,lastCoordinate=0;
    size_t Coordinate(double angle){
        if(lastCoordinate<coordinateCount&&coverageCoordinates[lastCoordinate]==angle)return lastCoordinate;
        const auto first=coverageCoordinates.get();
        const auto p=std::lower_bound(first,first+coordinateCount,angle);
        lastCoordinate=p!=first+coordinateCount&&*p==angle?size_t(p-first):coordinateCount;
        return lastCoordinate;
    }
    bool GridCoverage(Coverage& value,Slot key,size_t available,size_t raw,bool fits){
        if(e.nonconvexGeometry||!e.config.useGpu||!e.incremental||key[0]<4096||
           key[0]!=uint64_t(e.orientationBlock)||value.candidates.empty())return false;
        const size_t count=coordinateCount?coordinateCount:e.theta.size();
        if(count<256||count>coverageBudget->limit/sizeof(double))return false;
        const size_t bytes=(count+7)/8;
        if((fits&&bytes>=raw*sizeof(double))||bytes>available)return false;
        if(!coordinateCount){
            if(count>(available-bytes)/sizeof(double)||!std::is_sorted(e.theta.begin(),e.theta.end())||
               std::adjacent_find(e.theta.begin(),e.theta.end())!=e.theta.end()||
               !std::all_of(e.theta.begin(),e.theta.end(),[](double x){return std::isfinite(x);}))return false;
            coverageCoordinates.reset(new double[count]);
            std::copy(e.theta.begin(),e.theta.end(),coverageCoordinates.get());
            coordinateCount=count;coverageBudget->bytes+=count*sizeof(double);
        }
        std::unique_ptr<unsigned char[]> bits(new unsigned char[bytes]());
        const double* first=coverageCoordinates.get();
        for(const auto* j:value.candidates){
            const double* at=first;
            for(double angle:j->inputAngles){
                if(at==first+count||*at!=angle){
                    at=std::lower_bound(at,first+count,angle);
                    if(at==first+count||*at!=angle)return false;
                }
                const size_t index=at++-first;
                bits[index/8]|=static_cast<unsigned char>(1u<<(index%8));
            }
        }
        // All slots in the map live until this forecaster is destroyed.
        // Point to the first seed only after comparing every bit.
        key[4]=seeds[0];
        const auto peer=coverage.find(key);
        if(peer!=coverage.end()&&peer->second.bits&&
           std::equal(bits.get(),bits.get()+bytes,peer->second.bits))value.bits=peer->second.bits;
        else{
            value.owner=std::move(bits);value.bits=value.owner.get();
            coverageBudget->bytes+=bytes;
        }
        std::vector<const Job*>().swap(value.candidates);
        return true;
    }
    struct RequestLess {
        bool operator()(const std::vector<Engine::WorkRequest>& a,const std::vector<Engine::WorkRequest>& b)const{
            for(size_t i=0;i<std::min(a.size(),b.size());++i){
                const auto x=std::tie(a[i].count,a[i].offset,a[i].depth,a[i].pairedDepth);
                const auto y=std::tie(b[i].count,b[i].offset,b[i].depth,b[i].pairedDepth);
                if(x!=y)return x<y;
                if(a[i].angles!=b[i].angles)return a[i].angles<b[i].angles;
            }return a.size()<b.size();
        }
    };
    // These keys are process-local. Avoid formatting every theta as text for
    // each candidate allocation; keep the original request/angle order.
    std::map<std::vector<Engine::WorkRequest>,WorkForecast,RequestLess> forecasts;
    struct LeadingCoverage {int count=0;bool stopped=false;};
    std::map<std::tuple<int,int,int,double>,LeadingCoverage> leadingCoverage;
    std::map<int,std::unique_ptr<AdditionalWork>> phiWork;
    // Per-role orientation intervals of the staged estimator. Index only
    // canonical angular rows backed by the same prefix on all eight seeds.
    // These are estimates of work, never evidence to authorize a cache hit.
    using NativeInterval=std::tuple<int,int,int>; // depth, count, role
    std::map<NativeInterval,std::vector<unsigned char>> childCoverage;
    bool forecastChildren=false;
    bool HasNativeGrid(int n,int depth,int role,const std::vector<double>& x){
        const NativeInterval key{depth,n,role};
        auto saved=childCoverage.find(key);
        if(saved==childCoverage.end()){
            if(e.theta.size()>coverageBudget->limit-coverageBudget->bytes)return false;
            const auto signature=Hash(e.ExecutionHash()+(role==1?" staged-fast-child-v1":
                role==2?" off-child-v1":" staged-balanced-child-v1"));
            std::vector<unsigned char> mask;
            for(size_t s=0;s<seeds.size();++s){
                bool any=false;
                for(const auto& item:e.SamplingCandidates(n,seeds[s],depth,0)){
                    const auto& j=*item.second;
                    if(j.paired||j.pairedDepth||j.phi!=e.phi||j.block!=e.kernel.block||
                       j.warp!=e.kernel.warp||j.pipeline!=e.kernel.pipeline||j.mirrored!=e.mirror||
                       j.hasControls!=e.controls||j.executionHash!=signature||j.inputAngles.empty()||
                       (j.folder!=e.root+"/jobs/c"+j.identity&&j.folder!=e.root+"/jobs/v"+j.identity))continue;
                    if(mask.empty())mask.resize(e.theta.size());
                    any=true;
                    auto at=e.theta.begin();
                    for(double theta:j.inputAngles){
                        // Most stored grids are sorted subsets. Consecutive
                        // directions need no additional binary search.
                        if(at==e.theta.end()||*at!=theta){
                            if(at!=e.theta.begin()&&theta<=*(at-1))at=e.theta.begin();
                            at=std::lower_bound(at,e.theta.end(),theta);
                        }
                        if(at!=e.theta.end()&&*at==theta){mask[at-e.theta.begin()]|=1u<<s;++at;}
                    }
                }
                if(!any){std::vector<unsigned char>().swap(mask);break;}
            }
            coverageBudget->bytes+=mask.size();
            saved=childCoverage.emplace(key,std::move(mask)).first;
        }
        const auto& m=saved->second;
        if(m.empty()||m.size()!=e.theta.size())return false;
        for(double theta:x){
            auto at=std::lower_bound(e.theta.begin(),e.theta.end(),theta);
            if(at==e.theta.end()||*at!=theta||m[at-e.theta.begin()]!=255)return false;
        }
        return true;
    }
    int NativePrefix(int n,int depth,int role,const std::vector<double>& x){
        if(HasNativeGrid(n,depth,role,x))return n;
        if(n>=128&&n%2==0&&HasNativeGrid(n/2,depth,role,x))return n/2;
        return n>=256&&n%4==0&&HasNativeGrid(n/4,depth,role,x)?n/4:0;
    }
    void NativeCost(WorkForecast& result,int count,int depth,int paired,size_t rows,int role,int offset,int reused=0)const{
        auto profile=profiles.find(Depth{depth,paired,role});
        // The off child runs the same physical command. Reuse its timings,
        // never its samples, for a small uncorrected production block.
        if(profile==profiles.end()&&role==0)profile=profiles.find(Depth{depth,paired,2});
        // With correction enabled the physical command and its unpruned
        // correction child trace the same rays. Prefer the role's own timings.
        if(profile==profiles.end()&&role==2&&e.balancedCorrection&&e.selectedCutoff=="off")
            profile=profiles.find(Depth{depth,paired,0});
        ++result.jobs;
        if(profile==profiles.end()){
            result.profiled=false;
            result.firstUnknown=std::min(result.firstUnknown,paired?std::min(depth,paired):depth);
            ++result.unknownJobs;
            return;
        }
        const auto& p=profile->second;const double trace=count*p.trace;
        const double linear=count*p.diffraction*rows;
        double diffraction=linear;
        const auto packet=p.measuredPackets.find(count);
        if(!offset&&packet!=p.measuredPackets.end())
            diffraction=packet->second.Diffraction(rows,count*p.diffraction);
        const double cost=p.setup+trace+diffraction-p.overlap*std::min(trace,diffraction);
        double packetCost=cost;
        if(!offset&&!paired&&!p.rate.samples.empty()){
            const double fitted=p.rate.Cost(count,rows);
            if(fitted>0.&&std::isfinite(cost)&&p.setup+fitted<cost){
                packetCost=p.setup+fitted;
                ++result.packetRateJobs;result.packetSaving+=cost-packetCost;
            }
        }
        double teamCost=cost,combined=packetCost;
        if(!offset&&!paired&&rows<=128&&p.team.smallerTeam){
            const double rate=p.team.Estimate(count);
            if(rate>0.&&rate<p.trace&&std::isfinite(cost)){
                const double cpu=count*std::max(.5*p.trace,rate);
                const double adjusted=p.setup+cpu+diffraction-p.overlap*std::min(cpu,diffraction);
                // The independent packet fit already includes CPU time.
                // Use the cheaper of the two, never two additive discounts.
                if(adjusted<cost){teamCost=adjusted;++result.teamJobs;result.teamSaving+=cost-adjusted;}
                if(adjusted<packetCost){combined=adjusted;++result.teamPacketJobs;result.teamAfterPacket+=packetCost-adjusted;}
            }
        }
        if(reused>0&&std::isfinite(cost)){
            // Keep at least half the cost even at complete coverage. This
            // also reserves time for small suffixes and separate prefixes.
            const double fraction=std::min(.50,.80*double(reused)/count);
            result.childSaving+=fraction*std::max(0.,teamCost-p.setup);
            result.childAfterPacket+=fraction*std::max(0.,combined-p.setup);
            ++result.childJobs;
        }
        if(diffraction<linear)++result.measuredWidthJobs;
        result.seconds+=cost;
    }
    void CorrectedCost(WorkForecast& result,int count,int depth,int paired,size_t rows,int offset,const std::vector<double>* x){
        const Engine::CutoffSampleCounts samples(count);
        const int m=e.CorrectionSamples(count);
        if(e.StagedCutoff()){
            // Charge both fast runs conservatively when the prefix is embedded.
            // The balanced difference disappears identically at equal counts;
            // there is then no balanced worker to supply a timing profile.
            // This changes only the quote used for fresh production.
            // Keep the worker count and each setup charge intact, including
            // both fast terms when the smaller term could be embedded.
            const auto price=[&](int n,int role){
                const int saved=x&&!offset&&!paired&&rows>=2&&rows<=128&&n>=64?
                    NativePrefix(n,depth,role,*x):0;
                NativeCost(result,n,depth,paired,rows,role,offset,saved);
            };
            price(count,1);price(m,1);price(samples.off,2);
            if(!samples.BalancedTermsCancel()){price(m,3);price(samples.off,3);}
            return;
        }
        // Conservatively charge all three legs, including B_m when a verified
        // embedded prefix could save it. No native pilot or filesystem scan
        // is allowed inside a metadata-only forecast. Legacy paired parents
        // used five legs; retain that estimate if paired balanced timings are
        // absent instead of silently treating their base work as free.
        for(int n:{count,m}){
            if(paired&&!profiles.count(Depth{depth,paired,1})){
                NativeCost(result,n,depth,0,rows,1,offset);NativeCost(result,n,paired,0,rows,1,offset);
            }else NativeCost(result,n,depth,paired,rows,1,offset);
        }
        NativeCost(result,m,depth,paired,rows,2,offset);
    }
    Slot Key(int n,int offset,int depth,int paired,unsigned seed)const{return {{uint64_t(n),uint64_t(offset),uint64_t(depth),uint64_t(paired),seed}};}
    // Many angular aliases refer to the same grid on successive rounds. A
    // concatenation may consume the entire index budget before a single
    // native suffix can be priced. Form their exact union on the requested
    // grid, using one temporary byte per direction. Never round a coordinate
    // onto the grid. A legacy/off-grid source falls back to the original path.
    bool CompactCoverage(Coverage& value,size_t available)const{
        const auto& grid=e.theta;
        if(grid.empty()||grid.size()>available)return false; // forecastChildren requires a sorted grid.
        std::unique_ptr<unsigned char[]> used(new unsigned char[grid.size()]());
        size_t count=0;
        for(const auto* j:value.candidates){
            auto at=grid.begin();
            for(double angle:j->inputAngles){
                if(at==grid.end()||*at!=angle){
                    at=std::lower_bound(at,grid.end(),angle);
                    if(at==grid.end()||*at!=angle)return false;
                }
                auto& hit=used[at-grid.begin()];
                count+=!hit;hit=1;++at;
            }
        }
        if(count>(available-grid.size())/sizeof(double))return false;
        value.angles.reset(new double[count]);
        for(size_t i=0;i<grid.size();++i)if(used[i])value.angles[value.size++]=grid[i];
        coverageBudget->bytes+=count*sizeof(double);value.indexed=true;
        std::vector<const Job*>().swap(value.candidates);
        return true;
    }
    bool Covered(int n,int offset,int depth,int paired,unsigned seed,double angle){
        if(ignoreCoverage)return false;
        const auto key=Key(n,offset,depth,paired,seed);auto found=coverage.find(key);
        if(found==coverage.end()){
            Coverage value;size_t rawAngles=0;bool fits=true;
            const size_t available=(coverageBudget->limit-coverageBudget->bytes)/sizeof(double);
            for(const auto& item:e.SamplingCandidates(n,seed,depth,offset)){
                const Job& job=*item.second;
                if(e.SameSampling(job,n,seed,depth,offset)&&(!paired||job.pairedDepth==paired)){
                    value.candidates.push_back(&job);
                    if(fits){if(job.inputAngles.size()>available-rawAngles)fits=false;else rawAngles+=job.inputAngles.size();}
                }
            }
            // Prebound the unmerged input, including duplicates, before any
            // angle allocation. A full budget retains the original exact
            // candidate lookup; neither case changes saved-work coverage.
            const bool compact=GridCoverage(value,key,coverageBudget->limit-coverageBudget->bytes,rawAngles,fits)||
                (forecastChildren&&(!fits||rawAngles>std::max(size_t(512),e.theta.size()/2))&&
                 CompactCoverage(value,coverageBudget->limit-coverageBudget->bytes));
            if(fits&&!compact&&rawAngles<=(coverageBudget->limit-coverageBudget->bytes)/sizeof(double)){
                if(rawAngles){
                    value.angles.reset(new double[rawAngles]);double* next=value.angles.get();
                    for(const Job* job:value.candidates)next=std::copy(job->inputAngles.begin(),job->inputAngles.end(),next);
                    std::sort(value.angles.get(),next);
                    value.size=std::unique(value.angles.get(),next)-value.angles.get();
                }
                coverageBudget->bytes+=rawAngles*sizeof(double);value.indexed=true;
                std::vector<const Job*>().swap(value.candidates);
            }
            found=coverage.emplace(key,std::move(value)).first;
        }
        if(found->second.bits){
            const auto idx=Coordinate(angle);
            return idx<coordinateCount&&(found->second.bits[idx/8]&(1u<<(idx%8)));
        }
        if(found->second.indexed)return found->second.size&&std::binary_search(found->second.angles.get(),found->second.angles.get()+found->second.size,angle);
        for(const Job* job:found->second.candidates)if(std::binary_search(job->inputAngles.begin(),job->inputAngles.end(),angle))return true;
        return false;
    }
    int LeadingCovered(const Engine::WorkRequest& r,int block){
        if(ignoreCoverage)return 0;
        int common=r.count-r.count%block;
        if(!common)return 0;
        for(double angle:r.angles){
            const auto key=std::make_tuple(block,r.depth,r.pairedDepth,angle);
            auto found=leadingCoverage.find(key);
            // Bounded accelerator only; falling back scans the same leaves.
            if(found==leadingCoverage.end()){
                // Charge a conservative map-node bound to the same pool as
                // angular coverage (also shared by phi-specific planners).
                if(leadingCoverage.size()>=32768||coverageBudget->limit-coverageBudget->bytes<128)return 0;
                bool complete=true;for(unsigned seed:seeds)complete=complete&&Covered(block,0,r.depth,r.pairedDepth,seed,angle);
                if(!complete||coverageBudget->limit-coverageBudget->bytes<128)return 0;
                LeadingCoverage initial;initial.count=block;
                found=leadingCoverage.emplace(key,initial).first;
                coverageBudget->bytes+=128;
            }
            auto& saved=found->second;
            while(!saved.stopped&&saved.count<common){
                bool complete=true;for(unsigned seed:seeds)complete=complete&&Covered(block,saved.count,r.depth,r.pairedDepth,seed,angle);
                if(complete)saved.count+=block;else saved.stopped=true;
            }
            common=std::min(common,saved.count);if(!common)break;
        }return common;
    }

public:
    AdditionalWork(Engine& engine,const unsigned* seedSet,bool ignoreSaved=false,bool productionProfilesOnly=false,bool uniform=false,size_t coverageLimit=8*1024*1024):e(engine),ignoreCoverage(ignoreSaved),productionOnly(productionProfilesOnly),uniformPhi(uniform),coverageBudget(new CoverageBudget(coverageLimit)){
        std::copy(seedSet,seedSet+8,seeds.begin());const auto recipe=e.ExecutionHash();
        const auto balancedRecipe=Hash(recipe+(e.StagedCutoff()?" staged-fast-child-v1":" balanced-child-v1")),offRecipe=Hash(recipe+" off-child-v1");
        const auto stagedBalancedRecipe=Hash(recipe+" staged-balanced-child-v1");
        const bool column=!ignoreSaved&&!uniform&&ColumnRates::Eligible(e)&&
            std::equal(seeds.begin(),seeds.end(),e.seeds.begin());
        const int columnTeam=column?ColumnRates::Team(e):0;
        const bool tracePacking=e.productivePadding&&(!e.controls||e.sharedMeans);
        const bool measureWidths=e.nonconvexGeometry&&e.config.useGpu&&e.coherent&&!e.go&&
            (!e.controls||tracePacking)&&e.gpus.size()==1;
        const bool matchTeam=measureWidths&&e.ShareCutoffSlices()&&e.local&&e.incremental&&
            e.angularCache&&e.QueueEnabled()&&!ignoreSaved&&!uniform&&e.extendCutoffChild&&
            e.seeds.size()==8&&std::equal(seeds.begin(),seeds.end(),e.seeds.begin());
        forecastChildren=matchTeam&&e.kernel.pipeline&&e.cutoffPolicy=="staged-trace"&&
            !e.phiCutoffPilot&&!e.finalAudit&&e.selectedCutoff=="off"&&!e.theta.empty()&&
            std::is_sorted(e.theta.begin(),e.theta.end());
        for(const auto& item:e.cache){const Job& j=item.second;
            if(productionProfilesOnly&&std::find(e.seeds.begin(),e.seeds.end(),j.seed)==e.seeds.end())continue;
            const int role=j.executionHash==recipe?0:j.executionHash==balancedRecipe?1:j.executionHash==offRecipe?2:j.executionHash==stagedBalancedRecipe?3:-1;
            if(j.assembled||j.paired||j.count<=0||j.inputAngles.empty()||role<0||j.phi!=e.phi
                ||j.block!=e.kernel.block||j.pipeline!=e.kernel.pipeline||j.warp!=e.kernel.warp||j.mirrored!=e.mirror||j.hasControls!=e.controls)continue;
            if(j.seconds<=0||!std::isfinite(j.seconds))continue;
            auto& p=profiles[{j.depth,j.pairedDepth,role}];
            if(column&&j.depth==e.target-4&&role){
                const auto seed=std::find(seeds.begin(),seeds.end(),j.seed);
                columnRates.Observe(j,role,e.workerThreads,columnTeam,seed-seeds.begin());
            }
            if(matchTeam&&(!j.offset||j.offset==j.count)){
                const auto seed=std::find(seeds.begin(),seeds.end(),j.seed);
                if(seed!=seeds.end())p.team.Observe(j,e.dispatchThreads,seed-seeds.begin());
            }
            // CPU/older logs can lack a split. Their measured total remains a
            // useful conservative trace profile, with no invented theta gain.
            if(j.traceSeconds+j.diffractionSeconds>0){p.trace+=j.traceSeconds/j.count;p.diffraction+=j.diffractionSeconds/j.count/j.inputAngles.size();
                const double overlap=j.OverlapFraction();p.overlap+=overlap;
                p.setup+=std::max(0.,j.seconds-(j.traceSeconds+j.diffractionSeconds-overlap*std::min(j.traceSeconds,j.diffractionSeconds)));}
            else p.trace+=j.seconds/j.count;
            // An earlier placement survives in the checkpoint. Its timings
            // remain in the base model but cannot calibrate widths for a
            // different fixed producer count (or disable them permanently).
            if(measureWidths&&(!j.offset||(tracePacking&&j.offset==j.count))&&(!e.dispatchThreads||j.preparationThreads==e.dispatchThreads)
                &&j.inputAngles.size()<=(tracePacking?256u:128u)&&j.preparationThreads>0&&j.processingSeconds>0
                &&j.diffractionSeconds>0&&std::isfinite(j.diffractionSeconds)){
                const auto seed=std::find(seeds.begin(),seeds.end(),j.seed);
                if(seed!=seeds.end()){
                    const unsigned bit=1u<<(seed-seeds.begin());
                    if(!j.offset)p.measuredPackets[j.count].Observe(j,bit);
                    if(tracePacking&&e.dispatchThreads>0&&e.local&&e.incremental&&e.angularCache&&e.QueueEnabled())
                        (j.offset?p.secondHalf:p.rate).Observe(j,bit);
                }
            }
            ++p.observations;
        }
        for(auto& item:profiles){auto& p=item.second;p.trace/=p.observations;p.diffraction/=p.observations;p.setup/=p.observations;p.overlap/=p.observations;}
    }
    size_t CoverageIndexBytes()const{return coverageBudget->bytes;}
    ColumnRates::Limit ColumnOffer()const{return columnRates.Offer();}
    size_t CoverageIndexLimit()const{return coverageBudget->limit;}
    // The first corrected level contains F_512 - F_64 + O_64. The
    // unpruned O leg can saturate at much smaller widths than the fast
    // trace. Stay within demonstrated widths at this exact depth and CPU
    // placement, with at least four common scrambles per observation.
    size_t CorrectionTraceWidth(int depth,size_t occupied)const{
        // A singleton would otherwise include a second, padding direction.
        if(!forecastChildren||!occupied||occupied>8)return 0;
        size_t limit=24;
        for(int role:{1,2}){
            const auto profile=profiles.find(Depth{depth,0,role});
            if(profile==profiles.end())return 0;
            const auto& table=profile->second.rate.samples;
            const auto found=table.find(role==1?512:64);
            if(found==table.end())return 0;
            PacketRate::Sample small;
            for(const auto& item:found->second){
                if(item.first<2||item.first>std::max(size_t(4),occupied))continue;
                const auto& s=item.second;
                if(PacketRate::Replicated(s.seeds)&&s.seconds>=1.)
                    small.Add(s.orientations,s.seconds,s.waiting,s.seeds);
            }
            if(!(small.seconds>0.)||small.waiting<.50*small.seconds)return 0;
            size_t measured=0;
            for(const auto& item:found->second){
                const auto& s=item.second;
                if(item.first<=occupied||item.first>48||s.seconds<1.||
                   !PacketRate::Replicated(s.seeds&small.seeds))continue;
                const double relative=s.seconds*small.orientations/(small.seconds*s.orientations);
                if(relative>=.70&&relative<=1.35&&s.waiting>=.08*s.seconds)
                    measured=std::max(measured,item.first);
            }
            limit=std::min(limit,measured);
        }
        return limit;
    }
    // A worker consuming W rows in P seconds spent P-wait on the consumer
    // side, including packet setup and transfer. Charge *all* that time per
    // row when projecting a larger width. Leave 20% of the producer interval
    // free. This model applies only to extra rows on an already paid trace.
    // Keep a full window and a doubled window's second half distinct. A
    // wider observation on the other window is usable only with matching
    // scrambles and comparable wall time per orientation.
    size_t SpareTraceWidth(int depth,int count,size_t occupied)const{
        if(occupied>64||count<512||count>e.orientationBlock)return 0;
        auto capacity=[&](int role,int n)->size_t{
            const auto found=profiles.find(Depth{depth,0,role});
            if(found==profiles.end())return 0;
            const auto& p=found->second;
            size_t limit=128;
            bool supported=false;
            using Widths=std::map<size_t,PacketRate::Sample>;
            const auto full=p.rate.samples.find(n),half=p.secondHalf.samples.find(n/2);
            const Widths* windows[]={full==p.rate.samples.end()?nullptr:&full->second,
                                    half==p.secondHalf.samples.end()?nullptr:&half->second};
            for(const auto* window:windows){
                if(!window)continue;
                PacketRate::Sample small;
                for(const auto& item:*window){
                    const auto& s=item.second;
                    if(item.first>=2&&item.first<=std::max(size_t(4),occupied)&&
                       PacketRate::Replicated(s.seeds)&&s.seconds>=1.)
                        small.Add(s.orientations,s.seconds,s.waiting,s.seeds);
                }
                if(!(small.seconds>0.))continue;
                if(small.waiting<.50*small.seconds)return 0;
                supported=true;
                const double reference=small.seconds/small.orientations;
                double best=0.,ceiling=128.;
                for(const auto* source:windows)if(source)for(const auto& item:*source){
                    const size_t width=item.first;
                    const auto& s=item.second;
                    if(width<2||width>128||!PacketRate::Replicated(s.seeds&small.seeds)||s.seconds<1.)continue;
                    const double wall=s.seconds/s.orientations;
                    if(source!=window&&(wall<.8*reference||wall>1.25*reference))continue;
                    const double consumer=(s.seconds-s.waiting)/s.orientations;
                    // A measured wider packet on the same window overrides
                    // an optimistic extrapolation from producer-bound runs.
                    if(source==window&&width>=32&&consumer>0.)
                        ceiling=std::min(ceiling,.80*width*std::min(wall,reference)/consumer);
                    if(!(consumer>0.)||s.waiting<.2*s.seconds)continue;
                    // A fixed 4x cap stalls at 20 rows when all prior
                    // packets held at most five rows. Only lift that cap
                    // after doubling the width on this very Sobol window
                    // left >=85% wait on four common scrambles. The same
                    // 20% headroom, all-leg cap and cost check still apply.
                    double cap=std::min(64.,4.*width);
                    if(width>=4&&s.waiting>=.85*s.seconds&&small.waiting>=.85*small.seconds){
                        for(const auto& other:*source){
                            if(2*other.first>width)break;
                            const auto& a=other.second;
                            if(other.first<2||a.seconds<1.||a.waiting<.85*a.seconds||
                               !PacketRate::Replicated(s.seeds&small.seeds&a.seeds))continue;
                            const double relative=wall*a.orientations/a.seconds;
                            if(relative>=.80&&relative<=1.25){
                                cap=std::min(width>=16?128.:64.,12.*width);
                                break;
                            }
                        }
                    }
                    best=std::max(best,std::min(cap,.80*width*std::min(wall,reference)/consumer));
                }
                limit=std::min(limit,size_t(std::min(ceiling,best)));
            }
            if(supported)return limit;
            // A new CPU placement may have seen only wider packets. A
            // replicated wider packet that still waited on the producer is
            // direct evidence for that width, even without a two-row pilot.
            // Don't infer anything if a narrow sample is already in flight.
            size_t measured=0;
            for(const auto* window:windows)if(window){
                for(const auto& item:*window){
                    const size_t width=item.first;
                    const auto& s=item.second;
                    if(width<2||width>64)continue;
                    if(width<=std::max(size_t(4),occupied))return 0;
                    if(!PacketRate::Replicated(s.seeds)||s.seconds<1.)continue;
                    if(s.waiting<.50*s.seconds)break;
                    measured=std::max(measured,width);
                }
            }
            if(measured)return measured;
            // Cold counts: require two different nearby counts from the
            // same placement, cutoff and kind of Sobol window. Four common
            // scrambles and comparable work/orientation are mandatory.
            // Only reuse a demonstrated width; no extrapolation in theta.
            for(const auto* rate:{&p.rate,&p.secondHalf}){
                const int target=rate==&p.rate?n:n/2;
                if(target<128||rate->samples.count(target))continue;
                const auto& table=rate->samples;
                for(auto lo=table.lower_bound(target/4);lo!=table.end()&&lo->first<=4LL*target;++lo){
                    for(auto hi=std::next(lo);hi!=table.end()&&hi->first<=4LL*target;++hi){
                        for(const auto& a:lo->second)for(const auto& b:hi->second){
                            const auto& x=a.second;const auto& y=b.second;
                            const size_t width=std::min(size_t(32),std::min(a.first,b.first));
                            if(width<=std::max(occupied,measured)||a.first>64||b.first>64||
                               !PacketRate::Replicated(x.seeds&y.seeds)||std::min(x.seconds,y.seconds)<1.||
                               x.waiting<.5*x.seconds||y.waiting<.5*y.seconds)continue;
                            const double relative=x.seconds*y.orientations/(y.seconds*x.orientations);
                            if(relative>=.80&&relative<=1.25)measured=width;
                        }
                    }
                }
            }
            return measured;
        };
        size_t width=capacity(1,count);
        const Engine::CutoffSampleCounts legs(count);
        if(!legs.BalancedTermsCancel())
            width=std::min(width,capacity(3,legs.correction));
        return width;
    }
    // After the CPU placement has changed we may already have a successful
    // wide suffix, but no narrow calibration on that placement. Stay strictly
    // inside an observed width on both pruned legs. This is a conservative
    // fallback, never a cross-device or cross-prefix extrapolation.
    size_t ObservedSuffixWidth(int depth,int count,size_t occupied)const{
        if(!occupied||occupied>32||count<2048||count>e.orientationBlock||
           count%16||!e.extendCutoffChild||!e.dispatchThreads)return 0;
        const auto f=profiles.find(Depth{depth,0,1}),b=profiles.find(Depth{depth,0,3});
        if(f==profiles.end()||b==profiles.end())return 0;
        const auto& fast=f->second.secondHalf.samples;
        const auto& balanced=b->second.secondHalf.samples;
        const auto x=fast.find(count/2),y=balanced.find(count/16);
        if(x==fast.end()||y==balanced.end())return 0;
        size_t ceiling=48,best=0;
        for(const auto* observations:{&x->second,&y->second}){
            for(const auto& item:*observations){
                const auto& s=item.second;
                if(item.first<2||s.seconds<1.||!PacketRate::Replicated(s.seeds))continue;
                if(item.first<=occupied&&s.waiting<.50*s.seconds)return 0;
                if(s.waiting<.15*s.seconds)ceiling=std::min(ceiling,item.first/2);
            }
        }
        for(const auto& item:x->second){
            const auto width=item.first;
            if(width<8||width>128||width*3/4<=occupied)continue;
            const auto match=y->second.find(width);
            if(match==y->second.end())continue;
            const auto& a=item.second;const auto& c=match->second;
            if(std::min(a.seconds,c.seconds)<1.||!PacketRate::Replicated(a.seeds&c.seeds)||
               a.waiting<.15*a.seconds||c.waiting<.15*c.seconds)continue;
            best=std::max(best,width*3/4);
        }
        return std::min(best,ceiling);
    }
    // Narrow packets can repeat for hours after changing producer counts.
    // Match a narrow fast + balanced pair near the requested length to a
    // wider pair on a shorter prefix. Use per-orientation time, not aggregate
    // wait, to rule out slower wide samples. The placement, kernel and depth
    // are already filtered when the tables are built.
    size_t PairedTraceWidth(int depth,int count,size_t occupied)const{
        if(occupied<2||occupied>6||count<4096||count>e.orientationBlock||
           (count&(count-1))||!e.extendCutoffChild||e.dispatchThreads<=0)return 0;
        const auto f=profiles.find(Depth{depth,0,1}),b=profiles.find(Depth{depth,0,3});
        if(f==profiles.end()||b==profiles.end())return 0;
        const auto& fast=f->second.secondHalf.samples;
        const auto& balanced=b->second.secondHalf.samples;
        const auto& full=b->second.rate.samples;
        using Sample=PacketRate::Sample;
        auto stable=[](const Sample& small,const Sample& wide){
            if(!(small.seconds>=1.)||!(wide.seconds>=1.)||
               small.waiting<.55*small.seconds||wide.waiting<.15*wide.seconds)return false;
            const double cost=wide.seconds*small.orientations/(small.seconds*wide.orientations);
            return cost>=.75&&cost<=1.25;
        };
        size_t ceiling=16,best=0;
        // A replicated observation of a busy consumer always wins, even
        // when a different window of the same length suggests headroom.
        for(const auto* role:{&fast,&balanced,&full}){
            const int target=role==&fast?count/2:count/16;
            for(auto q=role->lower_bound(target/4);q!=role->end()&&q->first<=target;++q)
                for(const auto& item:q->second){
                    const auto& x=item.second;
                    if(item.first<2||x.seconds<1.||!PacketRate::Replicated(x.seeds))continue;
                    if(item.first<=occupied&&x.waiting<.50*x.seconds)return 0;
                    if(x.waiting<.15*x.seconds)ceiling=std::min(ceiling,item.first/2);
                }
        }
        for(int near=count;near>=count/4;near/=2){
            const auto x=fast.find(near/2),y=balanced.find(near/16);
            if(x==fast.end()||y==balanced.end())continue;
            for(const auto& row:x->second){
                if(row.first<2||row.first>6)continue;
                const auto match=y->second.find(row.first);
                if(match==y->second.end())continue;
                const auto& fn=row.second;const auto& bn=match->second;
                const unsigned narrow=fn.seeds&bn.seeds;
                if(!PacketRate::Replicated(narrow))continue;
                for(int small=near/2;small>=std::max(1024,count/16);small/=2){
                    const auto fw=fast.find(small/2);
                    if(fw==fast.end())continue;
                    for(const auto* rate:{&balanced,&full}){
                        const auto bw=rate->find(small/16);
                        if(bw==rate->end())continue;
                        for(const auto& item:fw->second){
                            const auto w=item.first;
                            if(w<12||w>96)continue;
                            const auto m=bw->second.find(w);
                            if(m==bw->second.end()||!PacketRate::Replicated(narrow&item.second.seeds&m->second.seeds))continue;
                            if(stable(fn,item.second)&&stable(bn,m->second))best=std::max(best,2*w/3);
                        }
                    }
                }
            }
        }
        return std::min(best,ceiling);
    }
    // A long prefix may be the first job of that length even after many
    // cheaper observations on the same worker. Interpolate throughput only
    // within one Sobol window kind. The two counts must bracket or approach
    // the target and share at least four scrambles. The caller prices any
    // extension separately, after protecting the original row selection.
    size_t NearbyTraceWidth(int depth,int count,size_t occupied)const{
        if(occupied>64||count<512||count>e.orientationBlock)return 0;
        auto capacity=[&](int role,int n)->size_t{
            const auto found=profiles.find(Depth{depth,0,role});
            if(found==profiles.end())return 0;
            const auto& p=found->second;
            double best=0.,ceiling=48.;
            const auto space=[](size_t width,const PacketRate::Sample& s){
                return .8*width*s.seconds/std::max(1.e-9,s.seconds-s.waiting);
            };
            for(const auto* rate:{&p.rate,&p.secondHalf}){
                const int target=rate==&p.rate?n:n/2;
                if(target<128)continue;
                const auto& samples=rate->samples;
                const auto same=samples.find(target);
                if(same!=samples.end())for(const auto& item:same->second){
                    const auto& a=item.second;const size_t width=item.first;
                    if(width<2||a.seconds<1.||!PacketRate::Replicated(a.seeds))continue;
                    if(width<=std::max(size_t(4),occupied)&&a.waiting<.50*a.seconds)return 0;
                    if(width>=std::max(size_t(16),occupied))ceiling=std::min(ceiling,space(width,a));
                }
                const auto stop=samples.upper_bound(int(std::min(8LL*target,(long long)INT_MAX)));
                for(auto lo=samples.lower_bound(target/8);lo!=stop;++lo){
                    if(lo->first>2LL*target)break;
                    for(auto hi=std::next(lo);hi!=stop;++hi){
                        if(2LL*hi->first<target)continue;
                        for(const auto& a:lo->second)for(const auto& b:hi->second){
                            const auto& x=a.second;const auto& y=b.second;
                            const size_t narrow=std::min(a.first,b.first),wide=std::max(a.first,b.first);
                            if(narrow<2||wide>128||std::min(x.seconds,y.seconds)<1.||
                               !PacketRate::Replicated(x.seeds&y.seeds)||
                               x.waiting<.5*x.seconds||y.waiting<.5*y.seconds)continue;
                            const double relative=x.seconds*y.orientations/(y.seconds*x.orientations);
                            if(relative<.80||relative>1.25)continue;
                            // Setup and transfers dominate at very small widths.
                            // Use the wider observation and retain 20% headroom.
                            const double room=a.first==b.first?std::min(space(wide,x),space(wide,y)):
                                              space(wide,a.first>b.first?x:y);
                            best=std::max(best,std::min({room,2.*wide,4.*narrow}));
                        }
                    }
                }
            }
            return size_t(std::min(ceiling,best));
        };
        size_t width=capacity(1,count);
        const Engine::CutoffSampleCounts legs(count);
        if(!legs.BalancedTermsCancel())width=std::min(width,capacity(3,legs.correction));
        return width;
    }
    // Production coverage, including projected and assembled sources.
    bool FreshTraceRow(int depth,int count,double theta){
        for(unsigned seed:seeds)if(Covered(count,0,depth,0,seed,theta))return false;
        return true;
    }
    size_t MissingTraceSeeds(int depth,int count,double theta){
        size_t missing=0;
        for(unsigned seed:seeds)missing+=!Covered(count,0,depth,0,seed,theta);
        return missing;
    }
    unsigned MissingTraceMask(int depth,int count,double theta){
        unsigned mask=0;
        for(size_t i=0;i<seeds.size();++i)
            if(!Covered(count,0,depth,0,seeds[i],theta))mask|=1u<<i;
        return mask;
    }
    // At restoration an individual child can already be durable while
    // the parent is not. Preserve that request's row set. The 64-sample
    // unpruned correction shared with the last completed count is not
    // evidence of progress on the next count.
    bool HasStartedTrace(int depth,int count,double theta,unsigned mask=255,
                         std::vector<const Job*>* sharedTails=nullptr,bool includeSubtractions=false)const{
        const auto parent=e.ExecutionHash();
        const Engine::CutoffSampleCounts legs(count),prior(count/2);
        auto started=[&](int size,const std::string& tag){
            const auto recipe=Hash(parent+tag);
            auto contains=[&](unsigned seed,int n,int offset){
                for(const auto& item:e.SamplingCandidates(n,seed,depth,offset)){
                    const Job& j=*item.second;
                    if(j.executionHash==recipe&&!j.paired&&!j.pairedDepth&&j.phi==e.phi&&
                       j.block==e.kernel.block&&j.warp==e.kernel.warp&&j.pipeline==e.kernel.pipeline&&
                       j.mirrored==e.mirror&&j.hasControls==e.controls&&
                       std::binary_search(j.inputAngles.begin(),j.inputAngles.end(),theta)){
                        // Outside restoration, a completed native F suffix
                        // can cover the entire enlarged grid. The caller
                        // requires identical sources for *every* row and
                        // RestoreCutoffSlice still verifies each command.
                        if(sharedTails&&size==count&&n==size/2&&offset==n&&
                           e.ShareCutoffSlices()&&e.IsCutoffSlice(j)){
                            sharedTails->push_back(&j);continue;
                        }
                        return true;
                    }
                }
                return false;
            };
            for(size_t i=0;i<seeds.size();++i){
                if(!(mask&(1u<<i)))continue;
                const unsigned seed=seeds[i];
                if(contains(seed,size,0)||contains(seed,size/2,size/2))return true;
                // A saved [N/4,N/2) is also the tail of the previous
                // doubling. Protect an unfinished 4x growth without
                // treating that already assembled N/2 as new work.
                if(size>=256&&contains(seed,size/4,size/4)&&!contains(seed,size/2,0))return true;
            }
            return false;
        };
        // A 256 -> 1024 probe has no previous staged estimate. Both
        // subtractions and the off term belong to this new transaction.
        if(includeSubtractions&&(started(legs.correction," staged-fast-child-v1")||
            started(legs.off," staged-balanced-child-v1")||started(legs.off," off-child-v1")))return true;
        return started(count," staged-fast-child-v1")||
            (!legs.BalancedTermsCancel()&&started(legs.correction," staged-balanced-child-v1"))||
            ((count==512||legs.off>prior.off)&&started(legs.off," off-child-v1"));
    }
    // Only propose 2x rows backed by the complete previous production
    // estimate. If the main trace can use a cached first half, don't add
    // rows lacking that child. This is a conservative scheduling hint.
    // CutoffWindowSource still verifies the command, coefficients and
    // provenance before any actual reuse.
    bool HasBasePrefix(int depth,int count,double theta,bool checkFast){
        const auto recipe=checkFast?Hash(e.ExecutionHash()+" staged-fast-child-v1"):std::string();
        for(unsigned seed:seeds){
            if(!Covered(count,0,depth,0,seed,theta))return false;
            if(!checkFast)continue;
            bool found=false;
            for(const auto& item:e.SamplingCandidates(count,seed,depth,0)){
                const Job& j=*item.second;
                if(j.executionHash==recipe&&!j.paired&&!j.pairedDepth&&j.phi==e.phi&&
                   j.block==e.kernel.block&&j.warp==e.kernel.warp&&j.pipeline==e.kernel.pipeline&&
                   j.mirrored==e.mirror&&j.hasControls==e.controls&&
                   std::binary_search(j.inputAngles.begin(),j.inputAngles.end(),theta)&&
                   (j.folder==e.root+"/jobs/c"+j.identity||j.folder==e.root+"/jobs/v"+j.identity)){
                    found=true;break;
                }
            }
            if(!found)return false;
        }
        return true;
    }
    bool HasPacketRates()const{
        for(const auto& item:profiles)for(const auto& group:item.second.rate.samples)
            if(!group.second.empty()&&group.second.rbegin()->first>=12)return true;
        // Phi-specific planners are created during the original quote.
        for(const auto& work:phiWork)if(work.second&&work.second->HasPacketRates())return true;
        return false;
    }
    // Pricing guard only. A 2x step has three positive legs and two
    // subtractions. An extra direction must not turn a suffix into a
    // full trace or require an extra subtraction on any of the eight seeds.
    bool HasStagedSuffixInputs(int depth,int n,const std::vector<double>& x){
        if(!forecastChildren||n<4096||n>e.orientationBlock||(n&(n-1))||x.empty())return false;
        const Engine::CutoffSampleCounts next(n),prev(n/2);
        return HasNativeGrid(n/2,depth,1,x)&&HasNativeGrid(prev.correction,depth,3,x)&&
               HasNativeGrid(prev.off,depth,2,x)&&HasNativeGrid(next.correction,depth,1,x)&&
               HasNativeGrid(next.off,depth,3,x);
    }
    // Price only a doubling whose five required inputs are already present.
    // A long prefix is not a new full trace: repeat the actual second halves,
    // not the full counts or either cached subtraction. Require an observation
    // bracketing each end on all eight seeds for each positive leg separately.
    // This quote never replaces the initial round budget or ranks.
    double SuffixEnvelope(int depth,int n,size_t occupied,size_t width)const{
        if(!forecastChildren||n<4096||n>e.orientationBlock||(n&(n-1))||
           occupied<2||width<occupied+4||width>64)return 0.;
        const Engine::CutoffSampleCounts next(n),prev(n/2);
        double base=0.,wide=0.,overhead=0.,busyOff=0.;
        auto leg=[&](int role,int count,bool cached){
            const auto p=profiles.find(Depth{depth,0,role});
            if(p==profiles.end())return false;
            overhead+=p->second.setup;
            if(cached)return true;
            const auto& samples=p->second.secondHalf.samples;
            const auto at=samples.find(count);
            if(at==samples.end())return false;
            double narrowRate=0.,slowest=0.;
            bool busy=false;
            for(const auto& item:at->second){
                if(item.first>64)break;
                const auto& s=item.second;
                if(item.first<2||s.seeds!=255||!(s.seconds>0.)||!(s.orientations>0.))continue;
                const double time=count*s.seconds/s.orientations;
                // The short unpruned leg alone can be GPU-bound. Charge
                // its worst observed cost and bound its share separately.
                if(s.waiting<.15*s.seconds){
                    if(role!=2)return false;
                    busy=true;
                }
                if(item.first<=occupied){
                    if(role!=2&&s.waiting<.50*s.seconds)return false;
                    narrowRate=std::max(narrowRate,time);
                }
                slowest=std::max(slowest,time);
                if(item.first<width)continue;
                if(!narrowRate||time<.67*narrowRate)return false;
                // The short unpruned correction can saturate at a few
                // angles. Price its full worst-case time even if it is
                // slower than the narrow packet. The 15% leg cap and the
                // unchanged all-leg bound below must still hold.
                if(slowest>1.40*narrowRate){
                    if(role!=2||slowest>2.*narrowRate)return false;
                    busy=true;
                }
                if(busy)busyOff=slowest;
                base+=narrowRate;wide+=slowest;return true;
            }
            return false;
        };
        if(!leg(1,n/2,false)||!leg(3,prev.correction,false)||!leg(2,prev.off,next.off==prev.off)||
           !leg(1,next.correction,true)||!leg(3,next.off,true)||
           wide>1.20*base||busyOff>.15*wide)return 0.;
        return 1.20*seeds.size()*(wide+overhead);
    }
    // EvaluateUniformBudget skips a whole paired production group when
    // CompleteCachedPrefix succeeds for both depths. For a cached upper
    // and lower result the original jobs need not have run as a pair.
    // Use the same exact lookup via Covered's bounded index. Never remove
    // individual rows of a partially covered request: SharedStage still
    // runs the original pair in that case. Two rows can include padding.
    size_t RemoveCachedProductionPairs(std::vector<Engine::WorkRequest>& requests){
        if(ignoreCoverage||!e.config.useGpu||!e.local||!e.QueueEnabled()||
           !e.depthSharing||!e.angularCache||(e.controls&&!e.sharedMeans)||
           !e.thetaPhi.empty()||e.go||!e.coherent)return 0;
        const auto before=requests.size();
        requests.erase(std::remove_if(requests.begin(),requests.end(),[&](const Engine::WorkRequest& r){
            if(!r.pairedDepth||r.offset||r.count<=0||r.angles.size()<=2)return false;
            for(unsigned seed:seeds)for(double q:r.angles)
                if(!Covered(r.count,0,r.depth,0,seed,q)||
                   !Covered(r.count,0,r.pairedDepth,0,seed,q))return false;
            return true;
        }),requests.end());
        return before-requests.size();
    }
    int CompletePrefix(int maximum,int depth,int paired,double angle){
        if(!uniformPhi&&!e.thetaPhi.empty()){
            const auto at=std::lower_bound(e.theta.begin(),e.theta.end(),angle);
            Require(at!=e.theta.end()&&*at==angle,"prefix coverage requires a requested theta");
            const int phi=e.PhiForTheta(at-e.theta.begin());PhiScope scope(e,phi);auto& work=phiWork[phi];
            if(!work){work.reset(new AdditionalWork(e,seeds.data(),ignoreCoverage,productionOnly,true));work->coverageBudget=coverageBudget;}
            return work->CompletePrefix(maximum,depth,paired,angle);
        }
        if(ignoreCoverage||!e.incremental||!e.angularCache||(e.controls&&!e.sharedMeans))return 0;
        const int block=e.orientationBlock;if(maximum<block)return 0;
        // Same exact coverage predicate as Forecast, including all eight seeds.
        // Unlike the optional accelerator, restoration must also work with a
        // full metadata budget. No payload reads, no completion from children.
        int complete=LeadingCovered({maximum,0,depth,paired,{angle}},block);
        for(int offset=complete;offset<=maximum-block;offset+=block){
            bool covered=true;for(unsigned seed:seeds)covered=covered&&Covered(block,offset,depth,paired,seed,angle);
            if(!covered)break;
            complete=offset+block;
        }
        int power=0;for(int n=1;n<=complete;){power=n;if(n>complete/2)break;n*=2;}return power;
    }
    WorkForecast Forecast(const std::vector<Engine::WorkRequest>& requests,bool packets=false,bool matchTeam=false){
        if(!uniformPhi&&!e.thetaPhi.empty()){
            WorkForecast total;total.packetRates=packets;const auto groups=PhiRequests(e,requests);
            for(const auto& group:groups){PhiScope scope(e,group.first);auto& work=phiWork[group.first];if(!work){work.reset(new AdditionalWork(e,seeds.data(),ignoreCoverage,productionOnly,true));work->coverageBudget=coverageBudget;}const auto part=work->Forecast(group.second,packets);
                total.firstUnknown=std::min(total.firstUnknown,part.firstUnknown);total.unknownJobs+=part.unknownJobs;
                total.seconds+=part.seconds;total.jobs+=part.jobs;total.measuredWidthJobs+=part.measuredWidthJobs;
                total.coveredScrambles+=part.coveredScrambles;
                total.packetRateJobs+=part.packetRateJobs;total.profiled=total.profiled&&part.profiled;}return total;
        }
        // Same requested rows, cache lookups and native legs in both quotes.
        // Store only the time delta, without copying the angular plan twice.
        const bool children=matchTeam&&forecastChildren;
        auto saved=forecasts.find(requests);
        if(saved!=forecasts.end()&&(!children||saved->second.childQuote))
            return saved->second.Quote(packets,matchTeam);
        WorkForecast result;result.childQuote=children;
        std::map<Slot,std::vector<double>> planned;
        auto covered=[&](const Engine::WorkRequest& r,unsigned seed,double angle){
            if(Covered(r.count,r.offset,r.depth,r.pairedDepth,seed,angle))return true;
            const auto it=planned.find(Key(r.count,r.offset,r.depth,r.pairedDepth,seed));
            return it!=planned.end()&&std::binary_search(it->second.begin(),it->second.end(),angle);
        };
        auto missingFor=[&](const Engine::WorkRequest& r,bool requireAny,size_t* unpadded){
            bool any=true;std::vector<double> missing;
            if(requireAny)for(unsigned seed:seeds){bool found=false;for(double q:r.angles)found=found||covered(r,seed,q);any=any&&found;}
            for(double q:r.angles){bool complete=true;for(unsigned seed:seeds)complete=complete&&covered(r,seed,q);if(!complete)missing.push_back(q);}
            if(requireAny&&!any)missing=r.angles;
            if(unpadded)*unpadded=missing.size();
            if(missing.size()==1&&r.angles.size()>1){missing.push_back(r.angles.front()==missing.front()?r.angles.back():r.angles.front());std::sort(missing.begin(),missing.end());}return missing;
        };
        auto remember=[&](int n,int offset,int depth,int paired,unsigned seed,const std::vector<double>& angles){
            auto& rows=planned[Key(n,offset,depth,paired,seed)];rows.insert(rows.end(),angles.begin(),angles.end());std::sort(rows.begin(),rows.end());rows.erase(std::unique(rows.begin(),rows.end()),rows.end());
        };
        auto leaf=[&](const Engine::WorkRequest& r){
            size_t unpadded=0;
            auto missing=missingFor(r,!e.QueueEnabled()&&!r.pairedDepth,&unpadded);if(missing.empty())return;
            // Prefetch skips complete scrambles of the merged leaf. A
            // singleton may acquire a different companion in PrefixPadding.
            // Leave it, and every partly missing scramble, at full price.
            const bool exactSeeds=!ignoreCoverage&&e.QueueEnabled()&&unpadded>=2&&
                unpadded<=128&&r.angles.size()<=size_t(e.maxTheta)&&
                e.CanUseSeedGrids(r.count,r.offset,r.depth,r.pairedDepth,seeds.data());
            for(unsigned seed:seeds){
                if(exactSeeds&&std::all_of(missing.begin(),missing.end(),
                    [&](double q){return covered(r,seed,q);})){
                    ++result.coveredScrambles;continue;
                }
                // DirectStage can reuse a completed native command for a seed
                // even when another seed of the batch was interrupted.
                bool exact=false;if(!ignoreCoverage&&!e.controls)for(const auto& item:e.SamplingCandidates(r.count,seed,r.depth,r.offset)){
                    const Job& j=*item.second;exact=exact||(!j.assembled&&j.pairedDepth==r.pairedDepth&&j.inputAngles==missing&&e.SameSampling(j,r.count,seed,r.depth,r.offset));}
                if(!exact){
                    const bool corrected=e.balancedCorrection&&r.count>=e.CutoffBlockMinimum()&&r.depth>=6
                        &&(e.DeepHollow()||e.phiCutoffPilot||std::find(e.seeds.begin(),e.seeds.end(),seed)!=e.seeds.end());
                    if(corrected)CorrectedCost(result,r.count,r.depth,r.pairedDepth,missing.size(),r.offset,result.childQuote?&missing:nullptr);
                    else NativeCost(result,r.count,r.depth,r.pairedDepth,missing.size(),0,r.offset);
                }
                // Prefetch prepares paired and standalone jobs separately;
                // LowerView becomes available only during the later Stage.
                if(!e.QueueEnabled()){
                    for(int depth:{r.depth,r.pairedDepth})if(depth)remember(r.count,r.offset,depth,0,seed,missing);
                    remember(r.count,r.offset,r.depth,r.pairedDepth,seed,missing);
                }
            }
        };
        int maximum=0;for(const auto& r:requests)maximum=std::max(maximum,r.count);
        if(e.QueueEnabled()){
            const int block=e.incremental?e.orientationBlock:maximum;
            // A complete leading prefix contributes no new jobs or seconds.
            // Prove coverage for ALL eight seeds at the native block size;
            // then omit only those zero-cost leaves. Keep the remaining leaf
            // groups, padding rules and summation order exactly as before.
            int first=maximum;
            if(e.incremental){for(const auto& r:requests){const int covered=LeadingCovered(r,block);if(covered<r.count)first=std::min(first,covered);}}
            else first=0;
            for(int offset=first;offset<maximum;offset+=block){std::map<std::string,Engine::WorkRequest> leaves;
                // Retain lexical leaf ordering: it fixes floating-point cost
                // accumulation order. All three fields are exact integers.
                for(const auto& r:requests)if(offset<r.count){const int n=std::min(block,r.count-offset);const auto key=std::to_string(n)+" "+std::to_string(r.depth)+" "+std::to_string(r.pairedDepth);
                    auto it=leaves.find(key);if(it==leaves.end())it=leaves.emplace(key,Engine::WorkRequest{n,offset,r.depth,r.pairedDepth,{}}).first;
                    it->second.angles.insert(it->second.angles.end(),r.angles.begin(),r.angles.end());}
                for(auto& item:leaves){auto& r=item.second;std::sort(r.angles.begin(),r.angles.end());r.angles.erase(std::unique(r.angles.begin(),r.angles.end()),r.angles.end());leaf(r);}}
        }else{
            for(const auto& request:requests){auto r=request;
                if(!r.pairedDepth&&e.angularCache){r.angles=missingFor(r,true,nullptr);if(r.angles.empty())continue;}
                // Without the angular cache only exact native/prefix commands
                // are reusable; decline decisions rather than assume row reuse.
                if(!e.angularCache){result.profiled=false;}
                const int block=e.incremental?e.orientationBlock:r.count;
                for(int offset=0;offset<r.count;offset+=block)leaf(Engine::WorkRequest{std::min(block,r.count-offset),offset,r.depth,r.pairedDepth,r.angles});
            }
        }
        if(saved==forecasts.end())forecasts.emplace(requests,result);
        else saved->second=result;
        return result.Quote(packets,matchTeam);
    }
};
bool ShareMiddleWindow(const Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids){
    if(!e.shareMiddleDepth||!e.reuseCutoffDepth||!e.depthVerified||!e.depthSharing||!e.angularCache||
       (e.controls&&!e.sharedMeans)||e.go||!e.coherent||depths.size()!=3)return false;
    return std::all_of(ids.begin(),ids.end(),[&](size_t id){return counts[1][id]==counts[2][id];});
}
std::vector<Engine::WorkRequest> BudgetRequests(const Engine& e,const std::vector<int>& depths,const Budgets& counts,const std::vector<size_t>& ids,bool uniform=false){
    std::vector<Engine::WorkRequest> requests;
    const bool shareMiddle=ShareMiddleWindow(e,depths,counts,ids);
    for(size_t l=0;l<depths.size();++l){std::map<int,std::vector<double>> groups;
        for(size_t id:ids)groups[counts[l][id]].push_back(e.theta[id]);
        for(auto& g:groups){auto& x=g.second;if(x.size()==1&&(uniform||e.thetaPhi.empty())){x.push_back(ids.size()>1?(e.theta[ids.front()]==x[0]?e.theta[ids.back()]:e.theta[ids.front()]):(e.theta.front()==x[0]?e.theta.back():e.theta.front()));std::sort(x.begin(),x.end());}
            // The top pair supplies the middle output. A separate base-depth
            // window is needed only where this count differs from the base budget.
            if(l==1&&shareMiddle){
                const bool sameBase=std::all_of(ids.begin(),ids.end(),[&](size_t id){
                    return counts[1][id]!=g.first||counts[0][id]==g.first;});
                if(!sameBase)requests.push_back({g.first,0,depths[0],0,x});
                continue;
            }
            requests.push_back(Engine::WorkRequest{g.first,0,depths[l],l&&e.depthSharing?depths[l-1]:0,x});
            if(l&&!e.depthSharing)requests.push_back(Engine::WorkRequest{g.first,0,depths[l-1],0,x});}}
    return requests;
}

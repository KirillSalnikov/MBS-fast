#include "PatchTransfer.h"
#include "BatchPlan.h"
#include "AzimuthOrbit.h"
// Compile this TU twice. Isolate all FEM types (including the CUDA kernels)
// and the inline mesh factory, whose layout depends on Mask::limit.
#ifdef MBS_WIDE_PATCH
#define eik eikWide
#define icePanels icePanelsWide
#endif
#include "multilevel.hpp"
#include "IceGeometry.h"

// Reuse the same quadrature, trace, panel diffraction and pair tables as the
// pinned FEM CLI. The fourth term is a paired depth audit and is not added
// to the published estimate. There is no independent subtraction of two means.
namespace eik {
struct MbsAccess {
    static const std::vector<Record>& rows(const Integrator& a) { return a.rows; }
    static std::vector<Record>& rows(Integrator& a) { return a.rows; }
    // Use the same incidence distribution and analytical pair tables.
    // Only the randomization and the prefix store are private to the pilot.
    // Restore both before a patch retry can snapshot this integrator.
    class PilotScope {
        Integrator& a;
        std::vector<Record> keep;
        Lattice original;
      public:
        explicit PilotScope(Integrator& v):a(v),keep(v.rows.size()),original(v.lattice){
            const auto& c=a.c;
            const auto seed=mbsprism::angularPilotSeed(c.seed);
            Lattice pilot(seed,2./(a.kH*sqrt(1.+c.diameter*c.diameter)),c.azimuths,
                          c.focus,c.mbsLattice,c.extendedLattice,c.domain,c.owen);
            a.lattice.seedOffset=seed;
            for(int k=0;k<shifts;++k)for(int j=0;j<3;++j)
                a.lattice.offset[k][j]=pilot.offset[k][j];
            keep.swap(a.rows);
        }
        ~PilotScope(){
            keep.swap(a.rows);
            a.lattice=std::move(original);
        }
        PilotScope(const PilotScope&)=delete;
        PilotScope& operator=(const PilotScope&)=delete;
    };
    static void enableBatches(Integrator& a) { a.adaptiveBatches=true; }
    static void enableColumnPackets(Integrator& a) { a.deepPacketLimit=mbsprism::columnPacketLimit; }
    static void setPlateLimits(Integrator& a,int id,const mbsprism::PlateLimits& counts){
        std::copy(counts.begin(),counts.end(),a.plateLimits[id]);
    }
    static void monitor(Integrator& a,const mbsprism::Model& m) { a.onIncidences=m.onIncidences; }
    static void enableBases(Integrator& a) { a.lattice.focusBase(a.kH*a.c.diameter); }
    static void enablePlate(Integrator& a) { a.lattice.focusPlateCone(); }
    static void fill(Integrator& a, int level, const std::vector<Counts>& target,bool joint=false) {
        for(;;){
            try {
                a.fill(level,target,joint);
                return;
            } catch(const BatchBudget&) {
                // A detector may have reduced part of the uncommitted interval.
                // Its local sums have unwound. Restart at the last committed
                // prefix of this level, never at the start of the entire tile.
                if(!a.shrinkBatch(level,a.levels[level].batch))throw;
            }
        }
    }
    static void join(Integrator& a,const std::vector<Counts>& target){
        fill(a,3,target,true);
    }
    static void batches(const Integrator& a,mbsprism::Timing& info){
        for(int k=0;k<4;k++){
            info.batches[k]=a.levels[k].batch;
            info.reductions[k]=a.reductions[k];
        }
    }
    static void restoreBatches(Integrator& a,const mbsprism::Timing& info){
        for(int k=0;k<4;k++)if(info.reductions[k]>0){
            a.levels[k].batch=std::min(a.levels[k].batch,info.batches[k]);
            a.reductions[k]=info.reductions[k];
        }
    }
    static double variation(const Integrator& a, int i, int level, const Precision& e) {
        return a.variation(a.rows.at(i),level,e);
    }
    static double termVariation(const Integrator& a,const Replicas& z,const Precision& e){
        return a.variationTerm(z,e);
    }
};
}
namespace mbsprism {
namespace {
std::string number(double v) {
    std::ostringstream s;
    s<<std::setprecision(17)<<v;
    return s.str();
}
bool checkProposals(bool allowed,const std::vector<double>& theta,const std::vector<double>& centers){
    if(!centers.empty() && centers.size()!=theta.size())
        throw std::invalid_argument("missing angular proposal");
    bool any=false;
    for(size_t i=0;i<centers.size();++i){
        const double center=centers[i];
        if(center==-1.)continue; // Preserve this detector's default law.
        if(!allowed || !(center>0. && center<180.) || theta[i]==0. || theta[i]==180.)
            throw std::invalid_argument("invalid proposal angle");
        any=true;
    }
    return any;
}
eik::Config configure(const Model& m, const std::vector<double>& theta) {
    if (!(m.im>=0. && m.im<=.0005)) throw std::invalid_argument("unsupported extinction index");
    if (m.extra<=m.depth || m.extra>512 || m.middle>m.depth || m.low>m.middle || m.low<1 ||
        theta.empty() || theta.size()>(m.meshControl||m.angleAuto?8192u:2048u))
        throw std::invalid_argument("invalid depth ladder or tile");
    eik::Mesh mesh=icePanels(m);
    const bool guide=m.beamAzimuth(theta);
    std::vector<std::string> flags{"mbs_prism_fem","--backend",m.cpu?"cpu":"cuda"};
    if(m.mesh())flags.insert(flags.end(),{"--particle-file","in-memory.mesh","--mesh-panels","whole",
                                          "--sampling",guide?"beams":"uniform"});
    else flags.insert(flags.end(),{"--caps","whole","--particle","1",number(m.H),number(m.D),
                                   "--sampling",theta.back()>=175.?"cone":"prism"});
    flags.insert(flags.end(),{
        "--ri",number(m.re),"0","--wavelength-um",number(m.lambda),"--trace-cutoff-jones",number(m.tau),
        "--depth",number(m.depth),"--precision",m.mixed?"mixed":"double",
        "--phi-points",number(m.phi),"--seed",number(m.seed),
        "--fullauto","--allocation","individual","--lattice","extended",
        "--rtol",number(m.target),"--max-orientations",number(m.cap),"--fast",
        "--low-depth",number(m.low),"--mid-depth",number(m.middle),
        "--coarse-flux",number(m.controlScreen()),"--coarse-aperture",number(m.controlScreen()),
        "--mid-flux",number(m.middleFlux()),"--mid-aperture",number(m.middleArea()),
        "--min-flux","0","--min-aperture","0"});
    if (m.bins) flags.insert(flags.end(), {"--pair-control",number(m.bins),"--pair-depth",number(m.pairDepth())});
    std::vector<char*> argv;
    for (auto& f: flags) argv.push_back(f.data());
    eik::Config c(int(flags.size()),argv.data(),m.mesh()?&mesh:nullptr);
    AzimuthOrbit::forKind(m.kind).check(c.domain);
    // Keep the prism distribution for the other angles and for the poles.
    // Beam-selected azimuths change neither the incidence rule nor the
    // analytic pair table.
    if(!m.mesh() && guide)c.beamFocus=true;
    c.apertureLast=m.apertureGuide()?m.apertureLast:-1.;
    if (c.beamFocus!=guide || c.prismFocus==m.mesh() || c.coneFocus!=(!m.mesh()&&theta.back()>=175.) ||
        c.mesh.present()!=m.mesh() || !c.three || c.wholeCaps==m.mesh() || !c.projected || c.automatic ||
        c.minFlux || c.minAperture || c.domain.mirror!=(m.kind!=0) || c.sizes.size()!=1)
        throw std::runtime_error("unexpected FEM sampling policy");
    // All transported levels use complex Fresnel amplitudes. The analytic
    // pair table is a lossless reference and has the same expectation in
    // both terms of its control variate.
    if(m.im>0. || m.mesh() || m.extra>m.depth+2)c.tirCycles=0;
    c.theta=theta;
    c.mbsFacetPower=m.facetPower;
    if(theta.back()>=m.sideStart()){
        if(!c.domain.mirror || std::abs(c.domain.gammaRange-pi/6.)>1.e-12 ||
           c.domain.cosineRange!=(m.kind==2?2.:1.) || c.planeFocus || c.prismFocus || c.coneFocus)
            throw std::logic_error("incompatible side incidence domain");
        c.sideStart=m.sideStart();
    }
    c.beamDepth=m.guideDepth();
    c.beamScreen=m.guideScreen();
    c.beamFirst=guide?m.beamFirst():181.;
    c.beamLast=m.beamLast();
    if(!m.proposalAngles.empty()){
        if(m.proposalAngles.size()!=theta.size() || m.angleGroups)
            throw std::invalid_argument("invalid angular proposal list");
        c.beamCenters=m.proposalAngles;
        if(checkProposals(m.canPreview(),theta,c.beamCenters))c.beamFocus=true;
    }else if(m.angleGroups && guide){
        c.beamCenters.reserve(theta.size());
        for(double angle:theta)c.beamCenters.push_back(m.guides(angle)?m.groupAzimuthCenter(angle):-1.);
    }
    c.restore=true;
    c.minRestored=128;
    return c;
}
class Engine final : public Transport {
    eik::Config c;
    const bool nativeGuide,allowGuide;
    eik::Shape shape;
    eik::Device d;
    eik::Buffer<eik::Shape> body;
    eik::Buffer<eik::Rim> rims;
    eik::Buffer<eik::Face> panels;
    eik::Buffer<eik::BulletLink> charts{d};
    eik::Transport stats{};
    eik::Times times{};
    std::unique_ptr<eik::Integrator> integrator;
    bool joint=false;
    long long joined=0;
    uint64_t previousPeak=0;
    int widenedAt=-1;
    bool recovering=false;
    // On devices with low FP64 throughput, factor the fixed part of
    // face-to-face projections once. Both formulas use double, including
    // the geometry tests on which the topology of the path depends.
    void cacheFaces(const Model& m,eik::Shape& sample) {
#ifdef __CUDACC__
        const int n=shape.count;
        if(d.cpu || !m.cacheFaces || !m.mixed || m.extra<=m.depth+2 ||
           (m.mesh() && !c.mesh.convex) || n<=0 || n>256) return;
        const size_t bytes=size_t(n)*n*sizeof(eik::BulletLink);
        if(d.reserved>=d.budget || bytes>(d.budget-d.reserved)/64) return;
        int id=0,ratio=0;
        CUDA_OK(cudaGetDevice(&id));
        CUDA_OK(cudaDeviceGetAttribute(&ratio,cudaDevAttrSingleToDoublePrecisionPerfRatio,id));
        if(ratio<16) return;
        auto face=[&](int i)->const eik::Face& {return m.mesh()?c.mesh.panels[i]:shape.f[i];};
        for(int i=0;i<n;++i) {
            const auto& g=face(i);
            if(eik::norm2(g.dualU)>1.e8 || eik::norm2(g.dualV)>1.e8) return;
        }
        std::vector<eik::BulletLink> table(n*n);
        for(int i=0;i<n;++i)
            for(int j=0;j<n;++j)
                table[i*n+j]=eik::BulletLink::make(face(i),face(j));
        charts.resize(table.size());
        charts.set(table.data());
        sample.convexCharts=charts.p;
#else
        (void)m;
        (void)sample;
#endif
    }
    void high(const std::vector<eik::Counts>& t,bool audit) {
        if(joint && audit){
            // Pair only equal prefixes. Differences left over from an earlier
            // unequal extension use the saved prefix in the regular path.
            auto target=t;
            const auto& rows=eik::MbsAccess::rows(*integrator);
            long long shared=0;
            for(size_t i=0;i<rows.size();++i){
                auto& n=target[i].restored;
                int first=rows[i].count(3);
                if(first!=rows[i].count(2))n=0;
                else if(n>first)shared+=8ll*(n-first);
            }
            if(shared>0){
                try {
                    eik::MbsAccess::join(*integrator,target);
                } catch(const eik::PatchOverflow&) {
                    // A join may have committed several smaller ranges.
                    for(size_t i=0;i<rows.size();++i)
                        shared-=8ll*std::max(0,target[i].restored-rows[i].count(3));
                    joined+=shared;
                    throw;
                }
                joined+=shared;
            }
        }
        eik::MbsAccess::fill(*integrator,2,t);
        if(audit)eik::MbsAccess::fill(*integrator,3,t);
    }
  public:
    Engine(const Model& m,const std::vector<double>& x):
        c(configure(m,x)),nativeGuide(m.beamAzimuth(x)),allowGuide(m.canPreview()),
        shape(c.n,c.diameter,c.mu,c.wholeCaps),d(c.cpu),body(d,1),
        rims(d,c.mesh.rims.size()),panels(d,c.mesh.panels.size()) {
        if(m.mesh()){
            panels.set(c.mesh.panels.data());
            if(!c.mesh.rims.empty())rims.set(c.mesh.rims.data());
            shape.attach(panels.p,int(c.mesh.panels.size()),c.mesh.req,rims.p);
        }
        // The CPU reference for the analytic pair integral is lossless.
        // Only the transported modes use the physical, absorbing material.
        eik::Shape sample=shape;
        sample.kappa=m.im;
        sample.apertureGuide=m.apertureGuide(x);
        sample.extinction=m.im*c.sizes.at(0)/sample.req;
        // One grazing incidence through a wide plate can produce millions
        // of exits. Even a batch of one requires more than the normal cap.
        // Device already limits us to 80 percent of free VRAM. Keep the
        // ordinary 2.73 GiB ceiling for non-plate runs and short ladders.
        const bool plateTail=!m.mesh() && m.extra>m.depth+2 && m.D>2.*m.H;
        if (!d.cpu) d.budget=std::min(d.budget,size_t(plateTail?10240:2800)<<20);
        if(!d.cpu && m.gpuBudgetMiB>0)
            d.budget=std::min(d.budget,size_t(m.gpuBudgetMiB)<<20);
        cacheFaces(m,sample);
        body.set(&sample);
        d.directExits=!d.cpu && m.mixed && m.extra>m.depth+2 && m.directExits;
        if(!d.cpu && m.extra>m.depth+2) d.reflectionWindow=m.reflectionWindow;
        d.fronts.enabled=!d.cpu && d.reflectionWindow>1 && m.predictFronts;
        d.parallelPole=!d.cpu && m.extra>m.depth+2 && m.parallelPole;
        d.batchGuides=!d.cpu && m.mixed && m.extra>m.depth+2 && m.batchGuides;
        d.usePhaseGroups=m.phaseGroups;
        if(m.fieldBlocks && c.projected && ((d.cpu && !c.prismFocus) ||
                                            (!d.cpu && m.mixed && c.azimuths==32))){
            // Every convex exit aperture is contained in the original face.
            // Orthogonal projection of a shadow cannot enlarge this radius.
            for(int i=0;i<shape.count;++i){
                const auto& f=m.mesh()?c.mesh.panels.at(i):shape.facet(i);
                eik::Mask mask;mask.fullFace(f,c.mesh.rims.data());
                for(int j=0;j<mask.n;++j){
                    const auto v=mask.v[j];
                    d.arcRadius=std::max(d.arcRadius,std::sqrt(eik::norm2(f.point(v.x,v.y))));
                }
            }
            d.arcRadius*=1.+1.e-9;
        }
        integrator.reset(new eik::Integrator(c,d,shape,body.p,stats,times,c.cpu?1:128));
        eik::MbsAccess::monitor(*integrator,m);
        // The lattice applies this only to the 180-degree proposal.
        // Both depth levels, the pilot and every prefix use the same law.
        if(m.basalPole())eik::MbsAccess::enableBases(*integrator);
        if(m.plateCone())eik::MbsAccess::enablePlate(*integrator);
        auto& levels=integrator->levels;
        levels[3].depth=m.extra;
        // Beyond order 29, an orbit-reduced walk can visit several orders
        // inside one launch. There is no single prefix in that case.
        joint=m.joint && (!m.mesh()||c.mesh.convex) && !c.cpu && (m.extra<30 || c.tirCycles==0);
        // Very deep unscreened trajectories have a much wider live front.
        // Reduce the incidence batch, never the number of trajectories.
        if (!c.cpu) {
            if(m.extra>m.depth+2)eik::MbsAccess::enableBatches(*integrator);
            for (int i=2;i<4;i++) {
                int n=levels[i].depth;
                int limit=n>=28?16:n>=24?32:n>=20?64:n>=16?128:256;
                if(m.tau==1.e-7) {
                    // The number of exits from a thin plate grows with
                    // diameter/thickness as well as with the path length.
                    // A fixed 128 incidence batch can exceed 2.8 GiB.
                    const double ratio=m.mesh()?1.:std::max(1.,m.D/m.H);
                    const int safe=int((plateTail?16777216.:12582912.)/(n*n*ratio));
                    limit=std::max(1,std::min(m.mesh()?64:128,safe));
                }
                levels[i].batch=std::min(levels[i].batch,limit);
            }
            Counts limits{};
            for(int j=0;j<4;++j)limits[j]=levels[j].batch;
            limits=incidentPlan(m,int(c.mesh.panels.size()),c.mesh.convex,x.back(),
                                unsigned(d.budget>>20),limits);
            for(int j=0;j<4;++j)levels[j].batch=limits[j];
            if(!m.mesh() && m.H>=m.D && limits[2]>512)
                eik::MbsAccess::enableColumnPackets(*integrator);
            for(int j=2;j<4;++j)
                eik::MbsAccess::setPlateLimits(*integrator,j,
                    plateLimits(m,unsigned(d.budget>>20),levels[j].depth,limits[j]));
        }
        if (levels[2].flux || levels[3].flux || levels[2].aperture || levels[3].aperture)
            throw std::runtime_error("the fine transports must be unscreened");
    }
#ifndef MBS_WIDE_PATCH
    // Integrator::extend appends prefixes only after every incidence batch
    // has succeeded. Discard its uncommitted sums and resume the same
    // quadrature from each last complete dyadic boundary.
    PatchTransfer snapshot(int order)const{
        PatchTransfer out;
        out.identity=eik::runIdentity(c);
        out.order=order;
        out.timing=timing();
        out.remaining=stats.remaining;
        const auto& rows=eik::MbsAccess::rows(*integrator);
        size_t count=0;
        for(const auto& row:rows)for(const auto& level:row.prefix)count+=level.size();
        out.prefixes.reserve(count);
        for(int i=0;i<int(rows.size());++i)for(int level=0;level<4;++level)
            for(const auto& item:rows[i].prefix[level]){
                out.prefixes.push_back({i,level,item.first,{}});
                auto& dest=out.prefixes.back().sums;
                for(int k=0;k<8;++k)for(int j=0;j<16;++j)
                    dest[k][j]=item.second[k].m[j];
            }
        return out;
    }
#else
    void resume(const PatchTransfer& state){
        if(state.order>=0 && state.identity!=eik::runIdentity(c))
            throw std::runtime_error("geometry or quadrature changed during facet recovery");
        auto& rows=eik::MbsAccess::rows(*integrator);
        for(const auto& p:state.prefixes){
            auto& dest=rows.at(p.angle).prefix[p.level][p.count];
            for(int k=0;k<8;++k)for(int j=0;j<16;++j)
                dest[k].m[j]=p.sums[k][j];
        }
        integrator->priorTraced=state.timing.traced;
        eik::MbsAccess::restoreBatches(*integrator,state.timing);
        times.transport=state.timing.transport;
        times.prepare=state.timing.preparation;
        times.diffraction=state.timing.diffraction;
        joined=state.timing.joined;
        d.interiorOrders=state.timing.interiorOrders;
        d.interiorReads=state.timing.interiorReads;
        d.interiorGrows=state.timing.interiorGrows;
        d.poleTiles=state.timing.poleTiles;
        d.fronts.reused=state.timing.frontReuse;
        d.fronts.retries=state.timing.frontRetries;
        d.indexedGuides=state.timing.indexedGuides;
        d.splitFields=state.timing.splitFields;
        d.arcNodes=state.timing.arcNodes;
        d.arcTargets=state.timing.arcTargets;
        d.windowNodes=state.timing.windowNodes;
        d.windowTargets=state.timing.windowTargets;
        d.pivotNodes=state.timing.pivotNodes;
        d.pivotTargets=state.timing.pivotTargets;
        d.phaseBase=state.timing.phaseBase;
        d.phaseEvaluated=state.timing.phaseEvaluated;
        d.phaseGroups=state.timing.phaseGroups;
        previousPeak=state.timing.peak;
        widenedAt=state.order;
        recovering=widenedAt>=0;
        stats.remaining=state.remaining;
    }
#endif
    void proposals(const std::vector<double>& centers)override{
        const bool any=checkProposals(allowGuide,c.theta,centers);
        for(const auto& row:eik::MbsAccess::rows(*integrator))
            for(int i=0;i<4;++i)
                if(row.count(i))throw std::logic_error("cannot change proposal after sampling");
        c.beamCenters=centers;
        c.beamFocus=nativeGuide || any;
    }
    void fill(const std::vector<Counts>& goals)override {
        if(goals.size()!=c.theta.size())throw std::invalid_argument("missing row targets");
        std::vector<eik::Counts> t;
        size_t k=0;
        for (auto& n: goals) {
            for(int j=0;j<4;++j)
                if(!eik::powerOfTwo(n[j]) || n[j]<128 || n[j]>c.maxSamples ||
                   n[j]<eik::MbsAccess::rows(*integrator)[k].count(j) || (j && n[j]>n[j-1]))
                    throw std::invalid_argument("invalid or decreasing prefix");
            t.push_back({n[0],n[2],n[1],n[3]});
            ++k;
        }
        recovering=false;
        for(int i=0;i<2;++i)eik::MbsAccess::fill(*integrator,i,t);
        high(t,true);
    }
    std::vector<AngularPilot> scout(int n,const std::vector<uint8_t>& active,int fine,
                                    ScoutClock* cost)override{
        if(active.size()!=c.theta.size() || n<128 || n>c.maxSamples || !eik::powerOfTwo(n) ||
           (fine && (fine<128 || fine>n || !eik::powerOfTwo(fine))))
            throw std::invalid_argument("invalid angular scout");
        eik::MbsAccess::PilotScope scope(*integrator);
        std::vector<eik::Counts> t;
        t.reserve(active.size());
        for(bool on:active){
            const int count=on?n:0;
            const int last=on && fine?fine:count;
            t.push_back({count,last,count,last});
        }
        if(cost)*cost={};
        for(int i=0;i<(fine?3:2);++i){
            const auto start=times;
            const auto before=integrator->traced;
            eik::MbsAccess::fill(*integrator,i,t);
            if(cost)cost->level[i]={times.transport-start.transport+times.prepare-start.prepare,
                                     times.diffraction-start.diffraction,integrator->traced-before};
        }
        const auto& rows=eik::MbsAccess::rows(*integrator);
        std::vector<AngularPilot> out(rows.size());
        for(size_t i=0;i<rows.size();++i)if(active[i]){
            const auto a=rows[i].term(0,n),b=rows[i].term(1,n);
            const auto unscreened=fine?rows[i].term(2,fine):eik::Replicas{};
            for(int k=0;k<8;++k)for(int j=0;j<16;++j){
                out[i].low[k][j]=a[k].m[j];
                out[i].middle[k][j]=b[k].m[j];
                out[i].fine[k][j]=unscreened[k].m[j];
            }
        }
        return out;
    }
    // With equal prefix lengths all cheap levels telescope out. No
    // screened fields are needed to measure the two unscreened means.
    void fillPilot(int count,bool audit)override{
        fillPilot(std::vector<int>(c.theta.size(),count),audit);
    }
    void fillPilot(const std::vector<int>& counts,bool audit)override{
        const auto& rows=eik::MbsAccess::rows(*integrator);
        if(counts.size()!=rows.size())throw std::invalid_argument("missing depth pilot targets");
        std::vector<eik::Counts> targets;
        targets.reserve(rows.size());
        for(size_t i=0;i<rows.size();++i){
            const auto& row=rows[i];
            const int count=counts[i];
            if(!eik::powerOfTwo(count)||count<128||count>c.maxSamples)
                throw std::invalid_argument("invalid depth pilot length");
            const bool paired=row.count(3)==(audit?row.count(2):0);
            // Independent pilots can reach the deeper step after the
            // primary one has finished. Resume only that missing suffix.
            const bool interruptedAudit=recovering && audit && !joint && row.count(3)<row.count(2);
            if(row.count(0)||row.count(1)||row.count(2)>count||(!paired&&!interruptedAudit))
                throw std::invalid_argument("invalid depth pilot prefix");
            targets.push_back({count,count,count,count});
        }
        // Already resolved rows retain both sums. The integrator traces
        // only the missing suffix for rows whose target has increased.
        recovering=false;
        high(targets,audit);
    }
    Row readPilot(int i,bool audit)const override{
        Row out;
        const auto& r=eik::MbsAccess::rows(*integrator).at(i);
        const int n=r.count(2);
        if(n<=0 || (audit && r.count(3)!=n))throw std::logic_error("incomplete depth pilot");
        out.counts={0,0,n,audit?n:0};
        const auto& a=r.prefix[2].at(n);
        const auto& b=r.prefix[audit?3:2].at(n);
        for(int k=0;k<8;++k)for(int j=0;j<16;++j){
            out.final[k][j]=a[k].m[j]/n;
            out.deeper[k][j]=b[k].m[j]/n;
        }
        return out;
    }
    Row read(int i,const AngularPrefix* spec)const override {
        const auto& rows=eik::MbsAccess::rows(*integrator);
        const auto& r=rows.at(i);
        Row out;
        eik::Replicas a{},adjusted[2]{};
        const int low=r.count(0),mid=r.count(1);
        const bool both=spec && (spec->directMiddle || spec->logicalMiddle);
        const int direct[]={spec?spec->direct:low,both?spec->directMiddle:mid};
        const int logical[]={spec?spec->logical:low,both?spec->logicalMiddle:mid};
        if(spec){
            if(direct[1]<r.count(2) || direct[0]<direct[1] || logical[0]<logical[1])
                throw std::logic_error("unpaired angular correction");
            for(int j=0;j<2;++j)
                if(logical[j]<direct[j] || logical[j]>c.maxSamples || direct[j]>r.count(j) ||
                   !eik::powerOfTwo(direct[j]) || !eik::powerOfTwo(logical[j]))
                    throw std::logic_error("inconsistent angular prefixes");
        }
        for(int l=0;l<4;++l) {
            out.counts[l]=r.count(l);
            const bool panel=spec && l<2;
            auto term=r.term(l,panel?direct[l]:0);
            if(panel){
                out.counts[l]=logical[l];
                if(logical[l]>direct[l]){
                    if(!(spec->left<i && i<spec->right && spec->weight>0. && spec->weight<1.))
                        throw std::logic_error("invalid angular control indices");
                    // term(1,n) subtracts the matching low prefix at n.
                    // Subtract before mixing detectors, within each shift.
                    const auto& left=rows.at(spec->left);
                    const auto& right=rows.at(spec->right);
                    const auto al=left.term(l,logical[l]),ar=right.term(l,logical[l]);
                    const auto bl=left.term(l,direct[l]),br=right.term(l,direct[l]);
                    for(int k=0;k<8;++k)
                        for(int j=0;j<16;++j)
                            term[k].m[j]+=(1.-spec->weight)*(al[k].m[j]-bl[k].m[j])+
                                         spec->weight*(ar[k].m[j]-br[k].m[j]);
                    // Correct the curvature of this zero-mean increment.
                    // The middle detector has only half the long prefix.
                    // Both endpoints must use exactly its two lengths.
                    // This is applied to individual shifts and terms, not
                    // to the final matrix, uncertainties, or ratios.
                    if(spec->pivot>=0 && spec->pivot!=i){
                        const double h=spec->pivotWeight, t=spec->weight;
                        if(!(spec->left<spec->pivot && spec->pivot<spec->right &&
                             h>=.325 && h<=.675))
                            throw std::logic_error("invalid angular midpoint");
                        const auto& center=rows.at(spec->pivot);
                        const int count=spec->pivotCount(l,center.count(l));
                        if(count>direct[l]){
                            const auto ac=center.term(l,count),bc=center.term(l,direct[l]);
                            const auto cl=left.term(l,count),cr=right.term(l,count);
                            const double f=t*(1.-t)/(h*(1.-h));
                            for(int k=0;k<8;++k)
                                for(int j=0;j<16;++j)
                                    term[k].m[j]+=f*((ac[k].m[j]-bc[k].m[j])-
                                                 (1.-h)*(cl[k].m[j]-bl[k].m[j])-
                                                     h*(cr[k].m[j]-br[k].m[j]));
                        }
                    }
                }
                adjusted[l]=term;
            }
            for (int k=0;k<8;++k)
                for(int j=0;j<16;++j) {
                    a[k].m[j]+=term[k].m[j];
                    if(l==2)out.final[k][j]=a[k].m[j];
                    if(l==3)out.deeper[k][j]=a[k].m[j];
                }
        }
        auto e=eik::estimate(a);
        for(int j=0;j<4;++j)
            out.variation[j]=spec && j<2 ?
                eik::MbsAccess::termVariation(*integrator,adjusted[j],e) :
                eik::MbsAccess::variation(*integrator,i,j,e);
        return out;
    }
    Timing timing()const override {
        Timing result{integrator->priorTraced+integrator->traced,times.transport,
                times.prepare,times.diffraction,std::max<uint64_t>(previousPeak,d.peak),joined,
                eik::Mask::limit,widenedAt};
        eik::MbsAccess::batches(*integrator,result);
        result.interiorOrders=d.interiorOrders;
        result.interiorReads=d.interiorReads;
        result.interiorGrows=d.interiorGrows;
        result.poleTiles=d.poleTiles;
        result.frontReuse=d.fronts.reused;
        result.frontRetries=d.fronts.retries;
        result.indexedGuides=d.indexedGuides;
        result.splitFields=d.splitFields;
        result.arcNodes=d.arcNodes;
        result.arcTargets=d.arcTargets;
        result.windowNodes=d.windowNodes;
        result.windowTargets=d.windowTargets;
        result.pivotNodes=d.pivotNodes;
        result.pivotTargets=d.pivotTargets;
        result.phaseBase=d.phaseBase;
        result.phaseEvaluated=d.phaseEvaluated;
        result.phaseGroups=d.phaseGroups;
        return result;
    }
    void save(const std::string& p,double elapsed)override {
        c.state=p;
        eik::saveState(c,eik::MbsAccess::rows(*integrator),
             std::vector<bool>(c.theta.size(),true),timing().traced,stats.remaining,elapsed);
    }
    void load(const std::string& p)override {
        c.state=p;
        std::vector<bool> a(c.theta.size(),true);
        std::vector<eik::Counts> target(c.theta.size());
        eik::readState(c,eik::MbsAccess::rows(*integrator),a,target,
                       integrator->priorTraced,integrator->priorLimit,integrator->priorMs);
    }
};
#ifndef MBS_WIDE_PATCH
class Adaptive final : public Transport {
    Model model;
    std::vector<double> angles;
    std::unique_ptr<Engine> compact;
    std::unique_ptr<Transport> wide;
    Transport& current()const{
        if(!compact && !wide)throw std::logic_error("failed facet recovery");
        return compact?*compact:*wide;
    }
    template<class Run> void advance(Run run){
        if(wide){run();return;}
        try {
            run();
            return;
        } catch(const eik::PatchOverflow& e) {
            // Only the compact walk throws this type. All other errors
            // (including CUDA, memory and pair-table errors) propagate.
            auto state=compact->snapshot(e.order);
            compact.reset(); // release the compact device buffers first
            wide=makeWide(model,angles,state);
            std::cerr<<"prism-fem: widened facet patches at order "<<e.order
                     <<" from "<<eik::Mask::limit<<" to "<<wide->timing().patchLimit
                     <<", retained "<<state.prefixes.size()<<" prefixes\n";
        }
        run();
    }
  public:
    Adaptive(const Model& m,const std::vector<double>& x):model(m),angles(x),compact(new Engine(m,x)){}
    void proposals(const std::vector<double>& centers)override{
        current().proposals(centers);
        model.proposalAngles=centers;
    }
    void fill(const std::vector<Counts>& t)override{advance([&]{current().fill(t);});}
    std::vector<AngularPilot> scout(int n,const std::vector<uint8_t>& active,int fine,
                                    ScoutClock* cost)override{
        std::vector<AngularPilot> out;
        advance([&]{out=current().scout(n,active,fine,cost);});
        return out;
    }
    void fillPilot(int n,bool a)override{advance([&]{current().fillPilot(n,a);});}
    void fillPilot(const std::vector<int>& n,bool a)override{advance([&]{current().fillPilot(n,a);});}
    Row read(int i,const AngularPrefix* spec)const override{return current().read(i,spec);}
    Row readPilot(int i,bool a)const override{return current().readPilot(i,a);}
    Timing timing()const override{return current().timing();}
    void save(const std::string& p,double elapsed)override{current().save(p,elapsed);}
    void load(const std::string& p)override{current().load(p);}
};
}
std::unique_ptr<Transport> make(const Model& m,const std::vector<double>& x) {
    return std::make_unique<Adaptive>(m,x);
}
#else
}
std::unique_ptr<Transport> makeWide(const Model& m,const std::vector<double>& x,
                                    const PatchTransfer& state){
    auto wide=std::make_unique<Engine>(m,x);
    wide->resume(state);
    return wide;
}
#endif
}

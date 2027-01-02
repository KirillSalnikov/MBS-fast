#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// The ABI contains physical quantities, not FEM device types. Only Transport.cu
// includes FEM. The controller can be compiled with an ordinary C++17 compiler.
namespace mbsprism {
using Cell = std::array<double,16>;
using Samples = std::array<Cell,8>;
using Counts = std::array<int,4>; // low, middle, high, paired depth test
// Eight independent pilot shifts. The shortlist uses Q0 + (Q1-Q0).
// Validation adds the unscreened difference Q2-Q1 at its own length.
struct AngularPilot {
    Samples low{}, middle{}, fine{};
};
// Costs of the angular probe only, in the same time units as Timing.
// Traces are shared among detectors and charged once per incidence.
struct ScoutClock {
    struct Step {
        double trace=0., field=0.;
        long long incidents=0;
    };
    std::array<Step,3> level{};
};
inline uint32_t angularPilotSeed(int seed) {
    // Both the production seed and the depth pilot use the low half.
    return uint32_t(seed)^0x80000000u;
}
// Each corrected term uses its own direct prefix and the increment
// of the same term at two nearby detectors in this tile. The middle
// term is already a matched difference, never an absolute field.
struct AngularPrefix {
    int direct=0,logical=0,left=0,right=0;
    double weight=0.;
    int directMiddle=0,logicalMiddle=0;
    // Optional third support for the paired, detector-local difference.
    // Negative when the interval is too short or far from uniform.
    int pivot=-1;
    double pivotWeight=0.;
    int pivotCount(int level,int available) const {
        return std::min((level?logicalMiddle:logical)/2,available);
    }
    bool shared() const { return logical>direct; }
    bool sharedMiddle() const { return logicalMiddle>directMiddle; }
};
constexpr double pi=3.1415926535897932384626433832795;
inline double opticalDepth(double im,double D,double lambda){return (4.*pi)*im*D/lambda;}
struct Model {
    double H, D, lambda, re, im, tau, target;
    int low, middle, depth, extra, phi, bins, seed, cap;
    bool mixed, cpu;
    bool joint=false;
    // 1 solid hexagon, 2 bullet, 4 droxtal, 0 convex file scaled to Dmax.
    int kind=1;
    std::string file={};
    int batchLimit=0;
    // Optional additional ceiling for embedding and reproducing a small GPU.
    // It can never override the free-memory guard or the per-model limit.
    int gpuBudgetMiB=0;
    // Number of consecutive interior orders per host read. Use one
    // for the original per-order traversal in comparison tests.
    int reflectionWindow=16;
    bool parallelPole=true;
    bool predictFronts=true;
    bool guideAzimuth=false;
    bool batchGuides=true;
    // Independent toggles for regression tests against the reference
    // projected-source builder and the face-to-face projection.
    bool directExits=true;
    bool cacheFaces=true;
    double apertureLast=172.;
    // Part of the sampling law. Set once for the physical job, even when a
    // later tile contains only directions outside the guided interval.
    bool resolvedControl=false;
    bool columnControl=false;
    // Convex files keep the original screen and analytic pair table.
    // Only the first estimate and its shared detector proposal grow together.
    bool meshControl=false;
    // Host-only notification. Indices count incidences across all replicas
    // within this extension. They never enter the estimator or a checkpoint.
    std::function<void(int,int,int,int,int,bool)> onIncidences{};
    bool angleGroups=false;
    bool angleAuto=false;
    bool facetPower=false;
    bool fieldBlocks=false;
    bool phaseGroups=false;
    // Alternate positive importance densities may be compared on the
    // private pilot. Explicitly pinned azimuth laws must never change.
    bool previewAzimuth=false;
    std::vector<double> proposalAngles{};
    bool canPreview() const {
        return angleAuto && previewAzimuth && !cpu && mixed && phi==32 &&
               low>=4 && extra>depth+2 && lambda>0.;
    }
    bool mesh() const { return kind!=1; }
    double azimuthScale() const { return kind==2 ? H : mesh() ? D : std::max(H,D); }
    bool largeClearIce() const {
        return lambda>0. && azimuthScale()>=200.*lambda &&
               re>=1.30 && re<=1.33 && opticalDepth(im,D,lambda)<.1;
    }
    // The side-incidence law and the tighter screens are specific to
    // built-in habits. Convex files retain their full incidence domain.
    bool largeFacetedIce() const { return kind!=0 && largeClearIce(); }
    int guideDepth() const {
        if(meshControl)return low;
        return columnControl ? 14 : resolvedControl ? 6 : 4;
    }
    // Keep the analytic pairs independent of the screened depth ladder.
    int pairDepth() const { return std::min(low,mesh()?2:6); }
    double controlScreen() const {
        return columnControl ? 1.e-4 : resolvedControl && mesh() ? 2.e-4 : 8.e-4;
    }
    double guideScreen() const { return columnControl ? 1.e-4 : 8.e-4; }
    double middleFlux() const { return columnControl ? 4.e-6 : 1.e-5; }
    double middleArea() const { return columnControl ? 8.e-6 : 2.e-5; }
    double beamFirst() const {
        if(!mesh())return D>=3.*H?6.:44.;
        if(kind==0)return largeClearIce()?6.:20.;
        if(largeFacetedIce())return kind==2?21.:20.;
        return kind==4?65.:50.;
    }
    double beamLast() const {
        if(!mesh())return D>=3.*H?174.:124.;
        if(kind==0)return largeClearIce()?172.:160.;
        if(kind==2)return sideStart()<=180.?179.:173.;
        return 175.;
    }
    bool guides(double theta) const { return theta>=beamFirst() && theta<=beamLast(); }
    // Anchor the azimuth proposal to the physical angle on the *full*
    // nominal grid. Active sets, tile size, and depth refinements must
    // never move the proposal assigned to one detector.
    double groupIntervals() const { return std::ceil(16.*pi*D/lambda); }
    int groupStep() const {
        if(!angleGroups)return 0;
        // Approximately 0.2 degrees, limited in units of the phase grid.
        return 8*int(std::max(2.,std::min(6.,std::round(groupIntervals()/7200.))));
    }
    int groupDivisor() const {
        if(!angleGroups)return 1;
        // Nearest dyadic number of intervals in 0.1 degrees. Keep one
        // extra octave of direct data when rounding a span upwards.
        const double intervals=std::max(1.,groupIntervals()/1800.);
        return 1<<int(std::clamp(std::round(std::log2(intervals)),3.,5.));
    }
    double groupIndex(double theta) const {
        return std::floor(std::round(theta*groupIntervals()/180.)/(groupStep()+1));
    }
    double groupAzimuthCenter(double theta) const {
        if(!angleGroups || !guides(theta))return theta;
        const int stride=groupStep();
        const double center=groupIndex(theta)*(stride+1)+stride/2;
        return std::clamp(180.*center/groupIntervals(),beamFirst(),beamLast());
    }
    // The azimuth law must not depend on the pilot outcome or on other
    // angles remaining in the current block.
    bool apertureGuide() const {
        return kind==2 && resolvedControl && largeClearIce() && tau==1.e-7 && beamAzimuth()
                && apertureLast>=beamFirst();
    }
    bool apertureGuide(const std::vector<double>& angles) const {
        return apertureGuide() && std::any_of(angles.begin(),angles.end(),
            [&](double t){return t>=beamFirst() && t<=apertureLast;});
    }
    // Keep a single proposal across the four levels, the pilot and every
    // adaptive prefix. Never change it when a tile shrinks or is retried.
    bool beamAzimuth() const {
        if(!guideAzimuth || cpu || !mixed || phi!=32 || low<4 || extra<=depth+2 || lambda<=0.)
            return false;
        if(mesh())return azimuthScale()>=80.*lambda;
        if(D>=3.*H)return D>=100.*lambda;
        return H>=D && H>=140.*lambda;
    }
    bool beamAzimuth(const std::vector<double>& angles) const {
        if(beamAzimuth())for(double theta:angles)if(guides(theta))return true;
        return false;
    }
    // The local n:n+2 comparison and the general mesh sampler keep
    // their previous quadratures. Only extended solid prisms use this.
    bool basalPole() const { return !mesh() && extra>depth+2; }
    bool plateCone() const {
        return basalPole() && H>0. && D>=3.*H && 6.283185307179586*D>=400.*lambda;
    }
    // The full job selects the incidence law once. A tile containing no
    // beam-guided detector still uses it in the same angular band.
    double sideStart() const {
        if(!resolvedControl || cpu || !mixed || phi!=32 || extra<=depth+2 ||
           !largeFacetedIce() || tau!=1.e-7)return 181.;
        return kind==4 ? 175. : kind==2 ? 173. : 181.;
    }
};
struct Row {
    Samples final{}, deeper{};
    Counts counts{};
    std::array<double,4> variation{};
};
struct Timing {
    long long traced;
    double transport, preparation, diffraction;
    uint64_t peak;
    long long joined=0;
    int patchLimit=16, widenedAt=-1;
    Counts batches{}, reductions{};
    long long interiorOrders=0, interiorReads=0, interiorGrows=0;
    long long poleTiles=0;
    long long frontReuse=0,frontRetries=0;
    long long indexedGuides=0,splitFields=0;
    long long arcNodes=0,arcTargets=0;
    long long windowNodes=0,windowTargets=0;
    long long pivotNodes=0,pivotTargets=0;
    long long phaseBase=0,phaseEvaluated=0,phaseGroups=0;
};
class Transport {
  public:
    virtual ~Transport() = default;
    virtual void fill(const std::vector<Counts>& target)=0;
    virtual Row read(int i,const AngularPrefix* spec=nullptr)const=0;
    // Frozen once any production direction has been integrated. Only the
    // importance distribution changes, never the detector coordinate.
    virtual void proposals(const std::vector<double>& centers)=0;
    virtual std::vector<AngularPilot> scout(int n,const std::vector<uint8_t>& active,int fine=0,
                                            ScoutClock* cost=nullptr)=0;
    virtual void fillPilot(int count,bool audit)=0;
    virtual void fillPilot(const std::vector<int>& counts,bool audit)=0;
    virtual Row readPilot(int i,bool audit)const=0;
    virtual Timing timing()const=0;
    virtual void save(const std::string& path, double elapsed)=0;
    virtual void load(const std::string& path)=0;
};
std::unique_ptr<Transport> make(const Model&,const std::vector<double>&);
}

#pragma once
#include <algorithm>
#include <array>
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
    // Host-only notification. Indices count incidences across all replicas
    // within this extension. They never enter the estimator or a checkpoint.
    std::function<void(int,int,int,int,int,bool)> onIncidences{};
    bool mesh() const { return kind!=1; }
    double azimuthScale() const { return kind==2 ? H : mesh() ? D : std::max(H,D); }
    bool largeClearIce() const {
        return lambda>0. && azimuthScale()>=200.*lambda &&
               re>=1.30 && re<=1.33 && opticalDepth(im,D,lambda)<.1;
    }
    // The control-depth ladder and side-incidence law are calibrated
    // only on the built-in habits. A convex file may change the detector
    // proposal, but retains its geometry, pair order and screening.
    bool largeFacetedIce() const { return kind!=0 && largeClearIce(); }
    int guideDepth() const { return columnControl ? 14 : resolvedControl ? 6 : 4; }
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
};
class Transport {
  public:
    virtual ~Transport() = default;
    virtual void fill(const std::vector<Counts>& target)=0;
    virtual Row read(int i)const=0;
    virtual void fillPilot(int count,bool audit)=0;
    virtual void fillPilot(const std::vector<int>& counts,bool audit)=0;
    virtual Row readPilot(int i,bool audit)const=0;
    virtual Timing timing()const=0;
    virtual void save(const std::string& path, double elapsed)=0;
    virtual void load(const std::string& path)=0;
};
std::unique_ptr<Transport> make(const Model&,const std::vector<double>&);
}

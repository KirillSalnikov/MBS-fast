#pragma once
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
    // Host-only notification. Indices count incidences across all replicas
    // within this extension. They never enter the estimator or a checkpoint.
    std::function<void(int,int,int,int,int,bool)> onIncidences{};
    bool mesh() const { return kind!=1; }
    double beamFirst() const {
        if(!mesh())return D>=3.*H?6.:44.;
        return kind==4?65.:kind==2?50.:20.;
    }
    double beamLast() const {
        if(!mesh())return D>=3.*H?174.:124.;
        return kind==0?160.:kind==2?173.:175.;
    }
    bool guides(double theta) const { return theta>=beamFirst() && theta<=beamLast(); }
    // Keep a single proposal across the four levels, the pilot and every
    // adaptive prefix. Never change it when a tile shrinks or is retried.
    bool beamAzimuth() const {
        if(!guideAzimuth || cpu || !mixed || phi!=32 || low<4 || extra<=depth+2 || lambda<=0.)
            return false;
        if(mesh())return (kind==2?H:D)>=80.*lambda;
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

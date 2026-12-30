#pragma once
#include <cstddef>
#include <functional>
#include <vector>

// The correction applies to the complete coherent Mueller sum at a fixed
// scattering angle. Neither the sequential ray trace nor any beam is pruned.
namespace PrismPairControl {
struct Pose {
    double alpha, beta, gamma;
    double weight; // Haar Jacobian/N, NOT normalized by the observed weights
};
struct Work {
    double kH, aspect, wavelength, refractiveIndex;
    int bins, phi, population, threads;
    bool cuda;
    Work(double h,double ratio,double wave,double real,int size,int angles,int count,int workers,bool gpu)
        : kH(h),aspect(ratio),wavelength(wave),refractiveIndex(real),
          bins(size),phi(angles),population(count),threads(workers),cuda(gpu) {}
};
struct Stats {
    std::size_t active=0, cached=0, residentBytes=0, gpuRows=0;
    double setup=0., evaluate=0.;
};
// Consecutive, disjoint orientation intervals, in local indices. The sink
// accepts a Mueller matrix already converted to the native azimuth cell
// basis. Distinct (phi,theta) cells may be filled concurrently.
using Sink=std::function<void(int,int,int,const double*)>;
Stats Apply(const Work&,const std::vector<Pose>&,const std::vector<int>& ends,
            const std::vector<double>& theta,const Sink&);
}

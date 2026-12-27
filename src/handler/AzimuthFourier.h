#pragma once

#include <vector>

struct PreparedOrientation;
class ScatteringRange;
class Arr2D;
class HandlerPO;
class Particle;
class Scattering;
class Light;

namespace AzimuthFourier {
// Maximum retained Jones order (including the two polarization shifts).
// The outgoing origin is the centre of the transverse bounding box.
int Add(const std::vector<PreparedOrientation> &poses, const ScatteringRange &grid,
        double wavelength, Arr2D &output);

struct GridStats {
    int maxNodes=0;
    unsigned long long cells=0, rows=0;
};

#ifdef USE_CUDA
// CUDA samples a periodic rule, independently of the CPU recurrences.
void AddGrid(const std::vector<PreparedOrientation>& poses, const HandlerPO& source,
             Particle *particle, Light *light, Scattering *scattering,
             unsigned long long cacheToken, Arr2D& output, GridStats& stats);
#endif
}

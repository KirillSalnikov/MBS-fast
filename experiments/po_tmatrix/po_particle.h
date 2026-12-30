#pragma once
#include "ArgPP.h"
#include "CliOptions.h"
#include "ConfiguredParticle.h"
#include "HandlerPO.h"
#include "Hexagonal.h"
#include <cstdlib>
#include <stdexcept>
#include <cstring>

namespace po_particle {
// An optional leading worker argument is deliberately outside the legacy
// numeric protocol. Old workers must fail closed instead of silently tracing
// the whole tree under a pruned cache key.
inline double takeTraceJones(int &argc, char **&argv) {
    if (argc < 2 || std::strcmp(argv[1], "--trace-cutoff-jones")) return 0.;
    char *end = nullptr;
    double v = argc < 3 ? 0. : std::strtod(argv[2], &end);
    if (!end || *end || !(v > 0. && v < 1.))
        throw std::invalid_argument("worker trace Jones threshold must be in (0,1)");
    argc -= 2;
    argv += 2;
    return v;
}

// The legacy protocol ends after the optional beam threshold at argv[first].
// Extended requests add --optics kappa samples followed by native geometry flags.
inline bool valid(int argc, char** argv, int first) {
    return argc == first || argc == first+1 ||
        (argc >= first+8 && !std::strcmp(argv[first+1], "--optics"));
}

// Exact index matching has zero scattering. Shadow and transmitted beams
// need not cancel numerically after tracing and clipping separate apertures.
inline bool matched(int argc, char** argv, int first) {
    return std::atof(argv[3]) == 1.0 &&
           (argc <= first + 1 || std::atof(argv[first + 2]) == 0.0);
}

inline std::unique_ptr<Particle> create(int argc, char** argv, int first) {
    const double n = std::atof(argv[3]);
    if (argc <= first+1)
        return std::unique_ptr<Particle>(new Hexagonal(::complex(n,0), std::atof(argv[2]), std::atof(argv[1])));
    ArgPP args;
    RegisterCliOptions(args);
    std::vector<const char*> native{argv[0]};
    for (int i=first+4; i<argc; ++i) native.push_back(argv[i]);
    args.Parse(static_cast<int>(native.size()), native.data());
    std::string summary;
    return CreateConfiguredParticle(args, ::complex(n,std::atof(argv[first+2])),
                                    std::atof(argv[4]),summary);
}

inline void absorption(HandlerPO& handler, int argc, char** argv, int first) {
    if (argc <= first+1) return;
    handler.SetAbsorptionAccounting(std::atof(argv[first+2]) != 0.);
    handler.SetAbsorptionPointCount(std::atoi(argv[first+3]));
}
} // namespace po_particle

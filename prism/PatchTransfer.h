#pragma once
#include "Transport.h"

// Only committed replica sums cross the two transport implementations.
// FEM geometry, scratch buffers and incomplete sums never cross this ABI.
namespace mbsprism {
struct PatchTransfer {
    struct Prefix {
        int angle, level, count;
        Samples sums;
    };
    std::vector<Prefix> prefixes;
    std::string identity;
    Timing timing{};
    long long remaining=0;
    int order=-1;
};
std::unique_ptr<Transport> makeWide(const Model&,const std::vector<double>&,
                                    const PatchTransfer&);
}

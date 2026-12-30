#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

// A scalar reflection / shadow control applied only to M11 can perturb
// cross-polarized power by more than the power itself in the forward lobe.
// Carry the same control along the identity Mueller matrix there. The small
// differences M11 - M22 and M33 - M44 then contain no scalar control noise.
// No coefficient is learned from a production realization.
namespace FullAutoPrismControls {
constexpr double forwardEnd = 25.0, transitionEnd = 45.0;
inline double ForwardWeight(double theta) {
    if (theta <= forwardEnd) return 1.;
    if (theta >= transitionEnd) return 0.;
    const double t = (transitionEnd-theta)/(transitionEnd-forwardEnd);
    return t*t*(3.-2.*t);
}
inline double Blend(double independent, double intensity, double w, unsigned element) {
    const bool diagonal = element == 5 || element == 10 || element == 15;
    return (1.-w)*independent + (diagonal ? w*intensity : 0.);
}

// Only the native, grid-independent schema carries validated row bounds.
// The header and table reader keep legacy and grid-dependent rows out of
// this vector. An incomplete vector cannot certify any subset of a packet.
inline double Refinement(double packet, const std::vector<double>& rows,
                         std::size_t count, std::size_t index) {
    if (rows.size()!=count || index>=count) return packet;
    const double r=rows[index];
    return std::isfinite(r) && r>=0 && r<=packet ? r : packet;
}

// Prefix blocks are joined with positive weights adding up to one. Keep
// the maximum of their certified errors at each angle. A signed cutoff
// correction has already added its absolute leg bounds before this step.
inline void IncludeBound(std::vector<double>& accumulated, std::size_t row,
                         const std::vector<double>& source, std::size_t count,
                         std::size_t index, double packet) {
    if (accumulated.empty()) return;
    if (source.size()!=count || index>=count || !std::isfinite(source[index]) ||
        source[index]<0 || source[index]>packet) {
        accumulated.clear();
        return;
    }
    double& dest=accumulated.at(row);
    dest=std::max(dest,source[index]);
}
} // namespace FullAutoPrismControls

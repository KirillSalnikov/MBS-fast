#pragma once
#include <array>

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
} // namespace FullAutoPrismControls

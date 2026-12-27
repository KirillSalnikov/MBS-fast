#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace AzimuthFourier {

// For two aperture points, the oscillatory part of a Mueller product
// has argument x <= k * transverse_diameter * sin(theta). Basis changes
// can shift its order by up to four. A P-point periodic rule keeps the
// harmonics at multiples of P, so bound the sum of *all* aliased terms.
// This is an absolute bound on the scalar kernel, not on relative errors
// at a polarization zero, the PO model, or floating point arithmetic.
inline int ProductNodes(double x, double tolerance)
{
    if (!(x>=0. && x<=200001.) || !(tolerance>0. && tolerance<1.))
        throw std::invalid_argument("Invalid azimuth support or kernel tolerance");
    if (x==0.) return 5;
    const auto adequate=[&](int p) {
        const double n=p-4.;
        if (n<=x) return false;
        // The contour bound B(n) on log|J_n(x)| is concave in n.
        // B'(n)=-acosh(n/x) gives a geometric majorant for the tail.
        const double alpha=std::acosh(n/x);
        const double bound=std::sqrt((n-x)*(n+x))-n*alpha;
        return 2.*std::exp(bound)<=tolerance*(-std::expm1(-p*alpha));
    };
    int lo=int(x)+4, hi=lo+8;
    while(!adequate(hi)) hi=lo+2*(hi-lo);
    while(hi-lo>1) {
        const int mid=lo+(hi-lo)/2;
        if(adequate(mid)) hi=mid;
        else lo=mid;
    }
    return hi;
}

} // namespace AzimuthFourier

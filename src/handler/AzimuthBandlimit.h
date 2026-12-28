#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace AzimuthFourier {

// For n > x, log |J_n(x)| is bounded by
// B(n,x) = sqrt(n*n-x*x) - n*acosh(n/x). dB/dx = sqrt(n*n-x*x)/x > 0
// and dB/dn = -acosh(n/x) < 0. Use the right end of each argument bin
// for a conservative order. The target includes headroom for two
// successive divisions by first-harmonic polynomials.
inline int HarmonicOrder(double x)
{
    if (x==0.) return 0;
    if (!(x>0. && x<=100001.))
        throw std::invalid_argument("Invalid Fourier azimuth radius");
    constexpr int bins=8, limit=1024;
    if (x<limit) {
        struct Table {
            std::array<unsigned short,limit*bins+1> n{};
            Table() {
                int m=1;
                for (size_t j=1;j<n.size();++j) {
                    const double r=double(j)/bins;
                    while (m<=r || std::sqrt((m-r)*(m+r))-m*std::acosh(m/r)>-53.) ++m;
                    n[j]=static_cast<unsigned short>(m);
                }
            }
        };
        static const Table orders;
        return orders.n[1+int(x*bins)];
    }
    int n=int(std::ceil(x+15.*std::cbrt(x+1.)+5.));
    while (std::sqrt((n-x)*(n+x))-n*std::acosh(n/x)>-53.) ++n;
    return n;
}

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

#pragma once
#include "PoVolumeTrace.h"
#include "po_simd.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace po_volume {
template <typename X> struct Vector {
    X x, y, z;
    X dot(const double *v) const { return x * v[0] + y * v[1] + z * v[2]; }
};

#ifdef PO_FRESNEL
inline double positive(double a) { return std::max(a, 0.); }
inline double root(double a) { return std::sqrt(a); }
#ifdef PO_DETECTOR_SIMD
inline __m512d positive(__m512d a) { return _mm512_max_pd(a, _mm512_setzero_pd()); }
inline __m512d root(__m512d a) { return _mm512_sqrt_pd(a); }
#endif
#endif

// Both output polarizations are transverse to s. Projection onto these
// axes implicitly includes the Maxwell projector I - s s^T.
template <typename X>
inline void collect(X *j, const Source &src, double n, const Vector<X> &s,
                    const Vector<X> &t, const Vector<X> &f, X re, X im) {
#ifdef PO_FRESNEL
    // Upward TE/TM spectrum of a finite, totally reflecting patch.
    // The tangential formula has no basis singularity at normal incidence.
    // a <= 0 emits no outward plane wave. See VOLUME_RU.md.
    const X a = positive(s.dot(src.normal)), b = root(n * n - 1. + a * a);
    const X w = a / (b + a), v = -w / (b + n * n * a);
    X off[4];
    for (int p = 0; p < 4; ++p)
        off[p] = v * ((n * n * b + a) * s.dot(src.electric.value[p]) +
                      (n * n - 1.) * s.dot(src.current.value[p]));
#else
    const X g = 1. / (n - s.dot(src.incoming.u));
    X E[4][3];
    for (int p = 0; p < 4; ++p)
        for (int k = 0; k < 3; ++k)
            E[p][k] = g * src.incoming.electric.value[p][k];
    if (src.pair) {
        const X r = 1. / (n - s.dot(src.reflected.u));
        for (int p = 0; p < 4; ++p)
            for (int k = 0; k < 3; ++k)
                E[p][k] += r * src.reflected.electric.value[p][k];
    }
#endif
    for (int row = 0; row < 2; ++row) {
        const auto &axis = row ? f : t;
        X value[4];
        for (int p = 0; p < 4; ++p) {
#ifdef PO_FRESNEL
            value[p] = w * (b * axis.dot(src.electric.value[p]) + axis.dot(src.current.value[p])) +
                       axis.dot(src.normal) * off[p];
#else
            value[p] = axis.x * E[p][0] + axis.y * E[p][1] + axis.z * E[p][2];
#endif
        }
        for (int p = 0; p < 4; p += 2) {
            j[4 * row + p] += re * value[p] - im * value[p + 1];
            j[4 * row + p + 1] += im * value[p] + re * value[p + 1];
        }
    }
}

inline void prepare(const Capture &cap, PreparedOrientation &o) {
    if (o.beams.size() != cap.exterior + cap.sources.size())
        throw std::runtime_error("Internal caps changed during preprocessing");
    for (size_t i = cap.exterior; i < o.beams.size(); ++i) {
        auto &b = o.beams[i];
        if (!b.edgeData.valid)
            throw std::runtime_error("Degenerate internal cap");
        // Only the aperture phase uses n*u. In the longitudinal
        // denominators and in the Fresnel tensor, u stays a unit vector.
        b.bdx *= cap.index;
        b.bdy *= cap.index;
        b.bdz *= cap.index;
    }
}

#ifdef PO_DETECTOR_SIMD
template <int N>
inline void accumulate(po_simd::Jones &a, const PreparedBeam &b, const po_simd::Directions &dir,
                       const po_simd::Wave &w, const Source &src, double n) {
    using namespace po_simd;
    const Phasor q = integral<N>(b, dir.d, w);
    const Phasor h = cis(w.k * (src.path - dir.d.dot(b.cenx, b.ceny, b.cenz)));
    collect<V>(a.j, src, n, {dir.d.x, dir.d.y, dir.d.z}, {dir.t.x, dir.t.y, dir.t.z},
               {dir.f.x, dir.f.y, dir.f.z}, q.re * h.re - q.im * h.im, q.re * h.im + q.im * h.re);
}
#endif
} // namespace po_volume

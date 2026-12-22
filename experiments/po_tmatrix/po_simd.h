#pragma once

// Eight independent observation directions for a single prepared orientation.
// Retain the scalar physical-optics limits and the original summation order.
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512VL__)
#define PO_DETECTOR_SIMD 1

#include "HandlerPO.h"
#include "HandlerPO_fast.h"

namespace po_simd {
using V = __m512d;
using Mask = __mmask8;

struct Wave {
    double k, k2, eps1, eps2;
    complex factor, inverse;
};

struct Vec3 {
    V x, y, z;
    inline V dot(double a, double b, double c) const { return x * a + y * b + z * c; }
};

struct Directions {
    Vec3 d, f, t;

    void set(int i, const Point3d &dir, const Point3d &axis) {
        d.x[i] = dir.x;
        d.y[i] = dir.y;
        d.z[i] = dir.z;
        f.x[i] = axis.x;
        f.y[i] = axis.y;
        f.z[i] = axis.z;
        double x, y, z;
        compute_transverse_basis_inline(axis.x, axis.y, axis.z, dir.x, dir.y, dir.z, x, y, z);
        t.x[i] = x;
        t.y[i] = y;
        t.z[i] = z;
    }
};

struct Phasor {
    V re, im;
};

inline Phasor cis(V phase) {
    alignas(64) double x[8], c[8], s[8];
    _mm512_store_pd(x, phase);
    fast_sincos_8x(x, s, c);
    return {_mm512_load_pd(c), _mm512_load_pd(s)};
}

// Do the uncommon stable sinc and polygon moment branches only in the
// affected lanes. The other seven directions need not repeat the edge sum.
__attribute__((noinline, cold)) inline void correct(const PreparedBeam &b, const Vec3 &d, const Wave &w,
                                                    Mask mask, Phasor &q) {
    const auto &e = b.edgeData;
    while (mask) {
        int i = __builtin_ctz(unsigned(mask));
        mask &= mask - 1;
        complex z = diffract_inline(e.x, e.y, e.nVertices, e.slope_yx, e.edge_valid_x, e.slope_xy,
                                    e.edge_valid_y, b.horAx, b.horAy, b.horAz, b.verAx, b.verAy,
                                    b.verAz, b.bdx, b.bdy, b.bdz, d.x[i], d.y[i], d.z[i], b.beam_area,
                                    w.k, w.k2, w.eps1, w.eps2, w.factor, w.inverse);
        q.re[i] = real(z);
        q.im[i] = imag(z);
    }
}

template <int N> inline Phasor integral(const PreparedBeam &b, const Vec3 &d, const Wave &w) {
    const auto &e = b.edgeData;
    const int count = N ? N : e.nVertices;
    const Vec3 diff = {b.bdx - d.x, b.bdy - d.y, b.bdz - d.z};
    const V a = diff.dot(b.horAx, b.horAy, b.horAz);
    const V c = diff.dot(b.verAx, b.verAy, b.verAz);
    const V ka = w.k * a, kc = w.k * c;
    const Mask useX = _mm512_cmp_pd_mask(_mm512_abs_pd(c), _mm512_abs_pd(a), _CMP_GT_OQ);
    const V base = _mm512_mask_blend_pd(useX, c, a);
    const V scale = _mm512_mask_blend_pd(useX, a, c);
    const V x0 = ka * e.x[0] + kc * e.y[0];
    const Phasor first = cis(x0);

    if (N == 2) {
        // Opposite edges have the same slope and opposite vertex phases.
        // Their imaginary parts cancel, leaving twice the cosine difference
        // times (1/d0 - 1/d1). Near poles reuse all four original edges.
        const V x1 = ka * e.x[1] + kc * e.y[1];
        const Phasor second = cis(x1);
        const V s0 =
            _mm512_mask_blend_pd(useX, _mm512_set1_pd(e.slope_xy[0]), _mm512_set1_pd(e.slope_yx[0]));
        const V s1 =
            _mm512_mask_blend_pd(useX, _mm512_set1_pd(e.slope_xy[1]), _mm512_set1_pd(e.slope_yx[1]));
        const V d0 = base + s0 * scale, d1 = base + s1 * scale;
        const Mask retry = _mm512_cmp_pd_mask(_mm512_max_pd(_mm512_abs_pd(x0), _mm512_abs_pd(x1)),
                                              _mm512_set1_pd(1e-3), _CMP_LE_OQ) |
                           _mm512_cmp_pd_mask(_mm512_min_pd(_mm512_abs_pd(d0), _mm512_abs_pd(d1)),
                                              _mm512_set1_pd(std::max(w.eps1, 1e-5)), _CMP_LE_OQ);
        const V val =
            _mm512_maskz_div_pd(Mask(~retry),
                                (second.re - first.re) * (d1 - d0) *
                                    _mm512_mask_blend_pd(useX, _mm512_set1_pd(-2.), _mm512_set1_pd(2.)),
                                d0 * d1 * scale);
        Phasor q = {real(w.factor) * val, imag(w.factor) * val};
        if (__builtin_expect(retry != 0, 0))
            correct(b, d, w, retry, q);
        return q;
    }
    Phasor current = first;
    V maxPhase = _mm512_abs_pd(x0);
    V sr = {}, si = {};
    Mask retry = 0;
    const V eps = _mm512_set1_pd(w.eps1);
    for (int j = 0; j < count; ++j) {
        Phasor next = first;
        if (j + 1 < count) {
            const V phase = ka * e.x[j + 1] + kc * e.y[j + 1];
            maxPhase = _mm512_max_pd(maxPhase, _mm512_abs_pd(phase));
            next = cis(phase);
        }
        // A lane near the X/Y boundary can select the opposite integration
        // axis from its neighbours. Invalid edges contribute exactly zero.
        const Mask valid =
            N ? 255 : (e.edge_valid_x[j] ? useX : 0) | (e.edge_valid_y[j] ? Mask(~useX) : 0);
        const V slope =
            _mm512_mask_blend_pd(useX, _mm512_set1_pd(N || e.edge_valid_y[j] ? e.slope_xy[j] : 0.),
                                 _mm512_set1_pd(N || e.edge_valid_x[j] ? e.slope_yx[j] : 0.));
        const V den = base + slope * scale;
        const Mask regular = _mm512_cmp_pd_mask(_mm512_abs_pd(den), eps, _CMP_GT_OQ);
        retry |= valid & ~regular;
        const V inv = _mm512_maskz_div_pd(valid & regular, _mm512_set1_pd(1.), den);
        sr += (next.re - current.re) * inv;
        si += (next.im - current.im) * inv;
        current = next;
    }
    retry |= _mm512_cmp_pd_mask(maxPhase, _mm512_set1_pd(1.e-3), _CMP_LE_OQ);
    const V norm = _mm512_maskz_div_pd(
        Mask(~retry), _mm512_mask_blend_pd(useX, _mm512_set1_pd(-1.), _mm512_set1_pd(1.)), scale);
    sr *= norm;
    si *= norm;
    Phasor q = {real(w.factor) * sr - imag(w.factor) * si, real(w.factor) * si + imag(w.factor) * sr};
    if (__builtin_expect(retry != 0, 0))
        correct(b, d, w, retry, q);
    return q;
}

// A parallelogram centered at the origin has conjugate vertex pairs.
// Test both the phase mismatch and slopes. Never use an uninitialized
// slope when one projection of an edge is too short.
inline int classify(const PreparedEdgeData &e, double k) {
    if (e.nVertices != 4)
        return 0;
    for (int j = 0; j < 4; ++j)
        if (!e.edge_valid_x[j] || !e.edge_valid_y[j])
            return 0;
    for (int j = 0; j < 2; ++j)
        if (k * (std::abs(e.x[j] + e.x[j + 2]) + std::abs(e.y[j] + e.y[j + 2])) > 2.e-12 ||
            std::abs(e.slope_yx[j] - e.slope_yx[j + 2]) > 1.e-12 ||
            std::abs(e.slope_xy[j] - e.slope_xy[j + 2]) > 1.e-12)
            return 4;
    return 2;
}

struct Jones {
    V j[8];

    template <int N = 0>
    inline void accumulate(const PreparedBeam &b, const Directions &dir, const Wave &w) {
        const Phasor q = integral<N>(b, dir.d, w);
        const Phasor center = cis(-w.k * dir.d.dot(b.cenx, b.ceny, b.cenz));
        const V re = q.re * center.re - q.im * center.im;
        const V im = q.re * center.im + q.im * center.re;
        const Vec3 &t = dir.t, &f = dir.f;
        const V r[4] = {
            (t.dot(b.pnxDTx, b.pnxDTy, b.pnxDTz) - f.dot(b.pNTx, b.pNTy, b.pNTz)) * 0.5,
            (t.dot(b.pnxDPx, b.pnxDPy, b.pnxDPz) - f.dot(b.pNPx, b.pNPy, b.pNPz)) * 0.5,
            (f.dot(b.pnxDTx, b.pnxDTy, b.pnxDTz) + t.dot(b.pNTx, b.pNTy, b.pNTz)) * 0.5,
            (f.dot(b.pnxDPx, b.pnxDPy, b.pnxDPz) + t.dot(b.pNPx, b.pNPy, b.pNPz)) * 0.5,
        };
        const double a[4] = {b.jp00r, b.jp00i, b.jp01r, b.jp01i};
        const double c[4] = {b.jp10r, b.jp10i, b.jp11r, b.jp11i};
        for (int v = 0; v < 4; v += 2)
            for (int p = 0; p < 4; p += 2) {
                const V x = r[v] * a[p] + r[v + 1] * c[p];
                const V y = r[v] * a[p + 1] + r[v + 1] * c[p + 1];
                j[2 * v + p] += re * x - im * y;
                j[2 * v + p + 1] += im * x + re * y;
            }
    }
};
} // namespace po_simd
#endif

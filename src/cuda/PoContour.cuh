#pragma once
// Shared by the prepared, coherent PO kernels and the Jones worker.
// The original vertices must remain intact for other kernels, notably
// incoherent PO and the reference legacy-sign branch.
namespace PoContour {
template <int Max>
inline void pack(const PreparedBeam &b, double coordinateScale, double scale2, GpuCompactBeam<Max> &out) {
    out.contour.paired = 0;
    // A centred parallelogram is the image of [-1,1]^2 under two
    // half-edge vectors. Its Fourier integral is the signed area times
    // sinc(k q.a) sinc(k q.b). Classify in double before packing to float.
    const auto &e = b.edgeData;
    if (e.nVertices == 4 && coordinateScale * (fabs(e.x[0] + e.x[2]) + fabs(e.y[0] + e.y[2]) + fabs(e.x[1] + e.x[3]) +
                                 fabs(e.y[1] + e.y[3])) <
                                2.e-10) {
        const double ax = .5 * (e.x[0] - e.x[1]), ay = .5 * (e.y[0] - e.y[1]);
        const double bx = .5 * (e.x[0] + e.x[1]), by = .5 * (e.y[0] + e.y[1]);
        const double signedArea = 4. * (ax * by - ay * bx);
        if (b.beam_area > 0. && fabs(fabs(signedArea) - b.beam_area) <= 1.e-8 * b.beam_area) {
            out.contour.paired = 1;
            out.contour.mx = coordinateScale * ax;
            out.contour.my = coordinateScale * ay;
            out.contour.mxx = coordinateScale * bx;
            out.contour.myy = coordinateScale * by;
            out.contour.mxy = signedArea * scale2;
        }
    }
    if (!out.contour.paired && e.nVertices >= 3) {
        // Shoelace moments in FP64 on the actual vertices packed for CUDA.
        // Match small_phase_polygon_factor_gpu's degenerate-area limit.
        double ar = 0., mx = 0., my = 0., xx = 0., yy = 0., xy = 0.;
        double xl = out.x[0], xh = xl, yl = out.y[0], yh = yl;
        for (int i = 0; i < e.nVertices; ++i) {
            const int j = i + 1 == e.nVertices ? 0 : i + 1;
            const double x = out.x[i], y = out.y[i], u = out.x[j], v = out.y[j], cr = x * v - u * y;
            ar += cr;
            mx += (x + u) * cr;
            my += (y + v) * cr;
            xx += (x * x + x * u + u * u) * cr;
            yy += (y * y + y * v + v * v) * cr;
            xy += ((2 * x + u) * y + (x + 2 * u) * v) * cr;
            xl = fmin(xl, x);
            xh = fmax(xh, x);
            yl = fmin(yl, y);
            yh = fmax(yh, y);
        }
        const double inv = fabs(ar) > ldexp((xh - xl) * (yh - yl), -40) ? 1. / ar : 0.;
        out.contour.mx = mx * inv / 3.;
        out.contour.my = my * inv / 3.;
        out.contour.mxx = xx * inv / 6.;
        out.contour.myy = yy * inv / 6.;
        out.contour.mxy = xy * inv / 6.; // Twice the mixed moment for the A*B term.
    }
}

// Reduce the high and low parts against the two words of pi/2 with
// separate FMAs. Only the small argument of the polynomial is rounded
// to one float. Retain the general reduction for out-of-range phases.
template <bool Bounded>
__device__ __forceinline__ void po_sincos(DsReal x, float *s, float *c) {
    using namespace MbsDS;
    if (!Bounded && !(fabsf(x.hi) <= 1048576.f && fabsf(x.lo) <= .0625f)) {
        MbsDS::sincos_float_loose(x, s, c);
        return;
    }
    const float p1 = 0x1.921fb60000000p+0f, p2 = -0x1.777a5c0000000p-25f;
    const float q = ::nearbyintf(mul_rn(add_rn(x.hi, x.lo), 0.63661977236758134308f));
    float d = fma_rn(-q, p1, x.hi);
    float t = fma_rn(-q, p2, x.lo);
    int quadrant = __float2int_rn(q);
    const float r = add_rn(d, t);
    float z = mul_rn(r, r);
    float ps = fma_rn(z, 1.0f / 362880.0f, -1.0f / 5040.0f);
    ps = fma_rn(z, ps, 1.0f / 120.0f);
    ps = fma_rn(z, ps, -1.0f / 6.0f);
    float sc = fma_rn(mul_rn(r, z), ps, r);
    float pc = fma_rn(z, -1.0f / 3628800.0f, 1.0f / 40320.0f);
    pc = fma_rn(z, pc, -1.0f / 720.0f);
    pc = fma_rn(z, pc, 1.0f / 24.0f);
    pc = fma_rn(z, pc, -0.5f);
    float cc = fma_rn(z, pc, 1.0f);
    const float ss = (quadrant & 1) ? cc : sc;
    const float cs = (quadrant & 1) ? sc : cc;
    *s = (quadrant & 2) ? -ss : ss;
    *c = ((quadrant + 1) & 2) ? -cs : cs;
}

template <bool Bounded>
__device__ __forceinline__ float aperture_sinc(DsReal x) {
    if (fabsf(x.hi) < 0.125f)
        return MbsDS::sinc_small(x.hi + x.lo);
    float sn, cs;
    po_sincos<Bounded>(x, &sn, &cs);
    return __fdividef(sn, x.hi + x.lo);
}

// Integrate along the entire edge. For |step| < 1/8 evaluate
// (exp(i*step)-1)/step by its Taylor expansion through degree five.
// This includes the limit at zero, even for an exactly repeated vertex.
__device__ __forceinline__ void add_edge(float cross, float step, float c, float s, float cn, float sn,
                                         float &sr, float &si) {
    if (fabsf(step) < .125f) {
        const float z = step * step;
        const float re = -step * cross * fmaf(z, fmaf(z, 1.f / 720, -1.f / 24), 0.5f);
        const float im = cross * fmaf(z, fmaf(z, 1.f / 120, -1.f / 6), 1.f);
        sr += c * re - s * im;
        si += c * im + s * re;
    } else {
        const float inv = __fdividef(cross, step);
        sr += (cn - c) * inv;
        si += (sn - s) * inv;
    }
}

template <bool Bounded, int Max>
__device__ __forceinline__ bool
po_integral(const GpuCompactBeam<Max> &b, int nv, float wr, float wi, float ir, float ii, float A, float B,
            DsReal commonPhase, bool &usedSmallPhase, float &fr, float &fi) {
    if (nv < 3)
        return false;
    if (b.contour.paired) {
        const float ax = aperture_sinc<Bounded>(MbsDS::dot2(A, b.contour.mx, B, b.contour.my));
        const float ay = aperture_sinc<Bounded>(MbsDS::dot2(A, b.contour.mxx, B, b.contour.myy));
        float sc, cc;
        po_sincos<Bounded>(commonPhase, &sc, &cc);
        const float val = -ii * b.contour.mxy * ax * ay;
        fr = -sc * val;
        fi = cc * val;
        usedSmallPhase = false;
        return true;
    }
    float sr = 0.f, si = 0.f;
    float x = b.x[0], y = b.y[0];
    const DsReal initial = MbsDS::dot2(A, x, B, y);
    float maxLocal = fabsf(initial.hi);
    float c0, s0;
    po_sincos<Bounded>(MbsDS::add_loose(initial, commonPhase), &s0, &c0);
    float c = c0, s = s0;
    DsReal prev = initial;
    for (int next = 1; next < nv; ++next) {
        const float xn = b.x[next], yn = b.y[next];
        const DsReal local = MbsDS::dot2(A, xn, B, yn);
        maxLocal = fmaxf(maxLocal, fabsf(local.hi));
        float sn, cn;
        po_sincos<Bounded>(MbsDS::add_loose(local, commonPhase), &sn, &cn);
        // Green's theorem with q=(A,B). The outward normal along the
        // oriented edge gives B*dx-A*dy in the phased-integral convention.
        // Reuse the two-word endpoint phases in the divided difference.
        add_edge(B * (xn - x) - A * (yn - y), (local.hi - prev.hi) + (local.lo - prev.lo), c, s, cn, sn,
                 sr, si);
        prev = local;
        c = cn;
        s = sn;
        x = xn;
        y = yn;
    }
    // Close the contour without an extra phase evaluation.
    add_edge(B * (b.x[0] - x) - A * (b.y[0] - y), (initial.hi - prev.hi) + (initial.lo - prev.lo), c, s,
             c0, s0, sr, si);
    // When the moment expansion is applicable it replaces the entire sum.
    // In particular, never divide by A or B before checking the origin.
    usedSmallPhase = false;
    // At 0.008 radians the cubic Taylor remainder of the normalized
    // aperture integral is <= 0.008^3/6, below one FP32 epsilon.
    if (maxLocal <= 8.e-3f) {
        const float real = 1.f - 0.5f * (A * A * b.contour.mxx + B * B * b.contour.myy + A * B * b.contour.mxy);
        const float imag = A * b.contour.mx + B * b.contour.my;
        usedSmallPhase = true;
        const float sign = -1.f;
        cmul(sign * ir * b.beam_area, sign * ii * b.beam_area, real, imag, fr, fi);
        return true;
    }
    const float inv = __fdividef(1.f, A * A + B * B);
    sr *= inv;
    si *= inv;
    cmul(wr, wi, sr, si, fr, fi);
    return true;
}

// The large, mixed-layout beam is also used for unscaled grids and
// multi-size paths. Leave it on the reference evaluator.
template <bool Bounded>
__device__ __forceinline__ bool po_integral(const GpuBeam &,int,float,float,float,float,float,float,
                                          DsReal,bool &,float &,float &) {
    return false;
}
} // namespace PoContour

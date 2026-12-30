#pragma once
#ifdef __CUDACC__
namespace eik {
struct Packed {
    float4 o, d, u, v; // anchor, carrier, two facet edge directions
    float4 j[3], k[3]; // two complex input columns
    float2 xy[Mask::limit - 1];
};
__device__ inline float4 vec4(Vec a, double b) {
    return make_float4(a.x, a.y, a.z, b);
}
__device__ inline float4 pair4(Z a, Z b, double c) {
    return make_float4(a.r * c, a.i * c, b.r * c, b.i * c);
}
template <bool projected> struct Pack {
    const Shape* model;
    const Mode* mode;
    const Source* source;
    Packed* out;
    double kH;
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        const Source& w = source[i];
        const Face& f = model->facet(w.face);
        const Mask& m = mode[w.index].support;
        Packed& p = out[i];
        Vec u = f.u, v = f.v, x = f.point(m.v[0].x, m.v[0].y);
        Vec d = w.carrier;
        if (w.shadow) {
            u = u - d * dot(d, u);
            v = v - d * dot(d, v);
            x = x - d * dot(d, x);
        }
        p.o = vec4(x * kH, remainder(kH * w.delay, 2 * pi));
        p.u = vec4(u * kH, m.n);
        p.v = vec4(v * kH, 0.);
        p.d = vec4(d, signed_area(m));
        if constexpr (projected) {
            // For an air wave store u=normal x p and v=normal x s
            // once, followed by the two rows of its Jones matrix.
            Frame axes = frame(w.carrier);
            Vec normal = w.shadow ? w.carrier : f.n;
            p.j[0] = vec4(cross(normal, axes.p), 0.);
            p.j[1] = vec4(cross(normal, axes.s), 0.);
            auto a = mode[w.index].wave.value;
            p.k[0] = pair4(a.a, a.b, w.jac);
            p.k[1] = pair4(a.c, a.d, w.jac);
            // Projected apertures only use two current rows. Use the
            // spare slot for guide width and energy, independent of phase.
            double area = fabs(w.jac * p.d.w);
            double power = (w.shadow || !mode[w.index].pilot) ? 0. : area * area * a.sq() * .5;
            p.j[2] = make_float4(kH * kH * area, 0.f, 0.f, power);
        } else {
            auto& a = w.current;
            p.j[0] = pair4(a.jp.x, a.js.x, w.jac);
            p.j[1] = pair4(a.jp.y, a.js.y, w.jac);
            p.j[2] = pair4(a.jp.z, a.js.z, w.jac);
            p.k[0] = pair4(a.kp.x, a.ks.x, w.jac);
            p.k[1] = pair4(a.kp.y, a.ks.y, w.jac);
            p.k[2] = pair4(a.kp.z, a.ks.z, w.jac);
        }
        // Store triangle edges from the first vertex. A negative count denotes this basis.
        if (m.n == 3) {
            Vec a = u * (m.v[1].x - m.v[0].x) + v * (m.v[1].y - m.v[0].y);
            Vec b = u * (m.v[2].x - m.v[0].x) + v * (m.v[2].y - m.v[0].y);
            p.u = vec4(a * kH, -1.);
            p.v = vec4(b * kH, 0.);
            return;
        }
        // The Fourier transform of a parallelogram is separable in its
        // edge coordinates. Test the actual vertices in double, never a
        // bounding rectangle. A zero vertex count denotes the sinc pair.
        if (m.n == 4 && fabs((m.v[0].x + m.v[2].x) - (m.v[1].x + m.v[3].x)) < 1.e-14 &&
            fabs((m.v[0].y + m.v[2].y) - (m.v[1].y + m.v[3].y)) < 1.e-14) {
            Vec a = (u * (m.v[1].x - m.v[0].x) + v * (m.v[1].y - m.v[0].y)) * .5;
            Vec b = (u * (m.v[3].x - m.v[0].x) + v * (m.v[3].y - m.v[0].y)) * .5;
            p.o = vec4((x + a + b) * kH, p.o.w);
            p.u = vec4(a * kH, 0.);
            p.v = vec4(b * kH, 0.);
            return;
        }
        for (int t = 1; t < m.n; ++t) p.xy[t - 1] = make_float2(m.v[t].x - m.v[0].x, m.v[t].y - m.v[0].y);
#else
        (void)i;
#endif
    }
};
__device__ __forceinline__ float product(float4 a, float3 f) {
    return fmaf(a.x, f.x, fmaf(a.y, f.y, a.z * f.z));
}
__device__ __forceinline__ float2 feature(float t) {
    float2 z;
    __sincosf(t, &z.y, &z.x);
    return z;
}
__device__ __forceinline__ float2 tangent(float2 a, float2 b, float h) {
    float q = __fdividef(1.f, h);
    float h2 = h * h;
    float f = fmaf(h2, fmaf(h2, 1.f / 240.f, 1.f / 24.f), .5f);
    return fabsf(h) > .125f ? make_float2((a.x - b.x) * q, (a.y - b.y) * q)
                            : make_float2((a.y + b.y) * f, -(a.x + b.x) * f);
}
__device__ __forceinline__ float2 aperture32(const Packed& p, float3 s) {
    float3 q = {p.d.x - s.x, p.d.y - s.y, p.d.z - s.z};
    float U = product(p.u, q), V = product(p.v, q);
    float2 ph = feature(p.o.w + product(p.o, q));
    if (p.u.w == 0.f) {
        float r = fabsf(U) < 1.e-3f ? 1.f - U * U / 6.f : __fdividef(__sinf(U), U);
        float z = fabsf(V) < 1.e-3f ? 1.f - V * V / 6.f : __fdividef(__sinf(V), V);
        float k = r * z * p.d.w;
        return {k * ph.x, k * ph.y};
    }
    if (p.u.w < 0.f) {
        // Second divided difference of exp on the three vertex phases.
        // Choose a denominator that is at least half the phase span.
        float2 a = feature(U), b = feature(V);
        auto u = tangent({1, 0}, a, U);
        bool flip = fabsf(U - V) < fabsf(V);
        auto v = tangent(flip ? a : make_float2(1.f, 0.f), b, flip ? V - U : V);
        float h = flip ? -V : U - V;
        if (fabsf(h) < .02f) {
            float t = (U + V) * (1.f / 3.f);
            float k = p.d.w * (1.f - (U * U - U * V + V * V) * (1.f / 36.f));
            float r = k * (1.f - .5f * t * t), i = k * t * (1.f - t * t / 6.f);
            return {r * ph.x - i * ph.y, r * ph.y + i * ph.x};
        }
        float q = __fdividef(2.f * p.d.w, h), r = (u.x - v.x) * q, z = (u.y - v.y) * q;
        return {r * ph.x - z * ph.y, r * ph.y + z * ph.x};
    }
    float q2 = U * U + V * V;
    float2 a = {0, 0}, b = {1, 0};
    float h = 0., r = 0., z = 0.;
    const int n = int(p.u.w) - 1;
    for (int k = 0; k < n; ++k) {
        float2 t = p.xy[k];
        float g = U * t.x + V * t.y;
        float2 e = feature(g);
        float2 edge = tangent(b, e, g - h);
        float weight = U * (t.y - a.y) - V * (t.x - a.x);
        r = fmaf(weight, edge.x, r);
        z = fmaf(weight, edge.y, z);
        h = g;
        b = e;
        a = t;
    }
    float2 last = tangent(b, {1, 0}, -h);
    float weight = V * a.x - U * a.y;
    float ir = __fdividef(1.f, q2);
    r = fmaf(weight, last.x, r) * ir;
    z = fmaf(weight, last.y, z) * ir;
    if (q2 < 1.e-7f) {
        r = p.d.w;
        z = 0.;
    }
    return {ph.x * r - ph.y * z, ph.y * r + ph.x * z};
}
__device__ __forceinline__ float4 axpy(float4 a, float b, float4 c) {
    return make_float4(fmaf(a.x, b, c.x), fmaf(a.y, b, c.y), fmaf(a.z, b, c.z), fmaf(a.w, b, c.w));
}
__device__ __forceinline__ float4 proj(const Packed& m, float3 p, float3 s) {
    float4 z = {};
    z = axpy(m.j[0], p.x, z);
    z = axpy(m.j[1], p.y, z);
    z = axpy(m.j[2], p.z, z);
    z = axpy(m.k[0], s.x, z);
    z = axpy(m.k[1], s.y, z);
    z = axpy(m.k[2], s.z, z);
    return z;
}
__device__ __forceinline__ float4 accumulate(float4 sum, float4 a, float2 b) {
    return axpy({-a.y, a.x, -a.w, a.z}, b.y, axpy(a, b.x, sum));
}
__device__ __forceinline__ float3 f32(Vec a) {
    return make_float3(a.x, a.y, a.z);
}
template <bool projected>
__device__ __forceinline__ Jones integrate32(const Packed* in, int lo, int hi, const Detector& d) {
    float3 u = f32(d.d), a = f32(d.axes.p), b = f32(d.axes.s), c = {-b.x, -b.y, -b.z};
    float4 x = {}, y = {};
    for (int h = lo; h < hi; ++h) {
        const auto& w = in[h];
        auto iq = aperture32(w, u);
        if constexpr (projected) {
            // The projected current map has the form [p,-q; q,p]
            // for both input polarizations, including the shadow.
            float p = product(w.j[1], a) - product(w.j[0], b);
            float q = product(w.j[0], a) + product(w.j[1], b);
            float4 r = axpy(w.k[0], p, axpy(w.k[1], -q, {}));
            float4 t = axpy(w.k[0], q, axpy(w.k[1], p, {}));
            x = accumulate(x, r, iq);
            y = accumulate(y, t, iq);
        } else {
            x = accumulate(x, proj(w, a, c), iq);
            y = accumulate(y, proj(w, b, a), iq);
        }
    }

    return {{x.x, x.y}, {x.z, x.w}, {y.x, y.y}, {y.z, y.w}};
}
template <bool projected> struct Mixed {
    const Packed* in;
    const Tile* tiles;
    const Detector* detectors;
    Jones* result;
    int width, stride;
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        int p = i % stride;
        if (p >= width) return;
        Tile tile = tiles[i / stride];
        int j = tile.pose * width + p;
        const auto& d = detectors[j];
        Jones sum = integrate32<projected>(in, tile.first, tile.end, d);
        Jones& out = result[j];
        if (tile.single) {
            out = sum;
            return;
        }
        atomicAdd(&out.a.r, sum.a.r);
        atomicAdd(&out.a.i, sum.a.i);
        atomicAdd(&out.b.r, sum.b.r);
        atomicAdd(&out.b.i, sum.b.i);
        atomicAdd(&out.c.r, sum.c.r);
        atomicAdd(&out.c.i, sum.c.i);
        atomicAdd(&out.d.r, sum.d.r);
        atomicAdd(&out.d.i, sum.d.i);
#else
        (void)i;
#endif
    }
};
} // namespace eik
#endif

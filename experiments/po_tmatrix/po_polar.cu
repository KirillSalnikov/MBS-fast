// Normalized vector spherical harmonics on phi=0 in project.modes order.
// The recurrence and normalization use FP64. Only the stored table is FP32.
#include <cuda_runtime.h>

namespace {
__device__ __forceinline__ void store_pair(float2 *out, size_t stride, float re, float im, float x,
                                           float d) {
    out[0] = make_float2(re * x, im * x);
    out[1] = make_float2(-re * d, -im * d);
    out[stride] = make_float2(im * d, -re * d);
    out[stride + 1] = make_float2(-im * x, re * x);
}

__global__ void polar_table(const double2 *trig, int limit, float2 *table) {
    const int m = blockIdx.x * blockDim.x + threadIdx.x;
    if (m > limit)
        return;
    const int t = blockIdx.y;
    const double u = trig[t].x, v = trig[t].y;
    const bool pole = fabs(v) < 1.e-12;
    const double inv = pole ? 0. : 1. / v;
    const size_t stride = size_t(2) * limit * (limit + 2);
    float2 *out = table + size_t(2) * t * stride;

    // First build Y_m^m and its theta derivative from Y_0^0.
    double y = 0.28209479177387814347, d = 0.;
    for (int l = 1; l <= m; ++l) {
        const double a = -sqrt((2. * l + 1.) / (2. * l));
        d = a * (u * y + v * d);
        y = (a * v) * y;
    }
    double prev = 0., dp = 0.;
    const double mm = double(m) * m;
    for (int l = m; l <= limit; ++l) {
        if (l > m) {
            double ll = double(l) * l, lm = double(l - 1) * (l - 1);
            const double a = sqrt((4. * ll - 1.) / (ll - mm));
            const double b = l == m + 1 ? 0. : sqrt((lm - mm) / (4. * lm - 1.));
            const double next = a * (u * y - b * prev);
            const double next_d = a * (u * d - v * y - b * dp);
            prev = y;
            dp = d;
            y = next;
            d = next_d;
        }
        if (!l)
            continue;
        const double x = pole && m == 1 ? -u * d : -m * y * inv;
        const double k = 1. / sqrt(double(l) * (l + 1));
        const float ax = float(x * k), ad = float(d * k);
        // (-i)^l, then Y_l^{-m} = (-1)^m conjugate(Y_l^m).
        const float sign = (l & 2) ? -1.f : 1.f;
        const float re = (l & 1) ? 0.f : sign, im = (l & 1) ? -sign : 0.f;
        float2 *center = out + 2 * (size_t(l) * l + l - 1);
        store_pair(center + 2 * m, stride, re, im, ax, ad);
        if (m) {
            float parity = (m & 1) ? -1.f : 1.f;
            store_pair(center - 2 * m, stride, re, im, -parity * ax, parity * ad);
        }
    }
}
} // namespace
extern "C" int po_meridian(const double2 *trig, int nt, int limit, float2 *table, cudaStream_t stream) {
    if (nt <= 0 || nt > 65535 || limit < 1)
        return int(cudaErrorInvalidValue);
    polar_table<<<dim3((limit + 64) / 64, nt), 64, 0, stream>>>(trig, limit, table);
    return int(cudaGetLastError());
}

// Compact SO(3) mean. Keep the two Jones columns adjacent throughout.
// The Python reference uses the same FP32 operations in the same order.
namespace {
__device__ __forceinline__ float2 axis_product(float2 v, float2 a) {
    return make_float2(v.x * a.x - v.y * a.y, v.y * a.x + v.x * a.y);
}

// Project the rows at +m and -m onto even and odd reflection parity,
// or undo that projection after evolution in the two eigensystems.
template <bool Inverse>
__global__ void reflection_pair(const float2 *__restrict__ src, const float2 *__restrict__ axis,
                                float2 *__restrict__ dst, int l, int width) {
    int j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= (l + 1) * width)
        return;
    const int m = j / width, pos = l * width + j;
    const int neg = pos - 2 * m * width, odd = j - width;
    float2 ap = axis[l + m], an = axis[l - m];
    if (Inverse) {
        float2 a = src[pos];
        if (m) {
            float2 b = src[odd];
            dst[neg] = axis_product(make_float2(a.x - b.x, a.y - b.y), an);
            a.x += b.x;
            a.y += b.y;
        }
        dst[pos] = axis_product(a, ap);
    } else {
        ap.y = -ap.y;
        an.y = -an.y;
        float2 p = axis_product(src[pos], ap);
        if (m) {
            float2 n = axis_product(src[neg], an);
            dst[odd] = make_float2(p.x - n.x, p.y - n.y);
            p.x += n.x;
            p.y += n.y;
        }
        dst[pos] = p;
    }
}

__global__ void input_columns(const float4 *__restrict__ v, float4 *__restrict__ dst,
                              int n, int count, int p, float a, float sign) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    float4 x = v[i];
    dst[i] = ((i / n) & 1) == p
        ? make_float4(a*x.x, a*x.y, sign*x.z, sign*x.w)
        : make_float4(-sign*x.w, sign*x.z, a*x.y, -a*x.x);
}

// z[k+1] P_- + z[k-1] P_+ followed by the layout for the 4x4 covariance.
// Fuse both rank-one Jones projectors and the transpose into a single write.
__global__ void roll_pairs(const float4 *__restrict__ z, float2 *__restrict__ dst, int n, int bands) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= bands * 362 * n)
        return;
    const int k = i / (362 * n), a = (i / n) % 362;
    const int stride = n * bands;
    const int pos = (2 * a) * stride + k * n + i % n;
    float4 left = z[i + 2 * 362 * n], right = z[i];
    float u = .5f * left.x - .5f * left.w, v = .5f * left.y + .5f * left.z;
    float x = .5f * right.x + .5f * right.w, y = .5f * right.y - .5f * right.z;
    dst[pos] = make_float2(u + x, v + y);
    dst[pos + stride] = make_float2(v - y, x - u);
}
} // namespace

extern "C" int po_reflection(const float2 *src, const float2 *axis, float2 *dst, int l, int width,
                              int inverse, cudaStream_t stream) {
    int blocks = ((l + 1) * width + 255) / 256;
    if (inverse)
        reflection_pair<true><<<blocks, 256, 0, stream>>>(src, axis, dst, l, width);
    else
        reflection_pair<false><<<blocks, 256, 0, stream>>>(src, axis, dst, l, width);
    return int(cudaGetLastError());
}
extern "C" int po_input_columns(const float4 *src, float4 *dst, int n, int count, int p, int a,
                                 int sign, cudaStream_t stream) {
    input_columns<<<(count+255)/256, 256, 0, stream>>>(src, dst, n, count, p, a, sign);
    return int(cudaGetLastError());
}
extern "C" int po_roll_pairs(const float4 *z, float2 *dst, int n, int bands, cudaStream_t stream) {
    roll_pairs<<<(bands*362*n+255)/256, 256, 0, stream>>>(z, dst, n, bands);
    return int(cudaGetLastError());
}

// Generate only the triangular, positive-m, first-polarization table. Each
// thread owns one (m,theta) column. Coefficients and phases are shared by all
// angles. With --fmad=false the recurrence matches polar.meridian in FP64.
namespace {
__global__ void folded_table(const double *trig, const double *diagonal, const double2 *coeff,
                             const double2 *scale, int n, int order, float4 *dst) {
    const int m = blockIdx.y, t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= n) return;
    const double u = trig[t], v = trig[n + t], inv = trig[2 * n + t];
    double y = diagonal[0], d = 0.;
    for (int l = 1; l <= m; ++l) {
        const double a = diagonal[l];
        d = a * (u * y + v * d);
        y = a * v * y;
    }
    double prev = 0., dp = 0.;
    size_t off = size_t(m) * order;
    if (m >= 2) off -= size_t(m - 1) * (m - 2) / 2;
    for (int l = max(m, 1); l <= order; ++l, ++off) {
        if (l > m) {
            const double2 ab = coeff[off];
            const double next = ab.x * (u * y - ab.y * prev);
            const double next_d = ab.x * (u * d - v * y - ab.y * dp);
            prev = y;
            dp = d;
            y = next;
            d = next_d;
        }
        const double x = fabs(v) < 1.e-12 && m == 1 ? -u * d : -m * y * inv;
        const double2 z = scale[l];
        dst[off * n + t] = make_float4(float(z.x * x), float(z.y * x),
                                        float(z.y * d), float(-z.x * d));
    }
}
} // namespace

extern "C" int po_folded_table(const double *trig, const double *diagonal, const double2 *coeff,
                                const double2 *scale, int n, int order, float4 *dst,
                                cudaStream_t stream) {
    if (n <= 0 || order < 1 || order >= 65535) return int(cudaErrorInvalidValue);
    folded_table<<<dim3((n+63)/64, order+1),64,0,stream>>>(trig,diagonal,coeff,scale,n,order,dst);
    return int(cudaGetLastError());
}

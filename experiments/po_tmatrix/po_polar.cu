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

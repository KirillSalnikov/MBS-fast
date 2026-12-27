// Aperture models for the coherent CUDA T-matrix worker. Included inside
// po_cuda.cu's private namespace, after Detector, Buffer and check().
#pragma once
namespace coherent_go {
enum class Profile { Full, Gaussian, Sinc, Ray };

struct V {
    double x, y, z;
    V operator+(const V &q) const { return {x + q.x, y + q.y, z + q.z}; }
    V operator-(const V &q) const { return {x - q.x, y - q.y, z - q.z}; }
    V operator*(double a) const { return {a * x, a * y, a * z}; }
    double dot(const V &q) const { return q.x * x + q.y * y + q.z * z; }
    V cross(const V &q) const { return {y * q.z - z * q.y, z * q.x - x * q.z, x * q.y - y * q.x}; }
    V unit() const { return *this * (1. / std::sqrt(dot(*this))); }
    float3 pack() const { return make_float3(x, y, z); }
};
struct Inverse {
    double cb, sb, cg, sg;
    Inverse(double beta, double gamma) : cb(cos(beta)), sb(sin(beta)), cg(cos(gamma)), sg(sin(gamma)) {}
    // R_y(beta) R_z(gamma) maps particle axes to the lab.
    V operator()(V v) const {
        const double a = cb * v.x - sb * v.z;
        return {cg * a + sg * v.y, -sg * a + cg * v.y, sb * v.x + cb * v.z};
    }
};

// A real-index ray has nonnegative geometric power before interference.
// All members of a tie at the cutoff stay together. This keeps the split
// independent of the order in which the tracer visited equivalent faces.
inline double power(const PreparedBeam &b) {
    return b.outputCrossSection * b.outputMueller00;
}
inline double cutoff(const PreparedOrientation &o, double target) {
    if (target == 1.)
        return 0.;
    const double inf = std::numeric_limits<double>::infinity();
    if (target <= 0.)
        return inf;
    std::vector<double> p;
    p.reserve(o.beams.size());
    double total = 0.;
    for (const auto &b : o.beams)
        if (!b.isExternal) {
            double w = power(b);
            if (!std::isfinite(w) || w < 0.)
                throw std::runtime_error("invalid ray power");
            total += w;
            p.push_back(w);
        }
    if (!total)
        return inf;
    std::sort(p.begin(), p.end(), std::greater<double>());
    double sum = 0.;
    for (double w : p) {
        sum += w;
        if (sum >= target * total)
            return w;
    }
    return 0.;
}

// Principal axes and variances of the uniform polygon. The stored edge
// coordinates are already relative to the phase reference point. Integrate
// each signed triangle (0, vertex_i, vertex_j) through degree two.
struct Moments {
    double x, y, xx, xy, yy;
    bool compute(const PreparedEdgeData &e) {
        double sum = 0.;
        x = y = xx = xy = yy = 0.;
        for (int j = 0, i = e.nVertices - 1; j < e.nVertices; i = j++) {
            double x0 = e.x[i], y0 = e.y[i], x1 = e.x[j], y1 = e.y[j];
            double w = x0 * y1 - y0 * x1;
            sum += w;
            x += w * (x0 + x1);
            y += w * (y0 + y1);
            xx += w * (x0 * x0 + x0 * x1 + x1 * x1);
            yy += w * (y0 * y0 + y0 * y1 + y1 * y1);
            xy += w * ((x0 + x1) * (y0 + y1) + x0 * y0 + x1 * y1);
        }
        if (!sum)
            return false;
        x /= 3 * sum;
        y /= 3 * sum;
        xx = xx / (6 * sum) - x * x;
        yy = yy / (6 * sum) - y * y;
        xy = xy / (12 * sum) - x * y;

        return std::isfinite(xx + yy + xy) && xx >= 0 && yy >= 0 && xy * xy <= xx * yy;
    }
};

// The 2x6 projection onto the detector basis is shared by every packet
// of one incidence. E stores six complex currents for both polarizations.
struct Packet {
    float3 b, kc, kx, ky;
    float E[24];
};
inline bool pack(const PreparedBeam &p, const Inverse &inv, double wave, Packet &z) {
    Moments a;
    if (!a.compute(p.edgeData))
        return false;
    const double xx = a.xx, yy = a.yy, xy = a.xy;
    V u = V{p.bdx, p.bdy, p.bdz}.unit();
    const V c = {p.cenx, p.ceny, p.cenz}, h = {p.horAx, p.horAy, p.horAz},
            v = {p.verAx, p.verAy, p.verAz};
    const V nt = inv({p.pNTx, p.pNTy, p.pNTz}), np = inv({p.pNPx, p.pNPy, p.pNPz});
    const V qt = inv({p.pnxDTx, p.pnxDTy, p.pnxDTz}), qp = inv({p.pnxDPx, p.pnxDPy, p.pnxDPz});
    double th = .5 * std::atan2(2 * xy, xx - yy);
    double d = std::hypot(xx - yy, 2 * xy);
    const double k = 2 * M_PI / wave;
    // Centroid translation contributes k*(u-d).(centroid-center).
    // Only the detector-dependent part belongs in the CUDA loop.
    z.b = inv(u).pack();
    z.kc = (inv(c + h * a.x + v * a.y) * k).pack();
    z.kx = (inv(h * cos(th) + v * sin(th)) * (k * sqrt(std::max(.0, .5 * (xx + yy + d))))).pack();
    z.ky = (inv(v * cos(th) - h * sin(th)) * (k * sqrt(std::max(.0, .5 * (xx + yy - d))))).pack();
    const double factor = p.beam_area / wave;
    const double phase = -k * u.dot(c);
    const double re = factor * sin(phase), im = -factor * cos(phase);
    const double j[8] = {p.jp00r, p.jp00i, p.jp01r, p.jp01i, p.jp10r, p.jp10i, p.jp11r, p.jp11i};
    for (int t = 0; t < 4; t += 2) {
        for (int r = 0; r < 2; ++r) {
            V left = r ? qt : nt, right = r ? qp : np;
            V er = left * j[t] + right * j[t + 4], ei = left * j[t + 1] + right * j[t + 5];
            V f = er * re - ei * im, g = er * im + ei * re;
            float *dst = z.E + 12 * r + t;
            dst[0] = f.x;
            dst[1] = g.x;
            dst[4] = f.y;
            dst[5] = g.y;
            dst[8] = f.z;
            dst[9] = g.z;
        }
    }
    return true;
}

// Optional reference approximation. A circular Gaussian transports the
// central transverse field. Its intensity integrates over the front hemisphere.
struct Ray {
    float3 b, kc;
    float eta;
    float3 E[4];
};
inline bool pack(const PreparedBeam &p, const Inverse &inv, double wave, Ray &z) {
    // At the geometrical direction, the aperture integral equals its area.
    // Use the physical optics normal and phase convention, so a change of
    // winding, a total internal reflection or the shadow sign stays coherent.
    V u = V{p.bdx, p.bdy, p.bdz}.unit();
    const V c = {p.cenx, p.ceny, p.cenz}, h = {p.horAx, p.horAy, p.horAz},
            v = {p.verAx, p.verAy, p.verAz};
    const V nt = {p.pNTx, p.pNTy, p.pNTz}, np = {p.pNPx, p.pNPy, p.pNPz};
    const V qt = {p.pnxDTx, p.pnxDTy, p.pnxDTz}, qp = {p.pnxDPx, p.pnxDPy, p.pnxDPz};
    V a = u.cross(nt) + qt, d = u.cross(np) + qp;
    a = inv(a - u * a.dot(u));
    d = inv(d - u * d.dot(u));

    double eta = M_PI * p.beam_area * std::abs(u.dot(h.cross(v))) / (wave * wave);
    if (!(eta > 0.) || !std::isfinite(eta))
        return false;
    const double norm = 1. / std::sqrt(-std::expm1(-2 * eta));
    z.b = inv(u).pack();
    z.kc = (inv(c) * (2 * M_PI / wave)).pack();
    z.eta = eta;
    const double fac = p.beam_area / wave;
    const double phase = -2 * M_PI / wave * u.dot(c);
    const double re = fac * std::sin(phase), im = -fac * std::cos(phase);
    const double j[8] = {p.jp00r, p.jp00i, p.jp01r, p.jp01i, p.jp10r, p.jp10i, p.jp11r, p.jp11i};
    for (int k = 0; k < 4; k += 2) {
        V er = a * j[k] + d * j[k + 4], ei = a * j[k + 1] + d * j[k + 5];
        z.E[k] = ((er * re - ei * im) * norm).pack();
        z.E[k + 1] = ((er * im + ei * re) * norm).pack();
    }
    return true;
}
__device__ __forceinline__ float dot3(float3 x, float3 y) {
    return x.x * y.x + x.y * y.y + x.z * y.z;
}
__device__ __forceinline__ float3 sub3(float3 x, float3 y) {
    return make_float3(x.x - y.x, x.y - y.y, x.z - y.z);
}
__device__ __forceinline__ float3 mul3(float3 x, float a) {
    return make_float3(x.x * a, x.y * a, x.z * a);
}
__global__ void ray_field(const Ray *rays, const int *offsets, const Detector *grid, int nd,
                          float *dst) {
    int id = blockDim.x * blockIdx.x + threadIdx.x, i = blockIdx.y;
    if (id >= nd)
        return;
    const auto &g = grid[id];
    float3 d = {g.x, g.y, g.z}, f = {g.fx, g.fy, g.fz},
           t = {g.fy * g.z - g.fz * g.y, g.fz * g.x - g.fx * g.z, g.fx * g.y - g.fy * g.x};
    float a[8] = {};
    for (int r = offsets[i]; r < offsets[i + 1]; ++r) {
        const auto &p = rays[r];
        // 1-u.b = |u-b|^2/2, stable inside narrow forward peaks.
        float3 v = sub3(d, p.b);
        float h = .5f * dot3(v, v), z = p.eta * h;
        if (h >= 1.f || z > 20.f)
            continue;
        float si, co;
        sincosf(-dot3(v, p.kc), &si, &co);
        float gain = expf(-z);
        si *= gain;
        co *= gain;
        float inv = 1.f / (2.f - h);
        // Parallel transport from the central direction to the detector.
        float3 ga = sub3(t, mul3(d, dot3(t, p.b) * inv)), gb = sub3(f, mul3(d, dot3(f, p.b) * inv));
#pragma unroll
        for (int j = 0; j < 4; j += 2) {
            float x = dot3(ga, p.E[j]), y = dot3(ga, p.E[j + 1]);
            a[j] += co * x - si * y;
            a[j + 1] += si * x + co * y;
            x = dot3(gb, p.E[j]);
            y = dot3(gb, p.E[j + 1]);
            a[j + 4] += co * x - si * y;
            a[j + 5] += si * x + co * y;
        }
    }
    for (int j = 0; j < 8; ++j) {
        const int address = (i * nd + id) * 8 + j;
        dst[address] += a[j];
    }
}

__device__ __forceinline__ float sinc(float x) {
    return fabsf(x) < 1.e-3f ? 1.f - x * x * (1.f / 6.f) : __sinf(x) / x;
}

// Gaussian and equivalent-rectangle profiles agree with the polygon through
// second order in transverse wave vector. The rectangular half-width is
// sqrt(3 * variance). Do not cut either profile at a scattering hemisphere.
template <bool Rectangle>
__global__ void packet_field(const Packet *__restrict__ rays, const int *offsets, const Detector *grid,
                             int nd, float *dst) {
    int id = blockDim.x * blockIdx.x + threadIdx.x, i = blockIdx.y;
    // Lanes beyond the detector array still take part in the barriers.
    const auto &g = grid[id < nd ? id : 0];
    float3 d = {g.x, g.y, g.z};
    float acc[24] = {};
    constexpr int words = sizeof(Packet) / sizeof(unsigned), group = 32;
    __shared__ __align__(16) unsigned tile[group * words];
    for (int start = offsets[i]; start < offsets[i + 1]; start += group) {
        int n = min(offsets[i + 1] - start, group);
        __syncthreads();
        const auto *memory = reinterpret_cast<const unsigned char *>(rays + start);
        for (int p = threadIdx.x; p < n * words; p += blockDim.x)
            memcpy(tile + p, memory + p * 4, 4);
        __syncthreads();
        for (int r = 0; r < n; r++) {
            const auto &p = reinterpret_cast<const Packet *>(tile)[r];
            float3 v = sub3(d, p.b);
            float x = dot3(v, p.kx), y = dot3(v, p.ky);
            float gain;
            if (Rectangle) {
                gain = sinc(1.73205080757f * x) * sinc(1.73205080757f * y);
            } else {
                const float z = .5f * (x * x + y * y);
                if (z > 20.f)
                    continue;
                gain = __expf(-z);
            }
            float si, co;
            __sincosf(-dot3(v, p.kc), &si, &co);
            si *= gain;
            co *= gain;
#pragma unroll
            for (int j = 0; j < 24; j += 2) {
                const float a = p.E[j], e = p.E[j + 1];
                acc[j] = fmaf(co, a, fmaf(-si, e, acc[j]));
                acc[j + 1] = fmaf(co, e, fmaf(si, a, acc[j + 1]));
            }
        }
    }
    if (id >= nd)
        return;
    float tx, ty, tz;
    transverse_basis_gpu(g.fx, g.fy, g.fz, g.x, g.y, g.z, tx, ty, tz);
    const float b[2][6] = {{-g.fx, -g.fy, -g.fz, tx, ty, tz}, {tx, ty, tz, g.fx, g.fy, g.fz}};
#pragma unroll
    for (int row = 0; row < 2; row++) {
#pragma unroll
        for (int j = 0; j < 4; j++) {
            float u = 0;
#pragma unroll
            for (int k = 0; k < 6; k++)
                u += b[row][k] * acc[k * 4 + j];
            int pos = (i * nd + id) * 8 + row * 4 + j;
            dst[pos] += u;
        }
    }
}

// OpenMP traces each incidence into a private vector. The exact apertures
// stay in their original order, including all exceptional CPU polygons.
// Negative power is only used for the optional all-ray diagnostic.
template <class T> struct Batch {
    std::vector<std::vector<T>> rows;
    std::vector<int> offsets;
    std::vector<T> host;
    Buffer<int> device_offsets;
    Buffer<T> device;
    size_t packet_count = 0, exact_count = 0;

    explicit Batch(int size) : rows(size) {}
    void split(int i, PreparedOrientation &o, const Inverse &inv, double wave, double target) {
        auto &row = rows[i];
        row.clear();
        row.reserve(o.beams.size());
        const double limit = cutoff(o, target);
        size_t keep = 0;
        for (size_t j = 0; j < o.beams.size(); ++j) {
            auto &b = o.beams[j];
            const bool exact = target >= 0. && (b.isExternal || power(b) >= limit);
            T p;
            if (!exact && b.edgeData.valid && pack(b, inv, wave, p)) {
                row.push_back(p);
            } else {
                if (keep < j)
                    o.beams[keep] = std::move(b);
                ++keep;
            }
        }
        o.beams.resize(keep);
    }
    void gather(int n, int threads, const std::vector<PreparedOrientation> &o) {
        offsets.resize(n + 1);
        offsets[0] = 0;
        for (int i = 0; i < n; ++i) {
            if (rows[i].size() > size_t(INT_MAX - offsets[i]))
                throw std::runtime_error("too many packets, reduce --batch");
            offsets[i + 1] = offsets[i] + int(rows[i].size());
            exact_count += o[i].beams.size();
        }
        host.resize(offsets.back());
        packet_count += host.size();
#pragma omp parallel for num_threads(threads)
        for (int i = 0; i < n; ++i)
            std::copy(rows[i].begin(), rows[i].end(), host.begin() + offsets[i]);
    }
    void upload() {
        if (!host.empty()) {
            device.upload(host);
            device_offsets.upload(offsets);
        }
    }
};
} // namespace coherent_go

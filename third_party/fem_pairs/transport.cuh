#pragma once
#include "device.hpp"
#include "billiard.hpp"

namespace eik {
EHD int add(int* x, int v = 1) {
#ifdef __CUDA_ARCH__
    return atomicAdd(x, v);
#else
    int t = *x;
    *x += v;
    return t;
#endif
}
// The relative Jones cutoff used by MBS-fast is scaled by the
// largest squared Frobenius norm after the *first* illuminated
// interface, including both reflected and transmitted waves.
EHD void raiseCutoff(double* p, double s) {
#ifdef __CUDA_ARCH__
    // Finite nonnegative doubles and their unsigned bits have the same ordering.
    atomicMax(reinterpret_cast<unsigned long long*>(p),
              static_cast<unsigned long long>(__double_as_longlong(s)));
#else
    *p = fmax(*p, s);
#endif
}
struct Bounds {
    Vec center;
    double radius;
    Vec a, b;
    EHD static Bounds of(const Face& f, const Mask& m) {
        double x0 = 1., y0 = 1., x1 = 0., y1 = 0.;
        for (int i = 0; i < m.n; ++i) {
            auto v = m.v[i];
            x0 = fmin(x0, v.x);
            x1 = fmax(x1, v.x);
            y0 = fmin(y0, v.y);
            y1 = fmax(y1, v.y);
        }
        Vec a = f.u * (.5 * (x1 - x0)), b = f.v * (.5 * (y1 - y0));
        return {f.point(.5 * (x0 + x1), .5 * (y0 + y1)), sqrt(fmax(norm2(a + b), norm2(a - b))) + 1.e-10, a,
                b};
    }
};
// This broad phase can only add candidates in its padded boundary
// strip. Facet clipping, Fresnel factors and path lengths stay in FP64.
// The receiver gradients are scaled by |n.d|, so no division by a
// grazing cosine occurs. The two half-axes are not assumed orthogonal.
#ifdef __CUDA_ARCH__
using FilterReal = float;
constexpr double slack = .0005;
#else
using FilterReal = double;
constexpr double slack = 2.e-10;
#endif
struct Coordinate {
    FilterReal x, y, z;
    EHD static Coordinate make(Vec v) { return {(FilterReal)v.x, (FilterReal)v.y, (FilterReal)v.z}; }
    EHD Coordinate operator-(Coordinate q) const { return {x - q.x, y - q.y, z - q.z}; }
    EHD Coordinate operator+(Coordinate q) const { return {x + q.x, y + q.y, z + q.z}; }
    EHD Coordinate operator*(FilterReal q) const { return {x * q, y * q, z * q}; }
    EHD FilterReal dot(Coordinate q) const { return x * q.x + y * q.y + z * q.z; }
    EHD FilterReal width(const Bounds& b) const {
        return fabs(this->dot(make(b.a))) + fabs(this->dot(make(b.b))) + FilterReal(slack);
    }
};
EHD bool intersects(const Face& g, Vec d, bool ice, const Bounds& b) {
    double den = dot(g.n, d);
    if ((ice ? den : -den) <= 1.e-12) return false;
    auto n = Coordinate::make(g.n);
    auto dir = Coordinate::make(ice ? d : -d);
    FilterReal D = (FilterReal)fabs(den);
    auto off = Coordinate::make(b.center - g.a);
    if ((ice ? 1 : -1) * off.dot(n) > (FilterReal)b.radius + FilterReal(slack)) return false;
    auto U = Coordinate::make(g.dualU), V = Coordinate::make(g.dualV);
    auto u = U * D - n * dir.dot(U);
    FilterReal x = off.dot(u), dx = fmax(-x, x - D);
    if (dx > 0 && dx > u.width(b)) return false;
    auto v = V * D - n * dir.dot(V);
    FilterReal y = off.dot(v), dy = fmax(-y, y - D);
    if (dy > 0 && dy > v.width(b)) return false;
    FilterReal ds = x + y - D;
    return !g.tri || ds <= 0 || ds <= (u + v).width(b);
}
// A row is an incoming carrier restricted to a continuous facet patch.
// The carrier phase is exp(ikH (delay + m d.x)). Each lifted row has
// one parent. Forward substitution can therefore be fused into assembly.
struct Wave {
    Vec d;
    double delay;
    Jones value;
};
struct Mode {
    Wave wave;
    Mask support;
    int panel; // orientation * faces + facet
    int pilot; // guide on exits, next physical layer on the interior front past the pilot cutoff
    EHD void set(int p, const Wave& w, const Mask& m, int guide = 0) {
        pilot = guide;
        panel = p;
        wave = w;
        support.copy_active(m);
    }
};
struct Progress {
    int regions, candidates, overflow, tir;
};
struct Append {
    Mode* rows;
    Progress* stats;
    int cap;
    EHD void put(int panel, const Wave& wave, const Mask& m, int guide = 0) const {
        if (m.n > Mask::limit) {
            add(&stats->overflow);
            return;
        }
        if (!m.good()) return;
        int idx = add(&stats->regions);
        if (idx < cap) rows[idx].set(panel, wave, m, guide);
    }
};
struct Start {
    const Shape* model;
    const Light* lights;
    Append dst;
    EHD void operator()(int i) const {
        auto& l = lights[i / faces];
        Mask m;
        sunlight(*model, i % faces, l.d, m);
        if (m.n > Mask::limit || m.area() > 1.e-17) dst.put(i, {l.d, 0., incident(l)}, m);
    }
};
struct Emitter {
    Wave wave;
    int ice;
};
struct Split {
    Emitter part[2];
    Bounds bounds;
};
struct Prepare {
    const Shape* model;
    const Mode* front;
    double* cutoff;
    Split* splitOut;
    Progress* stats;
    bool direct;
    double minFlux;
    double tau;
    EHD void operator()(int i) const {
        const auto& u = front[i];
        int panel = u.panel % faces;
        const Face& f = model->f[panel];
        Branch b[2];
        int n = split(f, u.wave.d, model->n, b);
        if (n == 1) add(&stats->tir);
        // The first step is uncut. All subsequent launches see the
        // complete reduction without a separate illumination pass.
        if (direct)
            for (int j = 0; j < n; ++j) raiseCutoff(cutoff + u.panel / faces, tau * b[j].F.sq());
        auto& dst = splitOut[i];
        double area = minFlux > 0. && !direct ? f.jacobian() * u.support.area() : 0.;
        for (int k = 0; k < 2; ++k) {
            Emitter& e = dst.part[k];
            e.ice = -1;
            // An exterior wave leaving a vertical side cannot re-enter.
            if (k >= n || (!b[k].ice && (panel / 6 == 1 || model->mu == 0.))) continue;
            Jones A = b[k].F * u.wave.value;
            double power = A.sq();
            if (power == 0. || (!direct && power < cutoff[u.panel / faces])) continue;
            // Throughput is conserved during propagation in a uniform medium.
            // Test before splitting the footprint across the receiver facets.
            if (minFlux > 0. && !direct) {

                const double flux = power * area * fabs(dot(b[k].d, f.n)) * (b[k].ice ? model->n : 1.);
                if (flux < minFlux) continue;
            }
            e.ice = b[k].ice;
            e.wave = {b[k].d, u.wave.delay + b[k].optical, A};
        }
        if (dst.part[0].ice >= 0 || dst.part[1].ice >= 0) dst.bounds = Bounds::of(f, u.support);
    }
};
// Reject only geometrically impossible transfers before polygon clipping.
struct Filter {
    const Shape* model;
    const Mode* front;
    const Split* flux;
    Progress* stats;
    int* entries;
    EHD void operator()(int task) const {
        const int wave = task / faces, j = task % faces;
        int i = front[wave].panel % faces;
        if (i == j) return;
        int a = i / 6, b = j / 6;
        // For each target exactly one side of the interface is possible.
        // Two facets of the same pit see each other through air. All other
        // transfers go through ice, including those between outer walls.
        const int inIce = (a == 1 || a != b);
        const auto& part = flux[wave];
        const int branch = part.part[0].ice == inIce ? 0 : 1;
        const auto& e = part.part[branch];
        if (e.ice != inIce) return;
        if (a + b == 2 && a != 1 && (a == 0 ? 1 : -1) * e.wave.d.z >= 0.) return;
        if (intersects(model->f[j], e.wave.d, inIce, part.bounds))
            entries[add(&stats->candidates)] = (2 * wave + branch) * faces + j;
    }
};
struct Store {
    Append dst;
    const Wave& wave;
    int panel;
    EHD void operator()(const Mask& m) const { dst.put(panel, wave, m); }
};
struct Transfer {
    const Shape* model;
    const Mode* front;
    const Split* flux;
    const int* entries;
    Append dst;
    EHD void operator()(int task) const {
        if (task >= dst.stats->candidates) return;
        task = entries[task];
        int q = task / faces, j = task % faces;
        const auto& e = flux[q / 2].part[q % 2];
        const auto& u = front[q / 2];
        int i = u.panel % faces;
        Store emit{dst, e.wave, u.panel - i + j};
        visible(*model, u.support, i, j, e.wave.d, bool(e.ice), emit);
    }
};

// Execute the compact list, including any number of extra candidates,
// without reading its size back to the host before each transfer.
struct CompactTransfer {
    Transfer transfer;
    int stride;
    EHD void operator()(int i) const {
        for (; i < transfer.dst.stats->candidates; i += stride) transfer(i);
    }
};
constexpr int team = 128, tailLimit = 96, tailSteps = 64;
struct Step {
    const Shape* shape;
    double* cut;
    Split* split;
    int* entries;
    Mode* data;
    int size;
};
struct Run {
    int count, end, steps, tir, overflow;
};
// The sparse suffix of a batch fits into one CUDA block. Commit only
// completed levels, returning to the host if the output needs to grow.
struct Tail {
    Step op;
    int offset, count, limit;
    Run* result;
    double minFlux;
    EHD void operator()(int lane) const {
#ifdef __CUDA_ARCH__
        __shared__ Progress stats;
        Run r{count, offset + count, 0, 0, 0};
        while (r.count && r.steps < limit && r.count <= tailLimit) {
            if (lane == 0) stats = {};
            __syncthreads();
            const Mode* front = op.data + r.end - r.count;
            Prepare prep{op.shape, front, op.cut, op.split, &stats, false, minFlux, 0.};
            if (lane < r.count) prep(lane);
            __syncthreads();
            Filter filter{op.shape, front, op.split, &stats, op.entries};
            for (int i = lane; i < r.count * faces; i += team) filter(i);
            __syncthreads();
            Transfer send{op.shape, front, op.split, op.entries, {op.data + r.end, &stats, op.size - r.end}};
            for (int i = lane; i < stats.candidates; i += team) send(i);
            __syncthreads();
            Progress p = stats;
            __syncthreads();
            if (p.overflow || p.regions > op.size - r.end) {
                r.overflow = p.overflow;
                break;
            }
            r.count = p.regions;
            r.end += r.count;
            ++r.steps;
            r.tir += p.tir;
        }
        if (lane == 0) *result = r;
#else
        (void)lane;
#endif
    }
};
// Certify long sequences of uncut total reflections in parallel.
// Noncommutative prefix products preserve the order of Jones blocks.
struct Chain {
    Step op;
    int offset, count, limit;
    Run* result;
    EHD void operator()(int lane) const {
#ifdef __CUDA_ARCH__
        __shared__ int stop;
        __shared__ Jones prefix[team];
        __shared__ double delays[team];
        if (lane == 0) stop = limit;
        __syncthreads();
        int slot = lane % count, h = lane / count;
        const Mode& base = op.data[offset + slot];
        Billiard b;
        Mask patch;
        Branch wave;
        const auto& s = *op.shape;
        int face = base.panel % faces;
        bool valid = h < limit && base.wave.value.sq() > op.cut[base.panel / faces] * (1. + 1.e-9) &&
                     b.init(s, face, base.wave.d) && b.segment(s, base.support, h, patch, wave);
        if (h < limit && !valid) atomicMin(&stop, h);
        __syncthreads();
        if (lane == 0) *result = {count, offset + (stop + 1) * count, stop, stop * count, 0};
        if (!stop) return;
        if (h < stop) {
            prefix[lane] = wave.F;
            delays[lane] = wave.optical;
        }
        __syncthreads();
        for (int jump = 1; jump < stop; jump *= 2) {
            Jones z;
            double path = 0.;
            if (h >= jump && h < stop) {
                z = prefix[lane] * prefix[lane - jump * count];
                path = delays[lane] + delays[lane - jump * count];
            }
            __syncthreads();
            if (h >= jump && h < stop) {
                prefix[lane] = z;
                delays[lane] = path;
            }
            __syncthreads();
        }
        if (h >= stop) return;
        patch.n = base.support.n;
        for (int i = 0; i < patch.n; ++i) patch.v[i] = b.at(base.support.v[i], h + 1);
        op.data[offset + count + lane].set(
            base.panel - face + b.side(h + 1),
            {wave.d, base.wave.delay + delays[lane], prefix[lane] * base.wave.value}, patch);
#else
        (void)lane;
#endif
    }
};
struct Transport {
    long long modes = 0, tir = 0, remaining = 0, orbit = 0;
    int depth = 0, resident = 0, parallel = 0, lastDirect = 0, fallbackBatches = 0;
};
inline void check_front(int count, int overflow) {
    if (overflow) throw std::runtime_error("facet patch exceeds vertex capacity");
    if (count < 0) throw std::runtime_error("facet count overflow");
}

inline int propagate(Device& d, const Shape* s, const Light* lights, int batch, int depth, double cutoff,
                     bool compact, Buffer<Mode>& rows, Transport& t, double minFlux = 0.) {
    Buffer<double> threshold(d, batch);
    threshold.clear();
    Buffer<Progress> progress(d, 1);
    Buffer<Run> run(d, 1);
    Buffer<Split> flux(d, tailLimit);
    Buffer<int> pairs(d, faces * tailLimit);
    int offset = 0, level = 0;
    rows.grow(batch * 1024, 0);
    progress.clear();
    d.run(batch * faces, Start{s, lights, {rows.p, progress.p, rows.size}});
    Progress p = progress.one();
    int n = p.regions;
    t.lastDirect = n;
    check_front(n, p.overflow);
    if (!n || n > rows.size) throw std::runtime_error("invalid direct illumination");
    while (n && level < depth) {
        if (n > INT_MAX / (2 * faces * 26)) throw std::runtime_error("front too large, reduce --batch");
        const int end = offset + n;
        if (!d.cpu && compact && level >= 2 && n <= tailLimit && depth - level >= 4) {
            Step op{s, threshold.p, flux.p, pairs.p, rows.p, rows.size};
            int span = std::min({(rows.size - end) / n, team / n, depth - level});
            Run r{};
            if (minFlux == 0. && n <= 4 && span >= 4) {
                d.run(team, Chain{op, offset, n, span, run.p});
                r = run.one();
                t.parallel += r.steps;
            }
            if (!r.steps) {
                d.run(team, Tail{op, offset, n, std::min(tailSteps, depth - level), run.p, minFlux});
                r = run.one();
                check_front(r.count, r.overflow);
                t.resident += r.steps;
            }
            if (r.steps) {
                n = r.count;
                offset = r.end - n;
                level += r.steps;
                t.tir += r.tir;
                continue;
            }
        }
        if (n > flux.size) {
            flux.resize(2 * n);
            pairs.resize(2 * faces * n);
        }
        progress.clear();
        d.run(n, Prepare{s, rows.p + offset, threshold.p, flux.p, progress.p, level == 0, minFlux, cutoff});
        d.run(n * faces, Filter{s, rows.p + offset, flux.p, progress.p, pairs.p});
        for (;;) {
            d.run(4 * n,
                  CompactTransfer{
                      {s, rows.p + offset, flux.p, pairs.p, {rows.p + end, progress.p, rows.size - end}},
                      4 * n});
            p = progress.one();
            check_front(p.regions, p.overflow);
            if (p.regions <= rows.size - end) break;
            if (p.regions > INT_MAX - end) throw std::runtime_error("too many masks, reduce --batch");
            rows.grow(end + p.regions, end);
            p.regions = 0;
            progress.set(&p);
        }
        t.tir += p.tir;
        offset = end;
        n = p.regions;
        ++level;
    }
    t.modes += offset + n;
    t.depth = std::max(t.depth, level - int(!n));
    t.remaining += n;
    return offset + n;
}
} // namespace eik

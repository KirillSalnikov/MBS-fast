#pragma once
#include "diffraction.hpp"
#include "transport.cuh"
#include <vector>

namespace eik {
// Alternative aperture convention. Each illuminated patch generates
// one piece of the negative projected shadow. Visible outgoing parts
// are obtained by tracing backwards through the same cavity opening.
struct Project {
    const Shape* model;
    Mode* rows;
    int count, direct;
    int* overflow;
    double minAperture;
    EHD void operator()(int i) const {
        Mode& r = rows[i];
        if (i < direct) rows[count + i].set(r.panel, r.wave, r.support);
        int face = r.panel % faces;
        const Face& f = model->f[face];
        Branch b[2];
        int n = split(f, r.wave.d, model->n, b);
        int k = dot(f.n, r.wave.d) > 0. ? 1 : 0;
        if (n <= k) {
            r.panel = -1;
            return;
        }
        through_opening(*model, face, -b[k].d, r.support);
        if (r.support.n > Mask::limit) add(overflow);
        if (r.support.area() <= 1.e-17) {
            r.panel = -1;
            return;
        }
        r.wave = {b[k].d, r.wave.delay + b[k].optical, b[k].F * r.wave.value};
        // Area times the Frobenius norm of the equivalent J,K currents.
        // This only culls escaping waves. Never cull the negative shadow.
        if (minAperture > 0.) {
            const double area = r.support.area() * f.jacobian();
            const double c = dot(f.n, r.wave.d);
            if (area * area * r.wave.value.sq() * (1. + c * c) < minAperture * minAperture) r.panel = -1;
        }
    }
};
// Optional convex-hull aperture for imported geometries. Replace only
// the radiating shadow prefix after all real rays have been transported.
struct Screen {
    const Shape* model;
    const Light* lights;
    Mode* rows;
    int offset, direct, count, total;
    EHD void operator()(int i) const {
        if (i < direct) rows[i].panel = -1;
        if (i >= total) return;
        int pose = i / count;
        const auto& f = model->facet(model->count + i % count);
        const auto& l = lights[pose];
        auto& m = rows[offset + i];
        m.panel = -1;
        m.pilot = 0;
        if (dot(l.d, f.n) >= -1.e-12) return;
        m.panel = pose * model->count;
        m.wave = {l.d, 0., incident(l)};
        m.support.full(1);
    }
};
struct Histogram {
    const Shape* model;
    const Mode* mode;
    int* counts;
    EHD void operator()(int i) const {
        if (mode[i].panel >= 0) add(counts + mode[i].panel / model->count);
    }
};
struct PrepareSources {
    const Shape* model;
    const Mode* mode;
    int* next;
    Source* dst;
    int projectedCount;
    int shadowPrefix;
    int screenAt, screenCount;
    EHD void operator()(int i) const {
        const Mode& m = mode[i];
        if (m.panel < 0) return;
        int j = add(next + m.panel / model->count);
        const bool screen = screenCount && i >= screenAt;
        int face = screen ? model->count + (i - screenAt) % screenCount : m.panel % model->count;
        const Wave& w = m.wave;
        if (!projectedCount && !shadowPrefix && !screen) {
            dst[j] = source(*model, face, m.support, w.d, w.value, w.delay, i);
            return;
        }
        const auto& f = model->facet(face);
        bool shadow = screen || (shadowPrefix ? i < shadowPrefix : i >= projectedCount);
        double jac = f.jacobian() * (signed_area(m.support) < 0. ? -1. : 1.);
        if (shadow) jac *= -fabs(dot(w.d, f.n));
        Source a{{}, w.d, w.delay, jac, face, i, shadow};
        a.current.add(shadow ? w.d : f.n, w.d, 1., w.value);
        dst[j] = a;
    }
};
struct Tile {
    int first, end, pose, single;
};
} // namespace eik
#include "mixed.cuh"
namespace eik {
struct Radiation {
    const Shape* shape;
    const Mode* rows;
    const Source* sources;
    const Tile* tiles;
    const Detector* detectors;
    Jones* result;
    int width, stride;
    double kH;
    EHD Jones integrate(int first, int end, const Detector& det) const {
        Jones sum{};
        for (int i = first; i < end; ++i) {
            const auto& a = sources[i];
            sum = sum + radiate(shape->facet(a.face), rows[a.index].support, a, det, kH);
        }
        return sum;
    }
    // Neighbouring GPU lanes read the same polygon for different
    // scattering directions. Only the tile sum uses atomic additions.
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        int p = i % stride;
        if (p >= width) return;
        Tile tile = tiles[i / stride];
        int j = tile.pose * width + p;
        Jones a = integrate(tile.first, tile.end, detectors[j]);
        Jones& out = result[j];
        if (tile.single) {
            out = a;
            return;
        }
        atomicAdd(&out.a.r, a.a.r);
        atomicAdd(&out.a.i, a.a.i);
        atomicAdd(&out.b.r, a.b.r);
        atomicAdd(&out.b.i, a.b.i);
        atomicAdd(&out.c.r, a.c.r);
        atomicAdd(&out.c.i, a.c.i);
        atomicAdd(&out.d.r, a.d.r);
        atomicAdd(&out.d.i, a.d.i);
#else
        (void)i;
#endif
    }
};

// Group the patches once by incidence. All wavelengths and detectors
// share the same mask geometry, Jones coefficients and optical delays.
struct FarField {
    Device& d;
    const Shape* shape;
    const Mode* rows;
    std::vector<int> begin;
    Buffer<Source> src;
    Buffer<Tile> tiles;
    Buffer<Detector> det;
    Buffer<Jones> result;
#ifdef __CUDACC__
    Buffer<Packed> pack{d};
    double packedK = 0.;
    bool apertures = false;
#endif
    bool clearResult = false;
    FarField(Device& dev, const Shape* s, Buffer<Mode>& data, int n, int batch, int shadowCount,
             double minAperture = 0., bool projectedPrefix = false, const Light* sun = nullptr,
             int screenCount = 0)
        : d(dev), shape(s), rows(data.p), begin(batch + 1), src(dev), tiles(dev), det(dev), result(dev) {
#ifdef __CUDACC__
        apertures = shadowCount > 0;
#endif
        int physical = n;
        if (screenCount) {
            if (!projectedPrefix || !sun || shadowCount <= 0 || shadowCount > n)
                throw std::logic_error("shadow hull requires projected mesh transport");
            if (screenCount > (INT_MAX - n) / batch)
                throw std::runtime_error("shadow screen too large, reduce --batch");
            int extra = batch * screenCount;
            data.grow(n + extra, n);
            rows = data.p;
            d.run(std::max(extra, shadowCount), Screen{s, sun, data.p, n, shadowCount, screenCount, extra});
            n += extra;
        } else if (shadowCount && !projectedPrefix) {
            data.grow(n + shadowCount, n);
            rows = data.p;
            Buffer<int> errors(d, 1);
            errors.clear();
            d.run(n, Project{s, data.p, n, shadowCount, errors.p, minAperture});
            if (errors.one()) throw std::runtime_error("projected patch exceeds vertex capacity");
            n += shadowCount;
        }
        Buffer<int> cursor(d, batch);
        cursor.clear();
        d.run(n, Histogram{shape, rows, cursor.p});
        cursor.get(begin.data() + 1, batch);
        for (int i = 0; i < batch; ++i) begin[i + 1] += begin[i];
        if (begin.back() < 1 || begin.back() > n) throw std::runtime_error("invalid incidence groups");
        src.resize(begin.back());
        cursor.set(begin.data());
        d.run(n, PrepareSources{shape, rows, cursor.p, src.p, shadowCount ? physical : 0,
                                projectedPrefix ? shadowCount : 0, physical, screenCount});
        if (!d.cpu) {
            std::vector<Tile> jobs;
            constexpr int span = 64;
            // A single tile owns all detector writes for its incidence.
            // Zero the buffer only if a group is empty or needs atomics.
            for (int i = 0; i < batch; ++i) {
                int n = begin[i + 1] - begin[i];
                clearResult |= n == 0 || n > span;
                for (int j = begin[i]; j < begin[i + 1]; j += span)
                    jobs.push_back({j, std::min(j + span, begin[i + 1]), i, n <= span});
            }
            tiles.resize(jobs.size());
            tiles.set(jobs.data());
        }
    }
#ifdef __CUDACC__
    void preparePacked(double kH) {
        if (packedK != kH) {
            pack.resize(src.size);
            if (apertures)
                d.run(src.size, Pack<true>{shape, rows, src.p, pack.p, kH});
            else
                d.run(src.size, Pack<false>{shape, rows, src.p, pack.p, kH});
            packedK = kH;
        }
    }
#endif
    void launch(int width, double kH, bool mixed) {
        const int stride = (width + 31) / 32 * 32;
        if (tiles.size > INT_MAX / stride)
            throw std::runtime_error("too many detector tiles, reduce --batch");
#ifdef __CUDACC__
        if (clearResult) result.clear();
        if (mixed) {
            preparePacked(kH);
            if (apertures)
                d.run(tiles.size * stride, Mixed<true>{pack.p, tiles.p, det.p, result.p, width, stride});
            else
                d.run(tiles.size * stride, Mixed<false>{pack.p, tiles.p, det.p, result.p, width, stride});
            return;
        }
#else
        (void)mixed;
#endif
        d.run(tiles.size * stride,
              Radiation{shape, rows, src.p, tiles.p, det.p, result.p, width, stride, kH});
    }
    void evaluate(const std::vector<Detector>& obs, int width, double kH, std::vector<Jones>& values,
                  bool mixed = false) {
        const int n = int(obs.size());
        values.resize(n);
        int stride = (width + 31) / 32 * 32;
        Radiation job{shape, rows, src.p, tiles.p, nullptr, nullptr, width, stride, kH};
        if (d.cpu) {
#pragma omp parallel for schedule(dynamic, 4)
            for (int j = 0; j < n; ++j) {
                int i = j / width;
                values[j] = job.integrate(begin[i], begin[i + 1], obs[j]);
            }
        } else {
            det.resize(n);
            result.resize(n);
            det.set(obs.data());
            launch(width, kH, mixed);
            result.get(values.data(), n);
        }
        for (int j = 0; j < n; ++j) {
            values[j] = obs[j].finish(values[j], kH);
            if (!std::isfinite(values[j].sq())) throw std::runtime_error("nonfinite far field");
        }
    }
};
} // namespace eik

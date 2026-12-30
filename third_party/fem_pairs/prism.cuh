#pragma once
#include "orbit.cuh"
namespace eik {
// In a convex prism only the reflected wave can remain inside. Once a
// wave leaves it sees clear space. Store only visible apertures and the
// two consecutive layers of interior footprints.
struct PrismStats {
    Progress footprint, visible;
    unsigned long long visits, tir, orbit;
    int depth, atLimit;
};
// A convex imported mesh and a solid hexagon have the same topology
// of branches. The known prism topology visits at most four candidate faces at each reflection.
struct StartMesh {
    const Shape* model;
    const Light* lights;
    Append dst;
    EHD void operator()(int i) const {
        const Light& l = lights[i / model->count];
        const Face& f = model->panels[i % model->count];
        if (dot(f.n, l.d) >= -1.e-12) return;
        Mask m;
        m.fullFace(f, model->rims);
        dst.put(i, {l.d, 0., incident(l)}, m);
    }
};
// Convexity ensures t >= 0. For a solid hexagon the only exits are the
// opposite cap and the six rectangular walls. A half-space containing
// every sender vertex contains the entire affine image. Only cut against
// the remaining edges. A complete image finishes the candidate search.
EHD bool prismExit(const Face& f, const Face& g, Vec d, const Mask& input, Mask& m) {
    Projection h(f, g, d, dot(g.n, d));
    unsigned outside = 15u, touched = 0u;
    for (int i = 0; i < input.n; ++i) {
        UV v = input.v[i];
        double x = h.x(v), y = h.y(v);
        unsigned bits =
            unsigned(x < 0.) | (unsigned(y < 0.) << 1) | (unsigned(x > 1.) << 2) | (unsigned(y > 1.) << 3);
        outside &= bits;
        touched |= bits;
    }
    if (outside) {
        m.n = 0;
        return false;
    }
    if (!touched && !g.hex) {
        m.n = input.n;
        for (int i = 0; i < m.n; ++i) m.v[i] = {h.x(input.v[i]), h.y(input.v[i])};
        return true;
    }
    m.copy_active(input);
    if (g.hex)
        h.hexagon(m);
    else {
        const Line one{0., 0., 1.};
        if (touched & 1u) m.crop(h.x);
        if (touched & 2u) m.crop(h.y);
        if (touched & 4u) m.crop(one - h.x);
        if (touched & 8u) m.crop(one - h.y);
    }
    h.project(m);
    return false;
}
// Select the same pilot paths in every level of the multilevel estimator.
// Only the azimuth density sees this extra threshold. Physical apertures
// are included according to their own level, with the original amplitude.
struct Guide {
    int depth = -1;
    double flux = 0., aperture = 0.;
};
// A pair of opposing normals has at most one outgoing wall.
EHD int prismTarget(const Shape* model, int from, Vec d, int k) {
    if (k == 3) return d.z > 0. ? 0 : 12;
    int q = (from + 3 + (k == 0 ? 0 : (k == 1 ? -1 : 1))) % 6;
    if (dot(model->f[6 + q].n, d) < 0.) q = q >= 3 ? q - 3 : q + 3;
    return 6 + q;
}
template <bool imported> struct WalkPrism {
    const Shape* model;
    const Mode* front;
    double* cutoff;
    bool direct, last;
    double tau, minFlux, minAperture;
    Append inside, exit;
    Guide guide;
    EHD void operator()(int i) const {
        const Mode& u = front[i];
        const int count = imported ? model->count : faces;
        const int from = u.panel % count;
        const Face& f = imported ? model->panels[from] : model->f[from];
        const auto& m = u.support;
        const auto& w = u.wave;
        double area = m.area() * f.jacobian();
        Branch b[2];
        int n = split(f, w.d, model->n, b);
        if (direct)
            for (int j = 0; j < n; ++j) raiseCutoff(cutoff + u.panel / count, tau * b[j].F.sq());
        int out = direct ? 0 : 1;
        if (out < n) {
            const auto& ray = b[out];
            Jones A = ray.F * w.value;
            double c = dot(ray.d, f.n);
            if (area * area * A.sq() * (1. + c * c) >= minAperture * minAperture)
                exit.put(u.panel, {ray.d, w.delay + ray.optical, A}, m,
                         guide.depth >= 0 && (direct || u.pilot) &&
                             area * area * A.sq() * (1. + c * c) >= guide.aperture * guide.aperture);
        }
        if (last) return;
        if (n == 1) add(&inside.stats->tir);
        int in = direct ? 1 : 0;
        if (in >= n) return;
        auto& ray = b[in];
        Jones A = ray.F * w.value;
        double power = A.sq();
        if (power == 0. || (!direct && (power < cutoff[u.panel / count] ||
                                        area * power * model->n * fabs(dot(ray.d, f.n)) < minFlux)))
            return;
        bool guided = guide.depth > 0 &&
                      (direct || (u.pilot && area * power * model->n * fabs(dot(ray.d, f.n)) >= guide.flux));
        Wave next{ray.d, w.delay + ray.optical, A};
        Bounds bound{};
        if constexpr (imported) bound = Bounds::of(f, m);
        // A pair of opposing side normals can contain at most one
        // outgoing face. The near-tangent exclusion in intersects is
        // much larger than roundoff when constructing the six normals.
        for (int k = 0; k < (imported ? count : 4); ++k) {
            int face = k;
            if constexpr (!imported) face = prismTarget(model, from, next.d, k);
            if (face == from) continue;
            const auto& g = imported ? model->panels[face] : model->f[face];
            if constexpr (imported) {
                if (!intersects(g, next.d, true, bound)) continue;
            } else if (dot(g.n, next.d) <= 1.e-12)
                continue;
            Mask target;
            bool complete = false;
            if constexpr (imported) {
                target.copy_active(m);
                push(f, g, next.d, dot(g.n, next.d), target, model->rims);
            } else
                complete = prismExit(f, g, next.d, m, target);
            if (target.n > Mask::limit || target.area() > 1.e-17)
                inside.put(u.panel - from + face, next, target, guided);
            if (complete) break;
        }
    }
};
// Consume a short unbranched path in one worker. On a split, enqueue
// every child with its physical depth. The guide is already complete,
// so the pilot slot is free on this otherwise private interior front.
struct WalkChain {
    const Shape* model;
    const Mode* front;
    double* cutoff;
    int first, depth, step;
    PrismStats* stats;
    double minFlux, minAperture;
    Append inside, exit;
    EHD void operator()(int i) const {
        auto& it = front[i];
        int panel = it.panel;
        int orientation = panel / faces;
        Wave w = it.wave;
        Mask m;
        m.copy_active(it.support);
        int start = first ? first : it.pilot;
        int level = start, tir = 0, orbit = 0;
        for (;;) {
            int from = panel % faces;
            const auto& f = model->f[from];
            double area = m.area() * f.jacobian();
            Branch b[2];
            int n = split(f, w.d, model->n, b);
            if (n == 2) {
                auto& ray = b[1];
                Jones A = ray.F * w.value;
                double c = dot(ray.d, f.n);
                if (area * area * A.sq() * (1. + c * c) >= minAperture * minAperture)
                    exit.put(panel, {ray.d, w.delay + ray.optical, A}, m, 0);
            }
            if (level == depth) {
                add(&stats->atLimit);
                break;
            }
            if (!n) break;
            tir += int(n == 1);
            auto& ray = b[0];
            Jones A = ray.F * w.value;
            double power = A.sq();
            if (power == 0. || power < cutoff[orientation] ||
                area * power * model->n * fabs(dot(ray.d, f.n)) < minFlux)
                break;
            if (n == 1) {
                int advanced =
                    circuit(model, from, m, w, ray, depth - level, cutoff[orientation], minFlux, area);
                if (advanced > 0) {
                    level += advanced;
                    orbit += advanced;
                    tir += advanced - 1;
                    continue;
                }
            }
            Wave next{ray.d, w.delay + ray.optical, A};
            bool nextStep = false;
            for (int k = 0; k < 4; ++k) {
                int face = prismTarget(model, from, next.d, k);
                if (face == from) continue;
                const auto& g = model->f[face];
                if (dot(g.n, next.d) <= 1.e-12) continue;
                Mask target;
                bool complete = prismExit(f, g, next.d, m, target);
                if (target.n > Mask::limit || target.area() > 1.e-17) {
                    int nextPanel = orientation * faces + face;
                    if (complete && level + 1 < start + step && target.good()) {
                        nextStep = true;
                        m.copy_active(target);
                        w = next;
                        panel = nextPanel;
                    } else
                        inside.put(nextPanel, next, target, level + 1);
                }
                if (complete) break;
            }
            if (!nextStep) break;
            ++level;
        }
#ifdef __CUDA_ARCH__
        if (tir) atomicAdd(&stats->tir, static_cast<unsigned long long>(tir));
        if (level > start) atomicAdd(&stats->visits, static_cast<unsigned long long>(level - start));
        if (orbit) atomicAdd(&stats->orbit, static_cast<unsigned long long>(orbit));
        atomicMax(&stats->depth, level);
#else
        stats->visits += level - start;
        stats->tir += tir;
        stats->orbit += orbit;
        if (stats->depth < level) stats->depth = level;
#endif
    }
};
template <bool imported = false>
inline int prism(Device& d, const Shape* s, const Light* lights, int batch, int depth, double tau,
                 Buffer<Mode>& rows, Transport& t, double minFlux, double minAperture, int nfaces = faces,
                 Guide guide = {}, int cycles = -1) {
    Buffer<Mode> left(d, 64 * batch), right(d, 64 * batch);
    Buffer<Mode>* front = &left;
    Buffer<Mode>* next = &right;
    Buffer<double> threshold(d, batch);
    threshold.clear();
    Buffer<PrismStats> stats(d, 1);
    stats.clear();
    rows.grow(batch * std::max(32, nfaces), 0);
    if constexpr (imported)
        d.run(batch * nfaces, StartMesh{s, lights, {rows.p, &stats.p->footprint, rows.size}});
    else
        d.run(batch * faces, Start{s, lights, {rows.p, &stats.p->footprint, rows.size}});
    auto direct = stats.one().footprint;
    // A copy of each illuminated patch starts the exit list. These
    // are the negative shadow, not additional reflected light.
    int count = direct.regions, available = count;
    check_front(count, direct.overflow);
    if (!count || count > rows.size) throw std::runtime_error("invalid direct illumination");
    t.lastDirect = count;
    const int step = cycles > 0 || (cycles < 0 && d.cpu) ? (d.cpu ? 8 : 2) : 0;
    const int start = std::max(guide.depth + 1, 24);
    for (int level = 0; count; level++) {
        const bool fuse = step > 1 && level >= start && !imported && depth >= start + 6;
        // Repeat the current layer if either buffer is too small.
        // On retry only completed output and the current input are live.
        PrismStats r;
        for (;;) {
            stats.clear();
            if (fuse)
                d.run(count, WalkChain{s,
                                       front->p,
                                       threshold.p,
                                       level == start ? start : 0,
                                       depth,
                                       step,
                                       stats.p,
                                       minFlux,
                                       minAperture,
                                       {next->p, &stats.p->footprint, next->size},
                                       {rows.p + available, &stats.p->visible, rows.size - available}});
            else
                d.run(count,
                      WalkPrism<imported>{s,
                                          level ? front->p : rows.p,
                                          threshold.p,
                                          level == 0,
                                          level == depth,
                                          tau,
                                          minFlux,
                                          minAperture,
                                          {next->p, &stats.p->footprint, next->size},
                                          {rows.p + available, &stats.p->visible, rows.size - available},
                                          {guide.depth - level, guide.flux, guide.aperture}});
            r = stats.one();
            check_front(r.footprint.regions, r.footprint.overflow);
            check_front(r.visible.regions, r.visible.overflow);
            if (r.footprint.regions <= next->size && r.visible.regions <= rows.size - available) break;
            if (r.visible.regions > INT_MAX - available)
                throw std::runtime_error("too many exits, reduce --batch");
            rows.grow(available + r.visible.regions, available);
            next->grow(r.footprint.regions, 0);
        }
        t.modes += count + r.visits;
        t.depth = std::max(t.depth, fuse ? r.depth : level);
        t.tir += r.footprint.tir + r.tir;
        t.orbit += r.orbit;
        if (fuse)
            t.remaining += r.atLimit;
        else if (level == depth)
            t.remaining += count;
        available += r.visible.regions;
        std::swap(front, next);
        count = r.footprint.regions;
    }
    return available;
}
} // namespace eik

#pragma once
#include "mask.hpp"
#include "optics.hpp"

namespace eik {
// Geometry of a sequence of lossless internal reflections on consecutive
// vertical faces. In coordinates tied to the side, two reflections give
// the same direction and an affine translation. A certified step never
// clips the support and keeps the entire connecting volume in ice.
struct Map2 {
    Line u, v;
    EHD UV operator()(UV p) const { return {u(p), v(p)}; }
};
EHD Map2 change_side(const Face& f, const Face& g, Vec d) {
    double h = dot(g.n, d);
    Vec a = d * (-1. / h);
    Vec u = f.u + a * dot(g.n, f.u), v = f.v + a * dot(g.n, f.v);
    UV c = g.project(f.a + a * dot(g.n, f.a - g.a));
    return {{dot(u, g.dualU), dot(v, g.dualU), c.x}, {dot(u, g.dualV), dot(v, g.dualV), c.y}};
}
EHD Vec reflected(const Face& f, Vec d) {
    return unit(d - f.n * (2. * dot(f.n, d)));
}
struct Billiard {
    int face, sign;
    Map2 first;
    UV jump;
    Vec d0, d1;
    EHD int side(int h) const { return 6 + (face + sign * (h % 6)) % 6; }
    EHD bool init(const Shape& s, int i, Vec d) {
        face = i;
        d0 = d;
        if (i / 6 != 1 || dot(s.f[i].n, d) <= 1.e-10) return false;
        sign = dot(s.f[i].u, d) > 0. ? -1 : 1;
        const Face& f = s.f[i];
        const Face& g = s.f[side(1)];
        const Face& h = s.f[side(2)];
        d1 = reflected(f, d);
        Vec d2 = reflected(g, d1);
        if (dot(g.n, d1) <= 1.e-9 || dot(h.n, d2) <= 1.e-9) return false;
        first = change_side(f, g, d1);
        Map2 second = change_side(g, h, d2);
        jump = second(first({0., 0.}));
        // Guard the translation identity even for nearly grazing incidence.
        UV a = second(first({1., 0.})), b = second(first({0., 1.}));
        return fabs(a.x - jump.x - 1.) + fabs(a.y - jump.y) + fabs(b.x - jump.x) + fabs(b.y - jump.y - 1.) <
               2.e-12;
    }
    EHD UV at(UV v, int h) const {
        int q = h / 2;
        UV w = {v.x + q * jump.x, v.y + q * jump.y};
        return h % 2 ? first(w) : w;
    }
    EHD Vec direction(const Shape& s, int h) const {
        Vec d = h % 2 ? d1 : d0;
        // A two-side advance rotates the body's horizontal axes by
        // +/- 120 degrees. Use dot products to avoid large angles.
        const auto& a = s.f[side(h % 2)].n;
        const auto& b = s.f[side(h)].n;
        double c = dot(a, b), sn = a.x * b.y - a.y * b.x;
        return unit({d.x * c - d.y * sn, d.x * sn + d.y * c, d.z});
    }
    // Project on the common corner bisector. At vertical coordinate v
    // the two disjoint cavities have support <= max(0,1-2 min(v,1-v)/mu)
    // in radius units. Both half-space tests are linear, hence checking
    // the end vertices certifies the convex hull of each swept mask.
    EHD bool clear(UV p, bool target, double mu) const {
        constexpr double guard = 2.e-10;
        if (p.x <= guard || p.x >= 1. - guard || p.y <= guard || p.y >= 1. - guard) return false;
        double away = ((sign > 0) != target) ? p.x : 1. - p.x;
        return fmin(p.y, 1. - p.y) > mu * .25 * away + guard;
    }
    EHD bool segment(const Shape& s, const Mask& start, int h, Mask& src, Branch& out) const {
        int i = side(h);
        Vec d = direction(s, h);
        Branch b[2];
        if (dot(s.f[i].n, d) <= 1.e-10 || split(s.f[i], d, s.n, b) != 1 || !b[0].ice) return false;
        out = b[0];
        if (norm2(out.d - direction(s, h + 1)) > 1.e-24) return false;
        src.n = start.n;
        for (int k = 0; k < start.n; ++k) {
            UV v = start.v[k];
            UV a = at(v, h), c = at(v, h + 1);
            if (!clear(a, false, s.mu) || !clear(c, true, s.mu)) return false;
            src.v[k] = a;
        }
        // Inside both rectangles, travel between two distinct sides is
        // forward since the post-reflection ray points into the prism.
        return src.area() > 1.e-13;
    }
};
} // namespace eik

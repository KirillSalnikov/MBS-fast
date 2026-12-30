#pragma once
#include "model.hpp"

namespace eik {
// An indicator times a plane carrier is a basis function of the lifted
// surface operator. The continuous polygon clips the envelope without
// sampling either the discontinuity or the oscillating carrier.
struct Line {
    double a, b, c;
    EHD double operator()(UV v) const { return a * v.x + b * v.y + c; }
    EHD Line operator-() const { return {-a, -b, -c}; }
    EHD Line operator-(Line q) const { return {a - q.a, b - q.b, c - q.c}; }
};
EHD Line restrict_plane(const Face& f, Vec origin, Vec normal) {
    return {dot(f.u, normal), dot(f.v, normal), dot(f.a - origin, normal)};
}
EHD UV cut(UV x, UV y, double a, double b) {
    // Endpoints are known to be on different sides.
    double t = a / (a - b);
    return {x.x + (y.x - x.x) * t, x.y + (y.y - x.y) * t};
}
struct Mask {
    static constexpr int limit = 16;
    UV v[limit];
    int n;
    EHD void copy_active(const Mask& src) {
        n = src.n;
        for (int i = 0; i < lo(n, limit); ++i) v[i] = src.v[i];
    }
    EHD void fullFace(const Face& f, const Rim* rims) {
        if (f.rim < 0) return full(f.tri);
        const Rim& b = rims[f.rim];
        n = b.count;
        for (int i = 0; i < n; ++i) v[i] = b.v[i];
    }
    EHD void full(int tri) {
        n = 4 - tri;
        v[0] = {0., 0.};
        v[1] = {1., 0.};
        v[2] = {1. - tri, 1.};
        v[3] = {0., 1.};
    }
    EHD static bool coincident(UV x, UV y) { return fabs(x.x - y.x) + fabs(x.y - y.y) < 2.e-13; }
    EHD void append(UV p) {
        if (n > 0 && n <= limit && coincident(v[n - 1], p)) return;
        if (n < limit) v[n] = p;
        ++n;
    }
    EHD bool good() const { return n >= 3 && n <= limit; }
    EHD double area() const {
        if (!good()) return 0.;
        double r = 0.;
        for (int i = 1; i < n - 1; ++i) {
            const auto x = v[0], y = v[i], z = v[i + 1];
            r += (y.x - x.x) * (z.y - x.y) - (z.x - x.x) * (y.y - x.y);
        }
        return .5 * fabs(r);
    }
    // Grazing projection can split a corner into two nearly coincident
    // vertices. The tiny connecting edge has an unreliable normal.
    // Ignore it for point classification only. Resnapping the polygon
    // here can move a real discontinuity after many more reflections.
    EHD bool contains(UV x) const {
        bool a = false, b = false;
        for (int i = 0, j = n - 1; i < n; j = i++) {
            if (fabs(v[i].x - v[j].x) + fabs(v[i].y - v[j].y) < hit_eps) continue;
            double t = (v[i].x - v[j].x) * (x.y - v[j].y) - (v[i].y - v[j].y) * (x.x - v[j].x);
            a |= t > 0.;
            b |= t < 0.;
            if (a && b) return false;
        }
        return a != b;
    }
    // Return 0 entirely inside, 1 entirely outside, 2 cut, w.r.t. h>=0.
    EHD int classify(Line h) const {
        bool a = false, b = false;
        for (int i = 0; i < n; ++i) {
            double r = h(v[i]);
            a |= r >= 0.;
            b |= r < 0.;
        }
        return b ? (a ? 2 : 1) : 0;
    }
    EHD void crop(Line h) {
        if (!good()) return;
        int kind = classify(h);
        if (!kind) return;
        if (kind == 1) {
            n = 0;
            return;
        }
        Mask out;
        out.n = 0;
        UV q = v[n - 1];
        double a = h(q);
        for (int i = 0; i < n; ++i) {
            UV p = v[i];
            double b = h(p);
            if ((a < 0. && b > 0.) || (a > 0. && b < 0.)) out.append(cut(q, p, a, b));
            if (b >= 0.) out.append(p);
            a = b;
            q = p;
        }
        n = out.n;
        if (n > 1 && n <= limit && coincident(out.v[0], out.v[n - 1])) --n;
        for (int i = 0; i < lo(n, limit); ++i) v[i] = out.v[i];
    }
};
// Clip the incident distribution through the hexagonal opening of a
// cavity. The other six (vertical) physical sides are fully illuminated
// on the front side. No ray history or MBS geometry is used.
EHD void through_opening(const Shape& s, int i, Vec d, Mask& m) {
    const auto& f = s.f[i];
    if (dot(f.n, d) >= -1.e-12) {
        m.n = 0;
        return;
    }
    if (!f.tri || s.mu == 0.) return;
    int side = i < 6 ? 1 : -1;
    if (side * d.z >= -1.e-12) {
        m.n = 0;
        return;
    }
    for (int k = 6; k < 12 && m.good(); ++k) {
        const auto& g = s.f[k];
        // Back projection to z=side/2 must lie in the cap.
        Vec normal = -g.n + Vec{0, 0, dot(g.n, d) / d.z};
        Vec a = {g.a.x, g.a.y, .5 * side};
        m.crop(restrict_plane(f, a, normal));
    }
}
EHD void sunlight(const Shape& s, int i, Vec d, Mask& m) {
    if (s.f[i].hex) {
        m.n = 6;
        m.v[0] = {1., .5};
        m.v[1] = {.75, 1.};
        m.v[2] = {.25, 1.};
        m.v[3] = {0., .5};
        m.v[4] = {.25, 0.};
        m.v[5] = {.75, 0.};
    } else
        m.full(s.f[i].tri);
    through_opening(s, i, d, m);
}
// Orthographic projection and target aperture. Projection is applied
// after clipping in sender coordinates to handle grazing transitions.
struct Projection {
    Line t, x, y;
    EHD Projection(const Face& f, const Face& g, Vec d, double dn) {
        t = {-dot(f.u, g.n) / dn, -dot(f.v, g.n) / dn, dot(g.a - f.a, g.n) / dn};
        Vec off = f.a + d * t.c, du = f.u + d * t.a, dv = f.v + d * t.b;
        auto q = g.project(off);
        x = {dot(du, g.dualU), dot(dv, g.dualU), q.x};
        y = {dot(du, g.dualV), dot(dv, g.dualV), q.y};
    }
    EHD void polygon(Mask& m, const Rim& rim) const {
        for (int i = 0, j = rim.count - 1; i < rim.count && m.good(); j = i++) {
            UV a = rim.v[j], b = rim.v[i];
            double u = b.x - a.x, v = b.y - a.y;
            m.crop({u * y.a - v * x.a, u * y.b - v * x.b, u * (y.c - a.y) - v * (x.c - a.x)});
        }
    }
    EHD void hexagon(Mask& m) const {
        // |2x - 1| + |y - 1/2| <= 1 and 0 <= y <= 1.
        m.crop(y);
        m.crop(Line{0., 0., 1.} - y);
        Line x2{2. * x.a, 2. * x.b, 2. * x.c};
        m.crop(Line{0., 0., 2.5} - x2 - y);
        m.crop(x2 - (-y) - Line{0., 0., .5});
        m.crop(Line{0., 0., 1.5} - x2 - (-y));
        m.crop(x2 - y - Line{0., 0., -.5});
    }
    EHD void project(Mask& m) const {
        if (m.good())
            for (int k = 0; k < m.n; ++k) {
                UV p = m.v[k];
                m.v[k] = {x(p), y(p)};
            }
    }
};
EHD void push(const Face& f, const Face& g, Vec d, double dn, Mask& m, const Rim* rims = nullptr) {
    Projection h(f, g, d, dn);
    const Line one{0., 0., 1.};
    m.crop(h.t);
    if (g.rim >= 0)
        h.polygon(m, rims[g.rim]);
    else if (g.hex)
        h.hexagon(m);
    else {
        m.crop(h.x);
        m.crop(h.y);
        if (g.tri)
            m.crop(one - h.x - h.y);
        else {
            m.crop(one - h.x);
            m.crop(one - h.y);
        }
    }
    h.project(m);
}
// The two removed volumes are convex pyramids. A projected edge is
// part of the silhouette iff the two adjacent normals straddle d.
// Each resulting line bounds a closed half-plane of the shadow.
struct Silhouette {
    Line h[12];
    int n;
    EHD void edge(Vec a, Vec b, Vec inside, Vec d, const Face& target) {
        Vec normal = cross(b - a, d);
        double sign = dot(normal, inside - a);
        if (fabs(sign) < 1.e-18) return;
        h[n++] = restrict_plane(target, a, sign > 0. ? normal : -normal);
    }
    EHD void build(const Shape& s, Vec d, int side, const Face& target) {
        n = 0;
        int start = side > 0 ? 0 : 12;
        Vec inside = {0., 0., side * (.5 - s.mu * .125)};
        const bool cap = -d.z * side > 0.;
        bool prior = dot(s.f[start + 5].n, d) > 0.;
        for (int i = start; i < start + 6; ++i) {
            const auto& f = s.f[i];
            bool front = dot(f.n, d) > 0.;
            if (front != prior) edge(f.a, f.a + f.v, inside, d, target);
            if (front != cap) edge(f.a, f.a + f.u, inside, d, target);
            prior = front;
        }
    }
};
// A shared edge has zero area. Its endpoint signs can change under fused
// arithmetic. A spurious split changes the partition of an entire footprint,
// hence also which pieces survive a per-patch throughput threshold.
EHD int shadowClass(const Mask& m, Line h) {
    double eps = 2.e-12 * (fabs(h.a) + fabs(h.b) + fabs(h.c));
    bool pos = false, neg = false;
    for (int i = 0; i < m.n; ++i) {
        const double r = h(m.v[i]);
        pos |= r > eps;
        neg |= r < -eps;
    }
    return neg ? (pos ? 2 : 1) : 0;
}
// Difference of convex masks. Do not cut a mask into pieces if a single
// separating line suffices. Emitted masks are disjoint up to boundaries.
template <class Sink> EHD void subtract(Mask& m, const Silhouette& shadow, Sink& emit) {
    if (!m.good()) {
        if (m.n > Mask::limit) emit(m);
        return;
    }
    for (int i = 0; i < shadow.n; ++i)
        if (shadowClass(m, shadow.h[i]) == 1) {
            emit(m);
            return;
        }
    for (int i = 0; i < shadow.n && m.good(); ++i) {
        auto h = shadow.h[i];
        int cls = shadowClass(m, h);
        if (cls == 0) continue;
        if (cls == 1) {
            emit(m);
            return;
        }
        Mask part;
        part.copy_active(m);
        part.crop(-h);
        if (part.n > Mask::limit || part.area() > 1.e-17) emit(part);
        m.crop(h);
    }
    if (m.n > Mask::limit) emit(m);
}
template <class Sink> struct SecondCut {
    const Silhouette& silhouette;
    Sink& emit;
    EHD void operator()(Mask& m) { subtract(m, silhouette, emit); }
};
// The vertical side coordinate v runs from the top rim to the bottom
// rim. A straight segment attains its largest (smallest) z at one of
// the two ends. A pit whose apex is beyond that extremum cannot shadow
// the transfer. Testing the whole source patch is conservative.
EHD bool reachesPit(const Mask& side, double depth, bool top) {
    for (int k = 0; k < side.n; ++k) {
        double y = side.v[k].y;
        if ((top ? y : 1. - y) <= .5 * depth + 1.e-10) return true;
    }
    return false;
}
// Segment visibility. An endpoint on a pit face excludes an obstruction
// by that same convex pit. A side endpoint is an extreme point of the
// line segment in the outer prism. With one pit endpoint the opposite
// pit can intervene only if dz points from the sender towards it, or
// from it towards the receiver. These tests are specific to this shape.
template <class Sink>
EHD void visible(const Shape& s, const Mask& src, int i, int j, Vec d, bool ice, Sink& emit) {
    if (i == j) return;
    const int a = i / 6, b = j / 6;
    if (ice ? (a == b && a != 1) : (a == 1 || a != b)) return;
    const Face& g = s.f[j];
    double den = dot(g.n, d);
    if ((ice ? den : -den) <= 1.e-12) return;
    if (a + b == 2 && a != 1 && ((a == 0 ? 1 : -1) * d.z >= 0.)) return;
    Mask m;
    m.copy_active(src);
    push(s.f[i], g, d, den, m);
    if (m.n > Mask::limit) {
        emit(m);
        return;
    }
    if (m.area() <= 1.e-17) return;
    bool top = ice && s.mu > 0. && a != 0 && b != 0 && (a != 2 || d.z > 0.) && (b != 2 || d.z < 0.);
    bool bottom = ice && s.mu > 0. && a != 2 && b != 2 && (a != 0 || d.z < 0.) && (b != 0 || d.z > 0.);
    if (top && (d.z > 0. ? b : a) == 1) top = reachesPit(d.z > 0. ? m : src, s.mu, true);
    if (bottom && (d.z < 0. ? b : a) == 1) bottom = reachesPit(d.z < 0. ? m : src, s.mu, false);
    if (!top && !bottom) {
        emit(m);
        return;
    }
    Silhouette h;
    h.build(s, d, top ? 1 : -1, g);
    if (!top || !bottom) {
        subtract(m, h, emit);
        return;
    }
    Silhouette k;
    k.build(s, d, -1, g);
    SecondCut<Sink> both{k, emit};
    subtract(m, h, both);
}
} // namespace eik

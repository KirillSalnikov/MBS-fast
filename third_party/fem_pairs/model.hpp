#pragma once
// Dimensionless body frame. Lengths are in units of column height.
// The carrier phase at x is exp(i kH m d.x), m = n (ice) or 1 (air).
#include <algorithm>
#include <cmath>
#include <stdexcept>
#ifdef __CUDACC__
#define EHD __host__ __device__ inline
#else
#define EHD inline
#endif

namespace eik {
constexpr double pi = 3.14159265358979323846264338327950;
constexpr int faces = 18;
constexpr double hit_eps = 1e-10;
struct Vec {
    double x, y, z;
    EHD Vec operator+(Vec q) const { return {x + q.x, y + q.y, z + q.z}; }
    EHD Vec operator-(Vec q) const { return {x - q.x, y - q.y, z - q.z}; }
    EHD Vec operator-() const { return {-x, -y, -z}; }
    EHD Vec operator*(double a) const { return {x * a, y * a, z * a}; }
};
EHD double dot(Vec a, Vec b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
EHD Vec cross(Vec a, Vec b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
EHD double norm2(Vec a) {
    return dot(a, a);
}
EHD Vec unit(Vec a) {
    return a * (1. / sqrt(norm2(a)));
}
EHD int lo(int a, int b) {
    return a < b ? a : b;
}
EHD int hi(int a, int b) {
    return a > b ? a : b;
}

struct UV {
    double x, y;
};
// A planar convex polygon in an orthonormal bounding box. Keep
// its unit-square chart when projecting a mask between arbitrary planes.
struct Rim {
    static constexpr int limit = 8;
    UV v[limit];
    int count;
    EHD bool inside(UV q) const {
        for (int i = 0, j = count - 1; i < count; j = i++) {
            UV p = v[j], r = v[i];
            if ((r.x - p.x) * (q.y - p.y) - (r.y - p.y) * (q.x - p.x) < -hit_eps) return false;
        }
        return true;
    }
};
struct Face {
    Vec a, u, v, n, dualU, dualV;
    int rim = -1;
    bool tri = false;
    bool hex = false, hull = false, subdivided = false;
    double area;
    EHD double jacobian() const {
        return rim < 0 ? area * (hex ? 4. / 3. : 1. + tri) : sqrt(norm2(cross(u, v)));
    }
    EHD Vec point(double x, double y) const { return a + u * x + v * y; }
    EHD UV project(Vec x) const { return {dot(x - a, dualU), dot(x - a, dualV)}; }
    EHD bool inside(UV q) const {
        return q.x >= -hit_eps && q.y >= -hit_eps && q.x <= 1. + hit_eps && q.y <= 1. + hit_eps &&
               (!tri || q.x + q.y <= 1. + hit_eps) &&
               (!hex || 2. * fabs(q.x - .5) + fabs(q.y - .5) <= 1. + hit_eps);
    }
};
struct Domain {
    double cosineRange = 1., gammaRange = pi / 6.;
    bool mirror = true;
    static Domain sphere() { return {2., 2. * pi, false}; }
};
struct Shape {
    Face f[faces];
    double n, mu, req;
    const Face* panels = nullptr;
    const Rim* rims = nullptr;
    int count = faces;
    EHD const Face& facet(int i) const { return panels ? panels[i] : f[i]; }
    void attach(const Face* p, int n, double radius, const Rim* data = nullptr) {
        rims = data;
        panels = p;
        count = n;
        req = radius;
    }
    // Search from a boundary point along a *single* segment. Skip the
    // starting face. The next normal points along the ray inside the ice.
    EHD int next(Vec x, Vec d, int skip, bool ice, Vec* point = nullptr) const {
        int g = -1;
        double best = 1.e20;
        for (int j = 0; j < count; ++j) {
            if (j == skip) continue;
            const Face& t = facet(j);
            const double c = dot(t.n, d);
            if ((ice ? c : -c) <= 1.e-12) continue;
            const double s = dot(t.a - x, t.n) / c;
            if (s > hit_eps && s < best &&
                (t.rim >= 0 ? rims[t.rim].inside(t.project(x + d * s)) : t.inside(t.project(x + d * s)))) {
                best = s;
                g = j;
            }
        }
        if (g >= 0 && point) *point = x + d * best;
        return g;
    }
    Shape(double index, double diameter, double mu, bool merge = false) : n(index), mu(mu) {
        if (!(n >= 1. && n <= 4. && diameter >= .05 && diameter <= 4. && mu >= 0. && mu < 1.))
            throw std::invalid_argument("expected 1 <= n <= 4, 0.05 <= D/H <= 4, 0 <= mu < 1");
        double r = diameter * .5, vol = 1.5 * sqrt(3.) * r * r * (1. - mu / 3.);
        req = cbrt(3. * vol / (4. * pi)); // equal-volume radius divided by H
        auto vertex = [r](int k, int side) {
            double angle = k * pi / 3.;
            return Vec{r * cos(angle), r * sin(angle), .5 * side};
        };
        auto add = [&](int id, Vec a, Vec b, Vec c, bool tri) {
            Face& f = this->f[id];
            f.a = a;
            f.u = b - a;
            f.v = c - a;
            Vec cr = cross(f.u, f.v);
            f.n = unit(cr);
            f.dualU = cross(f.v, cr) * (1. / norm2(cr));
            f.dualV = cross(cr, f.u) * (1. / norm2(cr));
            f.tri = tri;
            f.area = sqrt(norm2(cr)) * (tri ? .5 : 1.);
        };
        // Same numbering and orientation of the normals as type 10 in MBS.
        for (int i = 0; i < 6; ++i) add(i, vertex(i, 1), vertex(i + 1, 1), {0, 0, (1. - mu) * .5}, true);
        for (int i = 0; i < 6; ++i) add(6 + i, vertex(i + 1, 1), vertex(i, 1), vertex(i + 1, -1), false);
        for (int i = 0; i < 6; ++i)
            add(12 + i, vertex(1 - i, -1), vertex(-i, -1), {0, 0, -(1. - mu) * .5}, true);
        // For a solid column a single 6-gon is equivalent to the original
        // six triangular facets before any per-patch screening. Keep the
        // existing panel numbers. Unused slots have zero normals.
        if (mu == 0. && merge) {
            for (int cap : {0, 12}) {
                int sign = cap == 0 ? 1 : -1;
                double b = .5 * sign * sqrt(3.) * r, z = .5 * sign;
                add(cap, {-r, -b, z}, {r, -b, z}, {-r, b, z}, false);
                f[cap].hex = true;
                f[cap].area *= .75;
                for (int j = 1; j < 6; ++j) f[cap + j] = {};
            }
        }
    }
};
// Column law in eq. (1) of Konoshonkin et al., doi:10.1029/2025GL117090.
// Both the height and diameter are in micrometres. In the small overlap at
// the tabulated break choose the short branch when its height is < 100 um.
struct Dimensions {
    double height, diameter;
    static Dimensions scice(double ka, double wavelength) {
        const double a = ka * wavelength / (2. * pi);
        const double q = 4. * pi * a * a * a / 3. / (3. * sqrt(3.) / 8.);
        const double h0 = cbrt(q / (.7 * .7));
        if (h0 < 100.) return {h0, .7 * h0};
        const double h = sqrt(q) / 6.96;
        return {h, 6.96 * sqrt(h)};
    }
};
struct Frame {
    Vec p, s;
};
EHD Frame frame(Vec d) {
    Vec axis = fabs(d.z) < .87 ? Vec{0, 0, 1} : Vec{1, 0, 0};
    Vec s = unit(cross(axis, d));
    return {cross(s, d), s};
}
struct Light {
    Vec d;
    Frame axes;
    Light(double b, double g) {
        const double sb = sin(b), cb = cos(b), sg = sin(g), cg = cos(g);
        d = {sb * cg, -sb * sg, -cb};
        axes = {{-cb * cg, cb * sg, -sb}, {sg, cg, 0}};
    }
};
} // namespace eik

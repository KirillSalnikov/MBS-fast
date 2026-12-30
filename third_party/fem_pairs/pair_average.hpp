// MBS-fast adaptation: omit the CLI and the full-grid allocator. See README.md.
#pragma once
#include "prism.cuh"
#include "far_field.cuh"
#include "mirror.hpp"
#include <chrono>
#include <omp.h>
namespace eik {
namespace pairs {
// Reverse ray from an interior point of the exit aperture. Recover
// the incident point and reject ambiguous paths by direction and delay.
inline bool incidentPoint(const Shape& shape, const Source& s, Vec d, Vec exit, int depth, Vec& from) {
    int face = s.face;
    auto& f = shape.facet(face);
    Branch path[2];
    if (split(f, -s.carrier, shape.n, path) != 2) return false;
    auto matches = [&](Branch b, double optical) {
        return norm2(b.d + d) < 1.e-18 && fabs(b.optical + optical - s.delay) < 1.e-8;
    };
    if (matches(path[0], 0.)) {
        from = exit;
        return true;
    }
    double tau = path[1].optical;
    Vec ray = path[1].d;
    for (int j = 0; j < depth; ++j) {
        int next = shape.next(exit, ray, face, true, &from);
        if (next < 0) return false;
        int n = split(shape.facet(next), ray, shape.n, path);
        if (n == 2 && matches(path[1], tau)) return true;
        if (!n) return false;
        tau += path[0].optical;
        exit = from;
        ray = path[0].d;
        face = next;
    }
    return false;
}
// Rectangle width with the same second central moment along a.
// Triangle fan integration also gives the area centroid of the patch.
inline double equivalent(const Mask& p, const Face& f, Vec a, Vec& X) {
    auto pt = f.point(p.v[0].x, p.v[0].y);
    double sum = 0., s = 0., w = 0.;
    X = {};
    for (int k = 1; k + 1 < p.n; ++k) {
        Vec v = f.point(p.v[k].x, p.v[k].y) - pt, r = f.point(p.v[k + 1].x, p.v[k + 1].y) - pt;
        double q = dot(cross(v, r), f.n);
        X = X + (v + r) * (q / 3.);
        double u = dot(a, v), t = dot(a, r);
        s += q * (u + t) / 3.;
        w += q * (u * u + u * t + t * t) / 6.;
        sum += q;
    }
    if (!sum) return 0.;
    X = pt + X * (1. / sum);
    s /= sum;
    return sqrt(12. * fmax(0., w / sum - s * s));
}
enum class Family { Wall, Cap, Turn };
// For a stationary optical path the first variation is determined by
// the two endpoints: kH (dd.I - ds.X). The coordinates below convert
// these three derivatives to a rotation t and two local aperture units.
// At a half-turn, the two transverse coordinates must be rotated as
// theta approaches pi, otherwise both probe the same long dimension.
inline Echo model(Family family, const Mask& patch, const Face& f, const Source& s, const Shape& shape,
                  const Light& L, const Detector& det, double h, double c, double psi, double width,
                  double kH, int depth) {
    Vec exit{}, entry{}, z{0., 0., 1.};
    double x = cos(psi), y = sin(psi);
    Echo e{};
    double dist = sqrt(3.) * width;
    if (family == Family::Wall) {
        double xl = 10., xh = -10., zl = 10., zh = -10.;
        double rx = c * x / h, rz = c * y / h;
        for (int l = 0; l < patch.n; ++l) {
            auto v = f.point(patch.v[l].x, patch.v[l].y);
            exit = exit + v;
            double u = v.x - rx * v.y;
            double t = fabs(f.n.z) > .5 ? v.z - rz * v.y : v.z;
            xl = fmin(xl, u);
            xh = fmax(xh, u);
            zl = fmin(zl, t);
            zh = fmax(zh, t);
        }
        exit = exit * (1. / patch.n);
        if (!incidentPoint(shape, s, L.d, exit, depth, entry)) return {};
        e.u = (xh - xl) / width;
        e.v = zh - zl;
        e.omega = c * kH * ((exit.x - entry.x) * y - (exit.z - entry.z) * x);
        e.xi = (-(exit.x + entry.x) + rx * (exit.y - entry.y)) / width;
        e.eta = -(exit.z + entry.z) + rz * (exit.y - entry.y);
    } else if (family == Family::Cap) {
        Vec a{x, y, 0.}, b{-y, x, 0.};
        e.u = equivalent(patch, f, a - z * (c / h), exit) / width;
        e.v = equivalent(patch, f, b, exit) / width;
        if (!incidentPoint(shape, s, L.d, exit, depth, entry)) return {};
        e.omega = c * kH * dot(entry - exit, b);
        e.xi = (-dot(exit + entry, a) + (c / h) * (exit.z - entry.z)) / width;
        e.eta = -dot(exit + entry, b) / width;
        dist = 1.;
    } else {
        Vec a{0., -x, y}, b{0., y, x}, axis{1., 0., 0.};
        e.u = equivalent(patch, f, a * h - axis * c, exit) / width;
        e.v = equivalent(patch, f, b, exit) / width;
        if (!incidentPoint(shape, s, L.d, exit, depth, entry)) return {};
        e.omega = c * kH * dot(entry + exit, b);
        e.xi = (-c * (exit.x + entry.x) - h * dot(a, entry - exit)) / width;
        e.eta = dot(b, entry - exit) / width;
    }
    const Jones R{{det.cp, 0.}, {-det.sp, 0.}, {det.sp, 0.}, {det.cp, 0.}};
    const double area = s.jac * signed_area(patch);
    e.A = s.current.project(det.axes) * R * (cis(kH * (s.delay + dist * h)) * area);
    return e;
}
// At the centre of each bin, trace all illuminated faces. Keep the
// paths returning to the same direction even when they exit through
// different panels. The common phase reference cancels in each pair.
inline void trace(Packet* rows, Family family, double theta, int bins, const Shape& shape, double width,
                  double kH, int depth, double tau, double flux, double aperture, Device& dev,
                  Buffer<Mode>& data) {
    double h = sin(theta * pi / 360.), c = cos(theta * pi / 360.);
    if (family == Family::Turn) std::swap(h, c);
    double step = (family == Family::Cap ? pi / 6. : pi * .5) / bins;
    const int block = depth < 10 ? 256 : depth < 24 ? 64 : 16;
    for (int b = 0; b < bins; b += block) {
        int count = std::min(bins - b, block);
        std::vector<Light> lights;
        lights.reserve(count);
        for (int j = 0; j < count; ++j) {
            double psi = (b + j + .5) * step;
            if (family == Family::Wall)
                lights.emplace_back(acos(-c * sin(psi)), atan2(h, c * cos(psi)));
            else if (family == Family::Cap)
                lights.emplace_back(acos(h), -psi);
            else
                lights.emplace_back(acos(-c * sin(psi)), atan2(c * cos(psi), -h));
        }
        Transport tr;
        int m = prism(dev, &shape, lights.data(), count, depth, tau, data, tr, flux, aperture);
        FarField field(dev, &shape, data, m, count, tr.lastDirect, aperture, true, lights.data());
        for (int i = 0; i < count; ++i) {
            const auto& L = lights[i];
            auto& row = rows[b + i];
            double psi = (b + i + .5) * step;
            Vec e{h * cos(psi), c, h * sin(psi)};
            if (family == Family::Cap) e = {h * cos(psi), h * sin(psi), c};
            if (family == Family::Turn) e = {-c, h * cos(psi), -h * sin(psi)};
            auto view = Detector::make(L, theta * pi / 180., atan2(dot(e, L.axes.s), dot(e, L.axes.p)));
            for (int j = field.begin[i]; j < field.begin[i + 1]; ++j) {
                const auto& s = field.src.p[j];
                if (s.shadow || norm2(s.carrier - view.d) > 1.e-19) continue;
                auto result = model(family, field.rows[s.index].support, shape.facet(s.face), s, shape, L,
                                    view, h, c, psi, width, kH, depth);
                if (result.A.sq() > 0.) row.keep(result);
            }
        }
    }
}
// Haar integrals on each box in (x,y,t). See docs/pairs.md.
// Integrate the cross terms at their difference frequencies.
// The positive abscissae and weights below are a 28-point
// Gauss-Legendre rule mapped to [0,1].
struct PairMean {
    static constexpr double node[28] = {
        0.0017787512130227889, 0.0093484173145636507, 0.022870359685530917, 0.042183486803933967,
        0.067053738712802513,  0.097179314541410433,  0.13219456099318411,  0.17167445298056749,
        0.21513976409429914,   0.26206288752244089,   0.31187424195546065,  0.36396918618241098,
        0.41771535893330963,   0.47246035505798284,   0.52753964494201711,  0.58228464106669042,
        0.63603081381758897,   0.68812575804453935,   0.73793711247755911,  0.78486023590570086,
        0.82832554701943251,   0.86780543900681595,   0.90282068545858962,  0.93294626128719749,
        0.95781651319606609,   0.97712964031446914,   0.99065158268543629,  0.99822124878697727};
    static constexpr double weight[28] = {
        0.0045621412965473687, 0.010566056296386081, 0.016450713891152265, 0.022136467379501996,
        0.027553672837858392,  0.032636461983499836, 0.037323107117284329, 0.041556708614450467,
        0.045285872196516412,  0.048465328998964913, 0.051056483789030292, 0.053027882961423134,
        0.054355596129147012,  0.055023506508237549, 0.055023506508237549, 0.054355596129147012,
        0.053027882961423134,  0.051056483789030292, 0.048465328998964913, 0.045285872196516412,
        0.041556708614450467,  0.037323107117284329, 0.032636461983499836, 0.027553672837858392,
        0.022136467379501996,  0.016450713891152265, 0.010566056296386081, 0.0045621412965473687};
    // Even primitive K(z)=z Si(z)+cos(z)-1. Above 43, use the
    // asymptotic expansion stopped before its terms begin to grow.
    static double primitive(double z) {
        z = fabs(z);
        if (z > 43.) {
            double x = 1. / z, f = 0., g = 0., a = 1.;
            for (int k = 1; k < 42; k += 2) {
                f += a;
                a *= k * x;
                g += a;
                a *= -(k + 1) * x;
            }
            return z * .5 * pi - 1. - cos(z) * (f - 1.) - sin(z) * g;
        }
        double si = 0.;
        if (z > 25.) {
            for (int k = 0; k < 28; ++k)
                si += weight[k] * (specSinc(.5 * z * node[k]) + specSinc(.5 * z * (1. + node[k]))) * .5;
        } else {
            for (int k = 0; k < 28; ++k) si += weight[k] * specSinc(z * node[k]);
        }
        double s = sin(.5 * z);
        return z * z * si - 2. * s * s;
    }
    // Integral of cos(delta*x) sinc(a*x) sinc(b*x) over [-L,L].
    // Use a direct rule for narrow apertures to avoid cancellation.
    static double overlap(double a, double b, double delta = 0., double L = 4. * pi) {
        if (a * b < 1.e-2) {
            double panels = ceil((fabs(delta) + a + b) * L / 24.);
            if (!(panels <= 16384.))
                throw std::runtime_error("pilot frequencies too high, omit --pair-control");
            int parts = std::max(1, int(panels));
            double r = 0.;
            for (int t = 0; t < parts; ++t)
                for (int k = 0; k < 28; ++k) {
                    double x = (t + node[k]) * L / parts;
                    r += weight[k] * specSinc(a * x) * specSinc(b * x) * cos(delta * x);
                }
            return r * (2. * L / parts);
        }
        if (fabs(delta) < 1.e-12) return (primitive(L * (a + b)) - primitive(L * (a - b))) / (L * a * b);
        return (primitive(L * (delta + a + b)) + primitive(L * (delta - a - b)) -
                primitive(L * (delta + a - b)) - primitive(L * (delta - a + b))) /
               (2. * L * a * b);
    }
    static Mueller cell(const Packet& t, double step, double Ly = 4. * pi) {
        Mueller e{};
        Mueller diag[Packet::limit]{};
        for (int i = 0; i < t.n; ++i) {
            auto& a = t.entries[i];
            diag[i] = Mueller::from(a.A);
            double h = overlap(a.u, a.u) * overlap(a.v, a.v, 0., Ly);
            for (int k = 0; k < 16; ++k) e.m[k] += diag[i].m[k] * h;
            for (int j = 0; j < i; ++j) {
                auto& b = t.entries[j];
                double w = specSinc(.5 * (a.omega - b.omega) * step) * overlap(a.u, b.u, a.xi - b.xi) *
                           overlap(a.v, b.v, a.eta - b.eta, Ly);
                auto cross = Mueller::from(a.A + b.A);
                for (int k = 0; k < 16; ++k) e.m[k] += w * (cross.m[k] - diag[i].m[k] - diag[j].m[k]);
            }
        }
        return e;
    }
    static Mueller ring(const RingTable& tab) {
        double step = .5 * pi / tab.bins;
        Mueller m{};
        for (int j = 0; j < tab.bins; ++j) {
            auto e = cell(tab.packets[j], step);
            for (int k = 0; k < 16; ++k) m.m[k] += e.m[k];
        }
        for (double& x : m.m) x *= 6. / (4. * pi * tab.a * tab.b * tab.bins);
        if (tab.caps > 0) {
            double w = 2. / (4. * pi * tab.a * tab.a * tab.caps);
            for (int j = 0; j < tab.caps; ++j) {
                auto e = cell(tab.packets[j + tab.bins], pi / (6. * tab.caps));
                for (int k = 0; k < 16; ++k) m.m[k] += w * e.m[k];
            }
        }
        if (tab.turns > 0) {
            double w = 6. / (4. * pi * tab.kW * tab.kW * (.5 / tab.ic) * tab.turns);
            for (int j = 0; j < tab.turns; ++j) {
                auto e = cell(tab.packets[j + tab.bins + tab.caps], pi * .5 / tab.turns, tab.limitY);
                for (int k = 0; k < 16; ++k) m.m[k] += w * e.m[k];
            }
        }
        return m;
    }
};
} // namespace pairs
} // namespace eik

#pragma once
#include "diffraction.hpp"
#include <vector>

#include "pair_packet.hpp"

namespace eik {
// The integral of the central Fraunhofer lobe can be subtracted
// analytically in the tangent coordinates of a triangle or a
// parallelogram. Only complete faces on the supporting hull are used.
// This function is a control variate. Every patch of the true aperture
// still contributes to the coherent Jones field.
struct MirrorFacet {
    Vec n, u, v;
    double size, bound;
    bool tri;
    EHD static double shape(double x, double y, bool tri) {
        if (!tri) {
            double f = specSinc(.5 * x) * specSinc(.5 * y);
            return f * f;
        }
        // By vertex permutation use (0,z,w) with 0<=z<=w.
        double lo = fmin(0., fmin(x, y)), hi = fmax(0., fmax(x, y)), w = hi - lo, z = x + y - hi - 2. * lo;
        if (w < 1.e-6) return 1.;
        double a = specSinc(.5 * (w - z)), b = specSinc(.5 * z), s = sin(.25 * w);
        return 4. * ((a - b) * (a - b) + 4. * a * b * s * s) / (w * w);
    }
    EHD double spike(Vec q) const {
        double x = dot(q, u), y = dot(q, v);
        if (fabs(x) >= 8 * pi || fabs(y) >= 8 * pi || (tri && fabs(x - y) >= 8 * pi)) return 0.;
        return dot(q, n) * size * shape(x, y, tri);
    }
    static bool prepare(const Face& f, double kH, double h, MirrorFacet& r, double& avg) {
        double z = 2. * kH * h, d = norm2(f.u - f.v);
        double b = f.tri ? std::max({d, norm2(f.u), norm2(f.v)}) : std::max(d, norm2(f.u + f.v));
        // max norm of the tangent vector on the six/four vertices
        if (z == 0. || !f.hull || f.subdivided || f.rim >= 0) return false;
        double radius2 = b * pow(8 * pi / (z * f.jacobian()), 2);
        if (radius2 > .65 * .65) return false;
        double weight = f.area * f.area;
        // Triangle: six permutations of the ordered vertex phases
        // 0 <= t <= w <= 8*pi. For the rectangle the square integral
        // is (4*Si(8*pi))^2. The unit test integrates both independently.
        constexpr double triMass = 72.7132471397084, boxMass = 37.509808190034676;
        avg += weight * (f.tri ? triMass : boxMass) / (4 * pi * z * z * f.jacobian());
        r = {f.n, f.u * z, f.v * z, weight, sqrt(1. - radius2), bool(f.tri)};
        return true;
    }
};

// An analytically integrable control variate for the six specular wall
// lobes. This acts on Mueller elements AFTER all exit fields interfere.
// No geometrical path is removed. Angles in this constructor are degrees.
struct MirrorControl {
    double a, b, inverseChord, gain, intensity, polarization, coherence, mean;
    const MirrorFacet* facets = nullptr;
    int count = 0;
    RingTable echo{};
    Mueller expectation{};
    static MirrorControl mesh(double kH, const std::vector<Face>& faces, double index, double theta,
                              std::vector<MirrorFacet>& active) {
        double h = sin(theta * pi / 360.);
        active.clear();
        double mean = 0.;
        for (auto& face : faces) {
            MirrorFacet row;
            if (MirrorFacet::prepare(face, kH, h, row, mean)) active.push_back(row);
        }
        if (active.empty()) return {};
        double ct = sqrt(1. - (1. - h * h) / (index * index));
        double p = (index * h - ct) / (index * h + ct), s = (h - index * ct) / (h + index * ct);
        return {0,     0,    .5 / h,        4. * h * h,        .5 * (p * p + s * s), .5 * (p * p - s * s),
                p * s, mean, active.data(), int(active.size())};
    }
    static MirrorControl prism(double kH, double ratio, double index, double theta) {
        const double h = sin(theta * pi / 360.), width = .5 * ratio;
        double b = kH * h, a = b * width;
        // |u|,|v| < .3 keeps the six rectangles on the sphere disjoint.
        if (std::min(a, b) < 4. * pi / .3) return {};
        double ct = sqrt(1. - (1. - h * h) / (index * index));
        double p = (index * h - ct) / (index * h + ct), s = (h - index * ct) / (h + index * ct);
        // In tangent coordinates (u,v), (q.n) dOmega = du dv. The
        // integral of sinc^2(t) over [-4 pi,4 pi] is twice Si(8 pi).
        constexpr double si = 1.5311312849906658;
        double mean = 6. / (4. * pi) * 4. * si * si / (a * b);
        return {a,     b,   .5 / h, 4. * h * h * width * width, .5 * (p * p + s * s), .5 * (p * p - s * s),
                p * s, mean};
    }
    EHD double spike(Vec d, Vec s) const {
        // q is uniform on the sphere under Haar rotation at fixed theta.
        // Locate the nearest normal at pi/6 + j*pi/3 by its tangent.
        Vec q = (s - d) * inverseChord;
        if (facets) {
            double result = 0;
            for (int j = 0; j < count; ++j) {
                const auto& f = facets[j];
                if (dot(q, f.n) >= f.bound - 1.e-11) result += f.spike(q);
            }
            return result;
        }
        double v = q.z * b;
        if (fabs(v) >= 4. * pi) return 0.;
        double x = fabs(q.x);
        double u = fmin(x, fabs(.5 * x - .86602540378443864676 * fabs(q.y)));
        double t = u * a;
        if (t >= 4. * pi) return 0.;
        double g = specSinc(t) * specSinc(v);
        return g * g * sqrt(fmax(0., 1. - u * u - q.z * q.z));
    }
    EHD void remove(Mueller& m, Vec d, Vec s, double factor = 1.) const {
        if (!echo.bins) {
            correct(m, -factor * spike(d, s));
            return;
        }
        Jones wave{};
        double jac;
        constexpr int active[8] = {0, 1, 4, 5, 10, 11, 14, 15};
        if (echo.sample(d, s, wave, jac)) {
            auto cv = Mueller::from(wave);
            for (int j = 0; j < 8; ++j) m.m[active[j]] -= factor * jac * cv.m[active[j]];
        }
        if (echo.turns && echo.turnSample(d, s, wave, jac)) {
            auto cv = Mueller::from(wave);
            for (int j = 0; j < 8; ++j) m.m[active[j]] -= factor * jac * cv.m[active[j]];
        }
    }
    EHD void restore(Mueller& m, double factor) const {
        if (!echo.bins) {
            correct(m, factor * mean);
            return;
        }
        constexpr int active[8] = {0, 1, 4, 5, 10, 11, 14, 15};
        for (int j = 0; j < 8; ++j) m.m[active[j]] += factor * expectation.m[active[j]];
    }
    EHD void correct(Mueller& m, double value) const {
        const double w = gain * value;
        m.m[0] += intensity * w;
        m.m[5] += intensity * w;
        m.m[1] += polarization * w;
        m.m[4] += polarization * w;
        m.m[10] += coherence * w;
        m.m[15] += coherence * w;
    }
};
} // namespace eik

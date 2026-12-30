#pragma once
#include "diffraction.hpp"
namespace eik {
EHD double specSinc(double x) {
    return fabs(x) < 1.e-5 ? 1. - x * x / 6. : sin(x) / x;
}
// A local plane-wave phase times a separable aperture. The three
// detunings are coordinates of a *control* on the rotation group.
// The production transport and diffraction still evaluate the full field.
struct Echo {
    double u, v, omega;
    Jones A;
    double xi, eta;
    EHD Jones eval(double x, double y, double t) const {
        return A * (cis(omega * t + xi * x + eta * y) * (specSinc(x * u) * specSinc(y * v)));
    }
};
struct Packet {
    static constexpr int limit = 8;
    int n = 0;
    Echo entries[limit];
    // Rank only the pilot amplitudes, never the physical rays. The
    // residual from any ray outside this list is still sampled.
    void keep(Echo e) {
        int i = n;
        if (i == limit && e.A.sq() <= entries[i - 1].A.sq()) return;
        if (i == limit)
            --i;
        else
            ++n;
        for (; i > 0 && e.A.sq() > entries[i - 1].A.sq(); --i) entries[i] = entries[i - 1];
        entries[i] = e;
    }
    EHD Jones field(double x, double y, double t) const {
        Jones a{};
        for (int i = 0; i < n; ++i) a = a + entries[i].eval(x, y, t);
        return a;
    }
};
// One angular row. First the six walls, then both end faces,
// then directions related by a half-turn about a horizontal axis.
// All reductions here act on the known D6h symmetry of the pilot.
struct RingTable {
    int bins;
    double a, b, ih;
    const Packet* packets;
    int caps = 0;
    int turns = 0;
    double kW = 0., ic = 0., limitY = 0.;
    // A half-turn about n puts -(s+d) along n. Diagonalise the
    // two tangent detunings with the pulled-back direction of d-s.
    EHD bool turnSample(Vec d, Vec s, Jones& field, double& jac) const {
        Vec q = -(s + d) * ic;
        double X = fabs(q.x), Y = fabs(q.y);
        double t = fabs(.5 * Y - .86602540378443864676 * X);
        double u = fmin(Y, t);
        double A = 4. * pi / kW, B = limitY * (2. * ic) / kW;
        if (u * u + q.z * q.z > A * A + B * B) return false;
        Vec n = (Y < t) ? Vec{copysign(1., q.x), 0., 0.}
                        : Vec{copysign(.5, q.x), copysign(.86602540378443864676, q.y), 0.};
        double den = dot(q, n);
        Vec ray = d - s;
        Vec p = ray - (n + q) * (dot(n, ray) / (1. + den));
        Vec v{n.y, -n.x, 0.};
        double q1 = dot(q, v) * (dot(p, v) < 0. ? -1. : 1.);
        double q2 = p.z < 0. ? -q.z : q.z;
        double a = fabs(dot(p, v)), b = fabs(p.z);
        double scale = kW / sqrt(a * a + b * b);
        double x = (a * q1 + b * q2) * scale;
        double y = (b * q1 - a * q2) * scale * (.5 / ic);
        if (fabs(x) >= 4. * pi || fabs(y) >= limitY) return false;
        double psi = atan2(b, a), step = .5 * pi / turns;
        int j = lo(int(psi / step), turns - 1);
        field = packets[bins + caps + j].field(x, y, psi - step * (j + .5));
        jac = den;
        return true;
    }
    // Use the reduced pi/6 sector of a hexagonal cap.
    EHD bool capSample(Vec d, Vec s, Jones& field, double& jac) const {
        Vec q = (s - d) * ih;
        if ((q.x * q.x + q.y * q.y) * a * a >= 32. * pi * pi) return false;
        Vec n{0., 0., copysign(1., q.z)};
        double den = fabs(q.z), h = .5 / ih;
        Vec ray = d + q * h;
        Vec p = ray - (n + q) * (dot(n, ray) / (1. + den));
        double psi = atan2(p.y, p.x);
        double angle = psi - (pi / 3.) * nearbyint(psi / (pi / 3.));
        double r = hypot(p.x, p.y);
        if (!r) return false;
        double x = a * (p.x * q.x + p.y * q.y) / r, y = a * (p.x * q.y - p.y * q.x) / r;
        if (fabs(x) >= 4. * pi || fabs(y) >= 4. * pi) return false;
        if (angle < 0.) y = -y;
        psi = fabs(angle);
        double step = pi / 6. / caps;
        int j = lo(int(psi / step), caps - 1);
        field = packets[bins + j].field(x, y, psi - step * (j + .5));
        jac = den;
        return true;
    }
    // For ordinary specular reflection q=(s-d)/(2 sin(theta/2)).
    // Parallel transport its orthogonal bisector to the nearest
    // facet normal, folding the two signs into the local coordinates.
    EHD bool sample(Vec d, Vec s, Jones& field, double& jac) const {
        Vec q = (s - d) * ih;
        double y = q.z * b;
        if (fabs(y) >= 4. * pi) return caps && capSample(d, s, field, jac);
        double X = fabs(q.x), Y = fabs(q.y);
        double t = fabs(.5 * X - .86602540378443864676 * Y);
        double u = fmin(X, t), x = u * a;
        if (x >= 4. * pi) return false;
        double den = sqrt(fmax(0., 1. - u * u - q.z * q.z));
        Vec n = (X < t) ? Vec{0., copysign(1., q.y), 0.}
                        : Vec{copysign(.86602540378443864676, q.x), copysign(.5, q.y), 0.};
        double h = .5 / ih;
        Vec ray = d + q * h;
        Vec p = ray - (n + q) * (dot(n, ray) / (1. + den));
        Vec v{n.y, -n.x, 0.};
        x = a * dot(q, v) * (dot(p, v) < 0. ? -1. : 1.);
        if (p.z < 0.) y = -y;
        double psi = atan2(fabs(p.z), hypot(p.x, p.y));
        double step = pi * .5 / bins;
        int j = lo(int(psi / step), bins - 1);
        field = packets[j].field(x, y, psi - step * (j + .5));
        jac = den;
        return true;
    }
};
} // namespace eik

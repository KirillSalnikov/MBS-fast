#pragma once
#include "mask.hpp"
#include "optics.hpp"

namespace eik {
// e^(-i wt). U and V are the projections of kH (n_i d_i - s)
// onto the two (not necessarily orthonormal) edges of a facet.
EHD double signed_area(const Mask& m) {
    double twice = 0.;
    const UV o = m.v[0];
    for (int j = 1; j + 1 < m.n; ++j) {
        UV a = m.v[j], b = m.v[j + 1];
        twice += (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
    }
    return .5 * twice;
}
// (average exp(i t) - 1) / i on one straight edge. Subtracting the
// constant changes no closed-contour integral. Near the origin the
// expansions also remove cancellation in 1 - cos(mid) sinc(half).
EHD Z edge(double mid, double half) {
    double h = half * half;
    double loss = h * (1. / 6. - h * (1. / 120. - h / 5040.));
    double sinc = fabs(half) < .01 ? 1. - loss : sin(half) / half;
    if (fabs(mid) < .01 && fabs(half) < .01) {
        double x = mid * mid;
        return {mid * (1. - x * (1. / 6. - x * (1. / 120. - x / 5040.))) * sinc,
                loss + sinc * x * (.5 - x * (1. / 24. - x * (1. / 720. - x / 40320.)))};
    }
    return {sin(mid) * sinc, 1. - cos(mid) * sinc};
}
// Signed UV integral with the phase origin at v[0]. The divergence
// theorem gives one analytic integral per edge, including parallel edges.
EHD Z aperture(const Mask& m, double u, double v) {
    double r2 = u * u + v * v;
    if (r2 < 1.e-28) return {signed_area(m), 0.};
    const UV o = m.v[0];
    UV a = o;
    Z sum{};
    double t = 0.;
    for (int i = 1; i <= m.n; ++i) {
        UV b = i == m.n ? o : m.v[i];
        double w = u * (b.x - o.x) + v * (b.y - o.y);
        sum = sum + edge(.5 * (w + t), .5 * (w - t)) * (u * (b.y - a.y) - v * (b.x - a.x));
        a = b;
        t = w;
    }
    return sum * (1. / r2);
}
struct CVec {
    Z x, y, z;
    EHD Z along(Vec e) const { return x * e.x + y * e.y + z * e.z; }
    EHD void accumulate(Vec p, Vec s, Z a, Z b) {
        x = x + a * p.x + b * s.x;
        y = y + a * p.y + b * s.y;
        z = z + a * p.z + b * s.z;
    }
};
struct Currents {
    CVec jp, js, kp, ks; // J = nu x (Z0 H), K = nu x E, both input polarizations
    EHD void add(Vec normal, Vec d, double n, Jones wave) {
        const Frame b = frame(d);
        const Vec u = cross(normal, b.p), v = cross(normal, b.s);
        // d x p = s, d x s = -p
        jp.accumulate(v * n, u * (-n), wave.a, wave.c);
        js.accumulate(v * n, u * (-n), wave.b, wave.d);
        kp.accumulate(u, v, wave.a, wave.c);
        ks.accumulate(u, v, wave.b, wave.d);
    }
    EHD Jones project(Frame out) const {
        return {jp.along(out.p) - kp.along(out.s), js.along(out.p) - ks.along(out.s),
                jp.along(out.s) + kp.along(out.p), js.along(out.s) + ks.along(out.p)};
    }
};
struct Source {
    Currents current;
    Vec carrier;
    double delay, jac;
    int face, index;
    bool shadow = false;
};
// The incident and reflected waves have exactly the same tangential
// phase on the patch. Evaluate both traces on the incident side.
// For total reflection this keeps the nonzero tangential field even
// though no transmitted geometrical ray propagates into the air.
EHD Source source(const Shape& s, int face, const Mask& m, Vec d, Jones a, double delay, int id) {
    const Face& f = s.facet(face);
    double ni = dot(d, f.n) > 0. ? s.n : 1.;
    Branch b[2];
    int count = split(f, d, s.n, b);
    double jac = f.jacobian() * (signed_area(m) < 0. ? -1. : 1.);
    Source r{{}, d * ni, delay, jac, face, id};
    if (count) {
        r.current.add(f.n, d, ni, a);
        r.current.add(f.n, b[0].d, ni, b[0].F * a);
    }
    return r;
}
struct Detector {
    Vec d;
    Frame axes;
    double cp, sp;
    EHD static Detector make(const Light& l, double theta, double phi) {
        double c = cos(phi), s = sin(phi);
        Vec u = l.axes.p * c + l.axes.s * s, v = l.axes.s * c - l.axes.p * s;
        double ct = cos(theta), st = sin(theta);
        return {l.d * ct + u * st, {u * ct - l.d * st, v}, c, s};
    }
    // Rotate the incident columns into the scattering plane and include
    // the prefactor of k F for E_sca = exp(ikr) F E_in / r.
    EHD Jones finish(Jones a, double kH) const {
        return (a * Jones{{cp, 0}, {-sp, 0}, {sp, 0}, {cp, 0}}) * Z{0., kH * kH / (4. * pi)};
    }
};
EHD Jones radiate(const Face& f, const Mask& m, const Source& a, const Detector& out, double kH) {
    Vec q = a.carrier - out.d;
    // The projected incident silhouette lies in the central plane d.x=0.
    if (a.shadow) q = q - a.carrier * dot(q, a.carrier);
    double u = kH * dot(q, f.u), v = kH * dot(q, f.v);
    Vec x = f.point(m.v[0].x, m.v[0].y);
    Z phase = cis(kH * (a.delay + dot(q, x)));
    return a.current.project(out.axes) * (phase * aperture(m, u, v) * a.jac);
}

// Stokes order (I,Q,U,V), U = -2 Re(Ep Es*), V = 2 Im(Ep Es*).
struct Mueller {
    double m[16];
    // A verified reflection identifies orientations of equal weight.
    // A chiral particle keeps all four 2-by-2 blocks. On either pole
    // integrate the choice of the scattering plane analytically.
    void isotropic_symmetry(double theta_deg, bool reflected = true) {
        if (reflected)
            for (int p = 0; p < 16; ++p)
                if ((p / 4 < 2) != (p % 4 < 2)) m[p] = 0.;
        if (theta_deg == 0. || theta_deg == 180.) {
            double sign = theta_deg == 0. ? 1. : -1.;
            m[1] = m[2] = m[4] = m[8] = m[7] = m[11] = m[13] = m[14] = 0.;
            m[6] = .5 * (m[6] - sign * m[9]);
            m[9] = -sign * m[6];
            m[5] = .5 * (m[5] + sign * m[10]);
            m[10] = sign * m[5];
        }
    }
    EHD static Mueller from(Jones a) {
        double p = a.a.sq(), q = a.b.sq(), r = a.c.sq(), s = a.d.sq();
        Z x = a.a * a.b.conj(), y = a.c * a.d.conj();
        Z z = a.a * a.c.conj(), w = a.b * a.d.conj();
        Z u = a.a * a.d.conj(), v = a.b * a.c.conj();
        return {{.5 * (p + q + r + s), .5 * (p - q + r - s), -x.r - y.r, -x.i - y.i, .5 * (p + q - r - s),
                 .5 * (p - q - r + s), -x.r + y.r, -x.i + y.i, -z.r - w.r, -z.r + w.r, u.r + v.r, u.i - v.i,
                 z.i + w.i, z.i - w.i, -u.i - v.i, u.r - v.r}};
    }
};
} // namespace eik

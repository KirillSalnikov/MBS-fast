// Real flux of a finite, totally reflecting polygon in the edge approximation.
// y is perpendicular to the incidence plane. In a convex polygon the x chord
// at height y is affine between consecutive vertex heights. Its Fourier power
// can be integrated in y before the remaining one-dimensional integral.
#include "PoEdgePower.h"
#include <complex>

namespace po_edge {
namespace {
using Z = std::complex<double>;
constexpr int limit = 64;
struct Part {
    double dy, low, range;
    int next;
};

struct Chords {
    Part parts[limit * (limit - 1)];
    int first[limit];
    double longest[limit], integral[limit];

    Chords(const Point *v, int nv) {
        double y[limit];
        for (int i = 0; i < nv; ++i) {
            first[i] = -1;
            longest[i] = integral[i] = 0.;
            y[i] = v[i].y;
        }
        std::sort(y, y + nv);
        int used = 0;
        for (int j = 1; j < nv; ++j) {
            const double lo = y[j - 1], hi = y[j];
            if (hi <= lo) continue;
            // Tiny slivers at high depth can contain several intervals.
            // Pair the intersections from left to right with the even-odd rule.
            struct Hit { double x0, x1; int edge; };
            Hit hit[limit];
            int hits = 0;
            for (int i = 0; i < nv; ++i) {
                const Point &a = v[i], &b = v[i + 1 == nv ? 0 : i + 1];
                if (std::min(a.y, b.y) > lo || std::max(a.y, b.y) < hi) continue;
                hit[hits++] = {a.x + (b.x-a.x) * ((lo-a.y) / (b.y-a.y)),
                               a.x + (b.x-a.x) * ((hi-a.y) / (b.y-a.y)), i};
            }
            if (hits & 1) throw std::runtime_error("Unpaired intersections in TIR power calculation");
            if (hits > 2)
                std::sort(hit, hit + hits, [](const Hit &a, const Hit &b) {
                    return a.x0 + a.x1 < b.x0 + b.x1;
                });
            for (int k = 0; k < hits; k += 2) {
                const double a = std::abs(hit[k].x0 - hit[k+1].x0);
                const double b = std::abs(hit[k].x1 - hit[k+1].x1);
                for (auto i : {hit[k].edge, hit[k+1].edge}) {
                    parts[used] = {hi - lo, std::min(a, b), std::abs(a - b), first[i]};
                    first[i] = used++;
                    integral[i] += .5 * (a + b) * (hi - lo);
                    longest[i] = std::max(longest[i], std::max(a, b));
                }
            }
        }
    }

    // Mean exp(i*q*chord) on one interval. The real part of z is <= 0.
    // Expand short exponentials to avoid cancellation on almost parallel cuts.
    Z window(int edge, Z z) const {
        Z sum{};
        for (int j = first[edge]; j >= 0; j = parts[j].next) {
            const auto &h = parts[j];
            const Z t = z * h.range;
            const Z phi = std::norm(t) < 1.e-8
                ? 1. + t * (.5 + t * (1. / 6. + t / 24.))
                : (std::exp(t) - 1.) / t;
            sum += h.dy * (1. - std::exp(z * h.low) * phi);
        }
        // Add an analytic term which is purely imaginary on the real axis.
        // Its linear Taylor coefficient cancels the 1/q singularity of the
        // imaginary part at critical incidence before rotating the contour.
        const Z den = 1. + Z(z.imag(), -z.real()) * longest[edge];
        return sum + z * integral[edge] / (den * den);
    }
};
} // namespace

Sym gram(const Point *v, int nv, double area, double n, double u, bool cap) {
    if (!(area > 0.) || !(u > 0.) || n <= 1.) return {0., 0., 0.};
    if (nv < 3 || nv > limit) throw std::runtime_error("Invalid polygon size for edge flux");
    const double n2 = n * n, p2 = std::max(1., n2 - u * u), p = std::sqrt(p2);
    static const Rule rule;
    const Chords chords(v, nv);
    Sym out = {};
    for (int e = 0; e < nv; ++e) {
        const Point &e2 = v[(e + 1 == nv) ? 0 : e + 1];
        const double dx = e2.x - v[e].x, dy = e2.y - v[e].y;
        const double d2 = dx * dx + dy * dy;
        // Match the incident tangential momentum along the edge.
        if (d2 <= p2 * dx * dx || chords.longest[e] <= 0.) continue;
        const double len = std::sqrt(d2), mx = std::abs(dy) / len;
        const double my = (dy < 0. ? dx : -dx) / len;
        const double X = p * mx, R = std::sqrt(std::max(0., 1. - p2 * my * my));
        if (R == 0.) continue;
        const double gap = (p2 - 1.) / (X + R);
        const double width = mx * chords.longest[e];
        // Rotate the tan(phi/2) integration ray so that the exponential
        // is decaying. Re(a)>0 keeps the physical branch of b analytic.
        const Z beta = Z(.80901699437494742410, .58778525229247312917) *
                       std::sqrt((gap * width + 2.) / ((X + R) * width + 2.));
        const double factor = .5 / (area * u * mx);
        for (int j = 0; j < count; ++j) {
            const Z h = beta * rule.s[j];
            const double z = rule.c[j];
            const Z invden = 1. / (h * h + z * z);
            const Z a = 2. * R * h * z * invden;
            const Z q = gap + 2. * R * h * h * invden;
            const Z b = std::sqrt(n2 - 1. + a * a);
            const Z sx = p - q * mx, sy = -q * my;
            const Z w = chords.window(e, Z(-q.imag(), q.real()) * mx);
            const Z aq = a / q;
            const Z weight = (factor * rule.weight[j]) * beta * invden * w * aq * aq;
            const Z is = 1. / (b + a), ip = 1. / (b + n2 * a);
            const Z es = (b + u) * is, ps = (n + u * b / n) * is;
            // On the real contour, sx^2+sy^2=1-a^2. Cancel this
            // common denominator in B^T B before analytic continuation.
            const Z contrast = (n2 - 1.) * ip;
            const Z delta = (p2 / n2) * is * is * sy * sy;
            const Z x = contrast * es * sx, y = contrast * ps * sy;
            out.pp += (weight * (es * es + delta + x * x)).real();
            out.ss += (weight * (es * es + delta + y * y)).real();
            out.ps += (weight * x * y).real();
        }
    }
    // The Fourier transform of an aperture cannot exceed its area in
    // absolute value. Bound the Gram matrix by that of a constant aperture
    // spectrum. Its two eigenvalues are at least area/(48*pi*u).
    if (cap && out.pp + out.ss > area / (48. * pi * u)) {
        double mp = 0., ms = 0.;
        for (int j = 0; j < count; ++j) {
            const double a = rule.t[j], b = std::sqrt(n2 - 1. + a * a);
            const double es = (b + u) / (b + a), ps = (n + u * b / n) / (b + a);
            const double ep = (n2 + u * b) / (b + n2 * a), pp = n * (u + b) / (b + n2 * a);
            const double w = (area / (4. * pi * u)) * rule.weight[j] * a * a;
            mp += w * (ps * ps + pp * pp);
            ms += w * (es * es + ep * ep);
        }
        const double mix = std::sqrt(mp * ms);
        if (!(mix > 0.)) return {0., 0., 0.};
        Sym y = {out.pp / mp, out.ss / ms, out.ps / mix};
        y = y.apply([](double l) { return std::max(0., std::min(1., l)); });
        out = {mp * y.pp, ms * y.ss, mix * y.ps};
    }
    if (!std::isfinite(out.pp + out.ss + out.ps))
        throw std::runtime_error("Invalid TIR edge integral");
    if (out.ps * out.ps > out.pp * out.ss || out.pp < 0. || out.ss < 0.)
        out = out.apply([](double l) { return std::max(0., l); });
    return out;
}
} // namespace po_edge

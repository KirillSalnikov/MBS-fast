#pragma once
// Approximate the angularly integrated radiation of a finite, totally
// reflecting footprint. This is a local power closure, not the optical theorem
// for the full particle. The source and daughter are coupled by a 2x2
// Hermitian Gram matrix in the local (TM,TE) basis.
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace po_edge {
constexpr double pi = 3.1415926535897932384626433832795;
constexpr int count = 16;
struct Rule {
    double s[count], c[count], weight[count], t[count];

    Rule() {
        const double x[count / 2] = {
             0.98940093499164994, 0.9445750230732326,
             0.86563120238783176, 0.755404408355003,
             0.61787624440264377, 0.45801677765722743,
             0.28160355077925892, 0.095012509837637454};
        const double w[count / 2] = {
             0.027152459411756466, 0.06225352393864763,
             0.095158511682492314, 0.12462897125553363,
             0.14959598881657638, 0.16915651939500212,
             0.18260341504492328, 0.18945061045506811};
        for (int j = 0; j < count; ++j) {
            const int k = std::min(j, count - 1 - j);
            t[j] = .5 * (1. + (j < count / 2 ? -x[k] : x[k]));
            s[j] = std::sin(.5 * pi * t[j]);
            c[j] = std::cos(.5 * pi * t[j]);
            weight[j] = .5 * w[k];
        }
    }
};

struct Point {
    double x, y;
};

struct Sym {
    double pp, ss, ps;
    // Evaluate a real spectral function using the two spectral projectors.
    template <class F> Sym apply(F f) const {
        const double mid = .5 * (pp + ss), diff = .5 * (pp - ss);
        const double d = std::hypot(diff, ps);
        if (d == 0.) return {f(mid), f(mid), 0.};
        const double hi = f(mid + d), lo = f(mid - d);
        const double a = .5 * (hi + lo), b = .5 * (hi - lo);
        return {a + b * (diff / d), a - b * (diff / d), b * (ps / d)};
    }
    Sym emission() const {
        return apply([](double l) { return l > 1. ? 1. / std::sqrt(l) : 1.; });
    }
    Sym reflection() const {
        return apply([](double l) { return std::sqrt(std::max(0., 1. - std::max(0., l))); });
    }
};

Sym gram(const Point *v, int nv, double area, double n, double u, bool cap = true);
} // namespace po_edge

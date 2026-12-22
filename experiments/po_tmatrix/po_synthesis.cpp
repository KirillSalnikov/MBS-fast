// Evaluate one scattered Jones field per incident direction. The angular
// functions and phase match project.basis. Do not materialize the very large
// [incidence, detector, polarization, mode] table for a paired correction.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

using C = std::complex<double>;

struct Term {
    double a, b;
    C scale;
};

// For a fixed |m|, walk the normalized associated Legendre recurrence and
// its polar derivative together. The negative orders follow by conjugation.
static void point(const double *g, const C *c, C *out, int L, const Term *table) {
    const double u = g[2], v = std::hypot(g[0], g[1]);
    const double cp = v ? g[0]/v : 1., sp = v ? g[1]/v : 0.;
    const C az(cp, sp), I(0,1);
    C phase(1), et[2] = {}, ep[2] = {};
    double diag = 1/std::sqrt(4*std::acos(-1.)), deriv = 0;
    for (int m = 0; m <= L; ++m) {
        const Term *row = table + m*(L+1);
        if (m) {
            phase *= az;
            deriv = row[m].a*(u*diag + v*deriv);
            diag *= row[m].a*v;
        }
        double y = diag, d = deriv, y0 = 0, d0 = 0;
        for (int l = m; l <= L; ++l) {
            if (l > m) {
                const double yp = row[l].a*u*y - row[l].b*y0;
                const double dp = row[l].a*(u*d - v*y) - row[l].b*d0;
                y0 = y; d0 = d; y = yp; d = dp;
            }
            if (!l) continue;
            const double x = v > 1e-12 ? -m*y/v : (m == 1 ? -u*d : 0);
            const C positive = row[l].scale * phase;
            const C negative = (m%2 ? -row[l].scale : row[l].scale) * std::conj(phase);
            const C *p = c + 4*(l*l-1+l+m), *q = p-8*m;
            for (int k = 0; k < 2; ++k) {
                const C a = positive*p[k], b = positive*p[2+k];
                const C h = m ? negative*q[k] : C(), j = m ? negative*q[2+k] : C();
                et[k] += x*(a-h) - d*(b+j);
                ep[k] += I*(x*(b-j) - d*(a+h));
            }
        }
    }
    // Project the (e_theta,e_phi) basis onto (f cross d,f).
    const double ct = -sp*g[3] + cp*g[4];
    const double st = u*(cp*g[3]+sp*g[4]) - v*g[5];
    for (int k = 0; k < 2; ++k) {
        out[k] = ct*et[k] - st*ep[k];
        out[k+2] = st*et[k] + ct*ep[k];
    }
}

extern "C" int po_planes(int n, int angles, int L, const double *grid, const C *c, C *out) try {
    if (n <= 0 || angles <= 0 || L < 1 || L > 4096) return 1;
    std::vector<Term> table((L+1)*(L+1));
    C phase(1);
    for (int l = 1; l <= L; ++l) {
        phase *= C(0,-1);
        for (int m = 0; m <= l; ++m) {
            Term &s = table[m*(L+1)+l];
            s.scale = phase/std::sqrt(double(l*(l+1)));
            if (m == l) {
                s.a = -std::sqrt((2.*l+1)/(2*l));
            } else {
                s.a = std::sqrt((4.*l*l-1)/(l*l-m*m));
                s.b = s.a*std::sqrt(double((l-1)*(l-1)-m*m)/(4.*(l-1)*(l-1)-1));
            }
        }
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n*angles; ++i)
        point(grid+6*i, c+size_t(i/angles)*4*L*(L+2), out+4*i, L, table.data());
    return 0;
} catch (...) {
    return 2;
}

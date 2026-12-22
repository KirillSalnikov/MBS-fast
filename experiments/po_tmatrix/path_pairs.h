#pragma once
#include "Tracks.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <vector>

// The back direction in the rotated laboratory frame is +z. Use the same
// linear axes (-x,+y) on incidence and on return. In that frame reciprocity
// requires symmetric Jones amplitudes, WITHOUT complex conjugation.
namespace pathpair {
using Matrix = std::array<double, 8>;

inline double inner(const Matrix &a, const Matrix &b) {
    double dot = 0.;
    for (int k = 0; k < 8; ++k)
        dot += a[k] * b[k];
    return dot;
}

inline Matrix trans(Matrix a) {
    std::swap(a[2], a[4]);
    std::swap(a[3], a[5]);
    return a;
}

inline Matrix common(Matrix a) {
    for (int k = 4; k < 8; ++k)
        a[k] *= -1.;
    return a;
}

inline void add(Matrix &a, const Matrix &b, double t = 1.) {
    for (int j = 0; j < 8; ++j)
        a[j] += b[j] * t;
}

// Key[0] is the path length. Each following byte encodes the facet and
// whether the segment following this facet is in air. For a concave
// particle the segment flags must also be reversed. The final outgoing
// half-line and the incident half-line are always exterior, so skip both.
using Key = std::array<unsigned char, 32>;
struct Pair {
    Matrix c[2] = {};
    bool self = false;
};

inline Key encode(const std::vector<int> &path, unsigned locations, int facets, bool reverse) {
    Key key = {};
    const int size = int(path.size());
    if (size > 31)
        throw std::invalid_argument("At most 31 encounters can be paired");
    key[0] = static_cast<unsigned char>(size);
    for (int j = 0; j < size; ++j) {
        const int facet = path[reverse ? size - 1 - j : j];
        if (facet < 0 || facet >= facets)
            throw std::runtime_error("Invalid facet number in path");
        bool out = false;
        if (j + 1 < size && facets == 18)
            out = ((locations >> (reverse ? size - 2 - j : j)) & 1u) != 0;
        key[j + 1] = static_cast<unsigned char>(1 + facet + (out ? facets : 0));
    }
    return key;
}

inline Matrix correction(const std::vector<Beam> &rays, size_t regular, int n,
                         const std::vector<Matrix> &j) {
    if (j.size() != rays.size() || (n != 8 && n != 18) || regular > rays.size())
        throw std::invalid_argument("Pairing needs an intact prism trace");
    std::map<Key, Pair> all;
    std::vector<int> path;
    path.reserve(32);
    for (size_t i = 0; i < rays.size(); ++i) {
        const auto &b = rays[i];
        path.clear();
        // Empty path: physical shadow. Apertures at total internal reflection
        // store the incident beam's track and the additional encounter.
        if (b.lastFacetId != __INT_MAX__) {
            Tracks::RecoverTrack(b, n, path);
            if (i >= regular) path.push_back(b.lastFacetId);
            if (path.empty() || path.back() != b.lastFacetId)
                throw std::runtime_error("Incomplete prism path");
        }
        Key k = encode(path, unsigned(b.locations), n, false);
        Key r = encode(path, unsigned(b.locations), n, true);
        auto &pair = all[std::min(k, r)];
        pair.self = (k == r);
        add(pair.c[k > r], common(j[i]));
    }
    Matrix delta = {};
    for (const auto &item : all) {
        const auto &z = item.second;
        const double wt = inner(z.c[0], z.c[0]) + inner(z.c[1], z.c[1]);
        if (wt == 0.) continue;
        Matrix t = z.c[0];
        add(t, z.c[1]);
        // The soft overlap is a model for duplicate paths. It is not a
        // consequence of reciprocity. A self-reversed path is counted once.
        const double overlap = 2. * inner(z.c[0], trans(z.c[1])) / wt;
        const double rho = z.self ? 1. : std::max(0., std::min(1., overlap));
        Matrix sym = t;
        add(sym, trans(t));
        add(delta, sym, 1. / std::sqrt(2. * (1. + rho)));
        add(delta, t, -1.);
    }
    return delta;
}

// Vector spherical reproducing kernel divided by (1+z). The removable
// antipodal singularity of parallel transport cancels analytically.
inline double window(int L, double z) {
    z = std::max(-1., std::min(1., z));
    double p = 1., v = .5 * (5. * z - 1.);
    for (int k = 2; k < L; ++k) {
        const double a = 2. * k + 3.;
        const double f = ((a-1.) * ((a-2.) * a * z - 3.) * v -
                          2. * k * (k+1.) * a * p) / (2. * k * (k+3.) * (a-2.));
        p = v;
        v = f;
    }
    return (L == 1 ? p : v) / double(2 * L);
}

inline void apply(Matrix &out, const Matrix &delta, int L, const Point3d &s, const Point3d &f) {
    double x, y, z;
    compute_transverse_basis_inline(f.x, f.y, f.z, s.x, s.y, s.z, x, y, z);
    const double w = window(L, s.z);
    const double basis[2][3] = {{x,y,z}, {f.x,f.y,f.z}};
    for (int i = 0; i < 2; ++i) {
        const auto &b = basis[i];
        // Minimal-rotation transport of the two axes from +z to s.
        const double tx = w * (b[2] * s.x - (1. + s.z) * b[0]);
        const double ty = w * ((1. + s.z) * b[1] - b[2] * s.y);
        for (int k = 0; k < 4; ++k)
            out[4*i+k] += tx * delta[k] + ty * delta[4+k];
    }
}
} // namespace pathpair

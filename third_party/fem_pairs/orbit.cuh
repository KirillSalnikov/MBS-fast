#pragma once
#include "transport.cuh"
namespace eik {
// An orbit on successive neighbours alternates between two incidence
// angles. For every two reflections its local (u,v) coordinates translate
// by (du,dv). For six reflections its direction and its face also return.
EHD int circuit(const Shape* model, int from, Mask& m, Wave& w, const Branch& one, int available,
                double cutoff, double minFlux, double area) {
    if (available < 6 || from < 6 || from >= 12 || fabs(w.d.z) > .865) return 0;
    const auto& f = model->f[from];
    double c0 = dot(w.d, f.n);
    if (!(c0 > 1.e-6 && 1. - c0 * c0 > 1. / (model->n * model->n) + 1.e-9)) return 0;
    // Total reflection preserves power and projected area times index.
    // Leave grazing and near-threshold events to the ordinary stepper.
    double threshold = cutoff * (1. + 1.e-8);
    if (!(w.value.sq() > threshold && w.value.sq() * area * model->n * c0 > minFlux * (1. + 1.e-8))) return 0;
    int side = 1, other = (from + 1) % 6 + 6;
    if (dot(one.d, model->f[other].n) <= 0.) {
        side = -1;
        other = (from + 5) % 6 + 6;
    }
    const auto& g = model->f[other];
    double c1 = dot(one.d, g.n);
    if (!(c1 > 1.e-6 && 1. - c1 * c1 > 1. / (model->n * model->n) + 1.e-9)) return 0;
    // Along the wall put x = u for side +1 and x = 1-u for side -1.
    // After one hit x' = 1 - c0*x/c1. After two, x'' = x + 1 - c1/c0.
    // If x,x'' are inside the wall so is x'. The local v points DOWN,
    // advances monotonically and stays between its endpoint values.
    double du = side * (c0 - c1) / c0, dv = -.86602540378443864676 * sqrt(norm2(f.u)) * one.d.z / c0;
    if (fabs(du) >= 1. / 3 || fabs(dv) >= 1. / 3 || m.area() < 1.e-13) return 0;
    // One bound for the whole convex aperture. All vertices must
    // stay on uncut walls until a multiple of three *pairs* has passed.
    double n = available / 2;
    constexpr double eps = 1.e-9;
    double xmax = 0., zmax = 0.;
    for (int j = 0; j < m.n; ++j) {
        double x = m.v[j].x, y = m.v[j].y;
        xmax = fmax(xmax, du >= 0. ? x : 1. - x);
        zmax = fmax(zmax, dv >= 0. ? y : 1. - y);
    }
    if (du != 0.) n = fmin(n, (1. - eps - xmax) / fabs(du));
    if (dv != 0.) n = fmin(n, (1. - eps - zmax) / fabs(dv));
    if (!(n >= 3.)) return 0;
    int pairs = 3 * (int(n) / 3);
    Branch path[2];
    if (split(g, one.d, model->n, path) != 1) return 0;
    // For |d.z|<0.87 frame(d) co-rotates with the walls. The two
    // Jones factors repeat without any extra change of reference.
    int power = pairs;
    Jones A = path[0].F * one.F;
    while (power) {
        if (power & 1) w.value = A * w.value;
        power >>= 1;
        if (power) A = A * A;
    }
    w.delay += pairs * (one.optical + path[0].optical);
    for (int j = 0; j < m.n; ++j) {
        m.v[j].x += pairs * du;
        m.v[j].y += pairs * dv;
    }
    return 2 * pairs;
}
} // namespace eik

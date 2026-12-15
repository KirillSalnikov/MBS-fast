// Compare the full stable order rather than only on-axis intensity. The
// order of facets with disjoint cutouts also affects beam fragmentation.
#include "scattering/ScatteringNonConvex.h"
#include "particle/BulletRosette.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>

struct RosetteOrderingProbe {
    static bool prepare(ScatteringNonConvex &scattering)
    {
        scattering.BuildFacetNormalCache();
        return scattering.m_separatedArms;
    }

    static void compare(ScatteringNonConvex &scattering, Point3f dir, IntArray ids)
    {
        IntArray reference = ids;
        scattering.m_separatedArms = false;
        scattering.SortFacets_faster(dir, reference);
        scattering.m_separatedArms = true;
        scattering.SortFacets_faster(dir, ids);
        if (reference.size != ids.size ||
            !std::equal(reference.arr, reference.arr + reference.size, ids.arr))
            throw std::runtime_error("rosette changed the facet ordering");
    }
};

int main(int argc, char **argv)
{
    const int steps = argc > 1 ? std::atoi(argv[1]) : 96;
    if (steps <= 0 || steps > 100000) return 2;
    std::mt19937_64 rnd(0x887ac422);
    std::uniform_real_distribution<double> random(-1., 1.);
    Light incident;
    incident.direction = Point3f(0, 0, -1);
    incident.polarizationBasis = Point3f(0, 1, 0);
    const complex index(1.3116, 1.4898e-9);
    int total = 0;
    for (double diameter : {.0007, 54.83577863906333, 1., 7e5}) {
        for (double peak : {.82, .81, 2.1, 1.3, .15, -1.}) {
            const bool joined = peak > 0;
            std::unique_ptr<BulletRosette> p(new BulletRosette(
                index, diameter, 3.*diameter, std::abs(peak)*diameter, joined));
            std::unique_ptr<ScatteringNonConvex> tracer(
                new ScatteringNonConvex(p.get(), &incident, true, 14));
            for (int it = 0; it < 10; ++it) {
                const double a = random(rnd), b = random(rnd), g = random(rnd);
                p->Rotate(it ? 3*a : 0., it ? 6*b : 0., it ? 6*g : 0.);
                const bool enabled = RosetteOrderingProbe::prepare(*tracer);
                if (enabled != (joined && peak > .5))
                    throw std::runtime_error("unexpected geometry acceptance");
                if (!enabled) continue;
                for (int trial = 0; trial < steps; ++trial) {
                    Point3f d(random(rnd), random(rnd), random(rnd));
                    const int m = rnd()%78, n = rnd()%78;
                    // Sample normals, exact edges, coincident arm depths and
                    // near-tangent pairs as well as unconstrained rays.
                    switch (trial%7) {
                    case 1: d = p->facets[m].ex_normal; break;
                    case 2: d = p->facets[m].arr[1] - p->facets[m].arr[0]; break;
                    case 3: d = p->facets[m].center - p->facets[n].center; break;
                    case 4: d = CrossProduct(p->facets[m].ex_normal, p->facets[n].ex_normal); break;
                    case 5: d = p->facets[7 + 13*(rnd()%6)].ex_normal; break;
                    default: break;
                    }
                    if (!(Length(d) > 1.e-10*std::min(diameter, 1.))) continue;
                    Normalize(d);
                    if (trial%7 && trial%2) {
                        const double eps = std::pow(10., -6. - double(rnd()%10));
                        d = d + Point3f(random(rnd)*eps, random(rnd)*eps, random(rnd)*eps);
                        Normalize(d);
                    }
                    IntArray ids;
                    for (int id = 0; id < p->nFacets; ++id) {
                        const auto cosine = DotProduct(p->facets[id].ex_normal, d);
                        if (trial%11 == 0 || (trial%3 == 0 ? cosine > EPS_PROJECTION
                                                           : cosine < -EPS_PROJECTION))
                            ids.Add(id);
                    }
                    if (trial%5 == 1) {
                        std::shuffle(ids.arr, ids.arr + ids.size, rnd);
                        if (ids.size >= 2) ids.size = 2 + rnd()%(ids.size - 1);
                    }
                    RosetteOrderingProbe::compare(*tracer, d, ids);
                    ++total;
                }
            }
        }
    }
    std::cout << "PASS " << total << " full facet orders, 4 scales, separate tips and broad tips guarded\n";
    return 0;
}

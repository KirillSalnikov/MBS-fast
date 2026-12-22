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
    static bool equal(const Polygon &a, const Polygon &b)
    {
        if (a.nVertices != b.nVertices) return false;
        for (int i = 0; i < a.nVertices; ++i)
            if (a.arr[i].cx != b.arr[i].cx || a.arr[i].cy != b.arr[i].cy ||
                a.arr[i].cz != b.arr[i].cz) return false;
        return true;
    }

    static int compareApertures(ScatteringNonConvex &s)
    {
        if (!s.m_rosetteWholeAperture)
            throw std::runtime_error("joined aperture optimization not enabled");
        std::unique_ptr<PolygonArray> before(new PolygonArray), after(new PolygonArray);
        const double scale = s.m_geometryScale;
        int tests=0, full=0, partial=0;
        for (int axis = 0; axis < 3; ++axis) {
            const auto point = [axis](double x, double y, double z) {
                if (axis == 0) return Point3f(z, x, y);
                if (axis == 1) return Point3f(y, z, x);
                return Point3f(x, y, z);
            };
            Point3f normal = point(0., 0., 1.);
            normal.d_param = 0.;
            for (int n = 3; n <= 8; ++n)
            for (double winding : {-1., 1.})
            for (double aspect : {1., 1e-4, 1e-8})
            for (double drift : {0., 1e-15, 1e-13, -1e-12, 1e-8, .03, -.2})
            for (double slope : {0., .3, 1e5}) {
                const Point3f dir = point(slope, 0., -1.);
                Polygon source, clip, a, b;
                source.nVertices = clip.nVertices = n;
                for (int i = 0; i < n; ++i) {
                    const double phi = winding * 6.283185307179586 * i / n;
                    const double x = .113*scale*std::cos(phi), y = .157*aspect*scale*std::sin(phi);
                    const double dz = .15*scale/(1.+slope);
                    source.arr[i] = point(x, y, 0.);
                    clip.arr[i] = point(x-slope*dz+drift*scale, y, dz);
                }
                before->Clear(); after->Clear();
                s.m_rosetteWholeAperture = false;
                s.Difference(source, normal, clip, normal, dir, *before, &a);
                s.m_rosetteWholeAperture = true;
                s.Difference(source, normal, clip, normal, dir, *after, &b);
                if (!equal(a,b) || before->size != after->size)
                    throw std::runtime_error("changed reached aperture or number of fragments");
                for (size_t i = 0; i < before->size; ++i)
                    if (!equal(before->arr[i], after->arr[i]))
                        throw std::runtime_error("changed aperture complement");
                full += equal(source, a) && before->size == 0;
                partial += a.nVertices >= 3 && before->size;
                ++tests;
            }
        }
        if (!full || !partial) throw std::runtime_error("aperture cases missing");
        return tests;
    }
    static bool prepare(ScatteringNonConvex &scattering)
    {
        scattering.BuildFacetNormalCache();
        scattering.BuildFacetVisibilityCache();
        scattering.BuildFacetProjectionCache();
        return scattering.m_separatedArms;
    }

    static void compareHits(ScatteringNonConvex &s, int source, Point3f d, int trial)
    {
        const Facet& f = s.m_facets[source];
        Beam beam;
        beam.location = trial%2 ? Location::Out : Location::In;
        beam.lastFacetId = source;
        const auto sign = DotProduct(d, f.ex_normal);
        beam.direction = ((sign < 0.) == (beam.location == Location::Out)) ? -d : d;
        if (trial%5 == 0) {
            beam.SetPolygon(f);
        } else {
            // Small, convex apertures inside the source face. Cover lengths
            // 3..10, including both tails and the non-vectorized fallback.
            beam.nVertices = 3 + trial%8;
            const auto u = (f.arr[0]-f.center)*.08, v = (f.arr[1]-f.center)*.08;
            for (int i = 0; i < beam.nVertices; ++i) {
                const double angle = 6.283185307179586*i/beam.nVertices;
                beam.arr[i] = f.center + u*std::cos(angle) + v*std::sin(angle);
            }
        }
        IntArray ids;
        s.FindVisibleFacets(beam, ids);
        s.m_traceCpuProjectedPrefilterMargin = trial%3 == 0 ? 1.e-7*s.m_geometryScale : -1.;
        int first = -1, second = -1;
        Polygon a, b;
        s.m_separatedArms = false;
        const bool ref = s.FindSoleIntersection(beam, ids, first, a);
        s.m_separatedArms = true;
        const bool fast = s.FindSoleIntersection(beam, ids, second, b);
        if (ref != fast || (ref && (first != second || (first >= 0 && !equal(a,b)))))
            throw std::runtime_error("rosette changed an aperture hit");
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
    int total = 0, apertures = 0;
    for (double diameter : {.0007, 54.83577863906333, 1., 7e5}) {
        for (double peak : {.82, .81, 2.1, 1.3, .15, -1.}) {
            const bool joined = peak > 0;
            std::unique_ptr<BulletRosette> p(new BulletRosette(
                index, diameter, 3.*diameter, std::abs(peak)*diameter, joined));
            std::unique_ptr<ScatteringNonConvex> tracer(
                new ScatteringNonConvex(p.get(), &incident, true, 14));
            if (peak == .82) apertures += RosetteOrderingProbe::compareApertures(*tracer);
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
                    RosetteOrderingProbe::compareHits(*tracer, m, d, trial);
                    ++total;
                }
            }
        }
    }
    std::cout << "PASS " << total << " full facet orders and hit comparisons, " << apertures
              << " aperture differences, 4 scales, separate tips and broad tips guarded\n";
    return 0;
}

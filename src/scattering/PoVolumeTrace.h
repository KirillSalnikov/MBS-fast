#pragma once
#include "Beam.h"
#ifdef PO_FRESNEL
#include "PoEdgePower.h"
#endif
#include <vector>

// The optional CPU probes observe rays of one orientation at a time.
// The ordinary tracer is compiled without PO_INTERIOR and has no callback.
namespace po_volume {
struct JonesVectors {
    // Real and imaginary parts of the two vector columns in laboratory xyz.
    double value[4][3];

    void set(const Beam &b, const Point3f &first, const Point3f &second, double scale) {
        for (int i = 0; i < 3; ++i) {
            const double a = first.coordinates[i] * scale, c = second.coordinates[i] * scale;
            value[0][i] = a * real(b.J.m11) + c * real(b.J.m21);
            value[1][i] = a * imag(b.J.m11) + c * imag(b.J.m21);
            value[2][i] = a * real(b.J.m12) + c * real(b.J.m22);
            value[3][i] = a * imag(b.J.m12) + c * imag(b.J.m22);
        }
    }
};

#ifdef PO_FRESNEL
struct Source {
    double path, normal[3];
    JonesVectors electric, current;

    void set(const Beam &b, const Point3f &nu, double n) {
        const Point3f &p = b.polarizationBasis;
        Point3f t = CrossProduct(p, b.direction);
        Normalize(t);
        for (int i = 0; i < 3; ++i)
            normal[i] = nu.coordinates[i];
        // E_t and -nu x (Z0 H), on the material side, before reflection.
        electric.set(b, t - nu * DotProduct(nu, t), p - nu * DotProduct(nu, p), 1.);
        current.set(b, CrossProduct(nu, CrossProduct(b.direction, t)),
                    CrossProduct(nu, CrossProduct(b.direction, p)), -n);
    }
};
#else
struct Ray {
    double u[3];
    JonesVectors electric;

    void set(const Beam &b, const Point3f &nu, double contrast) {
        const Point3f &p = b.polarizationBasis;
        Point3f t = CrossProduct(p, b.direction);
        Normalize(t);
        for (int i = 0; i < 3; ++i)
            u[i] = b.direction.coordinates[i];
        electric.set(b, t, p, .5 * contrast * DotProduct(nu, b.direction));
    }
};

struct Source {
    double path;
    Ray incoming, reflected;
    bool pair;
};
#endif

struct Capture {
    double index = 0., wavelength = 0.;
    bool edge_power = false;
    bool pair_paths = false;
    size_t exterior = 0;
    std::vector<Beam> apertures;
    std::vector<Source> sources;

    void reset() {
        apertures.clear();
        sources.clear();
        exterior = 0;
    }

    void add(const Beam &b, const Polygon &face, const Point3f &nu, int facet,
             const Beam *r = nullptr) {
        apertures.push_back(b);
        Beam &cap = apertures.back();
        cap.SetPolygon(face);
        cap.lastFacetId = facet;
        cap.location = Location::Out;
        sources.emplace_back();
        Source &src = sources.back();
        src.path = b.opticalPath + index * (b.front + DotProduct(cap.Center(), b.direction));
#ifdef PO_FRESNEL
        (void)r;
        src.set(b, nu, index);
#else
        // At internal reflection the next entrance and the old exit have
        // identical polygons, phase and tangential wave vectors.
        src.incoming.set(b, nu, index * index - 1.);
        src.pair = r != nullptr;
        if (r)
            src.reflected.set(*r, nu, index * index - 1.);
#endif
    }

#ifdef PO_FRESNEL
    // The scattering code restores the incident matrix after splitting.
    // EMIT and REFLECT always act on the same input. The ordinary Fresnel
    // phase of total reflection is applied only after this step.
    void reflect(Beam &incBeam, const Beam &inBeam, const Point3f &normal, int facetID,
                 const Polygon *whole = nullptr) {
        if (!edge_power) {
            add(incBeam, inBeam, normal, facetID);
            return;
        }
        const double k = 2. * po_edge::pi / wavelength;
        const double n = index;
        const double u = n * std::abs(DotProduct(normal, incBeam.direction));
        Point3f ex = CrossProduct(incBeam.polarizationBasis, normal);
        Normalize(ex);
        // A non-convex trace can clip the same beam into adjacent
        // polygons in arbitrary order. Estimate attenuation on the physical
        // sidewall once per direction, keeping each actual cap for radiation.
        const Polygon &support = whole ? *whole : static_cast<const Polygon &>(inBeam);
        const auto anchor = support.arr[0];
        po_edge::Point xy[MAX_VERTEX_NUM];
        for (int j = 0; j < support.nVertices; ++j) {
            const auto v = support.arr[j] - anchor;
            xy[j] = {k * DotProduct(ex, v), k * DotProduct(incBeam.polarizationBasis, v)};
        }
        const po_edge::Sym loss = po_edge::gram(xy, support.nVertices,
                                               support.Area() * k * k, n, u);
        const auto original = incBeam.J;
        const auto apply = [&](const po_edge::Sym& a) {
            incBeam.J.m11 = original.m11 * a.pp + original.m21 * a.ps;
            incBeam.J.m12 = original.m12 * a.pp + original.m22 * a.ps;
            incBeam.J.m21 = original.m11 * a.ps + original.m21 * a.ss;
            incBeam.J.m22 = original.m12 * a.ps + original.m22 * a.ss;
        };
        apply(loss.emission());
        add(incBeam, inBeam, normal, facetID);
        apply(loss.reflection());
    }
#endif

    void finish(std::vector<Beam> &rays) {
#ifdef PO_FRESNEL
        exterior = rays.size();
        rays.insert(rays.end(), apertures.begin(), apertures.end());
#else
        rays.swap(apertures);
#endif
        apertures.clear();
    }
};

inline Capture *&active() {
    static thread_local Capture *current = nullptr;
    return current;
}

struct Scope {
    Capture *previous;

    explicit Scope(Capture &x) : previous(active()) {
        x.reset();
        active() = &x;
    }
    ~Scope() { active() = previous; }
    Scope(const Scope &) = delete;
    Scope &operator=(const Scope &) = delete;
};
} // namespace po_volume

#pragma once

#include "geometry_lib.h"

#include <algorithm>
#include <cfloat>
#include <cmath>

// All topology predicates and generated vertices use the same double storage.
// Tolerances are relative to the physical scale of the corresponding length,
// area, or scalar product instead of being absolute model-space constants.
// Keep roughly 40 significant binary bits for topology decisions.  This is
// well below physical/model resolution, but above accumulated roundoff from
// repeated projection and clipping in double precision.
constexpr double GEOMETRY_RELATIVE_EPSILON = 0x1p-40;
constexpr double EPS_PROJECTION = GEOMETRY_RELATIVE_EPSILON;

inline double geometry_length_tolerance(double scale)
{
    return GEOMETRY_RELATIVE_EPSILON
        * std::max(std::fabs(scale), DBL_MIN);
}

inline double geometry_area_tolerance(double scale)
{
    const double length = std::max(std::fabs(scale), DBL_MIN);
    return GEOMETRY_RELATIVE_EPSILON * length * length;
}

inline double geometry_depth_tolerance(double scale)
{
    // A depth classification combines a rotated plane parameter, a dot
    // product and a projection.  Allow their accumulated rounding while still
    // retaining about 37 significant binary bits of geometric separation.
    return 8.0 * geometry_length_tolerance(scale);
}

inline double geometry_parallel_tolerance(double productScale)
{
    return GEOMETRY_RELATIVE_EPSILON
        * std::max(std::fabs(productScale), DBL_MIN);
}

inline double geometry_length3(double x, double y, double z)
{
    return std::sqrt(x*x + y*y + z*z);
}

inline bool geometry_points_distinct(const Point3f &a, const Point3f &b,
                                     double geometryScale)
{
    const double dx = a.cx - b.cx;
    const double dy = a.cy - b.cy;
    const double dz = a.cz - b.cz;
    const double tolerance = geometry_length_tolerance(geometryScale);
    return dx*dx + dy*dy + dz*dz > tolerance*tolerance;
}

// Clip a convex polygon by an affine scalar field sampled at its vertices.
// The scalar is interpolated along every edge, so the generated crossing lies
// on the exact zero level set.  Values within tolerance are snapped to zero;
// this keeps topology decisions scale invariant without displacing the plane.
inline int clip_polygon_by_nonnegative_scalar(const Point3f *input,
                                               const double *scalar,
                                               int inputSize,
                                               double tolerance,
                                               Point3f *output)
{
    if (inputSize <= 0)
        return 0;
    if (inputSize > MAX_VERTEX_NUM)
        throw std::runtime_error("invalid polygon size in half-space clipping");

    const auto snapped = [tolerance](double value) {
        return std::fabs(value) <= tolerance ? 0.0 : value;
    };
    const auto append = [](Point3f *vertices, int &size,
                           const Point3f &point) {
        if (size >= MAX_VERTEX_NUM)
            throw std::runtime_error(
                "half-space clipping exceeds the 64-vertex geometry limit");
        vertices[size++] = point;
    };

    int outputSize = 0;
    Point3f start = input[inputSize - 1];
    double startValue = snapped(scalar[inputSize - 1]);
    bool startInside = startValue >= 0.0;

    for (int index = 0; index < inputSize; ++index)
    {
        const Point3f end = input[index];
        const double endValue = snapped(scalar[index]);
        const bool endInside = endValue >= 0.0;

        if (startInside != endInside)
        {
            const double denominator = startValue - endValue;
            if (std::fabs(denominator) > DBL_MIN)
            {
                const double fraction = std::max(0.0, std::min(1.0,
                    startValue / denominator));
                append(output, outputSize,
                       start + (end - start)*fraction);
            }
        }
        if (endInside)
            append(output, outputSize, end);

        start = end;
        startValue = endValue;
        startInside = endInside;
    }
    return outputSize;
}

// ProjectToFacetPlane maps p to p - t*direction, where
// t = plane(p)/(direction.planeNormal).  In the beam-clipping callers the
// projection direction points from a target facet back to the source aperture,
// so only t <= 0 belongs to the forward ray half-space.  Clip the polygon
// before projection: accepting the complete polygon when only one vertex is
// forward lets its behind-plane part shadow the aperture.
inline int clip_polygon_by_nonpositive_projection_parameter(
    const Point3f *input, int inputSize,
    const Point3f &planeNormal, const Point3f &projectionDirection,
    double depthTolerance, Point3f *output,
    bool *inputFullyForward = nullptr)
{
    if (inputFullyForward != nullptr)
        *inputFullyForward = false;
    if (inputSize <= 0)
        return 0;
    if (inputSize > MAX_VERTEX_NUM)
        throw std::runtime_error("invalid polygon size in projection-depth clipping");

    const double denominator = DotProduct(projectionDirection, planeNormal);
    const double denominatorScale = std::sqrt(
        DotProduct(projectionDirection, projectionDirection)
        * DotProduct(planeNormal, planeNormal));
    if (denominatorScale <= DBL_MIN
        || std::fabs(denominator)
            <= geometry_parallel_tolerance(denominatorScale))
    {
        return 0;
    }

    const double denominatorSign = denominator >= 0.0 ? 1.0 : -1.0;
    double forwardScalar[MAX_VERTEX_NUM];
    bool fullyForward = true;
    for (int i = 0; i < inputSize; ++i)
    {
        const double planeValue = DotProduct(input[i], planeNormal)
            + planeNormal.d_param;
        // -t >= 0, without dividing by a possibly small denominator.
        forwardScalar[i] = -planeValue * denominatorSign;
        fullyForward = fullyForward
            && forwardScalar[i] >= -depthTolerance * std::fabs(denominator);
    }
    if (fullyForward && inputFullyForward != nullptr)
    {
        *inputFullyForward = true;
        return inputSize;
    }
    return clip_polygon_by_nonnegative_scalar(
        input, forwardScalar, inputSize,
        depthTolerance * std::fabs(denominator), output);
}

inline bool is_inside_i(const Point3f &x, const Point3f &p1,
                        const Point3f &p2, const Point3f &normal)
{
    const double ex = p2.cx - p1.cx;
    const double ey = p2.cy - p1.cy;
    const double ez = p2.cz - p1.cz;
    const double qx = x.cx - p1.cx;
    const double qy = x.cy - p1.cy;
    const double qz = x.cz - p1.cz;

    const double crossX = ey*qz - ez*qy;
    const double crossY = ez*qx - ex*qz;
    const double crossZ = ex*qy - ey*qx;
    const double side = crossX*normal.cx
        + crossY*normal.cy + crossZ*normal.cz;
    const double edgeLengthSquared = ex*ex + ey*ey + ez*ez;
    const double offsetLengthSquared = qx*qx + qy*qy + qz*qz;
    const double normalLengthSquared = DotProduct(normal, normal);
    if (side >= 0.0)
        return true;
    const double scaleSquared = edgeLengthSquared
        * std::max(edgeLengthSquared, offsetLengthSquared)
        * normalLengthSquared;
    const double epsilonSquared = GEOMETRY_RELATIVE_EPSILON
        * GEOMETRY_RELATIVE_EPSILON;
    return side*side <= epsilonSquared*scaleSquared;
}

inline bool is_layOnLine_i(const Point3f &x, const Point3f &a,
                           const Point3f &b)
{
    const Point3f ab = b - a;
    const Point3f ax = x - a;
    const double length2 = Norm(ab);
    if (length2 <= DBL_MIN)
        return false;

    const double t = DotProduct(ax, ab) / length2;
    return t >= -EPS_PROJECTION && t <= 1.0 + EPS_PROJECTION;
}

// During clipping the first line is an aperture segment. A tolerance can
// classify one of two points on the same side as inside. The intersection
// with the infinite line then lies beyond an endpoint and must not grow
// the aperture. The clipping loop already emits the retained endpoint.
// The line/line primitive also has callers which need extrapolation.
template<bool segment = false>
inline Point3f intersect_geometry_lines(const Point3f &a1,
                                        const Point3f &b1,
                                        const Point3f &va,
                                        const Point3f &vb,
                                        const Point3f &normal,
                                        bool &ok)
{
    const Point3f transverse = CrossProduct(vb, normal);
    const double denominator = DotProduct(va, transverse);
    const double denominatorScale = std::sqrt(
        DotProduct(va, va) * DotProduct(transverse, transverse));
    if (denominatorScale <= DBL_MIN
        || std::fabs(denominator)
            <= geometry_parallel_tolerance(denominatorScale))
    {
        ok = false;
        return Point3f();
    }

    const double t = DotProduct(a1 - b1, transverse) / denominator;
    if (segment && (t > 0.0 || t < -1.0))
    {
        ok = false;
        return Point3f();
    }
    const Point3f result = a1 - va*t;
    if (!std::isfinite(result.cx) || !std::isfinite(result.cy)
        || !std::isfinite(result.cz))
    {
        ok = false;
        return Point3f();
    }

    ok = true;
    return result;
}

template<bool segment = false>
inline Point3f intersect_i(const Point3f &a1, const Point3f &a2,
                           const Point3f &b1, const Point3f &b2,
                           const Point3f &normal, bool &ok)
{
    return intersect_geometry_lines<segment>(a1, b1, a2 - a1, b2 - b1, normal, ok);
}

// A rotated facet is fixed while its many incident apertures are clipped.
// Store only edge invariants, retaining the operation order and tolerances of
// is_inside_i / intersect_geometry_lines. Rebuild after every particle rotation.
struct PreparedClippingEdge
{
    Point3f origin, edge, normal, transverse;
    double edgeLengthSquared, normalLengthSquared, transverseLengthSquared;
    PreparedClippingEdge(const Point3f& p1,const Point3f& p2,const Point3f& n)
        : origin(p1),edge(p2-p1),normal(n),transverse(CrossProduct(edge,normal)),
          edgeLengthSquared(edge.cx*edge.cx+edge.cy*edge.cy+edge.cz*edge.cz),
          normalLengthSquared(DotProduct(normal,normal)),
          transverseLengthSquared(DotProduct(transverse,transverse)) {}
    bool Contains(const Point3f& x)const
    {
        const double qx=x.cx-origin.cx,qy=x.cy-origin.cy,qz=x.cz-origin.cz;
        const double crossX=edge.cy*qz-edge.cz*qy;
        const double crossY=edge.cz*qx-edge.cx*qz;
        const double crossZ=edge.cx*qy-edge.cy*qx;
        const double side=crossX*normal.cx+crossY*normal.cy+crossZ*normal.cz;
        if(side>=0.0)return true;
        const double offsetLengthSquared=qx*qx+qy*qy+qz*qz;
        const double scaleSquared=edgeLengthSquared*std::max(edgeLengthSquared,offsetLengthSquared)*normalLengthSquared;
        const double epsilonSquared=GEOMETRY_RELATIVE_EPSILON*GEOMETRY_RELATIVE_EPSILON;
        return side*side<=epsilonSquared*scaleSquared;
    }
    template<bool segment = false>
    Point3f Intersect(const Point3f& a1,const Point3f& a2,bool& ok)const
    {
        const Point3f va=a2-a1;
        const double denominator=DotProduct(va,transverse);
        const double denominatorScale=std::sqrt(DotProduct(va,va)*transverseLengthSquared);
        if(denominatorScale<=DBL_MIN||std::fabs(denominator)<=geometry_parallel_tolerance(denominatorScale)){
            ok=false;return Point3f();
        }
        const double t=DotProduct(a1-origin,transverse)/denominator;
        if(segment&&(t>0.0||t< -1.0)){ok=false;return Point3f();}
        const Point3f result=a1-va*t;
        if(!std::isfinite(result.cx)||!std::isfinite(result.cy)||!std::isfinite(result.cz)){
            ok=false;return Point3f();
        }
        ok=true;return result;
    }
};

inline Point3f intersect_iv(const Point3f &a1, const Point3f &b1,
                            const Point3f &va, const Point3f &vb,
                            const Point3f &normal, bool &ok)
{
    return intersect_geometry_lines(a1, b1, va, vb, normal, ok);
}

void computeIntersection(const Point3f &s, const Point3f &e,
                         const Point3f &p1, const Point3f &p2,
                         const Point3f &normal, Point3f &x);

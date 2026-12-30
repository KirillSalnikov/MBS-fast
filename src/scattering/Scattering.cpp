#include "Scattering.h"

#include <float.h>
#include <assert.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "geometry_lib.h"

using namespace std;
using ::complex;

static bool DisableTraceTrackIds()
{
    static const bool disabled = []() {
        const char *value = std::getenv("MBS_DISABLE_TRACK_IDS");
        return value != nullptr && value[0] == '1' && value[1] == '\0';
    }();
    return disabled;
}

static bool ForceTraceTrackIds()
{
    static const bool forced = []() {
        const char *value = std::getenv("MBS_FORCE_TRACK_IDS");
        return value != nullptr && value[0] == '1' && value[1] == '\0';
    }();
    return forced;
}

Scattering::Scattering(Particle *particle, Light *incidentLight, bool isOpticalPath,
                       int nActs)
    : m_particle(particle),
      m_geometryScale(particle->MaximalDimention()),
      m_geometryLengthTolerance(geometry_length_tolerance(m_geometryScale)),
      m_geometryAreaTolerance(geometry_area_tolerance(m_geometryScale)),
      m_geometryDepthTolerance(geometry_depth_tolerance(m_geometryScale)),
      m_unitFacetNormals(true),
      splitting(isOpticalPath),
      m_incidentLight(incidentLight),
      m_nActs(nActs),
      m_incidentEnergy(0.0)
{
    const char *whole = std::getenv("MBS_ROSETTE_WHOLE_APERTURE");
    m_rosetteWholeAperture = particle->IsJoinedBulletRosette()
        && (!whole || std::string(whole) != "0");
    m_traceCutoffStatistics = std::make_shared<TraceCutoffStatistics>();
    m_facets = m_particle->facets;
    const double unitTolerance = 128.0*DBL_EPSILON;
    for (int facet = 0; facet < m_particle->nFacets; ++facet)
    {
        if (std::fabs(Norm(m_facets[facet].in_normal) - 1.0)
            > unitTolerance)
        {
            m_unitFacetNormals = false;
            break;
        }
    }

    m_incidentDir = m_incidentLight->direction;
    m_incidentDir.d_param = m_incidentLight->direction.d_param;

    m_polarBasis = m_incidentLight->polarizationBasis;

    ::complex ri = m_particle->GetRefractiveIndex();
    splitting.ComputeRiParams(ri);
}

Scattering::~Scattering()
{
    FlushTraceStatistics();
}

void Scattering::FlushTraceStatistics() const
{
    std::atomic<long long>* counters[]={&m_traceCutoffStatistics->evaluated,
        &m_traceCutoffStatistics->rejected,&m_traceCutoffStatistics->rejectedJones,
        &m_traceCutoffStatistics->rejectedArea,&m_traceCutoffStatistics->rejectedImportance};
    for(int k=0;k<5;++k)if(m_bufferedTraceStatistics[k]){
        counters[k]->fetch_add(m_bufferedTraceStatistics[k],std::memory_order_relaxed);
        m_bufferedTraceStatistics[k]=0;
    }
}

bool Scattering::EnsureBeamTree()
{
    if (m_beamTree.capacity() == 0)
    {
        m_beamTree.reserve(m_particle->InitialBeamTreeReserve());
    }
    return true;
}

void Scattering::CopyRuntimeOptionsFrom(const Scattering &source)
{
    m_wave = source.m_wave;
    restriction = source.restriction;
    m_traceCutoffJRel = source.m_traceCutoffJRel;
    m_traceCutoffAreaRel = source.m_traceCutoffAreaRel;
    m_traceCutoffImportanceRel = source.m_traceCutoffImportanceRel;
    m_traceMaxBeams = source.m_traceMaxBeams;
    m_traceLimitRetries = source.m_traceLimitRetries;
    m_traceRetryFactor = source.m_traceRetryFactor;
    m_cutoffProfileName = source.m_cutoffProfileName;
    m_traceCutoffStatistics = source.m_traceCutoffStatistics;
    m_gpuTracePrefilter = source.m_gpuTracePrefilter;
    m_traceCpuProjectedPrefilter = source.m_traceCpuProjectedPrefilter;
    m_traceCpuProjectedPrefilterMargin = source.m_traceCpuProjectedPrefilterMargin;
    m_tracePrefilterStats = source.m_tracePrefilterStats;
    m_trackIdsRequired = source.m_trackIdsRequired;
    m_coherentShadow = source.m_coherentShadow;
    m_surfaceShadow = source.m_surfaceShadow;
}

bool Scattering::ScatterLightWithLimitRetry(
    double beta, double gamma, std::vector<Beam> &scatteredBeams,
    bool formShadow)
{
    const int originalMaxBeams = m_traceMaxBeams;
    bool ok = false;
    bool retried = false;
    int attempt = 0;
    const auto growLimit = [this](int limit) {
        const double grown = std::ceil(
            static_cast<double>(limit) * m_traceRetryFactor);
        return grown >= std::numeric_limits<int>::max()
            ? std::numeric_limits<int>::max()
            : std::max(limit + 1, static_cast<int>(grown));
    };
    if (m_traceMaxBeams > 0 && m_traceLimitRetries > 0)
    {
        const int learnedLimit =
            m_traceCutoffStatistics->learnedBeamLimit.load(
                std::memory_order_relaxed);
        while (attempt < m_traceLimitRetries
               && m_traceMaxBeams < learnedLimit)
        {
            m_traceMaxBeams = growLimit(m_traceMaxBeams);
            ++attempt;
        }
        if (m_traceMaxBeams > originalMaxBeams)
        {
            m_traceCutoffStatistics->learnedLimitStarts.fetch_add(
                1, std::memory_order_relaxed);
        }
    }
    const auto prepareRetry = [&]() {
        m_traceCutoffStatistics->retryAttempts.fetch_add(
            1, std::memory_order_relaxed);
        m_traceMaxBeams = growLimit(m_traceMaxBeams);
        retried = true;
        ++attempt;
    };
    try
    {
        for (;;)
        {
            scatteredBeams.clear();
            if (formShadow)
                FormShadowBeam(scatteredBeams);
            try
            {
                ok = ScatterLight(beta, gamma, scatteredBeams);
            }
            catch (const TraceLimitExceeded &)
            {
                if (attempt >= m_traceLimitRetries)
                {
                    m_traceCutoffStatistics->unrecoveredOrientations.fetch_add(
                        1, std::memory_order_relaxed);
                    throw;
                }
                prepareRetry();
                continue;
            }
            if (ok)
            {
                if (m_traceMaxBeams > originalMaxBeams)
                {
                    int observed =
                        m_traceCutoffStatistics->learnedBeamLimit.load(
                            std::memory_order_relaxed);
                    while (observed < m_traceMaxBeams
                           && !m_traceCutoffStatistics->learnedBeamLimit
                                   .compare_exchange_weak(
                                       observed, m_traceMaxBeams,
                                       std::memory_order_relaxed,
                                       std::memory_order_relaxed))
                    {
                    }
                }
                if (retried)
                    m_traceCutoffStatistics->recoveredOrientations.fetch_add(
                        1, std::memory_order_relaxed);
                break;
            }
            m_traceCutoffStatistics->unrecoveredOrientations.fetch_add(
                1, std::memory_order_relaxed);
            throw std::runtime_error(
                "orientation tracing failed before producing a complete beam set");
        }
    }
    catch (...)
    {
        m_traceMaxBeams = originalMaxBeams;
        throw;
    }
    m_traceMaxBeams = originalMaxBeams;
    return ok;
}

bool Scattering::NeedsTraceTrackIds() const
{
    if (m_trackIdsRequired) return true;
    if (DisableTraceTrackIds()) return false;
    return ForceTraceTrackIds()
        || !(std::fabs(imag(m_particle->GetRefractiveIndex())) <= DBL_EPSILON);
}

IdType Scattering::RecomputeTrackId(const IdType &oldId, int facetId)
{
    if (!NeedsTraceTrackIds()) return 0;

    const unsigned long base =
        static_cast<unsigned long>(m_particle->nFacets + 1);
    BigInteger newId(oldId);
    newId.multiplyAddNonnegative(
        base, static_cast<unsigned long>(facetId + 1) * base);
    return newId;
}

bool Scattering::PushBeamToTree(Beam &beam, int facetId, int level, Location location)
{
    beam.SetTracingParams(facetId, level, location);
#ifdef _DEBUG // DEB
    beam.dirs.push_back(beam.direction);
#endif
    if (location == Location::In && IsTracePruned(beam))
    {
        return true;
    }
    if (m_traceMaxBeams > 0 && m_treeSize >= m_traceMaxBeams)
    {
        m_traceCutoffStatistics->configuredBeamLimitHits.fetch_add(
            1, std::memory_order_relaxed);
        throw TraceLimitExceeded(
            "beam tree reached --trace-max-beams="
            + std::to_string(m_traceMaxBeams)
            + "; raise the limit or use 0 to disable it");
    }
    if (!EnsureBeamTree())
        return false;

    m_beamTree.push_back(beam);
    m_treeSize = (int)m_beamTree.size();
    return true;
}

void Scattering::SetIncidentBeamOpticalParams(unsigned facetId,
                                              Beam &inBeam, Beam &outBeam)
{
    const Point3f &normal = m_facets[facetId].in_normal;
    splitting.ComputeCosA(m_incidentDir, normal);

    if (!splitting.IsNormalIncidence()) // regular incidence
    {
        Beam fakeIncidentBeam;
        fakeIncidentBeam.SetLight(*m_incidentLight);
        const Point3f &facetNormal = m_facets[facetId].in_normal;
        ComputePolarisationParams(-fakeIncidentBeam.direction, facetNormal,
                                  fakeIncidentBeam);
        splitting.ComputeRegularBeamParamsExternal(facetNormal,
                                                     fakeIncidentBeam,
                                                     inBeam, outBeam);
    }
    else // normal incidence
    {
        splitting.ComputeNormalBeamParamsExternal(*m_incidentLight,
                                                    inBeam, outBeam);
    }
}

void Scattering::ComputePolarisationParams(const Vector3f &dir,
                                           const Vector3f &facetNormal, Beam &beam)
{
    Point3f newBasis = CrossProduct(facetNormal, dir);
    Normalize(newBasis);
    beam.RotateJMatrix(newBasis);
    beam.polarizationBasis = newBasis;
}

void Scattering::SplitLightToBeams(int facetId, Beam &inBeam, Beam &outBeam)
{
    SetPolygonByFacet(facetId, inBeam); // REF: try to exchange this to inBeam = m_facets[facetId]
    SetPolygonByFacet(facetId, outBeam);
    SetIncidentBeamOpticalParams(facetId, inBeam, outBeam);

//	if (m_isOpticalPath)
    {
        Point3f p = splitting.PhaseAnchor(inBeam);
        double path = splitting.ComputeIncidentOpticalPath(m_incidentDir, p);
        inBeam.opticalPath = 0;
        outBeam.opticalPath = 0;
        inBeam.AddOpticalPath(path, p);
        outBeam.AddOpticalPath(path, p);
        outBeam.opticalPath += splitting.ComputeOutgoingOpticalPath(outBeam);
    }
}

void Scattering::AddProjectedIncidentEnergy(int facetId, const Polygon &lightedPolygon)
{
    const Point3f &normal = m_facets[facetId].in_normal;
    double cosA = DotProduct(m_incidentDir, normal);
    m_incidentEnergy += lightedPolygon.Area() * cosA;
}

// TODO: пофиксить
bool Scattering::ScatterLight(double /*beta*/, double /*gamma*/, const std::vector<std::vector<int>> &/*tracks*/,
                              std::vector<Beam> &/*outBeams*/)
{
//	m_particle->Rotate(beta, gamma, 0);

//	for (unsigned int i = 0; i < tracks.size(); ++i)
//	{
//		int facetId = tracks.at(i).at(0);
//		const Point3f &extNormal = m_facets[facetId].ex_normal;

//		double cosIN = DotProduct(m_incidentDir, extNormal);

//		if (cosIN < EPS_COS_90) /// beam is not incident to this facet
//		{
//			continue;
//		}

//		std::vector<Beam> outBuff;
//		Beam incidentBeam;

//		// first incident beam
//		{
//			Beam outBeam;
//			SplitLightToBeams(facetId, incidentBeam, outBeam);
//			outBuff.push_back(outBeam);
//		}

//		unsigned int size = tracks.at(i).size();

//		try // internal beams
//		{
//			for (unsigned int j = 1; j < size; ++j)
//			{
//				facetId = tracks.at(i).at(j);

//				Beam inBeam;
//				SplitSecondaryBeams(incidentBeam, facetId, inBeam, outBuff);

//				incidentBeam = inBeam;
//			}
//		}
//		catch (const std::exception &)
//		{
//			continue;
//		}

//		outBeams.push_back(outBuff.back());
    //	}
    return false;
}

void Scattering::OrderVertices2f(std::vector<Point2f> &vertices,
                                 Polygon &orderedPolygon)
{
    if (vertices.empty())
        return;

    std::sort(vertices.begin(), vertices.end(),
              [](const Point2f &a, const Point2f &b)
              {
                  return a.x < b.x || (a.x == b.x && a.y < b.y);
              });

    std::vector<Point2f> hull;
    hull.reserve(vertices.size());

    auto cross = [](const Point2f &o, const Point2f &a, const Point2f &b)
    {
        const double ax = static_cast<double>(a.x) - o.x;
        const double ay = static_cast<double>(a.y) - o.y;
        const double bx = static_cast<double>(b.x) - o.x;
        const double by = static_cast<double>(b.y) - o.y;
        return ax*by - ay*bx;
    };

    for (const Point2f &p : vertices)
    {
        while (hull.size() >= 2
               && cross(hull[hull.size()-2], hull[hull.size()-1], p) <= 0)
        {
            hull.pop_back();
        }
        hull.push_back(p);
    }

    const size_t lowerSize = hull.size();
    for (int i = (int)vertices.size() - 2; i >= 0; --i)
    {
        const Point2f &p = vertices[i];
        while (hull.size() > lowerSize
               && cross(hull[hull.size()-2], hull[hull.size()-1], p) <= 0)
        {
            hull.pop_back();
        }
        hull.push_back(p);
    }

    if (hull.size() > 1)
        hull.pop_back();

    double signedArea = 0.0;
    for (size_t i = 0; i < hull.size(); ++i)
    {
        const Point2f &a = hull[i];
        const Point2f &b = hull[(i + 1) % hull.size()];
        signedArea += a.x*b.y - b.x*a.y;
    }

    // Keep the shadow aperture normal along -z, matching Natalia's N = -k.
    if (signedArea > 0.0)
        std::reverse(hull.begin(), hull.end());

    for (const Point2f &p : hull)
        orderedPolygon.AddVertex(Point3f(p.x, p.y, 0));
}

void Scattering::ProjectParticleToXY(std::vector<Point2f> &projected)
{
    Point3f n(0, 0, 1, 0);
    n.d_param = m_geometryScale;

    for (int i = 0; i < m_particle->nFacets; i++)
    {
        auto &f = m_particle->facets[i];

        if (DotProduct(f.in_normal, -n) < EPS_GRAZING_INCIDENCE)
        {
            for (int j = 0; j < f.nVertices; j++)
            {
//				auto p = ProjectPointToPlane(f.arr[j], -m_incidentDir, n);
//				projected.push_back(Point2f(-p.coordinates[0], -p.coordinates[1]));
                double tmp = (n.d_param - DotProduct(n, f.arr[j]));
                auto p = f.arr[j] + n*tmp;
                projected.push_back(Point2f(p.coordinates[0], p.coordinates[1]));
            }
        }
    }
}

void Scattering::RemoveDublicatedVertices2f(const std::vector<Point2f> &projected,
                                          std::vector<Point2f> &cleared)
{
    for (size_t i = 0; i < projected.size(); ++i)
    {
        bool isUnique = true;

        for (size_t j = i + 1; j < projected.size(); ++j)
        {
            const double scale = std::max({
                std::fabs(static_cast<double>(projected[i].x)),
                std::fabs(static_cast<double>(projected[i].y)),
                std::fabs(static_cast<double>(projected[j].x)),
                std::fabs(static_cast<double>(projected[j].y))});
            const double tolerance = geometry_length_tolerance(scale);
            if (std::fabs(static_cast<double>(projected[i].x) - projected[j].x)
                    <= tolerance
                && std::fabs(static_cast<double>(projected[i].y) - projected[j].y)
                    <= tolerance)
            {
                isUnique = false;
            }
        }

        if (isUnique)
        {
            cleared.push_back(projected[i]);
        }
    }
}

void Scattering::FormShadowBeam(std::vector<Beam> &scaterredBeams)
{
    // On a convex surface the incident field on the illuminated facets closes
    // the Kirchhoff surface with the outgoing fields. A projected flat screen
    // has different off-forward phases and cannot cancel a transparent body.
    // Include tangent facets: they carry tangential E/H even at zero ray flux.
    // The incoherent beam-intensity approximation retains its single projected
    // diffraction beam; it cannot enforce a coherent transparent-body limit.
    // Surface shadow is explicit: its transparent-body cancellation does not
    // establish better finite-contrast accuracy than projected diffraction.
    if (UsesSurfaceShadow() && !m_particle->IsConcave())
    {
        for (int f = 0; f < m_particle->nFacets; ++f)
        {
            if (DotProduct(m_incidentDir, m_facets[f].in_normal)
                    < -EPS_GRAZING_INCIDENCE)
                continue;
            Beam shadow;
            SetPolygonByFacet(f, shadow);
            shadow.SetLight(*m_incidentLight);
            shadow.J.Fill(complex(0., 0.));
            shadow.J.m11 = shadow.J.m22 = complex(-1., 0.);
            shadow.opticalPath = shadow.front = 0.;
            shadow.nActs = 0;
            shadow.location = Location::Out;
            shadow.lastFacetId = __INT_MAX__;
            scaterredBeams.push_back(shadow);
        }
        return;
    }
    std::vector<Point2f> projected;
    ProjectParticleToXY(projected);

    std::vector<Point2f> projectedCleared;
    RemoveDublicatedVertices2f(projected, projectedCleared);

    Beam shadowBeam;
    OrderVertices2f(projectedCleared, shadowBeam);

    Matrix2x2c jones;
    jones.m11 = -jones.m11;
    jones.m22 = -jones.m22;
    shadowBeam.SetMatrix(jones);

    shadowBeam.direction = m_incidentLight->direction;
    shadowBeam.polarizationBasis = m_incidentLight->polarizationBasis;
    // All physical beams used the same artificial 2*FAR_ZONE_DISTANCE phase.
    // Omitting that common phase avoids reducing a very large argument in
    // sin/cos and leaves every Mueller matrix unchanged.
    shadowBeam.opticalPath = 0.0;
    shadowBeam.lastFacetId = __INT_MAX__;
    scaterredBeams.push_back(shadowBeam);
}

bool Scattering::IsTerminalAct(const Beam &beam)
{
    // Test the relative cutoff before selecting and intersecting candidate
    // facets.  For an outgoing branch the caller still performs the final
    // external clipping, matching the historical termination semantics.
    return beam.nActs >= m_nActs || IsTracePruned(beam);
}

void Scattering::ResetTraceReference()
{
    m_traceRefJNorm = 0;
    m_traceRefArea = 0;
    m_traceRefImportance = 0;
}

void Scattering::UpdateTraceReference(const Beam &beam)
{
    double jn = beam.J.Norm();
    double ar = beam.Area();
    double importance = jn * ar;
    if (jn > m_traceRefJNorm) m_traceRefJNorm = jn;
    if (ar > m_traceRefArea) m_traceRefArea = ar;
    if (importance > m_traceRefImportance) m_traceRefImportance = importance;
}

bool Scattering::IsTracePruned(const Beam &beam) const
{
    if (beam.nActs == 0)
        return false;
    const bool useJ = (m_traceCutoffJRel > 0 && m_traceRefJNorm > 0);
    const bool useArea = (m_traceCutoffAreaRel > 0 && m_traceRefArea > 0);
    const bool useImportance = (m_traceCutoffImportanceRel > 0
                                && m_traceRefImportance > 0);
    if (!useJ && !useArea && !useImportance)
        return false;

    if(m_bufferTraceStatistics)++m_bufferedTraceStatistics[0];
    else m_traceCutoffStatistics->evaluated.fetch_add(1, std::memory_order_relaxed);

    double jn = 0;
    double ar = 0;
    if (useJ || useImportance)
        jn = beam.J.Norm();
    if (useArea || useImportance)
        ar = beam.Area();

    const bool smallJ = useJ && jn < m_traceCutoffJRel * m_traceRefJNorm;
    const bool smallArea = useArea && ar < m_traceCutoffAreaRel * m_traceRefArea;
    const bool smallImportance = useImportance
        && jn * ar < m_traceCutoffImportanceRel * m_traceRefImportance;
    if (!(smallJ || smallArea || smallImportance))
        return false;

    if(m_bufferTraceStatistics){
        ++m_bufferedTraceStatistics[1];
        m_bufferedTraceStatistics[2]+=smallJ;
        m_bufferedTraceStatistics[3]+=smallArea;
        m_bufferedTraceStatistics[4]+=smallImportance;
    }else{
    m_traceCutoffStatistics->rejected.fetch_add(1, std::memory_order_relaxed);
    if (smallJ)
        m_traceCutoffStatistics->rejectedJones.fetch_add(
            1, std::memory_order_relaxed);
    if (smallArea)
        m_traceCutoffStatistics->rejectedArea.fetch_add(
            1, std::memory_order_relaxed);
    if (smallImportance)
        m_traceCutoffStatistics->rejectedImportance.fetch_add(
            1, std::memory_order_relaxed);
    }
    return true;
}

std::string Scattering::TraceCutoffReport() const
{
    FlushTraceStatistics();
    return FormatTraceCutoffReport(*m_traceCutoffStatistics,
                                   m_cutoffProfileName,
                                   m_traceCutoffJRel,
                                   m_traceCutoffAreaRel,
                                   m_traceCutoffImportanceRel,
                                   restriction,
                                   m_traceMaxBeams);
}

namespace {
// A facet often receives the entire beam. Certify the result of the *same*
// snapped half-space tests before sorting the projected points or cutting
// twice per edge. A false negative only sends the beam to the general clipper.
template<int N>
inline bool wholeAperture(const Point3f *input, const Point3f *p,
                          const Point3f &normal, double scale)
{
    constexpr double eps = GEOMETRY_RELATIVE_EPSILON;
    if (!(eps == 0x1p-40 && scale > 1e-45 && scale < 1e45)) return false;
    const auto dist2 = [](const Point3f &a, const Point3f &b) {
        const double x = a.cx-b.cx, y = a.cy-b.cy, z = a.cz-b.cz;
        return x*x + y*y + z*z;
    };
    // From any edge start at least one endpoint of this span is >= span/2
    // away. The incident pair therefore snaps to zero at sideTolerance
    // even after subtracting the endpoint coordinates in double precision.
    const double span2 = std::max(dist2(p[0], p[1]), dist2(p[0], p[2]));
    const double limit2 = eps*eps/64 * span2;
    for (int i = 0; i < N; ++i) {
        if (!(dist2(input[i], p[i]) <= limit2
              && std::fabs(p[i].cx) <= 2*scale && std::fabs(p[i].cy) <= 2*scale
              && std::fabs(p[i].cz) <= 2*scale)) return false;
    }

    // Use the axis of SetConvexOutputPolygon. Strict turns of *every*
    // triple certify cyclic hull order (either winding) and a wide margin
    // for the nonincident vertices, including small projection residuals.
    const double length2 = normal.cx*normal.cx + normal.cy*normal.cy + normal.cz*normal.cz;
    if (!(length2 >= .9 && length2 <= 1.1)) return false;
    const double ax = std::fabs(normal.cx), ay = std::fabs(normal.cy), az = std::fabs(normal.cz);
    const int drop = ax >= ay && ax >= az ? 0 : (ay >= az ? 1 : 2);
    double x[N], y[N];
    for (int i = 0; i < N; ++i) {
        if (i && !(std::fabs((p[i].cx-p[0].cx)*normal.cx
                           + (p[i].cy-p[0].cy)*normal.cy
                           + (p[i].cz-p[0].cz)*normal.cz) <= 8*eps*scale)) return false;
        x[i] = drop == 0 ? p[i].cy : p[i].cx;
        y[i] = drop == 2 ? p[i].cy : p[i].cz;
    }
    const auto turn = [&](int i, int j, int k) {
        return (x[j]-x[i])*(y[k]-y[i]) - (y[j]-y[i])*(x[k]-x[i]);
    };
    const double margin = 1e-7*scale*scale;
    const double first = turn(0, 1, 2);
    if (!(std::fabs(first) > margin)) return false;
    const double sign = first > 0 ? 1.0 : -1.0;
    for (int k = 3; k < N; ++k)
        for (int j = 1; j < k; ++j)
            for (int i = 0; i < j; ++i)
                if (!(sign*turn(i, j, k) > margin)) return false;
    return true;
}
}

void Scattering::Difference(const Polygon &subject, const Vector3f &subjNormal,
                         const Polygon &clip, const Vector3f &clipNormal,
                         const Vector3f &clipDir, PolygonArray &difference,
                         Polygon *overlap) const
{
    if (overlap != nullptr)
        overlap->Clear();
    if (subject.nVertices < MIN_VERTEX_NUM)
        return;
    if (clip.nVertices < MIN_VERTEX_NUM)
    {
        difference.Push(subject);
        return;
    }

    Point3f forwardClipPoints[MAX_VERTEX_NUM];
    bool clipFullyForward = false;
    const int forwardClipSize =
        clip_polygon_by_nonpositive_projection_parameter(
            clip.arr, clip.nVertices, subjNormal, clipDir,
            m_geometryDepthTolerance, forwardClipPoints, &clipFullyForward);
    Polygon forwardClipStorage;
    const Polygon *forwardClip = &clip;
    if (!clipFullyForward)
    {
        SetOutputPolygon(forwardClipPoints, forwardClipSize,
                         forwardClipStorage);
        forwardClip = &forwardClipStorage;
    }
    if (forwardClip->nVertices < MIN_VERTEX_NUM)
    {
        difference.Push(subject);
        return;
    }

    Point3f clipProjection[MAX_VERTEX_NUM];
    bool isProjected = ProjectToFacetPlane(*forwardClip, clipDir, subjNormal,
                                           clipProjection);

    if (!isProjected)
    {
        difference.Push(subject);
        return;
    }

    // For small non-aggregate concave particles the same geometric
    // certificate applies as for a joined rosette. Prepared edges are
    // cleared by --no-trace-prefilter, which leaves an independent
    // polygon clipping path for comparison.
    const bool testWhole = m_rosetteWholeAperture ||
        (!m_clippingEdges.empty() && !m_particle->isAggregated &&
         !m_particle->IsJoinedBulletRosette());
    if (overlap && testWhole && subject.nVertices == forwardClip->nVertices) {
        const auto *a = subject.arr;
        const int n = subject.nVertices;
        if ((n == 3 && wholeAperture<3>(a, clipProjection, clipNormal, m_geometryScale))
         || (n == 4 && wholeAperture<4>(a, clipProjection, clipNormal, m_geometryScale))
         || (n == 5 && wholeAperture<5>(a, clipProjection, clipNormal, m_geometryScale))
         || (n == 6 && wholeAperture<6>(a, clipProjection, clipNormal, m_geometryScale))) {
            *overlap = subject;
            return; // each outside fragment collapses to a single edge
        }
    }
    // Clipped target patches inherit the winding of the incident aperture.
    // Enforce the Difference contract after projection instead of relying on
    // the target facet or aperture to have a particular relative orientation.
    Polygon projectedClip;
    if (overlap != nullptr)
    {
        SetConvexOutputPolygon(clipProjection, forwardClip->nVertices, clipNormal,
                               projectedClip);
    }
    else
    {
        SetOutputPolygon(clipProjection, forwardClip->nVertices, projectedClip);
    }
    if (projectedClip.nVertices < MIN_VERTEX_NUM)
    {
        difference.Push(subject);
        return;
    }

    Point3f effectiveClipNormal = projectedClip.Normal();
    if (overlap == nullptr
        && DotProduct(effectiveClipNormal, clipNormal) < 0.0)
    {
        Polygon::InverseVertexOrder(projectedClip);
        effectiveClipNormal = -effectiveClipNormal;
    }
    const double normalLengthSquared =
        DotProduct(effectiveClipNormal, effectiveClipNormal);

    const Polygon *retained = &subject;
    Polygon retainedStorage;
    Point3f edgeEnd = projectedClip.arr[projectedClip.nVertices - 1];
    for (int edgeIndex = 0; edgeIndex < projectedClip.nVertices; ++edgeIndex)
    {
        if (retained->nVertices < MIN_VERTEX_NUM)
            break;

        const Point3f edgeStart = edgeEnd;
        edgeEnd = projectedClip.arr[edgeIndex];
        const double edgeX = edgeEnd.cx - edgeStart.cx;
        const double edgeY = edgeEnd.cy - edgeStart.cy;
        const double edgeZ = edgeEnd.cz - edgeStart.cz;
        const double edgeLengthSquared = edgeX*edgeX
                                       + edgeY*edgeY
                                       + edgeZ*edgeZ;

        double insideScalar[MAX_VERTEX_NUM];
        double outsideScalar[MAX_VERTEX_NUM];
        double maximumOffsetSquared = edgeLengthSquared;
        for (int vertex = 0; vertex < retained->nVertices; ++vertex)
        {
            const double offsetX = retained->arr[vertex].cx - edgeStart.cx;
            const double offsetY = retained->arr[vertex].cy - edgeStart.cy;
            const double offsetZ = retained->arr[vertex].cz - edgeStart.cz;
            const double offsetSquared = offsetX*offsetX
                                       + offsetY*offsetY
                                       + offsetZ*offsetZ;
            maximumOffsetSquared = std::max(
                maximumOffsetSquared, offsetSquared);
            const double crossX = edgeY*offsetZ - edgeZ*offsetY;
            const double crossY = edgeZ*offsetX - edgeX*offsetZ;
            const double crossZ = edgeX*offsetY - edgeY*offsetX;
            const double side = crossX*effectiveClipNormal.cx
                              + crossY*effectiveClipNormal.cy
                              + crossZ*effectiveClipNormal.cz;
            insideScalar[vertex] = side;
            outsideScalar[vertex] = -side;
        }
        const double sideTolerance = GEOMETRY_RELATIVE_EPSILON
            * std::sqrt(edgeLengthSquared * maximumOffsetSquared
                        * normalLengthSquared);

        Point3f insideVertices[MAX_VERTEX_NUM];
        Point3f outsideVertices[MAX_VERTEX_NUM];
        const int insideSize = clip_polygon_by_nonnegative_scalar(
            retained->arr, insideScalar, retained->nVertices, sideTolerance,
            insideVertices);
        const int outsideSize = clip_polygon_by_nonnegative_scalar(
            retained->arr, outsideScalar, retained->nVertices, sideTolerance,
            outsideVertices);

        Polygon outside;
        SetOutputPolygon(outsideVertices, outsideSize, outside);
        if (outside.nVertices >= MIN_VERTEX_NUM)
            difference.Push(outside);

        SetOutputPolygon(insideVertices, insideSize, retainedStorage);
        retained = &retainedStorage;
    }
    if (overlap != nullptr)
        *overlap = *retained;
}

bool Scattering::ProjectToFacetPlane(const Polygon &polygon, const Vector3f &dir,
                                  const Point3f &normal, Point3f *projection) const
{
    const double dp = DotProduct(dir, normal);
    const double productScale = std::sqrt(
        DotProduct(dir, dir) * DotProduct(normal, normal));
    if (productScale <= DBL_MIN
        || std::fabs(dp) <= geometry_parallel_tolerance(productScale))
    {
        return false; /// beam is parallel to facet
    }
    const double invDp = 1.0 / dp;

    for (int i = 0; i < polygon.nVertices; ++i)
    {
        const Point3f &p = polygon.arr[i];
        const double t = (DotProduct(p, normal) + normal.d_param) * invDp;
        projection[i] = Point3f(p.cx - t*dir.cx,
                                p.cy - t*dir.cy,
                                p.cz - t*dir.cz);
    }

    return true;
}

void Scattering::PrepareClippingEdges()
{
    m_clippingEdges.resize(m_particle->nFacets);
    for(int f=0;f<m_particle->nFacets;++f){
        const Facet& facet=m_facets[f];auto& edges=m_clippingEdges[f];edges.clear();
        if(facet.nVertices<=0)continue;
        if(facet.nVertices>MAX_VERTEX_NUM)throw std::runtime_error("facet has an invalid vertex count");
        edges.reserve(facet.nVertices);const Point3f normal=-facet.in_normal;
        for(int i=0;i<facet.nVertices;++i)
            edges.emplace_back(facet.arr[i?i-1:facet.nVertices-1],facet.arr[i],normal);
    }
}

/// NOTE: вершины пучка и грани должны быть ориентированы в одном направлении
void Scattering::Intersect(int facetID, const Beam &beam, Polygon &intersection) const
{
    intersection.nVertices = 0;
    Point3f outputPoints[MAX_VERTEX_NUM];
    const Facet &facet = m_particle->facets[facetID];
    // REF: перенести в случай невыпуклых частиц
    const Point3f &normal = facet.in_normal;

    const Point3f &normal1 = (beam.location == Location::In) ? facet.in_normal
                                                            : facet.ex_normal;
    bool isProjected = ProjectToFacetPlane(beam, beam.direction, normal1,
                                           outputPoints);
    if (!isProjected)
    {
        return;
    }
    if (beam.nVertices <= 0)
    {
        intersection.nVertices = 0;
        return;
    }
    if (beam.nVertices > MAX_VERTEX_NUM)
        throw std::runtime_error("beam has an invalid vertex count");

    const Point3f normalToFacet = -normal;
    Point3f *outputPtr = outputPoints;
    int outputSize = beam.nVertices;

    Point3f buffer[MAX_VERTEX_NUM];
    Point3f *bufferPtr = buffer;
    int bufferSize;

    int facetSize = facet.nVertices;
    if (facetSize <= 0)
    {
        intersection.nVertices = 0;
        return;
    }
    if (facetSize > MAX_VERTEX_NUM)
        throw std::runtime_error("facet has an invalid vertex count");

    Point3f p1, p2;
    Point3f startPoint, endPoint;
    bool isInsideE, isInsideS;

    p2 = facet.arr[facetSize-1];
    const bool prepared=facetID<int(m_clippingEdges.size())&&m_clippingEdges[facetID].size()==size_t(facetSize);

    for (int i = 0; i < facetSize; ++i)
    {
        p1 = p2;
        p2 = facet.arr[i];
        const PreparedClippingEdge* edge=prepared?&m_clippingEdges[facetID][i]:nullptr;

        // Most edges retain the whole aperture or reject it completely. Classify
        // once before copying vertices; a wholly retained pass is an identity.
        bool inside[MAX_VERTEX_NUM];int insideCount=0;
        for(int j=0;j<outputSize;++j){
            inside[j]=edge?edge->Contains(outputPtr[j]):is_inside_i(outputPtr[j],p1,p2,normalToFacet);
            insideCount+=inside[j];
        }
        if(insideCount==outputSize)continue;
        if(insideCount==0)return;

        bufferSize = outputSize;
        outputSize = 0;

        Point3f *temp = outputPtr;
        outputPtr = bufferPtr;
        bufferPtr = temp;

        startPoint = bufferPtr[bufferSize-1];
        isInsideS = inside[bufferSize-1];

        bool isIntersected;

        for (int j = 0; j < bufferSize; ++j)
        {
            endPoint = bufferPtr[j];
            isInsideE = inside[j];

            if (isInsideE)
            {
                if (!isInsideS)
                {
                    const Point3f x = edge ? edge->Intersect<true>(startPoint, endPoint, isIntersected)
                        : intersect_i<true>(startPoint, endPoint, p1, p2, normalToFacet, isIntersected);
                    if (isIntersected)
                    {
                        if (outputSize >= MAX_VERTEX_NUM)
                            throw std::runtime_error(
                                "beam/facet intersection exceeds the 64-vertex geometry limit");
                        outputPtr[outputSize++] = x;
                    }
                }

                if (outputSize >= MAX_VERTEX_NUM)
                    throw std::runtime_error(
                        "beam/facet intersection exceeds the 64-vertex geometry limit");
                outputPtr[outputSize++] = endPoint;
            }
            else if (isInsideS)
            {
                const Point3f x = edge ? edge->Intersect<true>(startPoint, endPoint, isIntersected)
                    : intersect_i<true>(startPoint, endPoint, p1, p2, normalToFacet, isIntersected);
                if (isIntersected)
                {
                    if (outputSize >= MAX_VERTEX_NUM)
                        throw std::runtime_error(
                            "beam/facet intersection exceeds the 64-vertex geometry limit");
                    outputPtr[outputSize++] = x;
                }
            }

            startPoint = endPoint;
            isInsideS = isInsideE;
        }

        if (outputSize < MIN_VERTEX_NUM)
        {
            return;
        }
    }

    SetOutputPolygon(outputPtr, outputSize, intersection);
    if (intersection.nVertices < MIN_VERTEX_NUM)
        return;

    // A nonconvex target facet may cross the aperture plane of the current
    // beam.  Keep only the part reached for a nonnegative ray parameter.
    // SplitBeamByFacet subsequently intersects its back-projection with the
    // source aperture and uses that one region for both children and parent
    // subtraction.
    if (beam.lastFacetId >= 0 && beam.lastFacetId < m_particle->nFacets)
    {
        const Point3f &beamPlane =
            m_facets[beam.lastFacetId].normal[beam.location];
        const double denominator = DotProduct(beam.direction, beamPlane);
        const double denominatorScale = std::sqrt(
            DotProduct(beam.direction, beam.direction)
            * DotProduct(beamPlane, beamPlane));
        if (denominatorScale > DBL_MIN
            && std::fabs(denominator)
                > geometry_parallel_tolerance(denominatorScale))
        {
            const double denominatorSign = denominator >= 0.0 ? 1.0 : -1.0;
            double forwardScalar[MAX_VERTEX_NUM];
            bool allForward = true;
            for (int i = 0; i < intersection.nVertices; ++i)
            {
                forwardScalar[i] =
                    (DotProduct(intersection.arr[i], beamPlane)
                     + beamPlane.d_param) * denominatorSign;
                allForward &= forwardScalar[i] >= -m_geometryDepthTolerance;
            }

            // Every point survives in input order. Repeating the cleanup is
            // identical only when its first pass retained all input vertices.
            if (allForward && intersection.nVertices == outputSize)
                return;
            Point3f forwardIntersection[MAX_VERTEX_NUM];
            const int forwardSize = clip_polygon_by_nonnegative_scalar(
                intersection.arr, forwardScalar, intersection.nVertices,
                m_geometryDepthTolerance, forwardIntersection);
            SetOutputPolygon(forwardIntersection, forwardSize, intersection);
        }
    }
}

void Scattering::SetOutputPolygon(const Point3f *outputPoints, int outputSize,
                                  Polygon &polygon) const
{
    polygon.nVertices = 0;
    if (outputSize <= 0)
        return;
    if (outputSize > MAX_VERTEX_NUM)
        throw std::runtime_error(
            "clipped polygon exceeds the 64-vertex geometry limit");

    const double pointToleranceSquared =
        m_geometryLengthTolerance*m_geometryLengthTolerance;
    if (outputSize == MIN_VERTEX_NUM)
    {
        const Point3f &p0 = outputPoints[0];
        const Point3f &p1 = outputPoints[1];
        const Point3f &p2 = outputPoints[2];
        const double d01x = static_cast<double>(p1.cx) - p0.cx;
        const double d01y = static_cast<double>(p1.cy) - p0.cy;
        const double d01z = static_cast<double>(p1.cz) - p0.cz;
        const double d12x = static_cast<double>(p2.cx) - p1.cx;
        const double d12y = static_cast<double>(p2.cy) - p1.cy;
        const double d12z = static_cast<double>(p2.cz) - p1.cz;
        const double d20x = static_cast<double>(p0.cx) - p2.cx;
        const double d20y = static_cast<double>(p0.cy) - p2.cy;
        const double d20z = static_cast<double>(p0.cz) - p2.cz;
        if (d01x*d01x + d01y*d01y + d01z*d01z
                <= pointToleranceSquared
            || d12x*d12x + d12y*d12y + d12z*d12z
                <= pointToleranceSquared
            || d20x*d20x + d20y*d20y + d20z*d20z
                <= pointToleranceSquared)
            return;

        const double areaX = d01y*(-d20z) - d01z*(-d20y);
        const double areaY = d01z*(-d20x) - d01x*(-d20z);
        const double areaZ = d01x*(-d20y) - d01y*(-d20x);
        const double twiceAreaSquared =
            areaX*areaX + areaY*areaY + areaZ*areaZ;
        if (twiceAreaSquared
            <= 4.0*m_geometryAreaTolerance*m_geometryAreaTolerance)
            return;

        polygon.arr[0] = p0;
        polygon.arr[1] = p1;
        polygon.arr[2] = p2;
        polygon.nVertices = MIN_VERTEX_NUM;
        return;
    }
    Point3f p0 = outputPoints[outputSize-1];
    double areaX = 0.0;
    double areaY = 0.0;
    double areaZ = 0.0;
    double previousX = 0.0;
    double previousY = 0.0;
    double previousZ = 0.0;
    for (int i = 0; i < outputSize; ++i)
    {
        const double dx = static_cast<double>(outputPoints[i].cx) - p0.cx;
        const double dy = static_cast<double>(outputPoints[i].cy) - p0.cy;
        const double dz = static_cast<double>(outputPoints[i].cz) - p0.cz;
        if (dx*dx + dy*dy + dz*dz > pointToleranceSquared)
        {
            const Point3f &point = outputPoints[i];
            if (polygon.nVertices == 0)
            {
                polygon.arr[0] = point;
            }
            else
            {
                const Point3f &base = polygon.arr[0];
                const double x = static_cast<double>(point.cx) - base.cx;
                const double y = static_cast<double>(point.cy) - base.cy;
                const double z = static_cast<double>(point.cz) - base.cz;
                if (polygon.nVertices > 1)
                {
                    areaX += previousY*z - previousZ*y;
                    areaY += previousZ*x - previousX*z;
                    areaZ += previousX*y - previousY*x;
                }
                previousX = x;
                previousY = y;
                previousZ = z;
                polygon.arr[polygon.nVertices] = point;
            }
            ++polygon.nVertices;
        }

        p0 = outputPoints[i];
    }

    const double twiceAreaSquared = areaX*areaX + areaY*areaY + areaZ*areaZ;
    if (polygon.nVertices < MIN_VERTEX_NUM
        || twiceAreaSquared
           <= 4.0*m_geometryAreaTolerance*m_geometryAreaTolerance)
        polygon.nVertices = 0;
}

void Scattering::SetConvexOutputPolygon(const Point3f *outputPoints,
                                        int outputSize,
                                        const Point3f &normal,
                                        Polygon &polygon) const
{
    polygon.Clear();
    if (outputSize < MIN_VERTEX_NUM)
        return;
    if (outputSize > MAX_VERTEX_NUM)
        throw std::runtime_error(
            "convex polygon exceeds the 64-vertex geometry limit");

    const double ax = std::fabs(normal.cx);
    const double ay = std::fabs(normal.cy);
    const double az = std::fabs(normal.cz);
    const int drop = ax >= ay && ax >= az ? 0 : (ay >= az ? 1 : 2);

    struct ProjectedVertex
    {
        double x;
        double y;
        Point3f point;
    };
    ProjectedVertex vertices[MAX_VERTEX_NUM];
    for (int i = 0; i < outputSize; ++i)
    {
        const Point3f &point = outputPoints[i];
        if (drop == 0)
            vertices[i] = {point.cy, point.cz, point};
        else if (drop == 1)
            vertices[i] = {point.cx, point.cz, point};
        else
            vertices[i] = {point.cx, point.cy, point};
    }
    std::sort(vertices, vertices + outputSize,
              [](const ProjectedVertex &left,
                 const ProjectedVertex &right)
              {
                  return left.x < right.x
                      || (left.x == right.x && left.y < right.y);
              });

    const double lengthTolerance = m_geometryLengthTolerance;
    ProjectedVertex unique[MAX_VERTEX_NUM];
    int uniqueSize = 0;
    for (int i = 0; i < outputSize; ++i)
    {
        const ProjectedVertex &vertex = vertices[i];
        if (uniqueSize == 0
            || std::fabs(vertex.x - unique[uniqueSize - 1].x) > lengthTolerance
            || std::fabs(vertex.y - unique[uniqueSize - 1].y) > lengthTolerance)
        {
            unique[uniqueSize++] = vertex;
        }
    }
    if (uniqueSize < MIN_VERTEX_NUM)
        return;

    const auto cross = [](const ProjectedVertex &origin,
                          const ProjectedVertex &first,
                          const ProjectedVertex &second)
    {
        return (first.x - origin.x)*(second.y - origin.y)
             - (first.y - origin.y)*(second.x - origin.x);
    };
    const double crossTolerance = m_geometryAreaTolerance;
    ProjectedVertex hull[MAX_VERTEX_NUM + 1];
    int hullSize = 0;
    for (int i = 0; i < uniqueSize; ++i)
    {
        const ProjectedVertex &vertex = unique[i];
        while (hullSize >= 2
               && cross(hull[hullSize - 2], hull[hullSize - 1], vertex)
                      <= crossTolerance)
        {
            --hullSize;
        }
        hull[hullSize++] = vertex;
    }
    const int lowerSize = hullSize;
    for (int i = uniqueSize - 2; i >= 0; --i)
    {
        const ProjectedVertex &vertex = unique[i];
        while (hullSize > lowerSize
               && cross(hull[hullSize - 2], hull[hullSize - 1], vertex)
                      <= crossTolerance)
        {
            --hullSize;
        }
        hull[hullSize++] = vertex;
    }
    if (hullSize > 1)
        --hullSize;
    if (hullSize < MIN_VERTEX_NUM)
        return;

    Point3f hullPoints[MAX_VERTEX_NUM];
    for (int i = 0; i < hullSize; ++i)
        hullPoints[i] = hull[i].point;
    SetOutputPolygon(hullPoints, hullSize, polygon);
    if (polygon.nVertices >= MIN_VERTEX_NUM
        && DotProduct(polygon.Normal(), normal) < 0.0)
    {
        Polygon::InverseVertexOrder(polygon);
    }
}

/** NOTE: Result beams are ordered in inverse direction */
void Scattering::SetPolygonByFacet(int facetId, Polygon &polygon) const
{
    const Polygon &facet = m_facets[facetId];
    int size = facet.nVertices;
    polygon.nVertices = size;
    --size;

    for (int i = 0; i <= size; ++i)
    {
        polygon.arr[i] = facet.arr[size-i];
    }
}

double Scattering::GetIncedentEnergy() const
{
    return m_incidentEnergy;
}

double Scattering::ComputeInternalOpticalPath(const Beam &beam,
                                              const Point3f sourcePoint,
                                              const vector<int> &track)
{
    double path = 0;
    Point3f dir = -beam.direction; // back direction
    Location loc = Location::Out;
    Location nextLoc;

    Point3f p1 = sourcePoint;
    Point3f p2;

    for (int i = track.size()-1; i > 0; --i)
    {
        nextLoc = beam.GetLocationByActNumber(i-1);

        Point3f &exNormal = m_facets[track[i]].ex_normal;
        dir = splitting.ChangeBeamDirection(dir, exNormal, loc, nextLoc);

        Point3f &inNormal = m_facets[track[i-1]].in_normal;
        double dirNorm2 = 1.0;
        double productScale = 1.0;
        if (!m_unitFacetNormals)
        {
            dirNorm2 = Norm(dir);
            productScale = std::sqrt(dirNorm2*Norm(inNormal));
        }
        const double denominator = DotProduct(dir, inNormal);
        if (productScale <= DBL_MIN
            || std::fabs(denominator)
               <= geometry_parallel_tolerance(productScale))
        {
            // A valid traced segment cannot be parallel to the previous
            // interface.  Stop the absorption-path reconstruction instead of
            // injecting an infinite point and NaNs into every Mueller element.
            return path;
        }
        const double rayParameter =
            (DotProduct(p1, inNormal) + inNormal.d_param)/denominator;
        const double x = static_cast<double>(p1.cx) - dir.cx*rayParameter;
        const double y = static_cast<double>(p1.cy) - dir.cy*rayParameter;
        const double z = static_cast<double>(p1.cz) - dir.cz*rayParameter;
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
            return path;
        p2 = Point3f(x, y, z);
        const double len = std::fabs(rayParameter)
            * (m_unitFacetNormals ? 1.0 : std::sqrt(dirNorm2));

        // Natalia_PO uses the geometric internal segment length here. The
        // effective-index scaling was tested, but it changes the back cone
        // interference pattern and does not match Natalia's active code path.

//#ifdef _DEBUG // DEB
//        Point3f dddd = inNormal;
//        dddd.d_param = -dddd.d_param;
//        Point3f p22 = ProjectPointToPlane(p1, dir, dddd);
//        double len1 = Length(p1 - p22);
//        len1 *= sqrt(real(splitting.GetRi()));
//        path1 += len1;
//#endif
        // While walking backwards, nextLoc is the medium on the
        // segment that led to this interface. Propagate through air
        // too, but do not apply the particle extinction to its length.
        if (nextLoc == Location::In) path += len;

        p1 = p2;
        loc = nextLoc;
    }

//#ifdef _DEBUG // DEB
//	path *= real(splitting.GetRi());
//    Point3f nFar1 = m_incidentDir;
//    Point3f nFar2 = -beam.direction;
//    double dd1 = splitting.FAR_ZONE_DISTANCE + DotProductD(p2, nFar1);
//    double dd2 = fabs(DotProductD(sourcePoint, nFar2) + splitting.FAR_ZONE_DISTANCE);
//    path += dd1;
//    path += dd2;
//	if (fabs(path - beam.opticalPath) > 1)
//		int ff = 0;
//#endif
    return path;
}

template<unsigned N>
void Scattering::ComputeInternalOpticalPathsBatch(
    const Beam &beam, const Point3f *sources,
    const std::vector<int> &track, double *paths)
{
    Point3f points[N];
    for (unsigned j = 0; j < N; ++j)
        points[j] = sources[j];
    for (unsigned j = 0; j < N; ++j)
        paths[j] = 0.0;
    Point3f dir = -beam.direction;
    Location loc = Location::Out;

    // Interface directions depend on the track, not on the aperture point.
    // Keep each point's projection arithmetic and segment summation order.
    for (int i = int(track.size()) - 1; i > 0; --i)
    {
        const Location nextLoc = beam.GetLocationByActNumber(i - 1);
        Point3f &exNormal = m_facets[track[i]].ex_normal;
        dir = splitting.ChangeBeamDirection(dir, exNormal, loc, nextLoc);
        Point3f &inNormal = m_facets[track[i - 1]].in_normal;
        double dirNorm2 = 1.0, productScale = 1.0;
        if (!m_unitFacetNormals)
        {
            dirNorm2 = Norm(dir);
            productScale = std::sqrt(dirNorm2 * Norm(inNormal));
        }
        const double denominator = DotProduct(dir, inNormal);
        if (productScale <= DBL_MIN
            || std::fabs(denominator) <= geometry_parallel_tolerance(productScale))
            break;

        for (size_t j = 0; j < N; ++j)
        {
            const double rayParameter =
                (DotProduct(points[j], inNormal) + inNormal.d_param) / denominator;
            const double x = static_cast<double>(points[j].cx) - dir.cx * rayParameter;
            const double y = static_cast<double>(points[j].cy) - dir.cy * rayParameter;
            const double z = static_cast<double>(points[j].cz) - dir.cz * rayParameter;
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
            {
                // Preserve scalar truncation and splitting state on bad input.
                for (unsigned k = 0; k < N; ++k)
                    paths[k] = ComputeInternalOpticalPath(beam, sources[k], track);
                return;
            }
            points[j] = Point3f(x, y, z);
            const double len = std::fabs(rayParameter)
                * (m_unitFacetNormals ? 1.0 : std::sqrt(dirNorm2));
            if (nextLoc == Location::In) paths[j] += len;
        }
        loc = nextLoc;
    }
}

void Scattering::ComputeInternalOpticalPaths3(const Beam &beam, const Point3f *sources,
    const std::vector<int> &track, double *paths)
{
    ComputeInternalOpticalPathsBatch<3>(beam, sources, track, paths);
}

void Scattering::ComputeInternalOpticalPaths4(const Beam &beam, const Point3f *sources,
    const std::vector<int> &track, double *paths)
{
    ComputeInternalOpticalPathsBatch<4>(beam, sources, track, paths);
}

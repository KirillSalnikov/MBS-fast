#pragma once

#include "Scattering.h"
#include <cstdint>

#ifdef USE_CUDA
struct GpuTraceExactHit;
#endif

/** NOTE: пучки выходят со случайно ориентированным порядком вершин */
class ReturnedBeams;
class ScatteringNonConvex : public Scattering
{
    ReturnedBeams *returnedSink = nullptr;
    // The lower trace stops on the original exterior aperture. Subsequent
    // polygon fragments at that same depth belong only to the upper trace.
    struct LowerTrace {
        int depth;
        ReturnedBeams &out;
        std::vector<size_t> stops;
    };
    LowerTrace *lowerTrace = nullptr;
    bool TraceRootGroups();
    void AppendOutgoingBeam(std::vector<Beam> &beams, const Beam &beam);
public:
    bool ScatterLightPair(std::vector<Beam>& upper, ReturnedBeams& lower, int depth);
    bool ScatterLightPacked(std::vector<Beam> &shadow, ReturnedBeams &destination);
    ScatteringNonConvex(Particle *particle, Light *incidentLight,
                        bool isOpticalPath, int nActs);

    Scattering* CloneFor(Particle *p, Light *l) override {
        ScatteringNonConvex *copy = new ScatteringNonConvex(p, l, true, m_nActs);
        copy->CopyRuntimeOptionsFrom(*this);
        return copy;
    }
    void PrepareForParallelTrace() override;
    void FormShadowBeam(std::vector<Beam>& beams) override;

    bool ScatterLight(double beta, double gamma, std::vector<Beam> &scaterredBeams) override;
    bool ScatterLight(double beta, double gamma, const std::vector<std::vector<int>> &tracks,
                             std::vector<Beam> &scaterredBeams) override;
private:
    friend struct RosetteOrderingProbe;
    void SortFacets_faster(const Point3f &beamDir, IntArray &facetIDs);
    bool CutBeamByFacet(const Polygon &intersection, int facetId, Beam &beam,
                        Polygon &reachedIntersection, PolygonArray &result);

    void CutExternalBeam(const Beam &beam, std::vector<Beam> &scaterredBeams,
                         const IntArray *readyFacetIds = nullptr,
                         ReturnedBeams *terminal = nullptr);

    void FindVisibleFacets(const Beam &beam, IntArray &facetIds);
    struct FacetProbe;
    bool FindSoleIntersection(const Beam &beam, const IntArray &candidates,
                              FacetProbe &probe) const;
    void FindVisibleFacetsForLight(IntArray &facetIDs);
    void BuildFacetVisibilityCache();
    void BuildFacetNormalCache();
    void BuildFacetOrderMasks();
    // Both signs of the ray's dot product with the outward normals.
    // Set bits are the following faces that may require a backward edge.
    static constexpr int orderMaskFaces = 32;
    std::uint32_t m_orderMasks[2][orderMaskFaces] = {};
    std::uint32_t m_disjointMasks[orderMaskFaces] = {};
    bool m_haveOrderMasks = false;
    bool CheckRosetteSeparators() const;
    bool m_separatedArms = false;
    void BuildFacetProjectionCache();
    void CopyVisibilityCacheFrom(const ScatteringNonConvex &source);

    void SelectVisibleFacets(const Beam &beam, IntArray &facetIDs);
    void SortVisibleFacets(const Beam &beam, IntArray &facetIDs);
    void SelectVisibleFacetsForLight(IntArray &facetIDs);

    bool SetOpticalBeamParams(const Facet &facet, const Beam &incidentBeam,
                              Beam &inBeam, Beam &outBeam);

    void IntersectWithFacet(const IntArray &facetIds, int prevFacetNum,
                            PolygonArray &resFacets);

    bool SplitLightToBeams();

    bool IsOutgoingBeam(Beam &incidentBeam);

    void TraceFirstBeamFixedFacet(int facetID, bool &isIncident);

    bool PushBeamsToTree(int facetId, const PolygonArray &polygons,
                         Beam &inBeam, Beam &outBeam);

    bool IsVisibleFacet(int facetID, const Beam &beam);
    bool MayBeamIntersectFacetProjected(const Beam &beam, int facetId) const;

    bool SplitByFacet(const IntArray &facetIDs, int facetIndex);

    bool SplitBeamByFacet(const Polygon &intersection, int facetId,
                          Beam &beam, bool &ok
#ifdef USE_CUDA
                          , const GpuTraceExactHit *preparedHit = nullptr
#endif
                          );

    void CutPolygonByFacets(const Polygon &pol,
                            const IntArray &facetIds, size_t size,
                            const Vector3f &polNormal, const Vector3f &clipNormal,
                            const Vector3f &dir,
                            PolygonArray &pols);
    void CutPolygonByAggregateParts(const Polygon &pol, int facetId,
                                    const Vector3f &polNormal,
                                    const Vector3f &dir,
                                    PolygonArray &pols);

    bool PushBeamPartsToTree(const Beam &beam,
                             const PolygonArray &parts);
    template<class T>
    bool PushBeamToTree(Beam &beam, const Beam &oldBeam,
                        const T &newId, int facetId,
                        Location loc);

protected:
    bool SplitBeams(std::vector<Beam> &scaterredBeams);

private:
    PolygonArray m_polygonBuffer;
    PolygonArray m_polygonResultBuffer;
    int m_visibleFacetCache[2][MAX_FACET_NUM][MAX_FACET_NUM];
    size_t m_visibleFacetCacheSize[2][MAX_FACET_NUM];
    double m_facetNormalComponents[2][MAX_FACET_NUM][3];
    double m_facetProjectionBounds[3][MAX_FACET_NUM][4];
    int m_facetProjectionDrop[2][MAX_FACET_NUM];
    size_t m_traceSortCalls = 0;
    size_t m_traceSortCandidates = 0;
    size_t m_traceSortOverlapCalls = 0;
    const ScatteringNonConvex *m_visibilityCacheOwner = nullptr;
    bool m_visibilityCacheBuilt = false;
};

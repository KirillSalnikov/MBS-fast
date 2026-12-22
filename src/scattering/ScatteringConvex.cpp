#include "ScatteringConvex.h"
#ifdef PO_INTERIOR
#include "PoVolumeTrace.h"
#endif
#include "FacetRayBounds.h"
#include "ReturnedBeams.h"
#include <cstdlib>

ScatteringConvex::ScatteringConvex(Particle *particle, Light *incidentLight,
                                   bool isOpticalPath, int nActs)
    : Scattering(particle, incidentLight, isOpticalPath, nActs)
{
}

bool ScatteringConvex::ScatterLight(double /*beta*/, double /*gamma*/,
                                    std::vector<Beam> &outBeams)
{
    return PrepareExternalBeams(outBeams) && TraceInternalBeams(outBeams);
}

bool ScatteringConvex::ScatterLightPacked(std::vector<Beam> &external, ReturnedBeams &packed, bool useBounds)
{
    packed.Clear();
    if (!PrepareExternalBeams(external)) return false;
    // Keep shadow and first reflections at the front in their original order.
    for (const Beam &beam : external) packed.Append(beam);
    return TraceInternalBeams(external, &packed, useBounds);
}

bool ScatteringConvex::PrepareExternalBeams(std::vector<Beam>& outBeams)
{
    // m_particle->Rotate(beta, gamma, 0);
    PrepareClippingEdges();

    m_incidentEnergy = 0;
    m_treeSize = 0;
    m_beamTree.clear();
    ResetTraceReference();

    /// first extermal beam
    for (int facetID = 0; facetID < m_particle->nFacets; ++facetID)
    {
        const Point3f &inNormal = m_facets[facetID].in_normal;
        splitting.ComputeCosA(m_incidentDir, inNormal);

        if (!splitting.IsIncident()) /// beam is not incident to this facet
        {
            continue;
        }

        Beam inBeam, outBeam;
        SplitLightToBeams(facetID, inBeam, outBeam);

        auto newId = RecomputeTrackId(0, facetID);

        outBeam.id = newId;
        outBeam.lastFacetId = facetID;
        outBeam.nActs = 0;
        UpdateTraceReference(outBeam);
        UpdateTraceReference(inBeam);
        outBeams.push_back(outBeam);

        inBeam.id = newId;
        if (!PushBeamToTree(inBeam, facetID, 0, Location::In))
            return false;

        AddProjectedIncidentEnergy(facetID, outBeam);
    }

    return true;
}

#ifdef USE_CUDA
#include "GpuTraceCapacity.h"
namespace {
GpuConvexQueue::Vec PackVec(const Point3f& p) { return {p.cx,p.cy,p.cz}; }
Point3f UnpackVec(const GpuConvexQueue::Vec& p) { return Point3f(p.x,p.y,p.z); }
GpuConvexQueue::Beam PackBeam(const Beam& b) {
    GpuConvexQueue::Beam p={};p.count=b.nVertices;p.depth=b.lastFacetId==__INT_MAX__?0:b.nActs;p.facet=b.lastFacetId;
    p.track[0]=b.lastFacetId;
    for(int v=0;v<p.count;++v)p.vertices[v]=PackVec(b.arr[v]);
    p.direction=PackVec(b.direction);p.basis=PackVec(b.polarizationBasis);p.path=b.opticalPath;p.front=b.lastFacetId==__INT_MAX__?0:b.front;
    const complex j[]={b.J.m11,b.J.m12,b.J.m21,b.J.m22};
    for(int i=0;i<4;++i)p.j[i]={real(j[i]),imag(j[i])};return p;
}
}
bool ScatteringConvex::EncodeGpuBeam(const Beam& beam,GpuConvexQueue::Beam& output) {
    if(beam.nVertices<3||beam.nVertices>GpuConvexQueue::MaxVertices)return false;
    // Shadow beams do not initialize the internal ray's front/depth fields.
    output=PackBeam(beam);return true;
}
bool ScatteringConvex::CanPrepareGpuInput() const {
    // Track/absorption reconstruction and nonconvex clipping are deliberately
    // excluded from this first prototype. Unsupported cases keep the CPU path.
    const complex ri=m_particle->GetRefractiveIndex();
    if(m_trackIdsRequired||imag(ri)!=0||!(real(ri)>0)||m_traceMaxBeams!=0
       ||m_nActs<0||m_nActs>(GpuConvexQueue::Capacity::DeepEnabled()?GpuConvexQueue::MaxDepth:GpuConvexQueue::LegacyMaxDepth)
       ||m_particle->nFacets<1||m_particle->nFacets>GpuConvexQueue::MaxFacets)return false;
    for(int f=0;f<m_particle->nFacets;++f)
        if(m_facets[f].nVertices<3||m_facets[f].nVertices>GpuConvexQueue::MaxVertices)return false;
    return true;
}
bool ScatteringConvex::PrepareGpuInput(GpuConvexQueue::Input& input,std::vector<Beam>& external) {
    if(!CanPrepareGpuInput())return false;
    if(!PrepareExternalBeams(external))return false;
    if(m_beamTree.size()>size_t(m_particle->nFacets))return false;
    for(const auto& b:m_beamTree)if(b.id!=0)return false;
    input.faceCount=m_particle->nFacets;input.seedCount=m_beamTree.size();input.maxDepth=m_nActs;input.ri=real(m_particle->GetRefractiveIndex());
    input.lengthTolerance=m_geometryLengthTolerance;input.areaTolerance=m_geometryAreaTolerance;input.depthTolerance=m_geometryDepthTolerance;
    input.reference[0]=m_traceRefJNorm;input.reference[1]=m_traceRefArea;input.reference[2]=m_traceRefImportance;
    input.cutoff[0]=m_traceCutoffJRel;input.cutoff[1]=m_traceCutoffAreaRel;input.cutoff[2]=m_traceCutoffImportanceRel;
    for(int f=0;f<input.faceCount;++f){auto& out=input.faces[f];const Facet& in=m_facets[f];out.count=in.nVertices;
        out.inward=PackVec(in.in_normal);out.outward=PackVec(in.ex_normal);out.plane=in.in_normal.d_param;
        for(int v=0;v<in.nVertices;++v)out.vertices[v]=PackVec(in.arr[v]);}
    for(int i=0;i<input.seedCount;++i)input.seeds[i]=PackBeam(m_beamTree[i]);
    return true;
}
Beam ScatteringConvex::DecodeGpuBeam(const GpuConvexQueue::Beam& p,int diagnosticFacets) {
    Beam b;b.nVertices=p.count;for(int v=0;v<p.count;++v)b.arr[v]=UnpackVec(p.vertices[v]);
    b.direction=UnpackVec(p.direction);b.polarizationBasis=UnpackVec(p.basis);b.opticalPath=p.path;b.front=p.front;
    b.J.m11=complex(p.j[0].re,p.j[0].im);b.J.m12=complex(p.j[1].re,p.j[1].im);
    b.J.m21=complex(p.j[2].re,p.j[2].im);b.J.m22=complex(p.j[3].re,p.j[3].im);
    b.id=0;if(diagnosticFacets)for(int i=0;i<=p.depth;++i)
        b.id.multiplyAddNonnegative(diagnosticFacets+1,(p.track[i]+1)*(diagnosticFacets+1));
    b.locations=0;b.lastFacetId=p.facet;b.nActs=p.depth;b.location=Location::Out;return b;
}
void ScatteringConvex::AddGpuStatistics(const GpuConvexQueue::Status& s) {
    m_traceCutoffStatistics->evaluated.fetch_add(s.evaluated,std::memory_order_relaxed);
    m_traceCutoffStatistics->rejected.fetch_add(s.rejected,std::memory_order_relaxed);
    m_traceCutoffStatistics->rejectedJones.fetch_add(s.rejectedJones,std::memory_order_relaxed);
    m_traceCutoffStatistics->rejectedArea.fetch_add(s.rejectedArea,std::memory_order_relaxed);
    m_traceCutoffStatistics->rejectedImportance.fetch_add(s.rejectedImportance,std::memory_order_relaxed);
}
#endif

bool ScatteringConvex::ScatterLight(double, double, const std::vector<std::vector<int>> &/*tracks*/, std::vector<Beam> &)
{
    return true;
}

bool ScatteringConvex::TraceInternalBeams(std::vector<Beam> &outBeams, ReturnedBeams *packed, bool useBounds)
{
    const bool needTrackIds = NeedsTraceTrackIds();
    const char* setting=std::getenv("MBS_CONVEX_FACET_BOUNDS");
    const int faceCount=m_particle->nFacets;
    std::vector<double> storage;
    std::vector<unsigned char> eligible;
    if (setting) useBounds = std::string(setting) == "1";
    if (useBounds && faceCount > 0) {
        storage.resize(size_t(faceCount)*10);
        eligible.resize(faceCount);
        for(int f=0;f<faceCount;++f){
            const auto box=FacetRayBounds::Limits(m_facets[f]);
            for(int j=0;j<3;++j){
                storage[j*faceCount+f]=box.center.coordinates[j];
                storage[(3+j)*faceCount+f]=box.half.coordinates[j];
                storage[(6+j)*faceCount+f]=m_facets[f].ex_normal.coordinates[j];
            }
            storage[9*faceCount+f]=box.usable?box.margin:std::numeric_limits<double>::infinity();
        }
    }
    while (m_treeSize != 0)
    {
        Beam beam = m_beamTree.back();
        m_beamTree.pop_back();
        m_treeSize = (int)m_beamTree.size();

        // Queued convex beams have already passed cutoff at their child depth.
        if (beam.nActs >= m_nActs)
        {
            continue;
        }

#if defined(PO_INTERIOR) && !defined(PO_FRESNEL)
        if (beam.nActs == 0 && po_volume::active())
            po_volume::active()->add(beam, beam, m_facets[beam.lastFacetId].ex_normal,
                                     beam.lastFacetId);
#endif
        // A rejected facet does not produce a child. Reuse the scratch child
        // instead of constructing its Jones matrix and track id for every
        // candidate facet. SplitSecondaryBeams overwrites it on every hit.
        Beam inBeam;
        if(!eligible.empty()){
            const FacetRayBounds::Footprint w(beam);
            const double* centerU=&storage[faceCount*w.u], *centerV=&storage[faceCount*w.v], *centerK=&storage[faceCount*w.k];
            const double* ex=&storage[faceCount*(3+w.u)],*ey=&storage[faceCount*(3+w.v)],*ez=&storage[faceCount*(3+w.k)];
            const double* nx=&storage[6*faceCount],*ny=&storage[7*faceCount],*nz=&storage[8*faceCount],*pad=&storage[9*faceCount];
            const double dx=beam.direction.cx,dy=beam.direction.cy,dz=beam.direction.cz;
            const double sx=std::abs(w.du),sy=std::abs(w.dv);
            unsigned char* mask=eligible.data();
            #pragma omp simd
            for(int f=0;f<faceCount;++f){
                const double cos=dx*nx[f]+dy*ny[f]+dz*nz[f];
                const double pu=centerU[f]-w.du*centerK[f],pv=centerV[f]-w.dv*centerK[f];
                const double a=ex[f]+sx*ez[f]+pad[f]+w.scale,b=ey[f]+sy*ez[f]+pad[f]+w.scale;
                const bool miss=(pu+a<w.loU)|(pu-a>w.hiU)|(pv+b<w.loV)|(pv-b>w.hiV);
                mask[f]=!((cos < -1.e-8)|((cos>.001)&miss));
            }
        }
        for (int id = 0; id < m_particle->nFacets; ++id)
        {
            if (id == beam.lastFacetId)
            {
                continue;
            }

            if(!eligible.empty() && !eligible[id])continue;
            bool isIncident = SplitSecondaryBeams(beam, id, inBeam, outBeams, packed, needTrackIds);

            if (!isIncident)
            {
                continue;
            }

            inBeam.locations = beam.locations;
            // PushBeamToTree sets child depth before checking cutoff.
#if defined(PO_INTERIOR) && !defined(PO_FRESNEL)
            const int before = m_treeSize;
#endif
            if (!PushBeamToTree(inBeam, id, beam.nActs+1, Location::In))
                return false;
#if defined(PO_INTERIOR) && !defined(PO_FRESNEL)
            if (po_volume::active()) {
                const bool next = m_treeSize > before && inBeam.nActs < m_nActs;
                po_volume::active()->add(beam, inBeam, m_facets[id].ex_normal, id,
                                         next ? &inBeam : nullptr);
            }
#endif
        }
    }

    return true;
}

bool ScatteringConvex::SplitSecondaryBeams(Beam &incidentBeam, int facetID,
                                           Beam &inBeam, std::vector<Beam> &outBeams,
                                           ReturnedBeams *packed, bool needTrackIds)
{
    const Point3f &incidentDir = incidentBeam.direction;

    // ext. normal uses in this calculating
    const Point3f &normal = m_facets[facetID].ex_normal;
    splitting.ComputeCosA(normal, incidentDir);

    if (!splitting.IsIncident())
    {
        return false;
    }

    // Clip directly into the scratch child. Splitting sets its Jones matrix
    // and light, but AddOpticalPath accumulates, so reset the path on each hit.
    Intersect(facetID, incidentBeam, inBeam);
    if (inBeam.nVertices < MIN_VERTEX_NUM) return false;
    inBeam.opticalPath = inBeam.front = 0;
#ifdef _DEBUG
    inBeam.pols.clear();
    inBeam.dirs.clear();
    inBeam.ops.clear();
#endif
    // Both branches have the same track. For transparent PO without track
    // diagnostics the scratch id stays zero throughout this orientation.
    if (needTrackIds) inBeam.id = RecomputeTrackId(incidentBeam.id, facetID);
    splitting.ComputeSplittingParams(incidentBeam.direction, normal);

    const auto emit = [&](Beam &outBeam) {
        if (needTrackIds) outBeam.id = inBeam.id;
        outBeam.nActs = incidentBeam.nActs + 1;
        outBeam.opticalPath += splitting.ComputeOutgoingOpticalPath(outBeam);
        outBeam.lastFacetId = facetID;
        if (packed) packed->Append(outBeam);
        else outBeams.push_back(outBeam);
    };

    if (!splitting.IsNormalIncidence())
    {	// regular incidence
        // Only Jones and its transverse basis change for this interface.
        // Keep the aperture/track/path in place rather than copying a Beam.
        // Each trace owns incidentBeam; restore even when a child allocation
        // throws, so the next candidate facet always sees the original basis.
        struct RestorePolarization {
            Beam& beam;
            Matrix2x2c matrix;
            Point3f basis;
            explicit RestorePolarization(Beam& value)
                : beam(value), matrix(value.J), basis(value.polarizationBasis) {}
            ~RestorePolarization() {
                beam.J=matrix;
                beam.polarizationBasis=basis;
            }
        } restore(incidentBeam);
        Beam& incBeam = incidentBeam;

        ComputePolarisationParams(incidentBeam.direction, normal, incBeam);

        if (splitting.IsCompleteReflection())
        {
#ifdef PO_FRESNEL
            if (auto* capture = po_volume::active())
                capture->reflect(incBeam, inBeam, normal, facetID);
#endif
            splitting.ComputeCRBeamParams(normal, incBeam, inBeam);
            return true;
        }

        Beam outBeam;
        outBeam.SetPolygon(inBeam);
        splitting.ComputeRegularBeamsParams(normal, incBeam, inBeam, outBeam);
        emit(outBeam);
    }
    else
    {
        Beam outBeam;
        outBeam.SetPolygon(inBeam);
        splitting.ComputeNormalBeamParams(incidentBeam, inBeam, outBeam);
        emit(outBeam);
    }
    return true;
}

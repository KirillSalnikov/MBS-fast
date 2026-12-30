#include "HandlerPO.h"
#include "GpuPhaseReduction.cuh"
#include "GpuUploadBuffer.h"
#include "GpuBeamReuse.h"
#include <list>
#include <map>
#include "BeamSegmentPlan.h"
#ifdef MBS_GPU_PHASE_DS
#include "DoubleSingle.cuh"
#else
using DsReal = double;
#endif

#include <cuda_runtime.h>
#include <cufft.h>
#include <cmath>
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cfloat>
#ifdef MBS_GPU_PHASE_DS
#define DS_REAL_MAX FLT_MAX
#define DS_REAL_MIN FLT_MIN
#else
#define DS_REAL_MAX DBL_MAX
#define DS_REAL_MIN DBL_MIN
#endif
#include <cstdio>
#include <vector>
#include <utility>
#include <future>
#include <limits>
#include <stdexcept>

#if defined(MBS_GPU_FLOAT) && !defined(MBS_GPU_FP32)
#define MBS_GPU_FP32 1
#endif
#if defined(MBS_GPU_FP32) && !defined(MBS_GPU_FLOAT)
#define MBS_GPU_FLOAT 1
#endif
#if defined(MBS_GPU_PHASE_FP32) && !defined(MBS_GPU_FLOAT)
#error "MBS_GPU_PHASE_FP32 requires FP32 diffraction storage"
#endif
#if defined(MBS_GPU_PHASE_REDUCED) && (!defined(MBS_GPU_FLOAT) || defined(MBS_GPU_PHASE_FP32))
#error "Reduced phase trigonometry requires FP32 storage and FP64 phase construction"
#endif
#if (defined(MBS_GPU_FP32) && defined(MBS_GPU_FP64)) || \
    (!defined(MBS_GPU_FP32) && !defined(MBS_GPU_FP64))
#error "CUDA diffraction requires exactly one of MBS_GPU_FP32 or MBS_GPU_FP64"
#endif

#ifdef MBS_GPU_FLOAT
using GpuReal = float;
using GpuComplex = cufftComplex;
static_assert(sizeof(GpuReal) == 4, "FP32 CUDA storage must use 32-bit scalars");
static_assert(sizeof(GpuComplex) == 2 * sizeof(GpuReal),
              "FP32 CUDA complex layout must contain two FP32 scalars");
static const cufftType GpuCufftType = CUFFT_C2C;
static inline cufftResult gpu_cufft_exec(cufftHandle plan, GpuComplex *in,
                                         GpuComplex *out, int direction)
{
    return cufftExecC2C(plan, in, out, direction);
}
#else
using GpuReal = double;
using GpuComplex = cufftDoubleComplex;
static_assert(sizeof(GpuReal) == 8, "FP64 CUDA storage must use 64-bit scalars");
static_assert(sizeof(GpuComplex) == 2 * sizeof(GpuReal),
              "FP64 CUDA complex layout must contain two FP64 scalars");
static const cufftType GpuCufftType = CUFFT_Z2Z;
static inline cufftResult gpu_cufft_exec(cufftHandle plan, GpuComplex *in,
                                         GpuComplex *out, int direction)
{
    return cufftExecZ2Z(plan, in, out, direction);
}
#endif

#if defined(MBS_GPU_PHASE_DS) && (!defined(MBS_GPU_FLOAT) || defined(MBS_GPU_PHASE_FP32) || defined(MBS_GPU_PHASE_REDUCED) || defined(MBS_GPU_FAST_MATH))
#error "Double-single requires FP32 storage, its own phase profile and precise math"
#endif

// Only old checkpoint cohorts use rounded grid angles. Keep the grid
// fingerprint and the physical quadrature coordinates at full precision.
#ifdef MBS_GPU_LEGACY_GRID_ANGLES
#if !defined(MBS_GPU_DS_LEGACY_PHASE) || !defined(MBS_GPU_PHASE_DS) || !defined(MBS_GPU_FLOAT) || defined(MBS_GPU_LOCAL_PHASE_EDGES)
#error "Legacy grid angles require the original double-single phase build"
#endif
using GpuGridRadians = float;
#else
using GpuGridRadians = double;
#endif

#ifdef MBS_GPU_PHASE_FP32
using GpuVertexPhaseReal = float;
static_assert(sizeof(GpuVertexPhaseReal) == 4,
              "Consumer vertex-phase arithmetic must use FP32");
#else
using GpuVertexPhaseReal = DsReal;
#endif

__device__ inline void gpu_sincos(GpuReal x, GpuReal *s, GpuReal *c)
{
#ifdef MBS_GPU_FLOAT
    sincosf(x, s, c);
#else
    sincos(x, s, c);
#endif
}

__device__ inline void gpu_sincos_phase(double x, GpuReal *s, GpuReal *c,
                                       bool precise = false)
{
#ifdef MBS_GPU_FLOAT
#ifdef MBS_GPU_PHASE_FP32
    // The consumer profile retains the common beam-centre phase in FP64,
    // then evaluates the completed phase on the much faster FP32 units.
    sincosf((GpuReal)x, s, c);
#elif defined(MBS_GPU_PHASE_REDUCED) || defined(MBS_GPU_PHASE_DS)
    double reduced;
    if (!precise && MbsGpuPhase::Reduce(x, reduced))
        sincosf((float)reduced, s, c);
    else
    {
        double sd, cd;
        sincos(x, &sd, &cd);
        *s = (GpuReal)sd;
        *c = (GpuReal)cd;
    }
#else
    double sd, cd;
    sincos(x, &sd, &cd);
    *s = (GpuReal)sd;
    *c = (GpuReal)cd;
#endif
#else
    sincos(x, s, c);
#endif
}

#ifdef MBS_GPU_PHASE_DS
__device__ inline void gpu_sincos_phase(DsReal x, GpuReal *s, GpuReal *c, bool precise = false)
{ MbsDS::sincos_float(x, s, c, precise); }
#endif

__device__ inline void gpu_atomic_add(GpuReal *address, GpuReal value)
{
#ifdef MBS_GPU_FLOAT
    atomicAdd(address, value);
#else
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 600
    atomicAdd(address, value);
#else
    // Native double atomicAdd is unavailable below sm_60.  Keep the
    // double-precision build portable instead of silently lowering storage
    // precision or requiring a particular -arch setting.
    unsigned long long int *bits =
        reinterpret_cast<unsigned long long int *>(address);
    unsigned long long int old = *bits;
    unsigned long long int assumed;
    do
    {
        assumed = old;
        old = atomicCAS(bits, assumed,
                        __double_as_longlong(value +
                            __longlong_as_double(assumed)));
    }
    while (assumed != old);
#endif
#endif
}

static inline double gpu_theta(const ScatteringRange &sphere, int t)
{
    return sphere.GetZenith(t);
}

static inline double gpu_grid_signature(const ScatteringRange &sphere, int nZen)
{
    double sig = sphere.azinuthStep * 0.12582917;
    sig += sphere.isNonUniform ? 0.31415926 : 0.27182818;
    for (int t = 0; t <= nZen; ++t)
    {
        const double theta = gpu_theta(sphere, t);
        sig += theta * (double)(t + 1) * 1.6180339887498948;
    }
    return sig;
}

struct GpuBeam
{
    GpuBeam() {}

    GpuReal x[32], y[32];
    GpuReal slope_yx[32], slope_xy[32];
    // Compact edge index lists after host packing.
    unsigned char edge_valid_x[32], edge_valid_y[32];
    int nVertices;
    int nEdgeX, nEdgeY;
    int isExternal;

    GpuReal bdx, bdy, bdz;
    GpuReal horAx, horAy, horAz;
    GpuReal verAx, verAy, verAz;
    GpuReal cenx, ceny, cenz;
    GpuReal beam_area;
    GpuReal pNTx, pNTy, pNTz;
    GpuReal pNPx, pNPy, pNPz;
    GpuReal pnxDTx, pnxDTy, pnxDTz;
    GpuReal pnxDPx, pnxDPy, pnxDPz;
    GpuReal jp00r, jp00i, jp01r, jp01i;
    GpuReal jp10r, jp10i, jp11r, jp11i;
    double raw00r, raw00i, raw01r, raw01i;
    double raw10r, raw10i, raw11r, raw11i;
    double phasePath;
    double phaseSign;
    int absOffset;
    int absCount;
    int orientation;
};

template <int MaxVertices>
struct GpuCompactBeam
{
#ifdef MBS_GPU_PO_CONTOUR
    // Five normalized polygon moments, or the two scaled half-edge
    // vectors and signed area of a centred parallelogram.
    struct { float mx, my, mxx, myy, mxy; int paired; } contour;
#endif
    GpuCompactBeam() {}

    GpuReal x[MaxVertices], y[MaxVertices];
    GpuReal slope_yx[MaxVertices], slope_xy[MaxVertices];
    unsigned char edge_valid_x[MaxVertices], edge_valid_y[MaxVertices];
    int nVertices;
    int nEdgeX, nEdgeY;
    int isExternal;

    GpuReal bdx, bdy;
    GpuReal horAx, horAy, horAz;
    GpuReal verAx, verAy, verAz;
    GpuReal cenx, ceny, cenz;
    GpuReal beam_area;
    GpuReal pNTx, pNTy, pNTz;
    GpuReal pNPx, pNPy, pNPz;
    GpuReal pnxDTx, pnxDTy, pnxDTz;
    GpuReal pnxDPx, pnxDPy, pnxDPz;
    GpuReal jp00r, jp00i, jp01r, jp01i;
    GpuReal jp10r, jp10i, jp11r, jp11i;
};

#ifdef MBS_GPU_PO_CONTOUR
namespace PoContour {
template <int Max>
inline void pack(const PreparedBeam &, double, double, GpuCompactBeam<Max> &);
}
#endif
using GpuBeam4 = GpuCompactBeam<4>;
using GpuBeam8 = GpuCompactBeam<8>;

// Keep registration and buffer growth separate from optical packing. The
// default capacity policy is unchanged; a bounded reserve candidate can be
// measured with MBS_GPU_UPLOAD_RESERVE_GROWTH=1 before enabling it generally.
using GpuUploadTimings=MbsGpuUpload::Timings;
struct GpuUploadBudget:MbsGpuUpload::Budget
{
    GpuUploadBudget():MbsGpuUpload::Budget(
#ifdef MBS_GPU_FP32
        true
#else
        false
#endif
    ){}
};
struct GpuUploadRegistration
{
    static int Register(void* pointer,size_t bytes){return int(cudaHostRegister(pointer,bytes,cudaHostRegisterPortable));}
    static int Unregister(void* pointer){return int(cudaHostUnregister(pointer));}
    static const char* Error(int code){return cudaGetErrorString(static_cast<cudaError_t>(code));}
    static void ClearError(){cudaGetLastError();}
};
template<class T>using GpuUploadVector=MbsGpuUpload::Vector<T,GpuUploadRegistration>;

// Direction-independent phased Jones matrix, reused by every angular cell.
struct GpuPhasedJones
{
    GpuReal v[8];
};

struct GpuWorkspace
{
    GpuBeam *beams = nullptr;
    GpuBeam4 *beams4 = nullptr;
    GpuBeam8 *beams8 = nullptr;
    GpuReal *sinTheta = nullptr, *cosTheta = nullptr;
    GpuReal *sinPhi = nullptr, *cosPhi = nullptr;
    GpuReal *vf = nullptr;
    GpuReal *j = nullptr, *jNoShadow = nullptr;
    GpuReal *weights = nullptr;
    PrismAzimuth::Frame *prismFrames = nullptr;
    size_t prismFrameCap = 0;
    std::vector<PrismAzimuth::Frame> hPrismFrames;
    GpuReal *scales = nullptr;
    GpuPhasedJones *phasedJones = nullptr;
    size_t phasedJonesCap = 0;
    double *absPaths = nullptr;
    int *beamOffsets = nullptr;
    int *beamOffsets4 = nullptr;
    int *beamOffsets4Quad = nullptr;
    int *beamOffsets8 = nullptr;
    GpuReal *m = nullptr, *mNoShadow = nullptr, *mOrient = nullptr;
    size_t beamCap = 0;
    size_t beam4Cap = 0;
    size_t beam8Cap = 0;
    size_t sinThetaCap = 0, cosThetaCap = 0;
    size_t sinPhiCap = 0, cosPhiCap = 0;
    size_t vfCap = 0, jCap = 0, jNoShadowCap = 0;
    size_t weightsCap = 0, scalesCap = 0, absPathsCap = 0, beamOffsetsCap = 0, mCap = 0, mNoShadowCap = 0, mOrientCap = 0;
    size_t beamOffsets4Cap = 0, beamOffsets4QuadCap = 0;
    size_t beamOffsets8Cap = 0;
    int gridNAz = -1, gridNZen = -1;
    double gridSignature = 0.0;
    GpuUploadBudget uploadBudget;
    GpuUploadVector<GpuBeam> hBeams{&uploadBudget};
    GpuUploadVector<GpuBeam4> hBeams4{&uploadBudget};
    GpuUploadVector<GpuBeam8> hBeams8{&uploadBudget};
    std::vector<GpuReal> hWeights;
    std::vector<GpuReal> hScales;
    std::vector<double> hAbsPaths;
    std::vector<int> hBeamOffsets;
    std::vector<int> hBeamOffsets4;
    std::vector<int> hBeamOffsets4Quad;
    std::vector<int> hBeamOffsets8;
    std::vector<GpuReal> hM;
    std::vector<GpuReal> hMNoShadow;
    // Paired-depth shared pass: split positions of the lower and the extra
    // beam ranges (four per orientation) and the lower-depth Mueller sum.
    int *pairedSplit = nullptr;
    GpuReal *mPairedLower = nullptr;
    size_t pairedSplitCap = 0, mPairedLowerCap = 0;
    std::vector<int> hPairedSplit;
    std::vector<GpuReal> hMPairedLower;
    unsigned long long packedCacheToken = 0;
    int packedStart = 0;
    int packedOrientCount = 0;
    size_t packedBeamCount = 0;
    size_t packedBeam4Count = 0;
    size_t packedBeam8Count = 0;
    size_t packedLargeBeamCount = 0;
    int packedMaxBeamVertices = 0;
    bool packedAllBeam8 = false;
    bool packedCompactAllAtLeast3 = true;
    bool packedWideVoltaGrid = false;
    bool packedDenseCoherentGrid = false;
    double packedScale = 1.0;
    double packedWaveIndex = 0.0;
    bool packedCacheValid = false;
    GpuComplex *fftLow = nullptr;
    GpuComplex *fftFull = nullptr;
    size_t fftLowCap = 0;
    size_t fftFullCap = 0;
    cufftHandle fftPlanLow = 0;
    cufftHandle fftPlanFull = 0;
    int fftNLow = 0;
    int fftNFull = 0;
    int fftBatch = 0;
    std::vector<GpuComplex> hFftLow;
    std::vector<GpuComplex> hFftFull;

    ~GpuWorkspace()
    {
        cudaFree(phasedJones);
        cudaFree(beams);
        cudaFree(beams4);
        cudaFree(beams8);
        cudaFree(sinTheta);
        cudaFree(cosTheta);
        cudaFree(sinPhi);
        cudaFree(cosPhi);
        cudaFree(vf);
        cudaFree(j);
        cudaFree(jNoShadow);
        cudaFree(weights);
        cudaFree(prismFrames);
        cudaFree(scales);
        cudaFree(absPaths);
        cudaFree(beamOffsets);
        cudaFree(beamOffsets4);
        cudaFree(beamOffsets4Quad);
        cudaFree(beamOffsets8);
        cudaFree(m);
        cudaFree(mNoShadow);
        cudaFree(mOrient);
        cudaFree(pairedSplit);
        cudaFree(mPairedLower);
        cudaFree(fftLow);
        cudaFree(fftFull);
        if (fftPlanLow)
            cufftDestroy(fftPlanLow);
        if (fftPlanFull)
            cufftDestroy(fftPlanFull);
    }
};

static thread_local GpuWorkspace g_gpuWorkspace;
static thread_local bool g_gpuMultiWorker = false;
static thread_local bool g_gpuFftLowDirect = false;
static thread_local unsigned long long g_gpuPackCacheToken = 0;
struct PackingWorkState
{
    GpuPackingWork*work;int start,count;
    bool begun=false,finished=false;
    PackingWorkState(GpuPackingWork&w,int first,int n):work(&w),start(first),count(n){}
};
static thread_local PackingWorkState*g_gpuPackingWork=nullptr;
// Set by TryHandleOrientationsToLocalGpuPaired for one direct call: the batch
// is packed with the lower-depth beams first in every bucket and one kernel
// writes both depths. used stays false when the call declined the batch
// before touching any accumulator or the pack cache.
struct PairedPassState
{
    int depth;
    Arr2D *lower;
    bool used = false;
    size_t lowerBeams = 0;
    PairedPassState(int pairedDepth, Arr2D &lowerMatrix) : depth(pairedDepth), lower(&lowerMatrix) {}
};
static thread_local PairedPassState *g_gpuPaired = nullptr;

static inline bool paired_lower_beam(const PreparedBeam &pb, int depth)
{
    // Same rule as the tracer uses to build the lower-depth set.
    return pb.nActs <= depth || pb.isExternal;
}

static inline double prepared_absorption_factor(const PreparedBeam &pb,
                                                double scale,
                                                double cAbs)
{
    if (pb.absorptionPaths.empty())
        return 1.0;
    double sum = 0.0;
    int count = 0;
    for (double path : pb.absorptionPaths)
    {
        sum += (path > DBL_EPSILON) ? std::exp(cAbs * path * scale) : 1.0;
        ++count;
    }
    return count > 0 ? sum / count : 1.0;
}

template <typename BeamT, int MaxEdges>
static inline void pack_prepared_gpu_beam(const PreparedBeam &pb,
                                          int orientation,
                                          double scale,
                                          double scale2,
                                          bool scaleOnPack,
                                          double waveIndex,
                                          double phaseCoordinateScale,
                                          double cAbs,
                                          BeamT &b)
{
    b.nVertices = pb.edgeData.nVertices;
    b.nEdgeX = 0;
    b.nEdgeY = 0;
    b.isExternal = pb.isExternal ? 1 : 0;
    b.orientation = orientation;
    const double coordinateScale = scale * phaseCoordinateScale;
    for (int e = 0; e < b.nVertices; ++e)
    {
        b.x[e] = pb.edgeData.x[e] * coordinateScale;
        b.y[e] = pb.edgeData.y[e] * coordinateScale;
        b.slope_yx[e] = pb.edgeData.slope_yx[e];
        b.slope_xy[e] = pb.edgeData.slope_xy[e];
        const bool validX = pb.edgeData.edge_valid_x[e];
        const bool validY = pb.edgeData.edge_valid_y[e];
        if (validX)
            b.edge_valid_x[b.nEdgeX++] = (unsigned char)e;
        if (validY)
            b.edge_valid_y[b.nEdgeY++] = (unsigned char)e;
    }
    b.bdx = (GpuReal)(pb.bdx * pb.horAx + pb.bdy * pb.horAy + pb.bdz * pb.horAz);
    b.bdy = (GpuReal)(pb.bdx * pb.verAx + pb.bdy * pb.verAy + pb.bdz * pb.verAz);
    b.bdz = 0.0;
    b.horAx = pb.horAx; b.horAy = pb.horAy; b.horAz = pb.horAz;
    b.verAx = pb.verAx; b.verAy = pb.verAy; b.verAz = pb.verAz;
    b.cenx = pb.cenx * coordinateScale;
    b.ceny = pb.ceny * coordinateScale;
    b.cenz = pb.cenz * coordinateScale;
    b.beam_area = pb.beam_area * scale2;
    b.pNTx = pb.pNTx; b.pNTy = pb.pNTy; b.pNTz = pb.pNTz;
    b.pNPx = pb.pNPx; b.pNPy = pb.pNPy; b.pNPz = pb.pNPz;
    b.pnxDTx = pb.pnxDTx; b.pnxDTy = pb.pnxDTy; b.pnxDTz = pb.pnxDTz;
    b.pnxDPx = pb.pnxDPx; b.pnxDPy = pb.pnxDPy; b.pnxDPz = pb.pnxDPz;
    const double phasePath = pb.projLength;
    const double phaseSign = pb.phaseSign;
    b.raw00r = real(pb.rawJ.m11);
    b.raw00i = imag(pb.rawJ.m11);
    b.raw01r = real(pb.rawJ.m12);
    b.raw01i = imag(pb.rawJ.m12);
    b.raw10r = real(pb.rawJ.m21);
    b.raw10i = imag(pb.rawJ.m21);
    b.raw11r = real(pb.rawJ.m22);
    b.raw11i = imag(pb.rawJ.m22);
    b.phasePath = phasePath;
    b.phaseSign = phaseSign;
    b.absOffset = 0;
    b.absCount = 0;
    if (scaleOnPack)
    {
        const double path = phasePath * scale;
        const double arg = waveIndex * path;
        double sn = std::sin(arg);
        double cs = std::cos(arg);
        const double absorption = prepared_absorption_factor(pb, scale, cAbs);
        auto set_j = [&](const ::complex &jc, GpuReal &reOut, GpuReal &imOut)
        {
            const double jr = real(jc) * absorption;
            const double ji = imag(jc) * absorption;
            reOut = (GpuReal)(phaseSign * (jr * cs - ji * sn));
            imOut = (GpuReal)(phaseSign * (jr * sn + ji * cs));
        };
        set_j(pb.rawJ.m11, b.jp00r, b.jp00i);
        set_j(pb.rawJ.m12, b.jp01r, b.jp01i);
        set_j(pb.rawJ.m21, b.jp10r, b.jp10i);
        set_j(pb.rawJ.m22, b.jp11r, b.jp11i);
    }
    else
    {
        b.jp00r = pb.jp00r; b.jp00i = pb.jp00i;
        b.jp01r = pb.jp01r; b.jp01i = pb.jp01i;
        b.jp10r = pb.jp10r; b.jp10i = pb.jp10i;
        b.jp11r = pb.jp11r; b.jp11i = pb.jp11i;
    }
}

template <typename CompactBeamT>
static inline void pack_prepared_gpu_compact_beam(const PreparedBeam &pb,
                                                  int orientation,
                                                  double scale,
                                                  double scale2,
                                                  bool scaleOnPack,
                                                  double waveIndex,
                                                  double phaseCoordinateScale,
                                                  double cAbs,
                                                  CompactBeamT &b)
{
    b.nVertices = pb.edgeData.nVertices;
    b.nEdgeX = 0;
    b.nEdgeY = 0;
    b.isExternal = pb.isExternal ? 1 : 0;
    const double coordinateScale = scale * phaseCoordinateScale;
    for (int e = 0; e < b.nVertices; ++e)
    {
        b.x[e] = pb.edgeData.x[e] * coordinateScale;
        b.y[e] = pb.edgeData.y[e] * coordinateScale;
        b.slope_yx[e] = pb.edgeData.slope_yx[e];
        b.slope_xy[e] = pb.edgeData.slope_xy[e];
        const bool validX = pb.edgeData.edge_valid_x[e];
        const bool validY = pb.edgeData.edge_valid_y[e];
        if (validX)
            b.edge_valid_x[b.nEdgeX++] = (unsigned char)e;
        if (validY)
            b.edge_valid_y[b.nEdgeY++] = (unsigned char)e;
    }
    b.bdx = (GpuReal)(pb.bdx * pb.horAx + pb.bdy * pb.horAy + pb.bdz * pb.horAz);
    b.bdy = (GpuReal)(pb.bdx * pb.verAx + pb.bdy * pb.verAy + pb.bdz * pb.verAz);
    b.horAx = pb.horAx; b.horAy = pb.horAy; b.horAz = pb.horAz;
    b.verAx = pb.verAx; b.verAy = pb.verAy; b.verAz = pb.verAz;
    b.cenx = pb.cenx * coordinateScale;
    b.ceny = pb.ceny * coordinateScale;
    b.cenz = pb.cenz * coordinateScale;
    b.beam_area = pb.beam_area * scale2;
#ifdef MBS_GPU_PO_CONTOUR
    PoContour::pack(pb, coordinateScale, scale2, b);
#endif
    b.pNTx = pb.pNTx; b.pNTy = pb.pNTy; b.pNTz = pb.pNTz;
    b.pNPx = pb.pNPx; b.pNPy = pb.pNPy; b.pNPz = pb.pNPz;
    b.pnxDTx = pb.pnxDTx; b.pnxDTy = pb.pnxDTy; b.pnxDTz = pb.pnxDTz;
    b.pnxDPx = pb.pnxDPx; b.pnxDPy = pb.pnxDPy; b.pnxDPz = pb.pnxDPz;
    if (scaleOnPack)
    {
        const double path = pb.projLength * scale;
        const double arg = waveIndex * path;
        double sn = std::sin(arg);
        double cs = std::cos(arg);
        const double sign = pb.phaseSign;
        const double absorption = prepared_absorption_factor(pb, scale, cAbs);
        auto set_j = [&](const ::complex &jc, GpuReal &reOut, GpuReal &imOut)
        {
            const double jr = real(jc) * absorption;
            const double ji = imag(jc) * absorption;
            reOut = (GpuReal)(sign * (jr * cs - ji * sn));
            imOut = (GpuReal)(sign * (jr * sn + ji * cs));
        };
        set_j(pb.rawJ.m11, b.jp00r, b.jp00i);
        set_j(pb.rawJ.m12, b.jp01r, b.jp01i);
        set_j(pb.rawJ.m21, b.jp10r, b.jp10i);
        set_j(pb.rawJ.m22, b.jp11r, b.jp11i);
    }
    else
    {
        b.jp00r = pb.jp00r; b.jp00i = pb.jp00i;
        b.jp01r = pb.jp01r; b.jp01i = pb.jp01i;
        b.jp10r = pb.jp10r; b.jp10i = pb.jp10i;
        b.jp11r = pb.jp11r; b.jp11i = pb.jp11i;
    }
    (void)orientation;
}

static GpuReal gpu_memory_fraction()
{
    const char *value = std::getenv("MBS_GPU_MEM_FRACTION");
    if (!value || !*value)
        return 0.88;
    char *end = nullptr;
    GpuReal parsed = std::strtod(value, &end);
    if (!end || *end != '\0' || parsed <= 0.1 || parsed > 0.98)
        return 0.88;
    return parsed;
}

static int gpu_no_atomics_mode()
{
    const char *value = std::getenv("MBS_GPU_NO_ATOMICS");
    if (!value || !*value)
        return -1;
    if (value[0] == '1' && value[1] == '\0')
        return 1;
    if (value[0] == '0' && value[1] == '\0')
        return 0;
    return -1;
}

static int gpu_fused_mueller_mode()
{
    const char *value = std::getenv("MBS_GPU_FUSED_MUELLER");
    if (!value || !*value)
        return -1;
    if (value[0] == '1' && value[1] == '\0')
        return 1;
    if (value[0] == '0' && value[1] == '\0')
        return 0;
    return -1;
}

static int gpu_no_vertex_cache_mode()
{
    const char *value = std::getenv("MBS_GPU_NO_VERTEX_CACHE");
    if (!value || !*value)
        return -1;
    if (value[0] == '1' && value[1] == '\0')
        return 1;
    if (value[0] == '0' && value[1] == '\0')
        return 0;
    return -1;
}

static int gpu_stage_mueller_mode()
{
    const char *value = std::getenv("MBS_GPU_STAGE_MUELLER");
    if (!value || !*value)
        return -1;
    if (value[0] == '1' && value[1] == '\0')
        return 1;
    if (value[0] == '0' && value[1] == '\0')
        return 0;
    return -1;
}

static bool gpu_compact_beams_enabled()
{
    const char *value = std::getenv("MBS_GPU_COMPACT_BEAMS");
    return !(value && value[0] == '0' && value[1] == '\0');
}

static bool gpu_compact_beam4_split_enabled()
{
    const char *value = std::getenv("MBS_GPU_COMPACT_BEAM4_SPLIT");
    return !(value && value[0] == '0' && value[1] == '\0');
}

static int gpu_warp_beams_mode()
{
    const char *value = std::getenv("MBS_GPU_WARP_BEAMS");
    if (value && value[0] == '0' && value[1] == '\0')
        return 0;
    if (value && value[0] == '1' && value[1] == '\0')
        return 1;
    return -1;
}

static bool gpu_wide_volta_grid(int block, int directions)
{
#if defined(MBS_GPU_FP64) && (__CUDACC_VER_MAJOR__ * 100 + __CUDACC_VER_MINOR__ >= 1208)
    if (directions < 1024 || block != 64) return false;
    int device = 0, major = 0, minor = 0;
    if (cudaGetDevice(&device) != cudaSuccess
        || cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device) != cudaSuccess
        || cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor, device) != cudaSuccess)
        return false;
    return BeamSegmentPlan::WideVoltaGrid(major, minor, block, directions);
#else
    (void)block;
    (void)directions;
    return false;
#endif
}

static bool gpu_warp_beams_enabled()
{
    const int mode = gpu_warp_beams_mode();
    if (mode >= 0)
        return mode != 0;

    int device = 0;
    int fp32_to_fp64_ratio = 0;
    if (cudaGetDevice(&device) != cudaSuccess
        || cudaDeviceGetAttribute(&fp32_to_fp64_ratio,
            cudaDevAttrSingleToDoublePrecisionPerfRatio, device) != cudaSuccess)
        return true;

    // A thread that owns one output cell outperforms the warp reduction on
    // consumer GPUs with a large FP32:FP64 throughput ratio. The direct
    // coherent path also checks the grid and beam distribution on Volta.
    return fp32_to_fp64_ratio < 16;
}

static bool gpu_warp_grid_3d_enabled()
{
    const char *value = std::getenv("MBS_GPU_WARP_GRID_3D");
    return !(value && value[0] == '0' && value[1] == '\0');
}

static int gpu_thread_grid_3d_mode()
{
    const char *value = std::getenv("MBS_GPU_THREAD_GRID_3D");
    if (value && value[0] == '0' && value[1] == '\0')
        return 0;
    if (value && value[0] == '1' && value[1] == '\0')
        return 1;
    return -1;
}

static bool gpu_beam_stats_enabled()
{
    const char *value = std::getenv("MBS_GPU_BEAM_STATS");
    return value && value[0] == '1' && value[1] == '\0';
}

static GpuReal gpu_effective_eps1(double eps1)
{
    double value = eps1;
    if (const char *env = std::getenv("MBS_GPU_EPS1"))
    {
        char *end = nullptr;
        double parsed = std::strtod(env, &end);
        if (end && *end == '\0' && parsed > 0.0)
            value = parsed;
    }
#ifdef MBS_GPU_FLOAT
    value = std::max(value, 3e-5);
#endif
    return (GpuReal)value;
}

static int gpu_fft_phi_factor()
{
    const char *value = std::getenv("MBS_FFT_PHI_FACTOR");
    if (!value || !*value)
        return 0;
    if ((value[0] == 'a' || value[0] == 'A') &&
        (value[1] == 'u' || value[1] == 'U') &&
        (value[2] == 't' || value[2] == 'T') &&
        (value[3] == 'o' || value[3] == 'O') &&
        value[4] == '\0')
        return 0;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    if (!end || *end != '\0' || parsed < 1 || parsed > 64)
        return 0;
    return (int)parsed;
}

static int gpu_fft_theta_factor()
{
    const char *value = std::getenv("MBS_FFT_THETA_FACTOR");
    if (!value || !*value)
        return 1;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    if (!end || *end != '\0' || parsed < 1 || parsed > 16)
        return 1;
    return (int)parsed;
}

static bool gpu_fft_check_enabled()
{
    const char *value = std::getenv("MBS_FFT_CHECK");
    return value && value[0] == '1' && value[1] == '\0';
}

static bool gpu_timing_enabled()
{
    const char *value = std::getenv("MBS_GPU_TIMING");
    return value && value[0] == '1' && value[1] == '\0';
}

static bool gpu_multik_full_enabled()
{
    const char *value = std::getenv("MBS_GPU_MULTI_K_FULL");
#ifdef MBS_GPU_FP64
    return !(value && value[0] == '0' && value[1] == '\0');
#else
    return value && value[0] == '1' && value[1] == '\0';
#endif
}

static bool gpu_multik_phase_cache_enabled()
{
    const char *value = std::getenv("MBS_GPU_MULTI_K_PHASE_CACHE");
    return !(value && value[0] == '0' && value[1] == '\0');
}

static bool gpu_fft_pair_enabled()
{
    const char *value = std::getenv("MBS_GPU_FFT_PAIR");
    return value && value[0] == '1' && value[1] == '\0';
}

static bool gpu_fft_debug_enabled()
{
    const char *value = std::getenv("MBS_FFT_DEBUG");
    return value && value[0] == '1' && value[1] == '\0';
}

static bool gpu_running_under_mpi()
{
    const char *names[] = {
        "OMPI_COMM_WORLD_SIZE",
        "PMI_SIZE",
        "PMIX_SIZE",
        "MPI_LOCALNRANKS"
    };
    for (const char *name : names)
    {
        const char *value = std::getenv(name);
        if (!value || !*value)
            continue;
        char *end = nullptr;
        long parsed = std::strtol(value, &end, 10);
        if (end && *end == '\0' && parsed > 1)
            return true;
    }
    return false;
}

static int gpu_multi_device_count(int workCount)
{
    if (workCount <= 1)
        return 1;
    const char *value = std::getenv("MBS_GPU_MULTI");
    if (value && value[0] == '0' && value[1] == '\0')
        return 1;
    if ((!value || !*value) && gpu_running_under_mpi())
        return 1;

    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count <= 1)
        return 1;

    int limit = count;
    if (value && *value)
    {
        char *end = nullptr;
        long parsed = std::strtol(value, &end, 10);
        if (end && *end == '\0' && parsed > 0)
            limit = (int)parsed;
    }
    if (const char *capEnv = std::getenv("MBS_GPU_MULTI_MAX"))
    {
        char *end = nullptr;
        long parsed = std::strtol(capEnv, &end, 10);
        if (end && *end == '\0' && parsed > 0)
            limit = std::min(limit, (int)parsed);
    }

    return std::max(1, std::min(std::min(count, limit), workCount));
}

static bool gpu_multi_debug_enabled()
{
    const char *value = std::getenv("MBS_GPU_MULTI_DEBUG");
    return value && value[0] == '1' && value[1] == '\0';
}

static bool gpu_fft_adaptive_phi_enabled()
{
    const char *value = std::getenv("MBS_FFT_ADAPTIVE_PHI");
    if (!value || !*value)
        return false;
    return !(value[0] == '0' && value[1] == '\0');
}

static double gpu_fft_adaptive_phi_threshold()
{
    const char *value = std::getenv("MBS_FFT_ADAPTIVE_PHI_THRESHOLD");
    if (!value || !*value)
        return 0.04;
    char *end = nullptr;
    double parsed = std::strtod(value, &end);
    if (!end || *end != '\0' || parsed <= 0.0)
        return 0.04;
    return parsed;
}

static int gpu_fft_adaptive_phi_max_rows()
{
    const char *value = std::getenv("MBS_FFT_ADAPTIVE_PHI_MAX_ROWS");
    if (!value || !*value)
        return 8;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    if (!end || *end != '\0' || parsed < 0 || parsed > 128)
        return 8;
    return (int)parsed;
}


static int gpu_block_size()
{
    const char *value = std::getenv("MBS_GPU_BLOCK");
    if (!value || !*value)
        return 64;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    if (!end || *end != '\0')
        return 64;
    if (parsed != 64 && parsed != 128 && parsed != 256)
        return 64;
    return (int)parsed;
}

static double gpu_now_ms()
{
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double, std::milli>(
        clock::now().time_since_epoch()).count();
}

static bool gpu_report_cuda_error(cudaError_t err, const char *where)
{
    if (err == cudaSuccess)
        return true;
    std::fprintf(stderr, "CUDA backend error at %s: %s\n",
                 where, cudaGetErrorString(err));
    const char *allowFallback = std::getenv("MBS_GPU_ALLOW_FALLBACK");
    if (!(allowFallback && allowFallback[0] == '1' && allowFallback[1] == '\0'))
    {
        std::fprintf(stderr,
                     "FATAL: CUDA backend failed. Set MBS_GPU_ALLOW_FALLBACK=1 "
                     "to allow the legacy CPU fallback after GPU errors.\n");
        std::fflush(stderr);
        std::exit(2);
    }
    return false;
}

static int choose_fft_phi_factor(int nFull, int configured)
{
    if (configured > 0)
        return configured;
    int requested = gpu_fft_phi_factor();
    if (requested > 0)
        return requested;
    if (nFull >= 2400)
        return 8;
    if (nFull >= 600)
        return 6;
    if (nFull >= 240)
        return 3;
    return 2;
}

template <typename T>
static bool ensure_device_capacity(T *&ptr, size_t &cap, size_t count)
{
    if (cap >= count)
        return true;
    cudaFree(ptr);
    ptr = nullptr;
    cap = 0;
    if (count == 0)
        return true;
    if (cudaMalloc(&ptr, count * sizeof(T)) != cudaSuccess)
        return false;
    cap = count;
    return true;
}

static bool ensure_fft_workspace(GpuWorkspace &ws, int nLow, int nFull, int batch)
{
    const size_t lowCount = (size_t)batch * nLow;
    const size_t fullCount = (size_t)batch * nFull;
    if (!ensure_device_capacity(ws.fftLow, ws.fftLowCap, lowCount))
        return false;
    if (!ensure_device_capacity(ws.fftFull, ws.fftFullCap, fullCount))
        return false;

    if (ws.fftPlanLow && ws.fftNLow == nLow && ws.fftNFull == nFull
        && ws.fftBatch == batch)
        return true;

    if (ws.fftPlanLow)
    {
        cufftDestroy(ws.fftPlanLow);
        ws.fftPlanLow = 0;
    }
    if (ws.fftPlanFull)
    {
        cufftDestroy(ws.fftPlanFull);
        ws.fftPlanFull = 0;
    }

    int nLowArr[1] = { nLow };
    int nFullArr[1] = { nFull };
    if (cufftPlanMany(&ws.fftPlanLow, 1, nLowArr,
                      nullptr, 1, nLow,
                      nullptr, 1, nLow,
                      GpuCufftType, batch) != CUFFT_SUCCESS)
        return false;
    if (cufftPlanMany(&ws.fftPlanFull, 1, nFullArr,
                      nullptr, 1, nFull,
                      nullptr, 1, nFull,
                      GpuCufftType, batch) != CUFFT_SUCCESS)
        return false;

    ws.fftNLow = nLow;
    ws.fftNFull = nFull;
    ws.fftBatch = batch;
    return true;
}

__device__ inline void cmul(GpuReal ar, GpuReal ai, GpuReal br, GpuReal bi,
                            GpuReal &cr, GpuReal &ci)
{
    cr = ar * br - ai * bi;
    ci = ar * bi + ai * br;
}

__global__ void fft_phi_pad_kernel(const GpuComplex *low,
                                   GpuComplex *full,
                                   int nLow,
                                   int nFull,
                                   int batch,
                                   GpuReal scale)
{
    int idx = (int)(blockIdx.x * blockDim.x + threadIdx.x);
    int total = nLow * batch;
    if (idx >= total) return;

    int k = idx % nLow;
    int b = idx / nLow;
    int freq = (k <= nLow / 2) ? k : k - nLow;
    int dstK = (freq >= 0) ? freq : nFull + freq;
    if (dstK < 0 || dstK >= nFull) return;

    GpuComplex v = low[(size_t)b * nLow + k];
    full[(size_t)b * nFull + dstK].x = v.x * scale;
    full[(size_t)b * nFull + dstK].y = v.y * scale;
}

__device__ inline void transverse_basis_gpu(GpuReal vfx, GpuReal vfy, GpuReal vfz,
                                            GpuReal dirx, GpuReal diry, GpuReal dirz,
                                            GpuReal &vtx, GpuReal &vty, GpuReal &vtz)
{
    vtx = vfy * dirz - vfz * diry;
    vty = vfz * dirx - vfx * dirz;
    vtz = vfx * diry - vfy * dirx;
    GpuReal vtLen2 = vtx * vtx + vty * vty + vtz * vtz;
    if (vtLen2 > 1e-30)
    {
        GpuReal invLen = rsqrt(vtLen2);
        vtx *= invLen; vty *= invLen; vtz *= invLen;
    }
}

__device__ inline void transverse_basis_orthonormal_gpu(
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal dirx, GpuReal diry, GpuReal dirz,
    GpuReal &vtx, GpuReal &vty, GpuReal &vtz)
{
    // SphereGrid constructs vf as a unit vector perpendicular to dir,
    // including its explicit forward/backward pole bases.
    vtx = vfy * dirz - vfz * diry;
    vty = vfz * dirx - vfx * dirz;
    vtz = vfx * diry - vfy * dirx;
}

__device__ inline void rotate_jones_precomputed_gpu(
    GpuReal NTx, GpuReal NTy, GpuReal NTz,
    GpuReal NPx, GpuReal NPy, GpuReal NPz,
    GpuReal nxDTx, GpuReal nxDTy, GpuReal nxDTz,
    GpuReal nxDPx, GpuReal nxDPy, GpuReal nxDPz,
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal vtx, GpuReal vty, GpuReal vtz,
    GpuReal &r00, GpuReal &r01, GpuReal &r10, GpuReal &r11)
{
    // The output basis is orthonormal and transverse to the scattering
    // direction. Scalar triple products eliminate the longitudinal projection
    // and avoid constructing two temporary projected vectors.
    r00 = (nxDTx * vtx + nxDTy * vty + nxDTz * vtz)
        - (NTx * vfx + NTy * vfy + NTz * vfz);
    r01 = (nxDPx * vtx + nxDPy * vty + nxDPz * vtz)
        - (NPx * vfx + NPy * vfy + NPz * vfz);
    r10 = (nxDTx * vfx + nxDTy * vfy + nxDTz * vfz)
        + (NTx * vtx + NTy * vty + NTz * vtz);
    r11 = (nxDPx * vfx + nxDPy * vfy + nxDPz * vfz)
        + (NPx * vtx + NPy * vty + NPz * vtz);
}

__device__ inline void rotate_jones_gpu(
    GpuReal NTx, GpuReal NTy, GpuReal NTz,
    GpuReal NPx, GpuReal NPy, GpuReal NPz,
    GpuReal nxDTx, GpuReal nxDTy, GpuReal nxDTz,
    GpuReal nxDPx, GpuReal nxDPy, GpuReal nxDPz,
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal dirx, GpuReal diry, GpuReal dirz,
    GpuReal &r00, GpuReal &r01, GpuReal &r10, GpuReal &r11)
{
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dirx, diry, dirz, vtx, vty, vtz);
    rotate_jones_precomputed_gpu(
        NTx, NTy, NTz, NPx, NPy, NPz,
        nxDTx, nxDTy, nxDTz, nxDPx, nxDPy, nxDPz,
        vfx, vfy, vfz, vtx, vty, vtz,
        r00, r01, r10, r11);
}

// Keep the generic FP32 polygon on the same small-phase branch as the
// compact contour. At 0.008 radians the cubic Taylor remainder is below
// one FP32 epsilon. Preserve the FP64 and non-scaled reference thresholds.
template <bool UnitWave>
__device__ constexpr double small_phase_limit_gpu()
{
#if defined(MBS_GPU_FLOAT) && defined(MBS_GPU_PO_CONTOUR)
    return UnitWave ? .008 : .001;
#else
    return .001;
#endif
}

template <bool UnitWave = false, typename BeamT>
__device__ inline bool small_phase_polygon_factor_gpu(
    const BeamT &b, int nv, GpuReal A, GpuReal B, GpuReal waveIndex,
    GpuReal &factorReal, GpuReal &factorImag)
{
    if (nv < 3)
        return false;
    // Keep the moment reduction in extended precision even in the optional
    // float GPU build: signed polygon moments are cancellation-prone.
    const DsReal qx = UnitWave ? (DsReal)A
                               : (DsReal)waveIndex * (DsReal)A;
    const DsReal qy = UnitWave ? (DsReal)B
                               : (DsReal)waveIndex * (DsReal)B;
    for (int i = 0; i < nv; ++i)
    {
        // The small-phase cone is rare. Most directions can reject it after
        // the first few vertices instead of scanning the complete polygon.
        if (fabs(qx * (DsReal)b.x[i] + qy * (DsReal)b.y[i]) > small_phase_limit_gpu<UnitWave>())
            return false;
    }

    DsReal twiceArea = 0.0;
    DsReal firstX6 = 0.0, firstY6 = 0.0;
    DsReal secondX12 = 0.0, secondY12 = 0.0, secondXY24 = 0.0;
    DsReal minX = DS_REAL_MAX, maxX = -DS_REAL_MAX;
    DsReal minY = DS_REAL_MAX, maxY = -DS_REAL_MAX;
    for (int i = 0; i < nv; ++i)
    {
        const int j = (i + 1 < nv) ? i + 1 : 0;
        const DsReal xi = (DsReal)b.x[i], yi = (DsReal)b.y[i];
        const DsReal xj = (DsReal)b.x[j], yj = (DsReal)b.y[j];
        const DsReal cross = xi * yj - xj * yi;
        twiceArea += cross;
        firstX6 += (xi + xj) * cross;
        firstY6 += (yi + yj) * cross;
        secondX12 += (xi * xi + xi * xj + xj * xj) * cross;
        secondY12 += (yi * yi + yi * yj + yj * yj) * cross;
        secondXY24 += (2.0 * xi * yi + xi * yj + xj * yi
                       + 2.0 * xj * yj) * cross;
        minX = fmin(minX, xi); maxX = fmax(maxX, xi);
        minY = fmin(minY, yi); maxY = fmax(maxY, yi);
    }
    const DsReal areaScale = fmax(
        (maxX - minX)*(maxY - minY), DS_REAL_MIN);
    if (fabs(twiceArea) <= 0x1p-40*areaScale)
    {
        factorReal = 1.0;
        factorImag = 0.0;
        return true;
    }

    const DsReal invArea = 2.0 / twiceArea;
    const DsReal meanX = (firstX6 / 6.0) * invArea;
    const DsReal meanY = (firstY6 / 6.0) * invArea;
    const DsReal meanXX = (secondX12 / 12.0) * invArea;
    const DsReal meanYY = (secondY12 / 12.0) * invArea;
    const DsReal meanXY = (secondXY24 / 24.0) * invArea;
    const DsReal meanPhase = qx * meanX + qy * meanY;
    const DsReal meanPhase2 = qx * qx * meanXX
                            + 2.0 * qx * qy * meanXY
                            + qy * qy * meanYY;
    factorReal = (GpuReal)(1.0 - 0.5 * meanPhase2);
    factorImag = (GpuReal)meanPhase;
    return true;
}

__device__ inline DsReal stable_sinc_gpu(DsReal x)
{
    const DsReal ax = fabs(x);
    if (ax < 1e-4)
    {
        const DsReal x2 = x*x;
        return 1.0 - x2/6.0 + x2*x2/120.0;
    }
    return sin(x)/x;
}

template <bool UnitWave = false>
__device__ inline void add_stable_edge_quotient_gpu(
    GpuReal phaseReal, GpuReal phaseImag,
    GpuReal delta, GpuReal coefficient, GpuReal waveIndex,
    GpuReal &sumReal, GpuReal &sumImag)
{
    // Evaluate the rare near-singular branch in extended precision even when
    // MBS_GPU_FLOAT is selected.  The result is the exact half-angle form of
    // exp(i*phaseStart)*(exp(i*k*coefficient*delta)-1)/coefficient.
    const DsReal d = (DsReal)delta;
    const DsReal c = (DsReal)coefficient;
    const DsReal k = UnitWave ? 1.0 : (DsReal)waveIndex;
    const DsReal z = k*c*d;
    const DsReal sincHalf = stable_sinc_gpu(0.5*z);
    const DsReal localReal = -0.5*k*k*c*d*d*sincHalf*sincHalf;
    const DsReal localImag = k*d*stable_sinc_gpu(z);
    const DsReal pr = (DsReal)phaseReal;
    const DsReal pi = (DsReal)phaseImag;
    sumReal += (GpuReal)(pr*localReal - pi*localImag);
    sumImag += (GpuReal)(pr*localImag + pi*localReal);
}

// The fused double-single phase path is the default of the double_single
// profile for beams whose coordinates are already scaled by the wave number
// (UnitWave). -DMBS_GPU_DS_LEGACY_PHASE restores the previous arithmetic; the
// experimental local-phase-edges variant also keeps it.
#if defined(MBS_GPU_PHASE_DS) && !defined(MBS_GPU_LOCAL_PHASE_EDGES) && !defined(MBS_GPU_DS_LEGACY_PHASE)
#define MBS_GPU_DS_FUSED_PHASE 1
#endif

#ifdef MBS_GPU_DS_FUSED_PHASE
// Polygon diffraction integral with fused double-single vertex phases.
//
// Same edge formula as compute_beam_integral_cached_gpu below, for UnitWave
// beams. Differences, all in how the numbers are formed, not in the formula:
//  - every vertex phase A*x + B*y + common is built from exact FMA products
//    and exact TwoSum steps (MbsDS::dot2, add_loose), then reduced and
//    evaluated by MbsDS::sincos_float_loose: about half the FP32 operations
//    of the general two-word operators, the same accuracy class;
//  - the small-phase test reuses the vertex phases that are needed anyway;
//  - an edge whose phase step |C*delta| is below 0.125 uses the cancellation-
//    free half-angle quotient in FP32 instead of switching all vertices of
//    the beam to the two-word trigonometry. The quotient
//        exp(i*p)*(exp(i*z)-1)/C = exp(i*p)*delta*(-(z/2)*sinc(z/2)^2 + i*sinc(z))
//    has no subtraction of nearly equal phasors, so it needs no extra digits.
template <int MaxVertices, typename BeamT>
__device__ inline bool compute_beam_integral_ds_fused_gpu(const BeamT &b,
                                                          int nv,
                                                          GpuReal waveIndex,
                                                          GpuReal eps1,
                                                          GpuReal complWaveR,
                                                          GpuReal complWaveI,
                                                          GpuReal invComplWaveR,
                                                          GpuReal invComplWaveI,
                                                          int legacySign,
                                                          int singularCorrection,
                                                          GpuReal A,
                                                          GpuReal B,
                                                          GpuReal absA,
                                                          GpuReal absB,
                                                          DsReal commonPhase,
                                                          bool &usedSmallPhase,
                                                          GpuReal &fr,
                                                          GpuReal &fi)
{
    // Local vertex phases A*x + B*y as loose pairs, and their largest size.
    DsReal local[MaxVertices];
    GpuReal maxLocal = 0.0f;
    for (int v = 0; v < nv; ++v)
    {
        local[v] = MbsDS::dot2(A, b.x[v], B, b.y[v]);
        maxLocal = fmaxf(maxLocal, fabsf(local[v].hi));
    }

    // Small-phase cone: the moment expansion replaces the edge formula. The
    // moment routine repeats the test in two-word arithmetic; if it disagrees
    // at the boundary, the regular path below is used.
    usedSmallPhase = false;
    if (maxLocal <= float(small_phase_limit_gpu<true>()))
    {
        GpuReal smallPhaseReal = 0.0f, smallPhaseImag = 0.0f;
        if (small_phase_polygon_factor_gpu<true>(
                b, nv, A, B, waveIndex, smallPhaseReal, smallPhaseImag))
        {
            usedSmallPhase = true;
            const GpuReal sign = legacySign ? 1.0f : -1.0f;
            const GpuReal areaR = sign * invComplWaveR * b.beam_area;
            const GpuReal areaI = sign * invComplWaveI * b.beam_area;
            cmul(areaR, areaI, smallPhaseReal, smallPhaseImag, fr, fi);
            return true;
        }
    }

    // Vertex phasors exp(i*(local + common)).
    GpuReal vc[MaxVertices], vs[MaxVertices];
    for (int v = 0; v < nv; ++v)
        MbsDS::sincos_float_loose(MbsDS::add_loose(local[v], commonPhase),
                                  &vs[v], &vc[v]);

    GpuReal sr = 0.0f, si = 0.0f;
    const bool useX = absB > absA;
    const int nEdge = useX ? b.nEdgeX : b.nEdgeY;
    for (int ii = 0; ii < nEdge; ++ii)
    {
        const int e = useX ? b.edge_valid_x[ii] : b.edge_valid_y[ii];
        const int en = (e + 1 < nv) ? e + 1 : 0;
        // Edge coefficient and the coordinate step along the integration axis.
        const GpuReal coefficient = useX ? A + b.slope_yx[e] * B
                                         : A * b.slope_xy[e] + B;
        const GpuReal delta = useX ? b.x[en] - b.x[e] : b.y[en] - b.y[e];
        const GpuReal absCoefficient = fabsf(coefficient);
        const GpuReal step = coefficient * delta;
        if (fabsf(step) < 0.125f && (singularCorrection || absCoefficient > eps1))
        {
            // Short phase step: half-angle quotient, no cancellation.
            const GpuReal half = 0.5f * step;
            const GpuReal sincHalf = MbsDS::sinc_small(half);
            const GpuReal localReal = -half * delta * sincHalf * sincHalf;
            const GpuReal localImag = delta * MbsDS::sinc_small(step);
            sr += vc[e] * localReal - vs[e] * localImag;
            si += vc[e] * localImag + vs[e] * localReal;
        }
        else if (absCoefficient > eps1)
        {
            const GpuReal inv = 1.0f / coefficient;
            sr += (vc[en] - vc[e]) * inv;
            si += (vs[en] - vs[e]) * inv;
        }
        else if (singularCorrection)
        {
            // Near-zero coefficient on a very long edge: previous two-word form.
            add_stable_edge_quotient_gpu<true>(
                vc[e], vs[e], delta, coefficient, waveIndex, sr, si);
        }
    }
    if (useX)
    {
        sr /= B; si /= B;
    }
    else
    {
        const GpuReal inv_nA = -1.0f / A;
        sr *= inv_nA; si *= inv_nA;
    }
    cmul(complWaveR, complWaveI, sr, si, fr, fi);
    return true;
}
#endif

#ifdef MBS_GPU_PO_CONTOUR
#include "PoContour.cuh"
#endif

template <int MaxVertices, bool UnitWave = false,
          bool NativePhase = false, bool BoundedPhase = false, typename BeamT>
__device__ inline bool compute_beam_integral_cached_gpu(const BeamT &b,
                                                              int nv,
                                                              GpuReal waveIndex,
                                                              GpuReal wi2,
                                                              GpuReal eps1,
                                                              GpuReal eps2,
                                                              GpuReal complWaveR,
                                                              GpuReal complWaveI,
                                                              GpuReal invComplWaveR,
                                                              GpuReal invComplWaveI,
                                                              int legacySign,
                                                              int singularCorrection,
                                                              GpuReal A,
                                                              GpuReal B,
                                                              GpuReal absA,
                                                              GpuReal absB,
                                                              DsReal commonPhase,
                                                              bool &usedSmallPhase,
                                                              GpuReal &fr,
                                                              GpuReal &fi)
{
    if (nv > MaxVertices)
        return false;
#ifdef MBS_GPU_DS_FUSED_PHASE
#ifdef MBS_GPU_PO_CONTOUR
    if (UnitWave && !NativePhase && !legacySign && singularCorrection
        && PoContour::po_integral<BoundedPhase>(b, nv, complWaveR, complWaveI, invComplWaveR, invComplWaveI,
                                  A, B, commonPhase, usedSmallPhase, fr, fi))
        return true;
#endif
    if (UnitWave && !NativePhase)
        return compute_beam_integral_ds_fused_gpu<MaxVertices>(
            b, nv, waveIndex, eps1, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign, singularCorrection,
            A, B, absA, absB, commonPhase, usedSmallPhase, fr, fi);
#endif
    GpuReal smallPhaseReal = 0.0, smallPhaseImag = 0.0;
    usedSmallPhase = small_phase_polygon_factor_gpu<UnitWave>(
        b, nv, A, B, waveIndex, smallPhaseReal, smallPhaseImag);
    if (usedSmallPhase)
    {
        GpuReal sign = legacySign ? 1.0 : -1.0;
        const GpuReal areaR = sign * invComplWaveR * b.beam_area;
        const GpuReal areaI = sign * invComplWaveI * b.beam_area;
        cmul(areaR, areaI, smallPhaseReal, smallPhaseImag, fr, fi);
        return true;
    }

    GpuReal vc[MaxVertices], vs[MaxVertices];
#ifdef MBS_GPU_LOCAL_PHASE_EDGES
    unsigned int preciseVertices = 0;
#else
    bool precisePhase = false;
#endif
#if defined(MBS_GPU_PHASE_REDUCED) || defined(MBS_GPU_PHASE_DS)
    if (!NativePhase)
    {
        // Edge quotients subtract endpoint phasors. For a short phase step,
        // their cancellation can amplify an extra FP32 argument rounding.
        // Keep both endpoints of each short edge in extended phase precision.
        // Shared vertices use the same phasor on all incident edges.
        // The small-phase moment branch above needs no endpoint phasors.
        const bool useX = absB > absA;
        const int edges = useX ? b.nEdgeX : b.nEdgeY;
        for (int i = 0; i < edges; ++i)
        {
            const int e = useX ? b.edge_valid_x[i] : b.edge_valid_y[i];
            const int en = (e + 1 < nv) ? e + 1 : 0;
            const GpuReal gradient = useX ? A + b.slope_yx[e]*B : B + b.slope_xy[e]*A;
            const GpuReal length = useX ? b.x[en]-b.x[e] : b.y[en]-b.y[e];
            const GpuReal step = gradient * length * (UnitWave ? (GpuReal)1 : waveIndex);
#ifdef MBS_GPU_LOCAL_PHASE_EDGES
            if (fabs(step) < (GpuReal)0.125)
                preciseVertices |= (1u << e) | (1u << en);
#else
            if (fabs(step) < (GpuReal)0.125) { precisePhase = true; break; }
#endif
        }
    }
#endif
    if (NativePhase)
    {
        const GpuReal qx = UnitWave ? A : waveIndex * A;
        const GpuReal qy = UnitWave ? B : waveIndex * B;
        for (int v = 0; v < nv; ++v)
            gpu_sincos(qx * b.x[v] + qy * b.y[v]
                       + (GpuReal)commonPhase, &vs[v], &vc[v]);
    }
    else
    {
        const GpuVertexPhaseReal qx = UnitWave ? (GpuVertexPhaseReal)A
            : (GpuVertexPhaseReal)waveIndex * (GpuVertexPhaseReal)A;
        const GpuVertexPhaseReal qy = UnitWave ? (GpuVertexPhaseReal)B
            : (GpuVertexPhaseReal)waveIndex * (GpuVertexPhaseReal)B;
        for (int v = 0; v < nv; ++v)
        {
            const GpuVertexPhaseReal x = (GpuVertexPhaseReal)b.x[v];
            const GpuVertexPhaseReal y = (GpuVertexPhaseReal)b.y[v];
            gpu_sincos_phase(qx * x + qy * y + commonPhase,
#ifdef MBS_GPU_LOCAL_PHASE_EDGES
                             &vs[v], &vc[v], (preciseVertices & (1u << v)) != 0);
#else
                             &vs[v], &vc[v], precisePhase);
#endif
        }
    }

    GpuReal sr = 0.0, si = 0.0;
    if (absB > absA)
    {
        const int nEdge = b.nEdgeX;
        for (int ii = 0; ii < nEdge; ++ii)
        {
            const int e = b.edge_valid_x[ii];
            int en = (e + 1 < nv) ? e + 1 : 0;
            GpuReal Ci = A + b.slope_yx[e] * B;
            GpuReal absCi = fabs(Ci);
            GpuReal inv = (absCi > eps1) ? (1.0 / Ci) : 0.0;
            sr += (vc[en] - vc[e]) * inv;
            si += (vs[en] - vs[e]) * inv;
            if (singularCorrection && absCi <= eps1)
            {
                add_stable_edge_quotient_gpu<UnitWave>(
                    vc[e], vs[e], b.x[en]-b.x[e], Ci, waveIndex, sr, si);
            }
        }
        sr /= B; si /= B;
    }
    else
    {
        const int nEdge = b.nEdgeY;
        for (int ii = 0; ii < nEdge; ++ii)
        {
            const int e = b.edge_valid_y[ii];
            int en = (e + 1 < nv) ? e + 1 : 0;
            GpuReal Ei = A * b.slope_xy[e] + B;
            GpuReal absEi = fabs(Ei);
            GpuReal inv = (absEi > eps1) ? (1.0 / Ei) : 0.0;
            sr += (vc[en] - vc[e]) * inv;
            si += (vs[en] - vs[e]) * inv;
            if (singularCorrection && absEi <= eps1)
            {
                add_stable_edge_quotient_gpu<UnitWave>(
                    vc[e], vs[e], b.y[en]-b.y[e], Ei, waveIndex, sr, si);
            }
        }
        GpuReal inv_nA = -1.0 / A;
        sr *= inv_nA; si *= inv_nA;
    }
    cmul(complWaveR, complWaveI, sr, si, fr, fi);
    return true;
}

template <typename BeamT, int MaxVertices, bool UnitWave = false,
          int FixedVertices = 0, bool BoundedPhase = false>
__device__ inline bool compute_beam_jones_context_limited_gpu(const BeamT &b,
                                                              GpuReal cp,
                                                              GpuReal sp,
                                                              GpuReal sin_t,
                                                              GpuReal cos_t,
                                                              GpuReal dx,
                                                              GpuReal dy,
                                                              GpuReal dz,
                                                              GpuReal vfx,
                                                              GpuReal vfy,
                                                              GpuReal vfz,
                                                              GpuReal vtx,
                                                              GpuReal vty,
                                                              GpuReal vtz,
                                                              GpuReal waveIndex,
                                                              GpuReal wi2,
                                                              GpuReal eps1,
                                                              GpuReal eps2,
                                                              GpuReal complWaveR,
                                                              GpuReal complWaveI,
                                                              GpuReal invComplWaveR,
                                                              GpuReal invComplWaveI,
                                                              int legacySign,
                                                              int singularCorrection,
                                                              GpuReal &d00r, GpuReal &d00i,
                                                              GpuReal &d01r, GpuReal &d01i,
                                                              GpuReal &d10r, GpuReal &d10i,
                                                              GpuReal &d11r, GpuReal &d11i)
{
    const int nv = FixedVertices > 0 ? FixedVertices : b.nVertices;
    if (nv <= 0) return false;

    GpuReal neg_cp = -cp, neg_sp = -sp;
    GpuReal a_sin = neg_cp * b.horAx + neg_sp * b.horAy;
    GpuReal a_cos = b.horAz;
    GpuReal a0 = b.bdx;
    GpuReal b_sin = neg_cp * b.verAx + neg_sp * b.verAy;
    GpuReal b_cos = b.verAz;
    GpuReal b0 = b.bdy;

    GpuReal A = sin_t * a_sin + cos_t * a_cos + a0;
    GpuReal B = sin_t * b_sin + cos_t * b_cos + b0;
    GpuReal absA = fabs(A);
    GpuReal absB = fabs(B);

    // The polygon integral is linear in every vertex phasor.  Folding the
    // beam-centre phase into those phasors removes one FP64 sincos per
    // internal beam in the normal branch.  The small-phase moment branch has
    // no vertex phasors, so it applies the common phase below as before.
    DsReal commonPhase = 0.0;
#ifdef MBS_GPU_DS_FUSED_PHASE
    if (UnitWave)
    {
        // -(sin_t*(cp*cenx + sp*ceny) - cos_t*cenz) from exact FMA products;
        // the same value as the general two-word expression below.
        const DsReal sinPart = MbsDS::mul_float(
            MbsDS::dot2(cp, b.cenx, sp, b.ceny), sin_t);
        const float cosPart = MbsDS::mul_rn(cos_t, b.cenz);
        const float cosRemainder = MbsDS::fma_rn(cos_t, b.cenz, -cosPart);
        DsReal sum = MbsDS::two_sum(cosPart, -sinPart.hi);
        sum.lo = MbsDS::add_rn(sum.lo, MbsDS::add_rn(cosRemainder, -sinPart.lo));
        commonPhase = MbsDS::normalize(sum);
    }
    else
#endif
    {
        const DsReal dpSin = (DsReal)cp * (DsReal)b.cenx
                           + (DsReal)sp * (DsReal)b.ceny;
        const DsReal dpCos = -(DsReal)b.cenz;
        const DsReal phaseWave = UnitWave ? 1.0 : (DsReal)waveIndex;
        commonPhase = -phaseWave
                    * ((DsReal)sin_t * dpSin + (DsReal)cos_t * dpCos);
    }

    GpuReal fr, fi;
    bool usedSmallPhase = false;
    bool integralOk = compute_beam_integral_cached_gpu<MaxVertices, UnitWave, false, BoundedPhase>(
        b, nv, waveIndex, wi2, eps1, eps2,
        complWaveR, complWaveI, invComplWaveR, invComplWaveI,
        legacySign, singularCorrection,
        A, B, absA, absB, commonPhase, usedSmallPhase, fr, fi);
    if (!integralOk)
        return false;
    if (isnan(fr)) return false;

    GpuReal cpr = fr, cpi = fi;
    if (usedSmallPhase)
    {
        GpuReal dpr, dpi;
        gpu_sincos_phase(commonPhase, &dpi, &dpr);
        cmul(fr, fi, dpr, dpi, cpr, cpi);
    }

    GpuReal r00, r01, r10, r11;
    rotate_jones_precomputed_gpu(
        b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz,
        b.pnxDTx, b.pnxDTy, b.pnxDTz,
        b.pnxDPx, b.pnxDPy, b.pnxDPz,
        vfx, vfy, vfz, vtx, vty, vtz,
        r00, r01, r10, r11);

    // R is real, so c*(R*J) needs fewer products and shorter-lived
    // temporaries than (c*R)*J while representing the same Jones transform.
    {
        const GpuReal ur = r00 * b.jp00r + r01 * b.jp10r;
        const GpuReal ui = r00 * b.jp00i + r01 * b.jp10i;
        d00r = cpr * ur - cpi * ui;
        d00i = cpr * ui + cpi * ur;
    }
    {
        const GpuReal ur = r00 * b.jp01r + r01 * b.jp11r;
        const GpuReal ui = r00 * b.jp01i + r01 * b.jp11i;
        d01r = cpr * ur - cpi * ui;
        d01i = cpr * ui + cpi * ur;
    }
    {
        const GpuReal ur = r10 * b.jp00r + r11 * b.jp10r;
        const GpuReal ui = r10 * b.jp00i + r11 * b.jp10i;
        d10r = cpr * ur - cpi * ui;
        d10i = cpr * ui + cpi * ur;
    }
    {
        const GpuReal ur = r10 * b.jp01r + r11 * b.jp11r;
        const GpuReal ui = r10 * b.jp01i + r11 * b.jp11i;
        d11r = cpr * ur - cpi * ui;
        d11i = cpr * ui + cpi * ur;
    }
    return true;
}

template <bool UnitWave = false>
__device__ inline bool compute_beam_jones_context_gpu(const GpuBeam &b,
                                                      GpuReal cp,
                                                      GpuReal sp,
                                                      GpuReal sin_t,
                                                      GpuReal cos_t,
                                                      GpuReal dx,
                                                      GpuReal dy,
                                                      GpuReal dz,
                                                      GpuReal vfx,
                                                      GpuReal vfy,
                                                      GpuReal vfz,
                                                      GpuReal vtx,
                                                      GpuReal vty,
                                                      GpuReal vtz,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      int singularCorrection,
                                                      GpuReal &d00r, GpuReal &d00i,
                                                      GpuReal &d01r, GpuReal &d01i,
                                                      GpuReal &d10r, GpuReal &d10i,
                                                      GpuReal &d11r, GpuReal &d11i)
{
    return compute_beam_jones_context_limited_gpu<GpuBeam, 32, UnitWave>(
        b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
        vtx, vty, vtz,
        waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
        invComplWaveR, invComplWaveI, legacySign, singularCorrection,
        d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i);
}

__device__ inline void phase_raw_jones_scaled(const GpuBeam &b,
                                              double waveIndex,
                                              GpuReal scale,
                                              const double *__restrict__ absPaths,
                                              GpuReal cAbs,
                                              GpuReal &jp00r, GpuReal &jp00i,
                                              GpuReal &jp01r, GpuReal &jp01i,
                                              GpuReal &jp10r, GpuReal &jp10i,
                                              GpuReal &jp11r, GpuReal &jp11i)
{
    double sn, cs;
    // Resident preparation supplies the original double wave number. Rounding
    // it to float before multiplication adds a phase error that grows with D.
    sincos(waveIndex * b.phasePath * (double)scale, &sn, &cs);
    const double sign = b.phaseSign;
    double absorption = 1.0;
    if (absPaths && b.absCount > 0)
    {
        double sum = 0.0;
        for (int i = 0; i < b.absCount; ++i)
        {
            const double path = absPaths[b.absOffset + i];
            sum += (path > DBL_EPSILON)
                ? exp((double)cAbs * path * (double)scale)
                : 1.0;
        }
        absorption = sum / (double)b.absCount;
    }
    jp00r = (GpuReal)(sign * absorption * (b.raw00r * cs - b.raw00i * sn));
    jp00i = (GpuReal)(sign * absorption * (b.raw00r * sn + b.raw00i * cs));
    jp01r = (GpuReal)(sign * absorption * (b.raw01r * cs - b.raw01i * sn));
    jp01i = (GpuReal)(sign * absorption * (b.raw01r * sn + b.raw01i * cs));
    jp10r = (GpuReal)(sign * absorption * (b.raw10r * cs - b.raw10i * sn));
    jp10i = (GpuReal)(sign * absorption * (b.raw10r * sn + b.raw10i * cs));
    jp11r = (GpuReal)(sign * absorption * (b.raw11r * cs - b.raw11i * sn));
    jp11i = (GpuReal)(sign * absorption * (b.raw11r * sn + b.raw11i * cs));
}

__global__ void prepare_multik_jones_kernel(
    const GpuBeam *__restrict__ beams, size_t nBeams,
    const GpuReal *__restrict__ scales, int nSizes,
    GpuReal waveIndex, const double *__restrict__ absPaths, GpuReal cAbs,
    GpuPhasedJones *__restrict__ output)
{
    const size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= nBeams * (size_t)nSizes) return;
    const size_t sizeIdx = idx / nBeams;
    const size_t beamIdx = idx - sizeIdx * nBeams;
    GpuPhasedJones &j = output[idx];
    phase_raw_jones_scaled(beams[beamIdx], waveIndex, scales[sizeIdx],
        absPaths, cAbs, j.v[0], j.v[1], j.v[2], j.v[3],
        j.v[4], j.v[5], j.v[6], j.v[7]);
}

template <bool CachedPhase>
__device__ inline bool compute_beam_jones_context_gpu_multik(
                                                      const GpuBeam &b,
                                                      const GpuPhasedJones *phasedJones,
                                                      GpuReal cp,
                                                      GpuReal sp,
                                                      GpuReal sin_t,
                                                      GpuReal cos_t,
                                                      GpuReal dx,
                                                      GpuReal dy,
                                                      GpuReal dz,
                                                      GpuReal vfx,
                                                      GpuReal vfy,
                                                      GpuReal vfz,
                                                      GpuReal vtx,
                                                      GpuReal vty,
                                                      GpuReal vtz,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal scale,
                                                      const double *__restrict__ absPaths,
                                                      GpuReal cAbs,
                                                      GpuReal &d00r, GpuReal &d00i,
                                                      GpuReal &d01r, GpuReal &d01i,
                                                      GpuReal &d10r, GpuReal &d10i,
                                                      GpuReal &d11r, GpuReal &d11i)
{
    int nv = b.nVertices;
    if (nv <= 0) return false;

    GpuReal neg_cp = -cp, neg_sp = -sp;
    GpuReal a_sin = neg_cp * b.horAx + neg_sp * b.horAy;
    GpuReal a_cos = b.horAz;
    GpuReal a0 = b.bdx;
    GpuReal b_sin = neg_cp * b.verAx + neg_sp * b.verAy;
    GpuReal b_cos = b.verAz;
    GpuReal b0 = b.bdy;

    GpuReal A = sin_t * a_sin + cos_t * a_cos + a0;
    GpuReal B = sin_t * b_sin + cos_t * b_cos + b0;
    GpuReal absA = fabs(A);
    GpuReal absB = fabs(B);
    const GpuReal scale2 = scale * scale;
    const GpuReal waveIndexEff = waveIndex * scale;
    const GpuReal wi2Eff = wi2 * scale2;

    DsReal commonPhase = 0.0;
    {
        const DsReal dpSin = (DsReal)cp * (DsReal)b.cenx
                           + (DsReal)sp * (DsReal)b.ceny;
        const DsReal dpCos = -(DsReal)b.cenz;
        commonPhase = -(DsReal)waveIndexEff
                    * ((DsReal)sin_t * dpSin + (DsReal)cos_t * dpCos);
    }

    GpuReal fr, fi;
    bool usedSmallPhase = false;
    bool integralOk = compute_beam_integral_cached_gpu<32>(
        b, nv, waveIndexEff, wi2Eff, eps1, eps2,
        complWaveR, complWaveI, invComplWaveR, invComplWaveI,
        legacySign, 1,
        A, B, absA, absB, commonPhase, usedSmallPhase, fr, fi);
    if (!integralOk)
        return false;
    if (usedSmallPhase)
    {
        fr *= scale2;
        fi *= scale2;
    }
    if (isnan(fr)) return false;

    GpuReal cpr = fr, cpi = fi;
    if (usedSmallPhase)
    {
        GpuReal dpr, dpi;
        gpu_sincos_phase(commonPhase, &dpi, &dpr);
        cmul(fr, fi, dpr, dpi, cpr, cpi);
    }

    GpuReal r00, r01, r10, r11;
    rotate_jones_precomputed_gpu(
        b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz,
        b.pnxDTx, b.pnxDTy, b.pnxDTz,
        b.pnxDPx, b.pnxDPy, b.pnxDPz,
        vfx, vfy, vfz, vtx, vty, vtz,
        r00, r01, r10, r11);

    GpuReal sr00r = cpr * r00, sr00i = cpi * r00;
    GpuReal sr01r = cpr * r01, sr01i = cpi * r01;
    GpuReal sr10r = cpr * r10, sr10i = cpi * r10;
    GpuReal sr11r = cpr * r11, sr11i = cpi * r11;

    GpuReal jp00r, jp00i, jp01r, jp01i, jp10r, jp10i, jp11r, jp11i;
    if (CachedPhase)
    {
        jp00r = phasedJones->v[0]; jp00i = phasedJones->v[1];
        jp01r = phasedJones->v[2]; jp01i = phasedJones->v[3];
        jp10r = phasedJones->v[4]; jp10i = phasedJones->v[5];
        jp11r = phasedJones->v[6]; jp11i = phasedJones->v[7];
    }
    else
        phase_raw_jones_scaled(b, waveIndex, scale, absPaths, cAbs,
                           jp00r, jp00i, jp01r, jp01i,
                           jp10r, jp10i, jp11r, jp11i);

    d00r = sr00r * jp00r - sr00i * jp00i + sr01r * jp10r - sr01i * jp10i;
    d00i = sr00r * jp00i + sr00i * jp00r + sr01r * jp10i + sr01i * jp10r;
    d01r = sr00r * jp01r - sr00i * jp01i + sr01r * jp11r - sr01i * jp11i;
    d01i = sr00r * jp01i + sr00i * jp01r + sr01r * jp11i + sr01i * jp11r;
    d10r = sr10r * jp00r - sr10i * jp00i + sr11r * jp10r - sr11i * jp10i;
    d10i = sr10r * jp00i + sr10i * jp00r + sr11r * jp10i + sr11i * jp10r;
    d11r = sr10r * jp01r - sr10i * jp01i + sr11r * jp11r - sr11i * jp11i;
    d11i = sr10r * jp01i + sr10i * jp01r + sr11r * jp11i + sr11i * jp11r;
    return true;
}

template <bool UnitWave = false>
__device__ inline bool compute_beam_jones_context_gpu8_auto(const GpuBeam8 &b,
                                                            GpuReal cp,
                                                            GpuReal sp,
                                                            GpuReal sin_t,
                                                            GpuReal cos_t,
                                                            GpuReal dx,
                                                            GpuReal dy,
                                                            GpuReal dz,
                                                            GpuReal vfx,
                                                            GpuReal vfy,
                                                            GpuReal vfz,
                                                            GpuReal vtx,
                                                            GpuReal vty,
                                                            GpuReal vtz,
                                                            GpuReal waveIndex,
                                                            GpuReal wi2,
                                                            GpuReal eps1,
                                                            GpuReal eps2,
                                                            GpuReal complWaveR,
                                                            GpuReal complWaveI,
                                                            GpuReal invComplWaveR,
                                                            GpuReal invComplWaveI,
                                                            int legacySign,
                                                            int singularCorrection,
                                                            GpuReal &d00r, GpuReal &d00i,
                                                            GpuReal &d01r, GpuReal &d01i,
                                                            GpuReal &d10r, GpuReal &d10i,
                                                            GpuReal &d11r, GpuReal &d11i)
{
    if (b.nVertices <= 4)
    {
        return compute_beam_jones_context_limited_gpu<GpuBeam8, 4, UnitWave>(
            b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
            vtx, vty, vtz,
            waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign, singularCorrection,
            d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i);
    }
    return compute_beam_jones_context_limited_gpu<GpuBeam8, 8, UnitWave>(
        b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
        vtx, vty, vtz,
        waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
        invComplWaveR, invComplWaveI, legacySign, singularCorrection,
        d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i);
}

__device__ inline bool compute_beam_jones_gpu(const GpuBeam &b,
                                              int grid,
                                              int nZen,
                                              const GpuReal *__restrict__ sinTheta,
                                              const GpuReal *__restrict__ cosTheta,
                                              const GpuReal *__restrict__ sinPhi,
                                              const GpuReal *__restrict__ cosPhi,
                                              const GpuReal *__restrict__ vf,
                                              GpuReal waveIndex,
                                              GpuReal wi2,
                                              GpuReal eps1,
                                              GpuReal eps2,
                                              GpuReal complWaveR,
                                              GpuReal complWaveI,
                                              GpuReal invComplWaveR,
                                              GpuReal invComplWaveI,
                                              int legacySign,
                                              int singularCorrection,
                                              GpuReal &d00r, GpuReal &d00i,
                                              GpuReal &d01r, GpuReal &d01i,
                                              GpuReal &d10r, GpuReal &d10i,
                                              GpuReal &d11r, GpuReal &d11i)
{
    int p = grid / (nZen + 1);
    int t = grid - p * (nZen + 1);
    GpuReal cp = cosPhi[p], sp = sinPhi[p];
    GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    GpuReal dx = sin_t * cp;
    GpuReal dy = sin_t * sp;
    GpuReal dz = -cos_t;
    GpuReal vfx = vf[(grid * 3) + 0];
    GpuReal vfy = vf[(grid * 3) + 1];
    GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    return compute_beam_jones_context_gpu(
        b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
        vtx, vty, vtz,
        waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
        invComplWaveR, invComplWaveI, legacySign, singularCorrection,
        d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i);
}

// Native grids use separate sine/cosine tables indexed by p. A packed
// periodic quadrature has a different phi for each cell. Its angles are
// interleaved in the second table and the first pointer is null. The
// branch is uniform over the entire launch, including the warp kernels.
__device__ __forceinline__ void read_grid_phi_gpu(const GpuReal *s, const GpuReal *c,
                                                   int grid, int p, GpuReal &sp, GpuReal &cp)
{
    if (s) { sp=s[p]; cp=c[p]; }
    else { sp=c[2*grid]; cp=c[2*grid+1]; }
}

__device__ inline bool compute_beam_jones_nocache_gpu(const GpuBeam &b,
                                                      int grid,
                                                      int nZen,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal &d00r, GpuReal &d00i,
                                                      GpuReal &d01r, GpuReal &d01i,
                                                      GpuReal &d10r, GpuReal &d10i,
                                                      GpuReal &d11r, GpuReal &d11i)
{
    int nv = b.nVertices;
    if (nv <= 0) return false;

    int p = grid / (nZen + 1);
    int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    GpuReal dx = sin_t * cp;
    GpuReal dy = sin_t * sp;
    GpuReal dz = -cos_t;

    GpuReal neg_cp = -cp, neg_sp = -sp;
    GpuReal a_sin = neg_cp * b.horAx + neg_sp * b.horAy;
    GpuReal a_cos = b.horAz;
    GpuReal a0 = b.bdx;
    GpuReal b_sin = neg_cp * b.verAx + neg_sp * b.verAy;
    GpuReal b_cos = b.verAz;
    GpuReal b0 = b.bdy;

    GpuReal A = sin_t * a_sin + cos_t * a_cos + a0;
    GpuReal B = sin_t * b_sin + cos_t * b_cos + b0;
    GpuReal absA = fabs(A);
    GpuReal absB = fabs(B);

    GpuReal fr, fi;
    GpuReal smallPhaseReal = 0.0, smallPhaseImag = 0.0;
    if (small_phase_polygon_factor_gpu(
            b, nv, A, B, waveIndex, smallPhaseReal, smallPhaseImag))
    {
        GpuReal sign = legacySign ? 1.0 : -1.0;
        const GpuReal areaR = sign * invComplWaveR * b.beam_area;
        const GpuReal areaI = sign * invComplWaveI * b.beam_area;
        cmul(areaR, areaI, smallPhaseReal, smallPhaseImag, fr, fi);
    }
    else
    {
        // MBS_GPU_NO_VERTEX_CACHE is an independent low-storage diagnostic.
        // Integrate each edge at its midpoint:
        // exp(i*q1)-exp(i*q0) = i*(q1-q0)*exp(i*mid)*sinc((q1-q0)/2).
        // The edge slope cancels. In particular there is no subtraction
        // of rounded vertex phasors near grazing incidence. Keep the
        // closed-contour sum in double even with FP32 beam storage.
        const bool alongX=absB>absA;
        const double inv=double(waveIndex)/(alongX ? double(B) : -double(A));
        double sr=0.,si=0.;
        for (int e=0;e<nv;++e)
        {
            const int next=e+1<nv ? e+1 : 0;
            const double x0=b.x[e], y0=b.y[e], x1=b.x[next], y1=b.y[next];
            const double delta=alongX ? x1-x0 : y1-y0;
            if (delta==0.) continue;
            const double half=.5*double(waveIndex)*(A*(x1-x0)+B*(y1-y0));
            const double mid=.5*double(waveIndex)*(A*(x1+x0)+B*(y1+y0));
            const double weight=delta*(half==0. ? 1. : sin(half)/half);
            double s,c;
            sincos(mid,&s,&c);
            sr-=weight*s;
            si+=weight*c;
        }
        cmul(complWaveR,complWaveI,GpuReal(sr*inv),GpuReal(si*inv),fr,fi);
    }
    if (isnan(fr)) return false;

    const double dp=double(waveIndex)*(double(cos_t)*b.cenz
        - double(sin_t)*(double(cp)*b.cenx+double(sp)*b.ceny));
    double s,c;
    sincos(dp,&s,&c);
    const GpuReal dpr=c, dpi=s;

    GpuReal vfx = vf[(grid * 3) + 0];
    GpuReal vfy = vf[(grid * 3) + 1];
    GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal r00, r01, r10, r11;
    rotate_jones_gpu(b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz,
                     b.pnxDTx, b.pnxDTy, b.pnxDTz,
                     b.pnxDPx, b.pnxDPy, b.pnxDPz,
                     vfx, vfy, vfz, dx, dy, dz,
                     r00, r01, r10, r11);

    GpuReal cpr, cpi;
    cmul(fr, fi, dpr, dpi, cpr, cpi);
    GpuReal sr00r = cpr * r00, sr00i = cpi * r00;
    GpuReal sr01r = cpr * r01, sr01i = cpi * r01;
    GpuReal sr10r = cpr * r10, sr10i = cpi * r10;
    GpuReal sr11r = cpr * r11, sr11i = cpi * r11;

    d00r = sr00r * b.jp00r - sr00i * b.jp00i + sr01r * b.jp10r - sr01i * b.jp10i;
    d00i = sr00r * b.jp00i + sr00i * b.jp00r + sr01r * b.jp10i + sr01i * b.jp10r;
    d01r = sr00r * b.jp01r - sr00i * b.jp01i + sr01r * b.jp11r - sr01i * b.jp11i;
    d01i = sr00r * b.jp01i + sr00i * b.jp01r + sr01r * b.jp11i + sr01i * b.jp11r;
    d10r = sr10r * b.jp00r - sr10i * b.jp00i + sr11r * b.jp10r - sr11i * b.jp10i;
    d10i = sr10r * b.jp00i + sr10i * b.jp00r + sr11r * b.jp10i + sr11i * b.jp10r;
    d11r = sr10r * b.jp01r - sr10i * b.jp01i + sr11r * b.jp11r - sr11i * b.jp11i;
    d11i = sr10r * b.jp01i + sr10i * b.jp01r + sr11r * b.jp11i + sr11i * b.jp11r;
    return true;
}

__device__ inline void mueller_accum_from_jones(GpuReal j00r, GpuReal j00i,
                                                GpuReal j01r, GpuReal j01i,
                                                GpuReal j10r, GpuReal j10i,
                                                GpuReal j11r, GpuReal j11i,
                                                GpuReal weight,
                                                GpuReal *__restrict__ out)
{
    GpuReal a11 = j00r*j00r + j00i*j00i;
    GpuReal a12 = j01r*j01r + j01i*j01i;
    GpuReal a21 = j10r*j10r + j10i*j10i;
    GpuReal a22 = j11r*j11r + j11i*j11i;

    const GpuReal half = (GpuReal)0.5;
    GpuReal A1 = a11 + a21, A2 = a12 + a22;
    gpu_atomic_add(&out[0], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[1], ((A1 - A2) * half) * weight);
    A1 = a11 - a21; A2 = a12 - a22;
    gpu_atomic_add(&out[4], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[5], ((A1 - A2) * half) * weight);

    GpuReal c1r = j00r*j01r + j00i*j01i;
    GpuReal c1i = j00i*j01r - j00r*j01i;
    GpuReal c2r = j11r*j10r + j11i*j10i;
    GpuReal c2i = j11i*j10r - j11r*j10i;
    gpu_atomic_add(&out[2], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[3], ( c2i - c1i) * weight);
    gpu_atomic_add(&out[6], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[7], (-c1i - c2i) * weight);

    c1r = j00r*j10r + j00i*j10i;
    c1i = j00i*j10r - j00r*j10i;
    c2r = j11r*j01r + j11i*j01i;
    c2i = j11i*j01r - j11r*j01i;
    gpu_atomic_add(&out[8], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[9], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[12], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[13], ( c2i + c1i) * weight);

    c1r = j00r*j11r + j00i*j11i;
    c1i = j00i*j11r - j00r*j11i;
    c2r = j01r*j10r + j01i*j10i;
    c2i = j01i*j10r - j01r*j10i;
    gpu_atomic_add(&out[10], ( c1r + c2r) * weight);
    gpu_atomic_add(&out[11], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[14], (-c1i - c2i) * weight);
    gpu_atomic_add(&out[15], ( c1r - c2r) * weight);
}

template <bool Atomic>
__device__ inline void mueller_write_from_jones_warp(
                                                GpuReal j00r, GpuReal j00i,
                                                GpuReal j01r, GpuReal j01i,
                                                GpuReal j10r, GpuReal j10i,
                                                GpuReal j11r, GpuReal j11i,
                                                GpuReal weight,
                                                GpuReal *__restrict__ out,
                                                int lane, unsigned mask)
{
    j00r = __shfl_sync(mask, j00r, 0);
    j00i = __shfl_sync(mask, j00i, 0);
    j01r = __shfl_sync(mask, j01r, 0);
    j01i = __shfl_sync(mask, j01i, 0);
    j10r = __shfl_sync(mask, j10r, 0);
    j10i = __shfl_sync(mask, j10i, 0);
    j11r = __shfl_sync(mask, j11r, 0);
    j11i = __shfl_sync(mask, j11i, 0);
    weight = __shfl_sync(mask, weight, 0);
    if (lane >= 16)
        return;

    const int k = lane & 3;
    GpuReal value;
    int outIndex;
    if (lane < 4)
    {
        const GpuReal a11 = j00r*j00r + j00i*j00i;
        const GpuReal a12 = j01r*j01r + j01i*j01i;
        const GpuReal a21 = j10r*j10r + j10i*j10i;
        const GpuReal a22 = j11r*j11r + j11i*j11i;
        const GpuReal A1 = (k < 2) ? a11 + a21 : a11 - a21;
        const GpuReal A2 = (k < 2) ? a12 + a22 : a12 - a22;
        value = ((k & 1) ? A1 - A2 : A1 + A2) * (GpuReal)0.5;
        outIndex = k + ((k >= 2) ? 2 : 0);
    }
    else if (lane < 8)
    {
        const GpuReal c1r = j00r*j01r + j00i*j01i;
        const GpuReal c1i = j00i*j01r - j00r*j01i;
        const GpuReal c2r = j11r*j10r + j11i*j10i;
        const GpuReal c2i = j11i*j10r - j11r*j10i;
        value = (k == 0) ? -c1r - c2r
              : (k == 1) ?  c2i - c1i
              : (k == 2) ?  c2r - c1r
                         : -c1i - c2i;
        outIndex = k + 2 + ((k >= 2) ? 2 : 0);
    }
    else if (lane < 12)
    {
        const GpuReal c1r = j00r*j10r + j00i*j10i;
        const GpuReal c1i = j00i*j10r - j00r*j10i;
        const GpuReal c2r = j11r*j01r + j11i*j01i;
        const GpuReal c2i = j11i*j01r - j11r*j01i;
        value = (k == 0) ? -c1r - c2r
              : (k == 1) ?  c2r - c1r
              : (k == 2) ?  c1i - c2i
                         :  c2i + c1i;
        outIndex = k + 8 + ((k >= 2) ? 2 : 0);
    }
    else
    {
        const GpuReal c1r = j00r*j11r + j00i*j11i;
        const GpuReal c1i = j00i*j11r - j00r*j11i;
        const GpuReal c2r = j01r*j10r + j01i*j10i;
        const GpuReal c2i = j01i*j10r - j01r*j10i;
        value = (k == 0) ?  c1r + c2r
              : (k == 1) ?  c1i - c2i
              : (k == 2) ? -c1i - c2i
                         :  c1r - c2r;
        outIndex = k + 10 + ((k >= 2) ? 2 : 0);
    }
    if (Atomic)
        gpu_atomic_add(&out[outIndex], value * weight);
    else
        out[outIndex] = value * weight;
}

__device__ inline void mueller_store_from_jones(GpuReal j00r, GpuReal j00i,
                                                GpuReal j01r, GpuReal j01i,
                                                GpuReal j10r, GpuReal j10i,
                                                GpuReal j11r, GpuReal j11i,
                                                GpuReal weight,
                                                GpuReal *__restrict__ out)
{
    GpuReal a11 = j00r*j00r + j00i*j00i;
    GpuReal a12 = j01r*j01r + j01i*j01i;
    GpuReal a21 = j10r*j10r + j10i*j10i;
    GpuReal a22 = j11r*j11r + j11i*j11i;

    const GpuReal half = (GpuReal)0.5;
    GpuReal A1 = a11 + a21, A2 = a12 + a22;
    out[0] = ((A1 + A2) * half) * weight;
    out[1] = ((A1 - A2) * half) * weight;
    A1 = a11 - a21; A2 = a12 - a22;
    out[4] = ((A1 + A2) * half) * weight;
    out[5] = ((A1 - A2) * half) * weight;

    GpuReal c1r = j00r*j01r + j00i*j01i;
    GpuReal c1i = j00i*j01r - j00r*j01i;
    GpuReal c2r = j11r*j10r + j11i*j10i;
    GpuReal c2i = j11i*j10r - j11r*j10i;
    out[2] = (-c1r - c2r) * weight;
    out[3] = ( c2i - c1i) * weight;
    out[6] = ( c2r - c1r) * weight;
    out[7] = (-c1i - c2i) * weight;

    c1r = j00r*j10r + j00i*j10i;
    c1i = j00i*j10r - j00r*j10i;
    c2r = j11r*j01r + j11i*j01i;
    c2i = j11i*j01r - j11r*j01i;
    out[8] = (-c1r - c2r) * weight;
    out[9] = ( c2r - c1r) * weight;
    out[12] = ( c1i - c2i) * weight;
    out[13] = ( c2i + c1i) * weight;

    c1r = j00r*j11r + j00i*j11i;
    c1i = j00i*j11r - j00r*j11i;
    c2r = j01r*j10r + j01i*j10i;
    c2i = j01i*j10r - j01r*j10i;
    out[10] = ( c1r + c2r) * weight;
    out[11] = ( c1i - c2i) * weight;
    out[14] = (-c1i - c2i) * weight;
    out[15] = ( c1r - c2r) * weight;
}

__device__ inline void mueller_add_from_jones(GpuReal j00r, GpuReal j00i,
                                              GpuReal j01r, GpuReal j01i,
                                              GpuReal j10r, GpuReal j10i,
                                              GpuReal j11r, GpuReal j11i,
                                              GpuReal weight,
                                              GpuReal *out)
{
    GpuReal beamMueller[16];
    mueller_store_from_jones(j00r, j00i, j01r, j01i,
                             j10r, j10i, j11r, j11i,
                             weight, beamMueller);
#pragma unroll
    for (int k = 0; k < 16; ++k)
        out[k] += beamMueller[k];
}

__global__ void diffraction_kernel(const GpuBeam *__restrict__ beams, int nBeams,
                                   const GpuReal *__restrict__ sinTheta,
                                   const GpuReal *__restrict__ cosTheta,
                                   const GpuReal *__restrict__ sinPhi,
                                   const GpuReal *__restrict__ cosPhi,
                                   const GpuReal *__restrict__ vf,
                                   int nAz, int nZen,
                                   GpuReal waveIndex,
                                   GpuReal wi2,
                                   GpuReal eps1,
                                   GpuReal eps2,
                                   GpuReal complWaveR,
                                   GpuReal complWaveI,
                                   GpuReal invComplWaveR,
                                   GpuReal invComplWaveI,
                                   int legacySign,
                                   GpuReal *__restrict__ jFull,
                                   GpuReal *__restrict__ jNoShadow)
{
    int gridCount = nAz * (nZen + 1);
    long long total = (long long)nBeams * gridCount;
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    int grid = (int)(idx % gridCount);
    int beamIdx = (int)(idx / gridCount);
    int p = grid / (nZen + 1);
    int t = grid - p * (nZen + 1);
    const GpuBeam &b = beams[beamIdx];
    int nv = b.nVertices;
    if (nv <= 0) return;

    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    GpuReal dx = sin_t * cp;
    GpuReal dy = sin_t * sp;
    GpuReal dz = -cos_t;

    GpuReal neg_cp = -cp, neg_sp = -sp;
    GpuReal a_sin = neg_cp * b.horAx + neg_sp * b.horAy;
    GpuReal a_cos = b.horAz;
    GpuReal a0 = b.bdx;
    GpuReal b_sin = neg_cp * b.verAx + neg_sp * b.verAy;
    GpuReal b_cos = b.verAz;
    GpuReal b0 = b.bdy;

    GpuReal A = sin_t * a_sin + cos_t * a_cos + a0;
    GpuReal B = sin_t * b_sin + cos_t * b_cos + b0;
    GpuReal absA = fabs(A);
    GpuReal absB = fabs(B);

    GpuReal fr, fi;
    GpuReal smallPhaseReal = 0.0, smallPhaseImag = 0.0;
    if (small_phase_polygon_factor_gpu(
            b, nv, A, B, waveIndex, smallPhaseReal, smallPhaseImag))
    {
        GpuReal sign = legacySign ? 1.0 : -1.0;
        const GpuReal areaR = sign * invComplWaveR * b.beam_area;
        const GpuReal areaI = sign * invComplWaveI * b.beam_area;
        cmul(areaR, areaI, smallPhaseReal, smallPhaseImag, fr, fi);
    }
    else
    {
        GpuReal vc[32], vs[32];
        for (int v = 0; v < nv; ++v)
        {
            const GpuVertexPhaseReal x = (GpuVertexPhaseReal)b.x[v];
            const GpuVertexPhaseReal y = (GpuVertexPhaseReal)b.y[v];
            const GpuVertexPhaseReal psin = (GpuVertexPhaseReal)waveIndex
                * ((GpuVertexPhaseReal)a_sin * x
                    + (GpuVertexPhaseReal)b_sin * y);
            const GpuVertexPhaseReal pcos = (GpuVertexPhaseReal)waveIndex
                * ((GpuVertexPhaseReal)a_cos * x
                    + (GpuVertexPhaseReal)b_cos * y);
            const GpuVertexPhaseReal p0 = (GpuVertexPhaseReal)waveIndex
                * ((GpuVertexPhaseReal)a0 * x
                    + (GpuVertexPhaseReal)b0 * y);
            gpu_sincos_phase((GpuVertexPhaseReal)sin_t * psin
                + (GpuVertexPhaseReal)cos_t * pcos + p0, &vs[v], &vc[v]);
        }

        GpuReal sr = 0.0, si = 0.0;
        if (absB > absA)
        {
            const int nEdge = b.nEdgeX;
            for (int ii = 0; ii < nEdge; ++ii)
            {
                const int e = b.edge_valid_x[ii];
                int en = (e + 1 < nv) ? e + 1 : 0;
                GpuReal Ci = A + b.slope_yx[e] * B;
                GpuReal absCi = fabs(Ci);
                GpuReal inv = (absCi > eps1) ? (1.0 / Ci) : 0.0;
                sr += (vc[en] - vc[e]) * inv;
                si += (vs[en] - vs[e]) * inv;
                if (absCi <= eps1)
                {
                    add_stable_edge_quotient_gpu(
                        vc[e], vs[e], b.x[en]-b.x[e], Ci, waveIndex, sr, si);
                }
            }
            sr /= B; si /= B;
        }
        else
        {
            const int nEdge = b.nEdgeY;
            for (int ii = 0; ii < nEdge; ++ii)
            {
                const int e = b.edge_valid_y[ii];
                int en = (e + 1 < nv) ? e + 1 : 0;
                GpuReal Ei = A * b.slope_xy[e] + B;
                GpuReal absEi = fabs(Ei);
                GpuReal inv = (absEi > eps1) ? (1.0 / Ei) : 0.0;
                sr += (vc[en] - vc[e]) * inv;
                si += (vs[en] - vs[e]) * inv;
                if (absEi <= eps1)
                {
                    add_stable_edge_quotient_gpu(
                        vc[e], vs[e], b.y[en]-b.y[e], Ei, waveIndex, sr, si);
                }
            }
            GpuReal inv_nA = -1.0 / A;
            sr *= inv_nA; si *= inv_nA;
        }
        cmul(complWaveR, complWaveI, sr, si, fr, fi);
    }
    if (isnan(fr)) return;

    GpuReal dpr = 1.0, dpi = 0.0;
    {
        GpuReal dp_sin = cp * b.cenx + sp * b.ceny;
        GpuReal dp_cos = -b.cenz;
        gpu_sincos(-waveIndex * (sin_t * dp_sin + cos_t * dp_cos), &dpi, &dpr);
    }

    GpuReal vfx = vf[(grid * 3) + 0];
    GpuReal vfy = vf[(grid * 3) + 1];
    GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal r00, r01, r10, r11;
    rotate_jones_gpu(b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz,
                     b.pnxDTx, b.pnxDTy, b.pnxDTz,
                     b.pnxDPx, b.pnxDPy, b.pnxDPz,
                     vfx, vfy, vfz, dx, dy, dz,
                     r00, r01, r10, r11);

    GpuReal cpr, cpi;
    cmul(fr, fi, dpr, dpi, cpr, cpi);
    GpuReal sr00r = cpr * r00, sr00i = cpi * r00;
    GpuReal sr01r = cpr * r01, sr01i = cpi * r01;
    GpuReal sr10r = cpr * r10, sr10i = cpi * r10;
    GpuReal sr11r = cpr * r11, sr11i = cpi * r11;

    GpuReal d00r = sr00r * b.jp00r - sr00i * b.jp00i + sr01r * b.jp10r - sr01i * b.jp10i;
    GpuReal d00i = sr00r * b.jp00i + sr00i * b.jp00r + sr01r * b.jp10i + sr01i * b.jp10r;
    GpuReal d01r = sr00r * b.jp01r - sr00i * b.jp01i + sr01r * b.jp11r - sr01i * b.jp11i;
    GpuReal d01i = sr00r * b.jp01i + sr00i * b.jp01r + sr01r * b.jp11i + sr01i * b.jp11r;
    GpuReal d10r = sr10r * b.jp00r - sr10i * b.jp00i + sr11r * b.jp10r - sr11i * b.jp10i;
    GpuReal d10i = sr10r * b.jp00i + sr10i * b.jp00r + sr11r * b.jp10i + sr11i * b.jp10r;
    GpuReal d11r = sr10r * b.jp01r - sr10i * b.jp01i + sr11r * b.jp11r - sr11i * b.jp11i;
    GpuReal d11i = sr10r * b.jp01i + sr10i * b.jp01r + sr11r * b.jp11i + sr11i * b.jp11r;

    int off = (b.orientation * gridCount + grid) * 8;
    gpu_atomic_add(&jFull[off + 0], d00r); gpu_atomic_add(&jFull[off + 1], d00i);
    gpu_atomic_add(&jFull[off + 2], d01r); gpu_atomic_add(&jFull[off + 3], d01i);
    gpu_atomic_add(&jFull[off + 4], d10r); gpu_atomic_add(&jFull[off + 5], d10i);
    gpu_atomic_add(&jFull[off + 6], d11r); gpu_atomic_add(&jFull[off + 7], d11i);
    if (jNoShadow && !b.isExternal)
    {
        gpu_atomic_add(&jNoShadow[off + 0], d00r); gpu_atomic_add(&jNoShadow[off + 1], d00i);
        gpu_atomic_add(&jNoShadow[off + 2], d01r); gpu_atomic_add(&jNoShadow[off + 3], d01i);
        gpu_atomic_add(&jNoShadow[off + 4], d10r); gpu_atomic_add(&jNoShadow[off + 5], d10i);
        gpu_atomic_add(&jNoShadow[off + 6], d11r); gpu_atomic_add(&jNoShadow[off + 7], d11i);
    }
}

__global__ void theta_m11_kernel(const GpuBeam *__restrict__ beams,
                                 int nBeams,
                                 const GpuReal *__restrict__ weights,
                                 const GpuReal *__restrict__ sinTheta,
                                 const GpuReal *__restrict__ cosTheta,
                                 const GpuReal *__restrict__ sinPhi,
                                 const GpuReal *__restrict__ cosPhi,
                                 const GpuReal *__restrict__ vf,
                                 int nAz,
                                 int nTheta,
                                 GpuReal waveIndex,
                                 GpuReal wi2,
                                 GpuReal eps1,
                                 GpuReal eps2,
                                 GpuReal complWaveR,
                                 GpuReal complWaveI,
                                 GpuReal invComplWaveR,
                                 GpuReal invComplWaveI,
                                 int legacySign,
                                 long long startIdx,
                                 GpuReal *__restrict__ m11)
{
    int gridCount = nAz * nTheta;
    long long total = (long long)nBeams * gridCount;
    long long idx = startIdx + (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    int grid = (int)(idx % gridCount);
    int thetaIdx = grid % nTheta;
    int beamIdx = (int)(idx / gridCount);

    GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
    const GpuBeam &b = beams[beamIdx];
    if (!compute_beam_jones_gpu(b, grid, nTheta - 1, sinTheta, cosTheta,
                                sinPhi, cosPhi, vf, waveIndex, wi2,
                                eps1, eps2, complWaveR, complWaveI,
                                invComplWaveR, invComplWaveI, legacySign,
                                0,
                                d00r, d00i, d01r, d01i, d10r, d10i,
                                d11r, d11i))
        return;

    GpuReal value = 0.5 * (d00r*d00r + d00i*d00i
                        + d01r*d01r + d01i*d01i
                        + d10r*d10r + d10i*d10i
                        + d11r*d11r + d11i*d11i)
                 * weights[b.orientation] / (nAz + 1);
    gpu_atomic_add(&m11[thetaIdx], value);
}

__global__ void diffraction_grid_kernel(const GpuBeam *__restrict__ beams,
                                        const int *__restrict__ beamOffsets,
                                        const GpuReal *__restrict__ sinTheta,
                                        const GpuReal *__restrict__ cosTheta,
                                        const GpuReal *__restrict__ sinPhi,
                                        const GpuReal *__restrict__ cosPhi,
                                        const GpuReal *__restrict__ vf,
                                        int nAz, int nZen,
                                        int nOrient,
                                        GpuReal waveIndex,
                                        GpuReal wi2,
                                        GpuReal eps1,
                                        GpuReal eps2,
                                        GpuReal complWaveR,
                                        GpuReal complWaveI,
                                        GpuReal invComplWaveR,
                                        GpuReal invComplWaveI,
                                        int legacySign,
                                        GpuReal *__restrict__ jFull,
                                        GpuReal *__restrict__ jNoShadow)
{
    int gridCount = nAz * (nZen + 1);
    long long total = (long long)nOrient * gridCount;
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    int orient = (int)(idx / gridCount);
    int grid = (int)(idx - (long long)orient * gridCount);
    int begin = beamOffsets[orient];
    int end = beamOffsets[orient + 1];
    int p = grid / (nZen + 1);
    int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    GpuReal dx = sin_t * cp;
    GpuReal dy = sin_t * sp;
    GpuReal dz = -cos_t;
    GpuReal vfx = vf[(grid * 3) + 0];
    GpuReal vfy = vf[(grid * 3) + 1];
    GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;
    GpuReal n00r = 0.0, n00i = 0.0;
    GpuReal n01r = 0.0, n01i = 0.0;
    GpuReal n10r = 0.0, n10i = 0.0;
    GpuReal n11r = 0.0, n11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
        if (!b.isExternal)
        {
            n00r += d00r; n00i += d00i;
            n01r += d01r; n01i += d01i;
            n10r += d10r; n10i += d10i;
            n11r += d11r; n11i += d11i;
        }
    }

    int off = ((orient * gridCount) + grid) * 8;
    jFull[off + 0] = j00r; jFull[off + 1] = j00i;
    jFull[off + 2] = j01r; jFull[off + 3] = j01i;
    jFull[off + 4] = j10r; jFull[off + 5] = j10i;
    jFull[off + 6] = j11r; jFull[off + 7] = j11i;
    if (jNoShadow)
    {
        jNoShadow[off + 0] = n00r; jNoShadow[off + 1] = n00i;
        jNoShadow[off + 2] = n01r; jNoShadow[off + 3] = n01i;
        jNoShadow[off + 4] = n10r; jNoShadow[off + 5] = n10i;
        jNoShadow[off + 6] = n11r; jNoShadow[off + 7] = n11i;
    }
}

__global__ void mueller_batch_kernel(const GpuReal *__restrict__ jFull,
                                     const GpuReal *__restrict__ jNoShadow,
                                     const GpuReal *__restrict__ weights,
                                     int nOrient,
                                     int gridCount,
                                     GpuReal *__restrict__ mFull,
                                     GpuReal *__restrict__ mNoShadow)
{
    long long total = (long long)nOrient * gridCount;
    long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    int orient = (int)(idx / gridCount);
    int grid = (int)(idx - (long long)orient * gridCount);
    const GpuReal half = (GpuReal)0.5;
    GpuReal weight = weights[orient] * (GpuReal)0.25;
    const GpuReal *j = &jFull[idx * 8];
    GpuReal *out = &mFull[grid * 16];

    GpuReal j00r = j[0], j00i = j[1];
    GpuReal j01r = j[2], j01i = j[3];
    GpuReal j10r = j[4], j10i = j[5];
    GpuReal j11r = j[6], j11i = j[7];

    GpuReal a11 = j00r*j00r + j00i*j00i;
    GpuReal a12 = j01r*j01r + j01i*j01i;
    GpuReal a21 = j10r*j10r + j10i*j10i;
    GpuReal a22 = j11r*j11r + j11i*j11i;

    GpuReal A1 = a11 + a21, A2 = a12 + a22;
    gpu_atomic_add(&out[0], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[1], ((A1 - A2) * half) * weight);
    A1 = a11 - a21; A2 = a12 - a22;
    gpu_atomic_add(&out[4], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[5], ((A1 - A2) * half) * weight);

    GpuReal c1r = j00r*j01r + j00i*j01i;
    GpuReal c1i = j00i*j01r - j00r*j01i;
    GpuReal c2r = j11r*j10r + j11i*j10i;
    GpuReal c2i = j11i*j10r - j11r*j10i;
    gpu_atomic_add(&out[2], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[3], ( c2i - c1i) * weight);
    gpu_atomic_add(&out[6], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[7], (-c1i - c2i) * weight);

    c1r = j00r*j10r + j00i*j10i;
    c1i = j00i*j10r - j00r*j10i;
    c2r = j11r*j01r + j11i*j01i;
    c2i = j11i*j01r - j11r*j01i;
    gpu_atomic_add(&out[8], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[9], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[12], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[13], ( c2i + c1i) * weight);

    c1r = j00r*j11r + j00i*j11i;
    c1i = j00i*j11r - j00r*j11i;
    c2r = j01r*j10r + j01i*j10i;
    c2i = j01i*j10r - j01r*j10i;
    gpu_atomic_add(&out[10], ( c1r + c2r) * weight);
    gpu_atomic_add(&out[11], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[14], (-c1i - c2i) * weight);
    gpu_atomic_add(&out[15], ( c1r - c2r) * weight);

    if (!jNoShadow || !mNoShadow)
        return;

    j = &jNoShadow[idx * 8];
    out = &mNoShadow[grid * 16];
    j00r = j[0]; j00i = j[1];
    j01r = j[2]; j01i = j[3];
    j10r = j[4]; j10i = j[5];
    j11r = j[6]; j11i = j[7];

    a11 = j00r*j00r + j00i*j00i;
    a12 = j01r*j01r + j01i*j01i;
    a21 = j10r*j10r + j10i*j10i;
    a22 = j11r*j11r + j11i*j11i;

    A1 = a11 + a21; A2 = a12 + a22;
    gpu_atomic_add(&out[0], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[1], ((A1 - A2) * half) * weight);
    A1 = a11 - a21; A2 = a12 - a22;
    gpu_atomic_add(&out[4], ((A1 + A2) * half) * weight);
    gpu_atomic_add(&out[5], ((A1 - A2) * half) * weight);

    c1r = j00r*j01r + j00i*j01i;
    c1i = j00i*j01r - j00r*j01i;
    c2r = j11r*j10r + j11i*j10i;
    c2i = j11i*j10r - j11r*j10i;
    gpu_atomic_add(&out[2], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[3], ( c2i - c1i) * weight);
    gpu_atomic_add(&out[6], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[7], (-c1i - c2i) * weight);

    c1r = j00r*j10r + j00i*j10i;
    c1i = j00i*j10r - j00r*j10i;
    c2r = j11r*j01r + j11i*j01i;
    c2i = j11i*j01r - j11r*j01i;
    gpu_atomic_add(&out[8], (-c1r - c2r) * weight);
    gpu_atomic_add(&out[9], ( c2r - c1r) * weight);
    gpu_atomic_add(&out[12], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[13], ( c2i + c1i) * weight);

    c1r = j00r*j11r + j00i*j11i;
    c1i = j00i*j11r - j00r*j11i;
    c2r = j01r*j10r + j01i*j10i;
    c2i = j01i*j10r - j01r*j10i;
    gpu_atomic_add(&out[10], ( c1r + c2r) * weight);
    gpu_atomic_add(&out[11], ( c1i - c2i) * weight);
    gpu_atomic_add(&out[14], (-c1i - c2i) * weight);
    gpu_atomic_add(&out[15], ( c1r - c2r) * weight);
}

template <bool WarpBeams = false>
__global__ void diffraction_grid_mueller_kernel(const GpuBeam *__restrict__ beams,
                                                const int *__restrict__ beamOffsets,
                                                const GpuReal *__restrict__ sinTheta,
                                                const GpuReal *__restrict__ cosTheta,
                                                const GpuReal *__restrict__ sinPhi,
                                                const GpuReal *__restrict__ cosPhi,
                                                const GpuReal *__restrict__ vf,
                                                const GpuReal *__restrict__ weights,
                                                int nAz, int nZen,
                                                int nOrient,
                                                GpuReal waveIndex,
                                                GpuReal wi2,
                                                GpuReal eps1,
                                                GpuReal eps2,
                                                GpuReal complWaveR,
                                                GpuReal complWaveI,
                                                GpuReal invComplWaveR,
                                                GpuReal invComplWaveI,
                                                int legacySign,
                                                GpuReal *__restrict__ mFull,
                                                GpuReal *__restrict__ mNoShadow,
                                                const int* residentCounts = nullptr)
{
    const int gridCount = nAz * (nZen + 1);
    const long long total = (long long)nOrient * gridCount;
    const long long thread = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    const long long idx = WarpBeams ? thread / 32 : thread;
    const int lane = WarpBeams ? (threadIdx.x & 31) : 0;
    if (idx >= total) return;

    const int orient = (int)(idx / gridCount);
    const int grid = (int)(idx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = residentCounts ? begin + residentCounts[orient] : beamOffsets[orient + 1];
    const int p = grid / (nZen + 1);
    const int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;
    GpuReal n00r = 0.0, n00i = 0.0;
    GpuReal n01r = 0.0, n01i = 0.0;
    GpuReal n10r = 0.0, n10i = 0.0;
    GpuReal n11r = 0.0, n11i = 0.0;

    for (int bi = begin + lane; bi < end; bi += WarpBeams ? 32 : 1)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
        if (!b.isExternal)
        {
            n00r += d00r; n00i += d00i;
            n01r += d01r; n01i += d01i;
            n10r += d10r; n10i += d10i;
            n11r += d11r; n11i += d11i;
        }
    }

    if (WarpBeams)
    {
        for (int offset = 16; offset > 0; offset >>= 1)
        {
            j00r += __shfl_down_sync(0xffffffffu, j00r, offset);
            j00i += __shfl_down_sync(0xffffffffu, j00i, offset);
            j01r += __shfl_down_sync(0xffffffffu, j01r, offset);
            j01i += __shfl_down_sync(0xffffffffu, j01i, offset);
            j10r += __shfl_down_sync(0xffffffffu, j10r, offset);
            j10i += __shfl_down_sync(0xffffffffu, j10i, offset);
            j11r += __shfl_down_sync(0xffffffffu, j11r, offset);
            j11i += __shfl_down_sync(0xffffffffu, j11i, offset);
            n00r += __shfl_down_sync(0xffffffffu, n00r, offset);
            n00i += __shfl_down_sync(0xffffffffu, n00i, offset);
            n01r += __shfl_down_sync(0xffffffffu, n01r, offset);
            n01i += __shfl_down_sync(0xffffffffu, n01i, offset);
            n10r += __shfl_down_sync(0xffffffffu, n10r, offset);
            n10i += __shfl_down_sync(0xffffffffu, n10i, offset);
            n11r += __shfl_down_sync(0xffffffffu, n11r, offset);
            n11i += __shfl_down_sync(0xffffffffu, n11i, offset);
        }
        if (lane) return;
    }
    const GpuReal weight = weights[orient] * (GpuReal)0.25;
    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weight, &mFull[grid * 16]);
    if (mNoShadow)
        mueller_accum_from_jones(n00r, n00i, n01r, n01i, n10r, n10i, n11r, n11i,
                                 weight, &mNoShadow[grid * 16]);
}

template <bool ComputeNoShadow>
__global__ void diffraction_grid_mueller_incoherent_kernel(
                                                const GpuBeam *__restrict__ beams,
                                                const int *__restrict__ beamOffsets,
                                                const GpuReal *__restrict__ sinTheta,
                                                const GpuReal *__restrict__ cosTheta,
                                                const GpuReal *__restrict__ sinPhi,
                                                const GpuReal *__restrict__ cosPhi,
                                                const GpuReal *__restrict__ vf,
                                                const GpuReal *__restrict__ weights,
                                                int nAz, int nZen,
                                                int nOrient,
                                                GpuReal waveIndex,
                                                GpuReal wi2,
                                                GpuReal eps1,
                                                GpuReal eps2,
                                                GpuReal complWaveR,
                                                GpuReal complWaveI,
                                                GpuReal invComplWaveR,
                                                GpuReal invComplWaveI,
                                                int legacySign,
                                                GpuReal *__restrict__ mFull,
                                                GpuReal *__restrict__ mNoShadow)
{
    const int gridCount = nAz * (nZen + 1);
    const long long total = (long long)nOrient * gridCount;
    const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    const int orient = (int)(idx / gridCount);
    const int grid = (int)(idx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];
    const int p = grid / (nZen + 1);
    const int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    const GpuReal weight = weights[orient] * (GpuReal)0.25;

    GpuReal full[16] = {};
    GpuReal noShadow[16] = {};
    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        // Incoherent PO adds beam intensities, not complex amplitudes.
        mueller_add_from_jones(d00r, d00i, d01r, d01i,
                               d10r, d10i, d11r, d11i,
                               weight, full);
        if (ComputeNoShadow && !b.isExternal)
            mueller_add_from_jones(d00r, d00i, d01r, d01i,
                                   d10r, d10i, d11r, d11i,
                                   weight, noShadow);
    }

#pragma unroll
    for (int k = 0; k < 16; ++k)
    {
        gpu_atomic_add(&mFull[grid * 16 + k], full[k]);
        if (ComputeNoShadow)
            gpu_atomic_add(&mNoShadow[grid * 16 + k], noShadow[k]);
    }
}

template <int MaxVertices>
__global__ void diffraction_grid_mueller_full_kernel(const GpuBeam *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const long long total = (long long)nOrient * gridCount;
    const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    const int orient = (int)(idx / gridCount);
    const int grid = (int)(idx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];
    const int p = grid / (nZen + 1);
    const int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_limited_gpu<GpuBeam, MaxVertices, true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    if (nOrient == 1)
    {
        mueller_store_from_jones(j00r, j00i, j01r, j01i,
                                 j10r, j10i, j11r, j11i,
                                 weights[orient] * (GpuReal)0.25,
                                 &mFull[grid * 16]);
    }
    else
    {
        mueller_accum_from_jones(j00r, j00i, j01r, j01i,
                                 j10r, j10i, j11r, j11i,
                                 weights[orient] * (GpuReal)0.25,
                                 &mFull[grid * 16]);
    }
}

template <bool CachedPhase>
__global__ void diffraction_grid_mueller_multik_kernel(const GpuBeam *__restrict__ beams,
                                                       const GpuPhasedJones *__restrict__ phasedJones,
                                                       size_t nBeams,
                                                       const int *__restrict__ beamOffsets,
                                                       const GpuReal *__restrict__ sinTheta,
                                                       const GpuReal *__restrict__ cosTheta,
                                                       const GpuReal *__restrict__ sinPhi,
                                                       const GpuReal *__restrict__ cosPhi,
                                                       const GpuReal *__restrict__ vf,
                                                       const GpuReal *__restrict__ weights,
                                                       const GpuReal *__restrict__ scales,
                                                       const double *__restrict__ absPaths,
                                                       int nAz, int nZen,
                                                       int nOrient,
                                                       int nSizes,
                                                       GpuReal waveIndex,
                                                       GpuReal wi2,
                                                       GpuReal eps1,
                                                       GpuReal eps2,
                                                       GpuReal complWaveR,
                                                       GpuReal complWaveI,
                                                       GpuReal invComplWaveR,
                                                       GpuReal invComplWaveI,
                                                       int legacySign,
                                                       GpuReal cAbs,
                                                       GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const long long perSize = (long long)nOrient * gridCount;
    const long long total = (long long)nSizes * perSize;
    const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    const int sizeIdx = (int)(idx / perSize);
    const long long localIdx = idx - (long long)sizeIdx * perSize;
    const int orient = (int)(localIdx / gridCount);
    const int grid = (int)(localIdx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];
    const int p = grid / (nZen + 1);
    const int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    const GpuReal scale = scales[sizeIdx];
    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        const GpuBeam &b = beams[bi];
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuPhasedJones *phase = CachedPhase
            ? &phasedJones[(size_t)sizeIdx * nBeams + bi] : nullptr;
        if (!compute_beam_jones_context_gpu_multik<CachedPhase>(
                b, phase, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, scale,
                absPaths, cAbs,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    mueller_accum_from_jones(j00r, j00i, j01r, j01i,
                             j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mFull[((size_t)sizeIdx * gridCount + grid) * 16]);
}

template <bool Grid3D>
__global__ void diffraction_grid_mueller_full8_kernel(const GpuBeam8 *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    int orient;
    int grid;
    int p;
    int t;
    if (Grid3D)
    {
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y * (int)blockDim.y + (int)threadIdx.y;
        t = (int)blockIdx.x * (int)blockDim.x + (int)threadIdx.x;
        if (orient >= nOrient || p >= nAz || t > nZen)
            return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long total = (long long)nOrient * gridCount;
        const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= total)
            return;
        orient = (int)(idx / gridCount);
        grid = (int)(idx - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mFull[grid * 16]);
}

template <typename BeamT, int MaxVertices, int FixedVertices = 0>
__device__ inline void accumulate_compact_beam_jones_gpu(
    const BeamT &b,
    GpuReal cp, GpuReal sp, GpuReal sin_t, GpuReal cos_t,
    GpuReal dx, GpuReal dy, GpuReal dz,
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal vtx, GpuReal vty, GpuReal vtz,
    GpuReal waveIndex, GpuReal wi2, GpuReal eps1, GpuReal eps2,
    GpuReal complWaveR, GpuReal complWaveI,
    GpuReal invComplWaveR, GpuReal invComplWaveI,
    int legacySign,
    GpuReal &j00r, GpuReal &j00i,
    GpuReal &j01r, GpuReal &j01i,
    GpuReal &j10r, GpuReal &j10i,
    GpuReal &j11r, GpuReal &j11i)
{
    GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
    if (!compute_beam_jones_context_limited_gpu<
            BeamT, MaxVertices, true, FixedVertices>(
            b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
            vtx, vty, vtz,
            waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign, 1,
            d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
        return;

    j00r += d00r; j00i += d00i;
    j01r += d01r; j01i += d01i;
    j10r += d10r; j10i += d10i;
    j11r += d11r; j11i += d11i;
}

template <typename BeamT, int MaxVertices, int FixedVertices = 0>
__device__ inline void accumulate_beam_mueller_incoherent_gpu(
    const BeamT &b,
    GpuReal cp, GpuReal sp, GpuReal sin_t, GpuReal cos_t,
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal vtx, GpuReal vty, GpuReal vtz,
    GpuReal waveIndex, GpuReal wi2, GpuReal eps1, GpuReal eps2,
    GpuReal complWaveR, GpuReal complWaveI,
    GpuReal invComplWaveR, GpuReal invComplWaveI,
    int legacySign, GpuReal weight, GpuReal *mueller)
{
    const int nv = FixedVertices > 0 ? FixedVertices : b.nVertices;
    if (nv <= 0)
        return;

    const GpuReal neg_cp = -cp, neg_sp = -sp;
    const GpuReal aSin = neg_cp * b.horAx + neg_sp * b.horAy;
    const GpuReal aCos = b.horAz;
    const GpuReal bSin = neg_cp * b.verAx + neg_sp * b.verAy;
    const GpuReal bCos = b.verAz;
    const GpuReal A = sin_t * aSin + cos_t * aCos + b.bdx;
    const GpuReal B = sin_t * bSin + cos_t * bCos + b.bdy;

    // A common scalar phase is absent here by construction: Mueller(cJ) is
    // |c|^2 Mueller(J), so incoherent beam accumulation needs only the power
    // of the aperture factor.  The remaining local phase is evaluated in the
    // native storage precision, avoiding consumer-GPU FP64 transcendental
    // throughput without changing the coherent path.
    GpuReal fr, fi;
    bool usedSmallPhase = false;
    if (!compute_beam_integral_cached_gpu<MaxVertices, true, true>(
            b, nv, waveIndex, wi2, eps1, eps2,
            complWaveR, complWaveI, invComplWaveR, invComplWaveI,
            legacySign, 1, A, B, fabs(A), fabs(B), 0.0,
            usedSmallPhase, fr, fi) || isnan(fr))
        return;

    GpuReal r00, r01, r10, r11;
    rotate_jones_precomputed_gpu(
        b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz,
        b.pnxDTx, b.pnxDTy, b.pnxDTz,
        b.pnxDPx, b.pnxDPy, b.pnxDPz,
        vfx, vfy, vfz, vtx, vty, vtz,
        r00, r01, r10, r11);

    const GpuReal j00r = r00 * b.jp00r + r01 * b.jp10r;
    const GpuReal j00i = r00 * b.jp00i + r01 * b.jp10i;
    const GpuReal j01r = r00 * b.jp01r + r01 * b.jp11r;
    const GpuReal j01i = r00 * b.jp01i + r01 * b.jp11i;
    const GpuReal j10r = r10 * b.jp00r + r11 * b.jp10r;
    const GpuReal j10i = r10 * b.jp00i + r11 * b.jp10i;
    const GpuReal j11r = r10 * b.jp01r + r11 * b.jp11r;
    const GpuReal j11i = r10 * b.jp01i + r11 * b.jp11i;
    const GpuReal powerWeight = weight * (fr * fr + fi * fi);
    mueller_add_from_jones(j00r, j00i, j01r, j01i,
                           j10r, j10i, j11r, j11i,
                           powerWeight, mueller);
}

template <bool Split4, bool HasGeneric, bool Fixed34>
__global__ void diffraction_grid_mueller_incoherent_compact_kernel(
                                                      const GpuBeam4 *__restrict__ beams4,
                                                      const int *__restrict__ beamOffsets4,
                                                      const int *__restrict__ beamOffsets4Quad,
                                                      const GpuBeam8 *__restrict__ beams8,
                                                      const int *__restrict__ beamOffsets8,
                                                      const GpuBeam *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    int orient;
    int grid;
    int p;
    int t;
    const bool grid3D = blockDim.y > 1;
    if (grid3D)
    {
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y * (int)blockDim.y + (int)threadIdx.y;
        t = (int)blockIdx.x * (int)blockDim.x + (int)threadIdx.x;
        if (orient >= nOrient || p >= nAz || t > nZen)
            return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long total = (long long)nOrient * gridCount;
        const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= total)
            return;
        orient = (int)(idx / gridCount);
        grid = (int)(idx - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }

    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    const GpuReal weight = weights[orient] * (GpuReal)0.25;
    GpuReal mueller[16] = {};

    if (Split4)
    {
        const int begin4 = beamOffsets4[orient];
        const int end4 = beamOffsets4[orient + 1];
        if (Fixed34)
        {
            const int beginQuad = beamOffsets4Quad[orient];
            for (int bi = begin4; bi < beginQuad; ++bi)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4, 3>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
            for (int bi = beginQuad; bi < end4; ++bi)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
        }
        else
        {
            for (int bi = begin4; bi < end4; ++bi)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
        }
    }

    for (int bi = beamOffsets8[orient]; bi < beamOffsets8[orient + 1]; ++bi)
        accumulate_beam_mueller_incoherent_gpu<GpuBeam8, 8>(
            beams8[bi], cp, sp, sin_t, cos_t,
            vfx, vfy, vfz, vtx, vty, vtz,
            waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign, weight, mueller);

    if (HasGeneric)
    {
        for (int bi = beamOffsets[orient]; bi < beamOffsets[orient + 1]; ++bi)
            accumulate_beam_mueller_incoherent_gpu<GpuBeam, 32>(
                beams[bi], cp, sp, sin_t, cos_t,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, weight, mueller);
    }

#pragma unroll
    for (int k = 0; k < 16; ++k)
        gpu_atomic_add(&mFull[grid * 16 + k], mueller[k]);
}

template <bool Split4, bool HasGeneric, bool Fixed34>
__global__ void diffraction_grid_mueller_incoherent_warp_kernel(
                                                      const GpuBeam4 *__restrict__ beams4,
                                                      const int *__restrict__ beamOffsets4,
                                                      const int *__restrict__ beamOffsets4Quad,
                                                      const GpuBeam8 *__restrict__ beams8,
                                                      const int *__restrict__ beamOffsets8,
                                                      const GpuBeam *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int grid3D,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const int lane = (int)threadIdx.x & 31;
    const unsigned mask = 0xffffffffu;
    int orient;
    int grid;
    int p;
    int t;
    if (grid3D)
    {
        const int warpInBlock = (int)threadIdx.x >> 5;
        const int warpsPerBlock = (int)blockDim.x >> 5;
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y;
        t = (int)blockIdx.x * warpsPerBlock + warpInBlock;
        if (orient >= nOrient || p >= nAz || t > nZen)
            return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long warp =
            ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
        const long long total = (long long)nOrient * gridCount;
        if (warp >= total)
            return;
        orient = (int)(warp / gridCount);
        grid = (int)(warp - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }

    GpuReal cp = 0.0, sp = 0.0;
    GpuReal sin_t = 0.0, cos_t = 0.0;
    GpuReal vfx = 0.0, vfy = 0.0, vfz = 0.0;
    GpuReal vtx = 0.0, vty = 0.0, vtz = 0.0;
    if (lane == 0)
    {
        read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
        sin_t = sinTheta[t]; cos_t = cosTheta[t];
        const GpuReal dx = sin_t * cp;
        const GpuReal dy = sin_t * sp;
        const GpuReal dz = -cos_t;
        vfx = vf[(grid * 3) + 0];
        vfy = vf[(grid * 3) + 1];
        vfz = vf[(grid * 3) + 2];
        transverse_basis_orthonormal_gpu(
            vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    }
    cp = __shfl_sync(mask, cp, 0); sp = __shfl_sync(mask, sp, 0);
    sin_t = __shfl_sync(mask, sin_t, 0);
    cos_t = __shfl_sync(mask, cos_t, 0);
    vfx = __shfl_sync(mask, vfx, 0); vfy = __shfl_sync(mask, vfy, 0);
    vfz = __shfl_sync(mask, vfz, 0);
    vtx = __shfl_sync(mask, vtx, 0); vty = __shfl_sync(mask, vty, 0);
    vtz = __shfl_sync(mask, vtz, 0);

    const GpuReal weight = weights[orient] * (GpuReal)0.25;
    GpuReal mueller[16] = {};
    if (Split4)
    {
        const int begin4 = beamOffsets4[orient];
        const int end4 = beamOffsets4[orient + 1];
        if (Fixed34)
        {
            const int beginQuad = beamOffsets4Quad[orient];
            for (int bi = begin4 + lane; bi < beginQuad; bi += 32)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4, 3>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
            for (int bi = beginQuad + lane; bi < end4; bi += 32)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
        }
        else
        {
            for (int bi = begin4 + lane; bi < end4; bi += 32)
                accumulate_beam_mueller_incoherent_gpu<GpuBeam4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign, weight, mueller);
        }
    }

    for (int bi = beamOffsets8[orient] + lane;
         bi < beamOffsets8[orient + 1]; bi += 32)
        accumulate_beam_mueller_incoherent_gpu<GpuBeam8, 8>(
            beams8[bi], cp, sp, sin_t, cos_t,
            vfx, vfy, vfz, vtx, vty, vtz,
            waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign, weight, mueller);

    if (HasGeneric)
    {
        for (int bi = beamOffsets[orient] + lane;
             bi < beamOffsets[orient + 1]; bi += 32)
            accumulate_beam_mueller_incoherent_gpu<GpuBeam, 32>(
                beams[bi], cp, sp, sin_t, cos_t,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, weight, mueller);
    }

#pragma unroll
    for (int k = 0; k < 16; ++k)
        for (int offset = 16; offset > 0; offset >>= 1)
            mueller[k] += __shfl_down_sync(mask, mueller[k], offset);

    if (lane == 0)
    {
#pragma unroll
        for (int k = 0; k < 16; ++k)
            gpu_atomic_add(&mFull[grid * 16 + k], mueller[k]);
    }
}

template <bool Grid3D, bool Fixed34>
__global__ void diffraction_grid_mueller_full48_kernel(
                                                      const GpuBeam4 *__restrict__ beams4,
                                                      const int *__restrict__ beamOffsets4,
                                                      const int *__restrict__ beamOffsets4Quad,
                                                      const GpuBeam8 *__restrict__ beams8,
                                                      const int *__restrict__ beamOffsets8,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    int orient;
    int grid;
    int p;
    int t;
    if (Grid3D)
    {
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y * (int)blockDim.y + (int)threadIdx.y;
        t = (int)blockIdx.x * (int)blockDim.x + (int)threadIdx.x;
        if (orient >= nOrient || p >= nAz || t > nZen)
            return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long total = (long long)nOrient * gridCount;
        const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= total)
            return;
        orient = (int)(idx / gridCount);
        grid = (int)(idx - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    const int begin4 = beamOffsets4[orient];
    const int end4 = beamOffsets4[orient + 1];
    if (Fixed34)
    {
        const int beginQuad = beamOffsets4Quad[orient];
        for (int bi = begin4; bi < beginQuad; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 3>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
        for (int bi = beginQuad; bi < end4; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 4>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    }
    else
    {
        for (int bi = begin4; bi < end4; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    }

    for (int bi = beamOffsets8[orient]; bi < beamOffsets8[orient + 1]; ++bi)
        accumulate_compact_beam_jones_gpu<GpuBeam8, 8>(
            beams8[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
            vfx, vfy, vfz, vtx, vty, vtz,
            waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
            invComplWaveR, invComplWaveI, legacySign,
            j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);

    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mFull[grid * 16]);
}

template <bool Grid3D>
__global__ void diffraction_grid_mueller_full8_warp_kernel(
                                                      const GpuBeam8 *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const int lane = threadIdx.x & 31;
    const unsigned mask = 0xffffffffu;
    int orient, grid, p, t;
    if (Grid3D)
    {
        const int warpInBlock = threadIdx.x >> 5;
        const int warpsPerBlock = blockDim.x >> 5;
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y;
        t = (int)blockIdx.x * warpsPerBlock + warpInBlock;
        if (orient >= nOrient || p >= nAz || t > nZen) return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long warp =
            ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
        const long long total = (long long)nOrient * gridCount;
        if (warp >= total) return;
        orient = (int)(warp / gridCount);
        grid = (int)(warp - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp = 0.0, sp = 0.0;
    GpuReal sin_t = 0.0, cos_t = 0.0;
    GpuReal dx = 0.0, dy = 0.0, dz = 0.0;
    GpuReal vfx = 0.0, vfy = 0.0, vfz = 0.0;
    GpuReal vtx = 0.0, vty = 0.0, vtz = 0.0;
    if (lane == 0)
    {
        read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
        sin_t = sinTheta[t]; cos_t = cosTheta[t];
        dx = sin_t * cp;
        dy = sin_t * sp;
        dz = -cos_t;
        vfx = vf[(grid * 3) + 0];
        vfy = vf[(grid * 3) + 1];
        vfz = vf[(grid * 3) + 2];
        transverse_basis_orthonormal_gpu(
            vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    }
    cp = __shfl_sync(mask, cp, 0); sp = __shfl_sync(mask, sp, 0);
    sin_t = __shfl_sync(mask, sin_t, 0);
    cos_t = __shfl_sync(mask, cos_t, 0);
    dx = __shfl_sync(mask, dx, 0); dy = __shfl_sync(mask, dy, 0);
    dz = __shfl_sync(mask, dz, 0);
    vfx = __shfl_sync(mask, vfx, 0); vfy = __shfl_sync(mask, vfy, 0);
    vfz = __shfl_sync(mask, vfz, 0);
    vtx = __shfl_sync(mask, vtx, 0); vty = __shfl_sync(mask, vty, 0);
    vtz = __shfl_sync(mask, vtz, 0);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = beamOffsets[orient] + lane;
         bi < beamOffsets[orient + 1]; bi += 32)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    for (int offset = 16; offset > 0; offset >>= 1)
    {
        j00r += __shfl_down_sync(mask, j00r, offset);
        j00i += __shfl_down_sync(mask, j00i, offset);
        j01r += __shfl_down_sync(mask, j01r, offset);
        j01i += __shfl_down_sync(mask, j01i, offset);
        j10r += __shfl_down_sync(mask, j10r, offset);
        j10i += __shfl_down_sync(mask, j10i, offset);
        j11r += __shfl_down_sync(mask, j11r, offset);
        j11i += __shfl_down_sync(mask, j11i, offset);
    }
    GpuReal weight = (lane == 0)
        ? weights[orient] * (GpuReal)0.25 : (GpuReal)0.0;
    mueller_write_from_jones_warp<true>(
        j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
        weight, &mFull[grid * 16], lane, mask);
}

template <bool Grid3D>
__global__ void diffraction_grid_mueller_full8_warp_stage_kernel(
                                                      const GpuBeam8 *__restrict__ beams,
                                                      const int *__restrict__ beamOffsets,
                                                      const GpuReal *__restrict__ sinTheta,
                                                      const GpuReal *__restrict__ cosTheta,
                                                      const GpuReal *__restrict__ sinPhi,
                                                      const GpuReal *__restrict__ cosPhi,
                                                      const GpuReal *__restrict__ vf,
                                                      const GpuReal *__restrict__ weights,
                                                      int nAz, int nZen,
                                                      int nOrient,
                                                      GpuReal waveIndex,
                                                      GpuReal wi2,
                                                      GpuReal eps1,
                                                      GpuReal eps2,
                                                      GpuReal complWaveR,
                                                      GpuReal complWaveI,
                                                      GpuReal invComplWaveR,
                                                      GpuReal invComplWaveI,
                                                      int legacySign,
                                                      GpuReal *__restrict__ mOrient)
{
    const int gridCount = nAz * (nZen + 1);
    const int lane = threadIdx.x & 31;
    const unsigned mask = 0xffffffffu;
    int orient, grid, p, t;
    if (Grid3D)
    {
        const int warpInBlock = threadIdx.x >> 5;
        const int warpsPerBlock = blockDim.x >> 5;
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y;
        t = (int)blockIdx.x * warpsPerBlock + warpInBlock;
        if (orient >= nOrient || p >= nAz || t > nZen) return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long warp =
            ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
        const long long total = (long long)nOrient * gridCount;
        if (warp >= total) return;
        orient = (int)(warp / gridCount);
        grid = (int)(warp - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp = 0.0, sp = 0.0;
    GpuReal sin_t = 0.0, cos_t = 0.0;
    GpuReal dx = 0.0, dy = 0.0, dz = 0.0;
    GpuReal vfx = 0.0, vfy = 0.0, vfz = 0.0;
    GpuReal vtx = 0.0, vty = 0.0, vtz = 0.0;
    if (lane == 0)
    {
        read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
        sin_t = sinTheta[t]; cos_t = cosTheta[t];
        dx = sin_t * cp;
        dy = sin_t * sp;
        dz = -cos_t;
        vfx = vf[(grid * 3) + 0];
        vfy = vf[(grid * 3) + 1];
        vfz = vf[(grid * 3) + 2];
        transverse_basis_orthonormal_gpu(
            vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    }
    cp = __shfl_sync(mask, cp, 0); sp = __shfl_sync(mask, sp, 0);
    sin_t = __shfl_sync(mask, sin_t, 0);
    cos_t = __shfl_sync(mask, cos_t, 0);
    dx = __shfl_sync(mask, dx, 0); dy = __shfl_sync(mask, dy, 0);
    dz = __shfl_sync(mask, dz, 0);
    vfx = __shfl_sync(mask, vfx, 0); vfy = __shfl_sync(mask, vfy, 0);
    vfz = __shfl_sync(mask, vfz, 0);
    vtx = __shfl_sync(mask, vtx, 0); vty = __shfl_sync(mask, vty, 0);
    vtz = __shfl_sync(mask, vtz, 0);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = beamOffsets[orient] + lane;
         bi < beamOffsets[orient + 1]; bi += 32)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    for (int offset = 16; offset > 0; offset >>= 1)
    {
        j00r += __shfl_down_sync(mask, j00r, offset);
        j00i += __shfl_down_sync(mask, j00i, offset);
        j01r += __shfl_down_sync(mask, j01r, offset);
        j01i += __shfl_down_sync(mask, j01i, offset);
        j10r += __shfl_down_sync(mask, j10r, offset);
        j10i += __shfl_down_sync(mask, j10i, offset);
        j11r += __shfl_down_sync(mask, j11r, offset);
        j11i += __shfl_down_sync(mask, j11i, offset);
    }
    const long long out = ((long long)orient * gridCount + grid) * 16;
    GpuReal weight = (lane == 0)
        ? weights[orient] * (GpuReal)0.25 : (GpuReal)0.0;
    mueller_write_from_jones_warp<false>(
        j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
        weight, &mOrient[out], lane, mask);
}

// Each segment owns a disjoint contiguous range of each packed beam bucket.
// The second launch adds the complex fields before forming polarization products.
struct PackedBeamRange { int first, end; };

template <bool Segmented>
__device__ inline PackedBeamRange packed_beam_range(int first, int end)
{
    if (!Segmented)
        return {first, end};
    const long long width = end-first;
    return {first+static_cast<int>(width*blockIdx.y/gridDim.y),
            first+static_cast<int>(width*(blockIdx.y+1)/gridDim.y)};
}

template <bool Split4, bool Fixed34, bool Grid3D = false, bool Segmented = false>
__global__ void diffraction_grid_mueller_mixed8_kernel(const GpuBeam4 *__restrict__ beams4,
                                                       const int *__restrict__ beamOffsets4,
                                                       const int *__restrict__ beamOffsets4Quad,
                                                       const GpuBeam8 *__restrict__ beams8,
                                                       const int *__restrict__ beamOffsets8,
                                                       const GpuBeam *__restrict__ beams,
                                                       const int *__restrict__ beamOffsets,
                                                       const GpuReal *__restrict__ sinTheta,
                                                       const GpuReal *__restrict__ cosTheta,
                                                       const GpuReal *__restrict__ sinPhi,
                                                       const GpuReal *__restrict__ cosPhi,
                                                       const GpuReal *__restrict__ vf,
                                                       const GpuReal *__restrict__ weights,
                                                       int nAz, int nZen,
                                                       int nOrient,
                                                       GpuReal waveIndex,
                                                       GpuReal wi2,
                                                       GpuReal eps1,
                                                       GpuReal eps2,
                                                       GpuReal complWaveR,
                                                       GpuReal complWaveI,
                                                       GpuReal invComplWaveR,
                                                       GpuReal invComplWaveI,
                                                       int legacySign,
                                                       GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    int orient, grid, p, t;
    if (Grid3D)
    {
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y * (int)blockDim.y + (int)threadIdx.y;
        t = (int)blockIdx.x * (int)blockDim.x + (int)threadIdx.x;
        if (orient >= nOrient || p >= nAz || t > nZen) return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long total = (long long)nOrient * gridCount;
        const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= total) return;
        orient = (int)(idx / gridCount);
        grid = (int)(idx - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    if (Split4)
    {
        const int begin4 = beamOffsets4[orient];
        const int end4 = beamOffsets4[orient + 1];
        if (Fixed34)
        {
            const int beginQuad = beamOffsets4Quad[orient];
            const auto triangles = packed_beam_range<Segmented>(begin4, beginQuad);
            for (int bi = triangles.first; bi < triangles.end; ++bi)
                accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 3>(
                    beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign,
                    j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
            const auto quads = packed_beam_range<Segmented>(beginQuad, end4);
            for (int bi = quads.first; bi < quads.end; ++bi)
                accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign,
                    j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
        }
        else
        {
            const auto small = packed_beam_range<Segmented>(begin4, end4);
            for (int bi = small.first; bi < small.end; ++bi)
                accumulate_compact_beam_jones_gpu<GpuBeam4, 4>(
                    beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                    vfx, vfy, vfz, vtx, vty, vtz,
                    waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                    invComplWaveR, invComplWaveI, legacySign,
                    j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
        }
    }

    // All direct packets use k-scaled coordinates, including the mixed
    // and paired kernels. Keep the same stable small-phase evaluator even
    // when a single large aperture switches the rest of the batch to mixed.
    const auto octets = packed_beam_range<Segmented>(beamOffsets8[orient], beamOffsets8[orient + 1]);
    for (int bi = octets.first; bi < octets.end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams8[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    const auto large = packed_beam_range<Segmented>(beamOffsets ? beamOffsets[orient] : 0, beamOffsets ? beamOffsets[orient + 1] : 0);
    for (int bi = large.first; bi < large.end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    if (Segmented) {
        const size_t i = (static_cast<size_t>(blockIdx.y)*nOrient+orient)*gridCount+grid;
        GpuReal* part = mFull+8*i;
        part[0]=j00r; part[1]=j00i; part[2]=j01r; part[3]=j01i;
        part[4]=j10r; part[5]=j10i; part[6]=j11r; part[7]=j11i;
        return;
    }
    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mFull[grid * 16]);
}

__global__ void sum_beam_segments_kernel(const GpuReal* partial, const GpuReal* weights,
                                         int directions, int orientations, int segments, GpuReal* matrix)
{
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    const int cells = directions*orientations;
    if (i >= cells) return;
    double field[8] = {};
    for (int segment=0; segment<segments; ++segment) {
        const GpuReal* part = partial+(static_cast<size_t>(segment)*cells+i)*8;
        for (int c=0; c<8; ++c) field[c] += part[c];
    }
    mueller_accum_from_jones(field[0],field[1],field[2],field[3],field[4],field[5],field[6],field[7],
                             weights[i/directions]*(GpuReal)0.25, matrix+16*(i%directions));
}

// Paired-depth shared pass (docs/PAIRED_DEPTH_SHARED_PASS.md).
// Adds the beams of one range of every bucket to the field of one
// (orientation, direction). Beam4: [first4, quad4) triangles and
// [quad4, end4) quads with Fixed34, else [first4, end4) of any size up to 4.
// The per-beam evaluation is the one of the non-paired kernel for the same
// packing: diffraction_grid_mueller_full48_kernel without generic beams,
// diffraction_grid_mueller_mixed8_kernel with them.
template <bool Fixed34, bool HasGeneric>
__device__ inline void accumulate_paired_range_gpu(
    const GpuBeam4 *__restrict__ beams4, int first4, int quad4, int end4,
    const GpuBeam8 *__restrict__ beams8, int first8, int end8,
    const GpuBeam *__restrict__ beams, int firstLarge, int endLarge,
    GpuReal cp, GpuReal sp, GpuReal sin_t, GpuReal cos_t,
    GpuReal dx, GpuReal dy, GpuReal dz,
    GpuReal vfx, GpuReal vfy, GpuReal vfz,
    GpuReal vtx, GpuReal vty, GpuReal vtz,
    GpuReal waveIndex, GpuReal wi2, GpuReal eps1, GpuReal eps2,
    GpuReal complWaveR, GpuReal complWaveI,
    GpuReal invComplWaveR, GpuReal invComplWaveI,
    int legacySign,
    GpuReal &j00r, GpuReal &j00i,
    GpuReal &j01r, GpuReal &j01i,
    GpuReal &j10r, GpuReal &j10i,
    GpuReal &j11r, GpuReal &j11i)
{
    if (Fixed34)
    {
        for (int bi = first4; bi < quad4; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 3>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
        for (int bi = quad4; bi < end4; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4, 4>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    }
    else
    {
        for (int bi = first4; bi < end4; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam4, 4>(
                beams4[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    }

    if (!HasGeneric)
    {
        for (int bi = first8; bi < end8; ++bi)
            accumulate_compact_beam_jones_gpu<GpuBeam8, 8>(
                beams8[bi], cp, sp, sin_t, cos_t, dx, dy, dz,
                vfx, vfy, vfz, vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign,
                j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
        return;
    }

    for (int bi = first8; bi < end8; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams8[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    for (int bi = firstLarge; bi < endLarge; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }
}

// One thread per (orientation, direction), as the thread-reduction kernels
// above. Inside every bucket the orientation's lower-depth beams come first
// and the remaining ("extra") beams after them. pairedSplit holds four
// positions per orientation: the end of the lower beam4 range, the first extra
// quad (Fixed34 only), the end of the lower beam8 range and the end of the
// lower generic range (HasGeneric only); beamOffsets4Quad holds the first
// lower quad. The Mueller matrix of the field after the lower ranges goes to
// mLower, the one of the complete field to mFull.
#include "PrismAzimuth.cuh"

template <bool Grid3D, bool Fixed34, bool HasGeneric>
__global__ void diffraction_grid_mueller_paired_kernel(const GpuBeam4 *__restrict__ beams4,
                                                       const int *__restrict__ beamOffsets4,
                                                       const int *__restrict__ beamOffsets4Quad,
                                                       const GpuBeam8 *__restrict__ beams8,
                                                       const int *__restrict__ beamOffsets8,
                                                       const GpuBeam *__restrict__ beams,
                                                       const int *__restrict__ beamOffsets,
                                                       const int *__restrict__ pairedSplit,
                                                       const GpuReal *__restrict__ sinTheta,
                                                       const GpuReal *__restrict__ cosTheta,
                                                       const GpuReal *__restrict__ sinPhi,
                                                       const GpuReal *__restrict__ cosPhi,
                                                       const GpuReal *__restrict__ vf,
                                                       const GpuReal *__restrict__ weights,
                                                       int nAz, int nZen,
                                                       int nOrient,
                                                       GpuReal waveIndex,
                                                       GpuReal wi2,
                                                       GpuReal eps1,
                                                       GpuReal eps2,
                                                       GpuReal complWaveR,
                                                       GpuReal complWaveI,
                                                       GpuReal invComplWaveR,
                                                       GpuReal invComplWaveI,
                                                       int legacySign,
                                                       GpuReal *__restrict__ mFull,
                                                       GpuReal *__restrict__ mLower)
{
    const int gridCount = nAz * (nZen + 1);
    int orient, grid, p, t;
    if (Grid3D)
    {
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y * (int)blockDim.y + (int)threadIdx.y;
        t = (int)blockIdx.x * (int)blockDim.x + (int)threadIdx.x;
        if (orient >= nOrient || p >= nAz || t > nZen) return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long total = (long long)nOrient * gridCount;
        const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
        if (idx >= total) return;
        orient = (int)(idx / gridCount);
        grid = (int)(idx - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    const int *split = pairedSplit + 4 * orient;
    const int begin4 = beamOffsets4[orient];
    const int end4 = beamOffsets4[orient + 1];
    const int lowerEnd4 = split[0];
    const int lowerQuad = Fixed34 ? beamOffsets4Quad[orient] : lowerEnd4;
    const int extraQuad = Fixed34 ? split[1] : end4;
    const int begin8 = beamOffsets8[orient];
    const int end8 = beamOffsets8[orient + 1];
    const int lowerEnd8 = split[2];
    const int beginLarge = HasGeneric ? beamOffsets[orient] : 0;
    const int endLarge = HasGeneric ? beamOffsets[orient + 1] : 0;
    const int lowerEndLarge = HasGeneric ? split[3] : 0;
    const GpuReal weight = weights[orient] * (GpuReal)0.25;

    accumulate_paired_range_gpu<Fixed34, HasGeneric>(
        beams4, begin4, lowerQuad, lowerEnd4,
        beams8, begin8, lowerEnd8,
        beams, beginLarge, lowerEndLarge,
        cp, sp, sin_t, cos_t, dx, dy, dz,
        vfx, vfy, vfz, vtx, vty, vtz,
        waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
        invComplWaveR, invComplWaveI, legacySign,
        j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weight, &mLower[grid * 16]);

    accumulate_paired_range_gpu<Fixed34, HasGeneric>(
        beams4, lowerEnd4, extraQuad, end4,
        beams8, lowerEnd8, end8,
        beams, lowerEndLarge, endLarge,
        cp, sp, sin_t, cos_t, dx, dy, dz,
        vfx, vfy, vfz, vtx, vty, vtz,
        waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
        invComplWaveR, invComplWaveI, legacySign,
        j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i);
    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weight, &mFull[grid * 16]);
}

template <bool Grid3D>
__global__ void diffraction_grid_mueller_mixed8_warp_kernel(
                                                       const GpuBeam8 *__restrict__ beams8,
                                                       const int *__restrict__ beamOffsets8,
                                                       const GpuBeam *__restrict__ beams,
                                                       const int *__restrict__ beamOffsets,
                                                       const GpuReal *__restrict__ sinTheta,
                                                       const GpuReal *__restrict__ cosTheta,
                                                       const GpuReal *__restrict__ sinPhi,
                                                       const GpuReal *__restrict__ cosPhi,
                                                       const GpuReal *__restrict__ vf,
                                                       const GpuReal *__restrict__ weights,
                                                       int nAz, int nZen,
                                                       int nOrient,
                                                       GpuReal waveIndex,
                                                       GpuReal wi2,
                                                       GpuReal eps1,
                                                       GpuReal eps2,
                                                       GpuReal complWaveR,
                                                       GpuReal complWaveI,
                                                       GpuReal invComplWaveR,
                                                       GpuReal invComplWaveI,
                                                       int legacySign,
                                                       GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const int lane = threadIdx.x & 31;
    const unsigned mask = 0xffffffffu;
    int orient, grid, p, t;
    if (Grid3D)
    {
        const int warpInBlock = threadIdx.x >> 5;
        const int warpsPerBlock = blockDim.x >> 5;
        orient = (int)blockIdx.z;
        p = (int)blockIdx.y;
        t = (int)blockIdx.x * warpsPerBlock + warpInBlock;
        if (orient >= nOrient || p >= nAz || t > nZen) return;
        grid = p * (nZen + 1) + t;
    }
    else
    {
        const long long warp =
            ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
        const long long total = (long long)nOrient * gridCount;
        if (warp >= total) return;
        orient = (int)(warp / gridCount);
        grid = (int)(warp - (long long)orient * gridCount);
        p = grid / (nZen + 1);
        t = grid - p * (nZen + 1);
    }
    GpuReal cp = 0.0, sp = 0.0;
    GpuReal sin_t = 0.0, cos_t = 0.0;
    GpuReal dx = 0.0, dy = 0.0, dz = 0.0;
    GpuReal vfx = 0.0, vfy = 0.0, vfz = 0.0;
    GpuReal vtx = 0.0, vty = 0.0, vtz = 0.0;
    if (lane == 0)
    {
        read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
        sin_t = sinTheta[t]; cos_t = cosTheta[t];
        dx = sin_t * cp;
        dy = sin_t * sp;
        dz = -cos_t;
        vfx = vf[(grid * 3) + 0];
        vfy = vf[(grid * 3) + 1];
        vfz = vf[(grid * 3) + 2];
        transverse_basis_orthonormal_gpu(
            vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);
    }
    cp = __shfl_sync(mask, cp, 0); sp = __shfl_sync(mask, sp, 0);
    sin_t = __shfl_sync(mask, sin_t, 0);
    cos_t = __shfl_sync(mask, cos_t, 0);
    dx = __shfl_sync(mask, dx, 0); dy = __shfl_sync(mask, dy, 0);
    dz = __shfl_sync(mask, dz, 0);
    vfx = __shfl_sync(mask, vfx, 0); vfy = __shfl_sync(mask, vfy, 0);
    vfz = __shfl_sync(mask, vfz, 0);
    vtx = __shfl_sync(mask, vtx, 0); vty = __shfl_sync(mask, vty, 0);
    vtz = __shfl_sync(mask, vtz, 0);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = beamOffsets8[orient] + lane;
         bi < beamOffsets8[orient + 1]; bi += 32)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam8 &b = beams8[bi];
        if (!compute_beam_jones_context_gpu8_auto<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    for (int bi = beamOffsets[orient] + lane;
         bi < beamOffsets[orient + 1]; bi += 32)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    for (int offset = 16; offset > 0; offset >>= 1)
    {
        j00r += __shfl_down_sync(mask, j00r, offset);
        j00i += __shfl_down_sync(mask, j00i, offset);
        j01r += __shfl_down_sync(mask, j01r, offset);
        j01i += __shfl_down_sync(mask, j01i, offset);
        j10r += __shfl_down_sync(mask, j10r, offset);
        j10i += __shfl_down_sync(mask, j10i, offset);
        j11r += __shfl_down_sync(mask, j11r, offset);
        j11i += __shfl_down_sync(mask, j11i, offset);
    }
    GpuReal weight = (lane == 0)
        ? weights[orient] * (GpuReal)0.25 : (GpuReal)0.0;
    mueller_write_from_jones_warp<true>(
        j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
        weight, &mFull[grid * 16], lane, mask);
}

__global__ void diffraction_grid_mueller_orient_kernel(const GpuBeam *__restrict__ beams,
                                                       const int *__restrict__ beamOffsets,
                                                       const GpuReal *__restrict__ sinTheta,
                                                       const GpuReal *__restrict__ cosTheta,
                                                       const GpuReal *__restrict__ sinPhi,
                                                       const GpuReal *__restrict__ cosPhi,
                                                       const GpuReal *__restrict__ vf,
                                                       const GpuReal *__restrict__ weights,
                                                       int nAz, int nZen,
                                                       int nOrient,
                                                       GpuReal waveIndex,
                                                       GpuReal wi2,
                                                       GpuReal eps1,
                                                       GpuReal eps2,
                                                       GpuReal complWaveR,
                                                       GpuReal complWaveI,
                                                       GpuReal invComplWaveR,
                                                       GpuReal invComplWaveI,
                                                       int legacySign,
                                                       GpuReal *__restrict__ mOrient)
{
    const int gridCount = nAz * (nZen + 1);
    const long long total = (long long)nOrient * gridCount;
    const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    const int orient = (int)(idx / gridCount);
    const int grid = (int)(idx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];
    const int p = grid / (nZen + 1);
    const int t = grid - p * (nZen + 1);
    GpuReal cp, sp;
    read_grid_phi_gpu(sinPhi,cosPhi,grid,p,sp,cp);
    const GpuReal sin_t = sinTheta[t], cos_t = cosTheta[t];
    const GpuReal dx = sin_t * cp;
    const GpuReal dy = sin_t * sp;
    const GpuReal dz = -cos_t;
    const GpuReal vfx = vf[(grid * 3) + 0];
    const GpuReal vfy = vf[(grid * 3) + 1];
    const GpuReal vfz = vf[(grid * 3) + 2];
    GpuReal vtx, vty, vtz;
    transverse_basis_gpu(vfx, vfy, vfz, dx, dy, dz, vtx, vty, vtz);

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_context_gpu<true>(
                b, cp, sp, sin_t, cos_t, dx, dy, dz, vfx, vfy, vfz,
                vtx, vty, vtz,
                waveIndex, wi2, eps1, eps2, complWaveR, complWaveI,
                invComplWaveR, invComplWaveI, legacySign, 1,
                d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    mueller_store_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mOrient[idx * 16]);
}

__global__ void reduce_mueller_orient_kernel(const GpuReal *__restrict__ mOrient,
                                             int nOrient,
                                             int gridCount,
                                             GpuReal *__restrict__ mFull)
{
    const int grid = (int)((long long)blockIdx.x * blockDim.x + threadIdx.x);
    if (grid >= gridCount) return;

    // Only the final reduction uses extended precision in an FP32 build. Diffraction,
    // storage and transfers retain their selected precision.
    DsReal sum[16];
#pragma unroll
    for (int k = 0; k < 16; ++k)
        sum[k] = 0.0;

    for (int orient = 0; orient < nOrient; ++orient)
    {
        const GpuReal *src = &mOrient[((long long)orient * gridCount + grid) * 16];
#pragma unroll
        for (int k = 0; k < 16; ++k)
            sum[k] += src[k];
    }

    GpuReal *dst = &mFull[grid * 16];
#pragma unroll
    for (int k = 0; k < 16; ++k)
        dst[k] = (GpuReal)sum[k];
}

__global__ void reduce_mueller_orient_warp_kernel(
                                             const GpuReal *__restrict__ mOrient,
                                             int nOrient,
                                             int gridCount,
                                             GpuReal *__restrict__ mFull)
{
    const int lane = threadIdx.x & 31;
    const long long warp =
        ((long long)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const int element = lane & 15;
    const long long grid = warp * 2 + (lane >> 4);
    if (grid >= gridCount) return;

    DsReal sum = 0.0;
    for (int orient = 0; orient < nOrient; ++orient)
    {
        const long long src =
            ((long long)orient * gridCount + grid) * 16 + element;
        sum += mOrient[src];
    }
    mFull[grid * 16 + element] = (GpuReal)sum;
}

__global__ void diffraction_grid_mueller_full_nocache_kernel(const GpuBeam *__restrict__ beams,
                                                            const int *__restrict__ beamOffsets,
                                                            const GpuReal *__restrict__ sinTheta,
                                                            const GpuReal *__restrict__ cosTheta,
                                                            const GpuReal *__restrict__ sinPhi,
                                                            const GpuReal *__restrict__ cosPhi,
                                                            const GpuReal *__restrict__ vf,
                                                            const GpuReal *__restrict__ weights,
                                                            int nAz, int nZen,
                                                            int nOrient,
                                                            GpuReal waveIndex,
                                                            GpuReal wi2,
                                                            GpuReal eps1,
                                                            GpuReal eps2,
                                                            GpuReal complWaveR,
                                                            GpuReal complWaveI,
                                                            GpuReal invComplWaveR,
                                                            GpuReal invComplWaveI,
                                                            int legacySign,
                                                            GpuReal *__restrict__ mFull)
{
    const int gridCount = nAz * (nZen + 1);
    const long long total = (long long)nOrient * gridCount;
    const long long idx = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= total) return;

    const int orient = (int)(idx / gridCount);
    const int grid = (int)(idx - (long long)orient * gridCount);
    const int begin = beamOffsets[orient];
    const int end = beamOffsets[orient + 1];

    GpuReal j00r = 0.0, j00i = 0.0;
    GpuReal j01r = 0.0, j01i = 0.0;
    GpuReal j10r = 0.0, j10i = 0.0;
    GpuReal j11r = 0.0, j11i = 0.0;

    for (int bi = begin; bi < end; ++bi)
    {
        GpuReal d00r, d00i, d01r, d01i, d10r, d10i, d11r, d11i;
        const GpuBeam &b = beams[bi];
        if (!compute_beam_jones_nocache_gpu(b, grid, nZen, sinTheta, cosTheta,
                                            sinPhi, cosPhi, vf, waveIndex, wi2,
                                            eps1, eps2, complWaveR, complWaveI,
                                            invComplWaveR, invComplWaveI, legacySign,
                                            d00r, d00i, d01r, d01i,
                                            d10r, d10i, d11r, d11i))
            continue;

        j00r += d00r; j00i += d00i;
        j01r += d01r; j01i += d01i;
        j10r += d10r; j10i += d10i;
        j11r += d11r; j11i += d11i;
    }

    mueller_accum_from_jones(j00r, j00i, j01r, j01i, j10r, j10i, j11r, j11i,
                             weights[orient] * (GpuReal)0.25,
                             &mFull[grid * 16]);
}

static void add_mueller_from_jones(const std::vector<GpuReal> &jones,
                                   GpuReal weight,
                                   int nAz, int nZen,
                                   Arr2D &out)
{
    // Match the existing CPU coherent accumulator normalization.
    weight *= 0.25;

    for (int p = 0; p < nAz; ++p)
    {
        for (int t = 0; t <= nZen; ++t)
        {
            int grid = p * (nZen + 1) + t;
            const GpuReal *j = &jones[grid * 8];
            GpuReal j00r = j[0], j00i = j[1];
            GpuReal j01r = j[2], j01i = j[3];
            GpuReal j10r = j[4], j10i = j[5];
            GpuReal j11r = j[6], j11i = j[7];

            GpuReal a11 = j00r*j00r + j00i*j00i;
            GpuReal a12 = j01r*j01r + j01i*j01i;
            GpuReal a21 = j10r*j10r + j10i*j10i;
            GpuReal a22 = j11r*j11r + j11i*j11i;

            GpuReal A1 = a11 + a21, A2 = a12 + a22;
            out(p, t, 0, 0) += ((A1 + A2) * 0.5) * weight;
            out(p, t, 0, 1) += ((A1 - A2) * 0.5) * weight;
            A1 = a11 - a21; A2 = a12 - a22;
            out(p, t, 1, 0) += ((A1 + A2) * 0.5) * weight;
            out(p, t, 1, 1) += ((A1 - A2) * 0.5) * weight;

            GpuReal c1r = j00r*j01r + j00i*j01i;
            GpuReal c1i = j00i*j01r - j00r*j01i;
            GpuReal c2r = j11r*j10r + j11i*j10i;
            GpuReal c2i = j11i*j10r - j11r*j10i;
            out(p, t, 0, 2) += (-c1r - c2r) * weight;
            out(p, t, 0, 3) += ( c2i - c1i) * weight;
            out(p, t, 1, 2) += ( c2r - c1r) * weight;
            out(p, t, 1, 3) += (-c1i - c2i) * weight;

            c1r = j00r*j10r + j00i*j10i;
            c1i = j00i*j10r - j00r*j10i;
            c2r = j11r*j01r + j11i*j01i;
            c2i = j11i*j01r - j11r*j01i;
            out(p, t, 2, 0) += (-c1r - c2r) * weight;
            out(p, t, 2, 1) += ( c2r - c1r) * weight;
            out(p, t, 3, 0) += ( c1i - c2i) * weight;
            out(p, t, 3, 1) += ( c2i + c1i) * weight;

            c1r = j00r*j11r + j00i*j11i;
            c1i = j00i*j11r - j00r*j11i;
            c2r = j01r*j10r + j01i*j10i;
            c2i = j01i*j10r - j01r*j10i;
            out(p, t, 2, 2) += ( c1r + c2r) * weight;
            out(p, t, 2, 3) += ( c1i - c2i) * weight;
            out(p, t, 3, 2) += (-c1i - c2i) * weight;
            out(p, t, 3, 3) += ( c1r - c2r) * weight;
        }
    }
}

bool HandlerPO::HandleBeamsToLocalGpu(const PreparedOrientation &prepared,
                                       Arr2D &localM,
                                       Arr2D &localM_noshadow)
{
    auto failSingle = [](const char *where) {
        if (gpu_fft_debug_enabled())
            std::fprintf(stderr, "GPU single-orientation failed at %s\n", where);
        return false;
    };
    if (!isCoh)
    {
        std::vector<PreparedOrientation> one(1, prepared);
        return HandleOrientationsToLocalGpu(one, 0, 1,
                                            localM, localM_noshadow);
    }

    const int nBeams = (int)prepared.beams.size();
    const int nAz = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    const int gridCount = nAz * (nZen + 1);
    const bool computeNoShadow = ComputeNoShadow();
    if (nBeams == 0 || gridCount == 0)
        return true;

    std::vector<GpuBeam> hBeams(nBeams);
    for (int i = 0; i < nBeams; ++i)
    {
        const PreparedBeam &pb = prepared.beams[i];
        if (!pb.edgeData.valid || pb.edgeData.nVertices <= 0 || pb.edgeData.nVertices > 32)
            return false;
        GpuBeam &b = hBeams[i];
        b.nVertices = pb.edgeData.nVertices;
        b.nEdgeX = 0;
        b.nEdgeY = 0;
        b.isExternal = pb.isExternal ? 1 : 0;
        b.orientation = 0;
        for (int e = 0; e < b.nVertices; ++e)
        {
            b.x[e] = pb.edgeData.x[e];
            b.y[e] = pb.edgeData.y[e];
            b.slope_yx[e] = pb.edgeData.slope_yx[e];
            b.slope_xy[e] = pb.edgeData.slope_xy[e];
            const bool validX = pb.edgeData.edge_valid_x[e];
            const bool validY = pb.edgeData.edge_valid_y[e];
            if (validX)
                b.edge_valid_x[b.nEdgeX++] = (unsigned char)e;
            if (validY)
                b.edge_valid_y[b.nEdgeY++] = (unsigned char)e;
        }
        b.bdx = (GpuReal)(pb.bdx * pb.horAx + pb.bdy * pb.horAy + pb.bdz * pb.horAz);
        b.bdy = (GpuReal)(pb.bdx * pb.verAx + pb.bdy * pb.verAy + pb.bdz * pb.verAz);
        b.bdz = 0.0;
        b.horAx = pb.horAx; b.horAy = pb.horAy; b.horAz = pb.horAz;
        b.verAx = pb.verAx; b.verAy = pb.verAy; b.verAz = pb.verAz;
        b.cenx = pb.cenx; b.ceny = pb.ceny; b.cenz = pb.cenz;
        b.beam_area = pb.beam_area;
        b.pNTx = pb.pNTx; b.pNTy = pb.pNTy; b.pNTz = pb.pNTz;
        b.pNPx = pb.pNPx; b.pNPy = pb.pNPy; b.pNPz = pb.pNPz;
        b.pnxDTx = pb.pnxDTx; b.pnxDTy = pb.pnxDTy; b.pnxDTz = pb.pnxDTz;
        b.pnxDPx = pb.pnxDPx; b.pnxDPy = pb.pnxDPy; b.pnxDPz = pb.pnxDPz;
        b.jp00r = pb.jp00r; b.jp00i = pb.jp00i;
        b.jp01r = pb.jp01r; b.jp01i = pb.jp01i;
        b.jp10r = pb.jp10r; b.jp10i = pb.jp10i;
        b.jp11r = pb.jp11r; b.jp11i = pb.jp11i;
    }

    std::vector<GpuReal> hJ(gridCount * 8, 0.0);
    std::vector<GpuReal> hJns;
    if (computeNoShadow)
        hJns.assign(gridCount * 8, 0.0);
    GpuWorkspace &ws = g_gpuWorkspace;

    if (!ensure_device_capacity(ws.beams, ws.beamCap, hBeams.size())) return false;
    if (!ensure_device_capacity(ws.sinTheta, ws.sinThetaCap, (size_t)nZen + 1)) return false;
    if (!ensure_device_capacity(ws.cosTheta, ws.cosThetaCap, (size_t)nZen + 1)) return false;
    if (!ensure_device_capacity(ws.sinPhi, ws.sinPhiCap, (size_t)nAz)) return false;
    if (!ensure_device_capacity(ws.cosPhi, ws.cosPhiCap, (size_t)nAz)) return false;
    if (!ensure_device_capacity(ws.vf, ws.vfCap, (size_t)gridCount * 3)) return false;
    if (!ensure_device_capacity(ws.j, ws.jCap, hJ.size())) return false;
    if (computeNoShadow
        && !ensure_device_capacity(ws.jNoShadow, ws.jNoShadowCap, hJns.size())) return false;

    const double gridSignature = gpu_grid_signature(m_sphere, nZen);
    if (ws.gridNAz != nAz || ws.gridNZen != nZen || fabs(ws.gridSignature - gridSignature) > 1e-12)
    {
        std::vector<GpuReal> hSinTheta(nZen + 1), hCosTheta(nZen + 1);
        for (int t = 0; t <= nZen; ++t)
        {
            // By default, round only the sine and cosine. Rounding the
            // angle first moved FP32 directions by up to 2e-7 rad (near 180 deg).
            const GpuGridRadians theta = gpu_theta(m_sphere, t);
            hSinTheta[t] = (GpuReal)sin(theta);
            hCosTheta[t] = (GpuReal)cos(theta);
        }
        std::vector<GpuReal> hSinPhi(nAz), hCosPhi(nAz);
        for (int p = 0; p < nAz; ++p)
        {
            const GpuGridRadians phi = p * m_sphere.azinuthStep;
            hSinPhi[p] = (GpuReal)sin(phi);
            hCosPhi[p] = (GpuReal)cos(phi);
        }
        std::vector<GpuReal> hVf(gridCount * 3);
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t <= nZen; ++t)
            {
                int grid = p * (nZen + 1) + t;
                Point3d &v = m_sphere.vf[p][t];
                hVf[grid * 3 + 0] = v.x;
                hVf[grid * 3 + 1] = v.y;
                hVf[grid * 3 + 2] = v.z;
            }

        if (cudaMemcpy(ws.sinTheta, hSinTheta.data(), hSinTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failSingle("copy-sintheta");
        if (cudaMemcpy(ws.cosTheta, hCosTheta.data(), hCosTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failSingle("copy-costheta");
        if (cudaMemcpy(ws.sinPhi, hSinPhi.data(), hSinPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failSingle("copy-sinphi");
        if (cudaMemcpy(ws.cosPhi, hCosPhi.data(), hCosPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failSingle("copy-cosphi");
        if (cudaMemcpy(ws.vf, hVf.data(), hVf.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failSingle("copy-vf");
        ws.gridNAz = nAz;
        ws.gridNZen = nZen;
        ws.gridSignature = gridSignature;
    }

    cudaError_t errSingle = cudaMemcpy(ws.beams, hBeams.data(), hBeams.size() * sizeof(GpuBeam), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errSingle, "single copy-beams")) return failSingle("copy-beams");
    errSingle = cudaMemset(ws.j, 0, hJ.size() * sizeof(GpuReal));
    if (!gpu_report_cuda_error(errSingle, "single memset-j")) return failSingle("memset-j");
    if (computeNoShadow)
    {
        errSingle = cudaMemset(ws.jNoShadow, 0, hJns.size() * sizeof(GpuReal));
        if (!gpu_report_cuda_error(errSingle, "single memset-j-ns")) return failSingle("memset-j-ns");
    }

    long long total = (long long)nBeams * gridCount;
    int block = gpu_block_size();
    int grid = (int)((total + block - 1) / block);
    diffraction_kernel<<<grid, block>>>(
        ws.beams, nBeams, ws.sinTheta, ws.cosTheta, ws.sinPhi, ws.cosPhi, ws.vf,
        nAz, nZen, m_waveIndex, m_wi2, gpu_effective_eps1(m_eps1), m_eps2,
        real(m_complWave), imag(m_complWave),
        real(m_invComplWave), imag(m_invComplWave),
        m_legacySign ? 1 : 0, ws.j,
        computeNoShadow ? ws.jNoShadow : nullptr);

    errSingle = cudaGetLastError();
    if (!gpu_report_cuda_error(errSingle, "single diffraction kernel launch"))
        return failSingle("kernel-launch");
    errSingle = cudaDeviceSynchronize();
    if (!gpu_report_cuda_error(errSingle, "single diffraction kernel sync"))
        return failSingle("kernel-sync");

    errSingle = cudaMemcpy(hJ.data(), ws.j, hJ.size() * sizeof(GpuReal), cudaMemcpyDeviceToHost);
    if (!gpu_report_cuda_error(errSingle, "single copy-j-host")) return failSingle("copy-j-host");
    if (computeNoShadow)
    {
        errSingle = cudaMemcpy(hJns.data(), ws.jNoShadow, hJns.size() * sizeof(GpuReal), cudaMemcpyDeviceToHost);
        if (!gpu_report_cuda_error(errSingle, "single copy-j-ns-host")) return failSingle("copy-j-ns-host");
    }

    add_mueller_from_jones(hJ, prepared.sinZenith, nAz, nZen, localM);
    if (computeNoShadow)
        add_mueller_from_jones(hJns, prepared.sinZenith, nAz, nZen, localM_noshadow);
    return true;
}

void HandlerPO::SetAzimuthQuadrature(std::vector<double> theta, std::vector<double> phi)
{
    if (theta.empty() || theta.size()!=phi.size() || theta.size()>1048576 ||
        !IsGpuEnabled() || !isCoh || ComputeNoShadow() || IsFftEnabled())
        throw std::invalid_argument("Invalid direct CUDA azimuth quadrature");
    m_sphere=ScatteringRange(theta.front(),theta.back(),1,int(theta.size())-1);
    m_sphere.isNonUniform=true;
    m_sphere.thetaValues.swap(theta);
    m_quadraturePhi.swap(phi);
    M=Arr2D(1,m_sphere.nZenith+1,4,4);
    M.ClearArr();
}

int HandlerPO::SelectGpuOrientationBatchSize(const std::vector<PreparedOrientation> &prepared,
                                             int start,
                                             int maxCount) const
{
    if (maxCount <= 1)
        return std::max(1, maxCount);

    size_t freeBytes = 0, totalBytes = 0;
    if (cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess || freeBytes == 0)
        return std::min(64, maxCount);

    const int nAz = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    const size_t gridCount = (size_t)nAz * ((size_t)nZen + 1);

    const bool computeNoShadow = ComputeNoShadow();
    const int noAtomicsMode = gpu_no_atomics_mode();
    const bool definitelyNoAtomics = (noAtomicsMode > 0)
        || (noAtomicsMode < 0 && !computeNoShadow);
    const int fusedMuellerMode = gpu_fused_mueller_mode();
    const bool fusedMueller = definitelyNoAtomics && ((fusedMuellerMode >= 0)
        ? (fusedMuellerMode != 0)
        : true);
    // This estimator has no coherence argument. Conservatively reserve the
    // staged buffer when requested, even if an incoherent launch will skip it.
    const bool stageMueller = fusedMueller && !computeNoShadow
        && gpu_stage_mueller_mode() == 1;
    GpuWorkspace &ws = g_gpuWorkspace;

    size_t usable = (size_t)(freeBytes * gpu_memory_fraction());
    const size_t safetyBytes = 256ULL << 20;
    if (usable <= safetyBytes)
        return 1;
    usable -= safetyBytes;

    auto grow_bytes = [](size_t required, size_t capacity, size_t elemSize) -> size_t {
        return required > capacity ? (required - capacity) * elemSize : 0;
    };

    const size_t fixedGrowth =
        grow_bytes((size_t)nZen + 1, ws.sinThetaCap, sizeof(GpuReal)) +
        grow_bytes((size_t)nZen + 1, ws.cosThetaCap, sizeof(GpuReal)) +
        grow_bytes((size_t)nAz, ws.sinPhiCap, sizeof(GpuReal)) +
        grow_bytes(m_quadraturePhi.empty() ? (size_t)nAz : gridCount*2, ws.cosPhiCap, sizeof(GpuReal)) +
        grow_bytes(gridCount * 3, ws.vfCap, sizeof(GpuReal)) +
        grow_bytes(gridCount * 16, ws.mCap, sizeof(GpuReal)) +
        (computeNoShadow
            ? grow_bytes(gridCount * 16, ws.mNoShadowCap, sizeof(GpuReal))
            : 0);
    if (usable <= fixedGrowth)
        return 1;
    usable -= fixedGrowth;

    int count = 0;
    size_t beamCount = 0;
    for (int i = start; i < (int)prepared.size() && count < maxCount; ++i)
    {
        const int nextCount = count + 1;
        beamCount += prepared[i].beams.size();
        size_t used =
            grow_bytes(beamCount, ws.beamCap, sizeof(GpuBeam)) +
            grow_bytes((size_t)nextCount, ws.weightsCap, sizeof(GpuReal)) +
            grow_bytes((size_t)nextCount + 1, ws.beamOffsetsCap, sizeof(int));
        if (!fusedMueller)
        {
            used += grow_bytes((size_t)nextCount * gridCount * 8,
                               ws.jCap, sizeof(GpuReal));
        }
        if (!fusedMueller && computeNoShadow)
            used += grow_bytes((size_t)nextCount * gridCount * 8,
                               ws.jNoShadowCap, sizeof(GpuReal));
        if (stageMueller)
            used += grow_bytes((size_t)nextCount * gridCount * 16,
                               ws.mOrientCap, sizeof(GpuReal));

        if (count > 0 && used > usable)
            break;
        ++count;
    }

    int selected = std::max(1, count);
    if (!g_gpuMultiWorker)
    {
        const int nDevices = gpu_multi_device_count(maxCount);
        if (nDevices > 1)
            selected = std::min(maxCount, selected * nDevices);
    }
    return selected;
}

static void add_arr2d_inplace(const Arr2D &src, int nAz, int nZen, Arr2D &dst)
{
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t <= nZen; ++t)
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    dst(p, t, r, c) += src(p, t, r, c);
}

static void copy_arr2d_theta_row(const Arr2D &src, int srcT,
                                 int nAz, Arr2D &dst, int dstT)
{
    for (int p = 0; p < nAz; ++p)
    {
        const double *s = src.RawCell(p, srcT);
        double *d = dst.RawCell(p, dstT);
        for (int k = 0; k < 16; ++k)
            d[k] = s[k];
    }
}

static void azimuth_average_output_cell(const Arr2D &src, int nAz, int nZen,
                                        int t, double out[16])
{
    for (int k = 0; k < 16; ++k)
        out[k] = 0.0;

    const bool isPole = (t == 0 || t == nZen);
    for (int p = 0; p < nAz; ++p)
    {
        const double *m = src.RawCell(p, t);
        if (isPole)
        {
            for (int k = 0; k < 16; ++k)
                out[k] += m[k];
            continue;
        }

        const double radAz = -p * (M_2PI / (double)nAz);
        const double cs = cos(2.0 * radAz);
        const double sn = sin(2.0 * radAz);
        for (int r = 0; r < 4; ++r)
        {
            const int base = r * 4;
            out[base + 0] += m[base + 0];
            out[base + 1] += m[base + 1] * cs - m[base + 2] * sn;
            out[base + 2] += m[base + 1] * sn + m[base + 2] * cs;
            out[base + 3] += m[base + 3];
        }
    }

    const double inv = 1.0 / (double)nAz;
    for (int k = 0; k < 16; ++k)
        out[k] *= inv;
}

static std::vector<int> detect_fft_phi_spike_rows(const Arr2D &m,
                                                  int nAz,
                                                  int nZen,
                                                  double threshold,
                                                  int maxRows)
{
    std::vector<int> rows;
    if (maxRows <= 0 || nAz <= 0 || nZen < 2)
        return rows;

    const int elems[] = {
        1 * 4 + 2, 1 * 4 + 3,
        2 * 4 + 1, 2 * 4 + 3,
        3 * 4 + 1, 3 * 4 + 2,
        0 * 4 + 2, 0 * 4 + 3
    };
    const int nElems = (int)(sizeof(elems) / sizeof(elems[0]));

    double prev[16], cur[16], next[16];
    std::vector<std::pair<double, int>> scored;
    for (int t = 1; t < nZen; ++t)
    {
        azimuth_average_output_cell(m, nAz, nZen, t - 1, prev);
        azimuth_average_output_cell(m, nAz, nZen, t, cur);
        azimuth_average_output_cell(m, nAz, nZen, t + 1, next);
        const double c11 = std::max(fabs(cur[0]), 1e-30);
        const double p11 = std::max(fabs(prev[0]), 1e-30);
        const double n11 = std::max(fabs(next[0]), 1e-30);
        double score = 0.0;
        for (int i = 0; i < nElems; ++i)
        {
            const int e = elems[i];
            const double yc = cur[e] / c11;
            const double yn = 0.5 * (prev[e] / p11 + next[e] / n11);
            score = std::max(score, fabs(yc - yn));
        }
        if (score >= threshold)
            scored.push_back(std::make_pair(score, t));
    }

    std::sort(scored.begin(), scored.end(),
              [](const std::pair<double, int> &a,
                 const std::pair<double, int> &b) {
                  return a.first > b.first;
              });
    for (const auto &entry : scored)
    {
        rows.push_back(entry.second);
        if ((int)rows.size() >= maxRows)
            break;
    }
    std::sort(rows.begin(), rows.end());
    return rows;
}

struct FftCheckResult
{
    double maxAbs = 0.0;
    double maxRel = 0.0;
    double significantM11MaxRel = 0.0;
    double normalizedMuellerMaxRel = 0.0;
    double rmsRel = 0.0;
    int samples = 0;
    int significantSamples = 0;

    double EstimatedRelativeError() const
    {
        return std::max(significantM11MaxRel, normalizedMuellerMaxRel);
    }
};

static FftCheckResult report_fft_check(const Arr2D &fftM, const Arr2D &refM,
                                       int nAz, int nZen, const char *name)
{
    FftCheckResult result;
    double refMax = 0.0;
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t <= nZen; ++t)
            refMax = std::max(refMax, fabs(refM(p, t, 0, 0)));
    double significant = 1e-3 * refMax;
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t <= nZen; ++t)
        {
            double a = refM(p, t, 0, 0);
            double b = fftM(p, t, 0, 0);
            double absErr = fabs(b - a);
            double relErr = absErr / std::max(fabs(a), 1e-12);
            result.maxAbs = std::max(result.maxAbs, absErr);
            result.maxRel = std::max(result.maxRel, relErr);
            if (fabs(a) >= significant)
            {
                result.significantM11MaxRel = std::max(
                    result.significantM11MaxRel, relErr);
                ++result.significantSamples;
            }
            const double muellerScale = std::max(fabs(a), significant);
            for (int element = 0; element < 16; ++element)
            {
                const double normalizedError = fabs(
                    fftM(p, t, element / 4, element % 4)
                    - refM(p, t, element / 4, element % 4)) / muellerScale;
                result.normalizedMuellerMaxRel = std::max(
                    result.normalizedMuellerMaxRel, normalizedError);
            }
            result.rmsRel += relErr * relErr;
            ++result.samples;
        }
    result.rmsRel = sqrt(result.rmsRel / std::max(1, result.samples));
    std::fprintf(stderr,
                 "GPU FFT check %s: M11 max_abs=%.6g max_rel=%.6g "
                 "significant_max_rel=%.6g rms_rel=%.6g, "
                 "Mueller/M11 max_rel=%.6g, samples=%d significant_samples=%d\n",
                 name, result.maxAbs, result.maxRel,
                 result.significantM11MaxRel, result.rmsRel,
                 result.normalizedMuellerMaxRel, result.samples,
                 result.significantSamples);
    return result;
}

static bool fft_upsample_phi_arr2d_impl(const Arr2D &low,
                                        const Arr2D *low2,
                                        int nLow,
                                        int nFull,
                                        int nZen,
                                        Arr2D &dst,
                                        Arr2D *dst2)
{
    if (nLow <= 0 || nFull <= 0 || nZen < 0)
        return false;

    const int nElem = 16;
    const int sideCount = (low2 && dst2) ? 2 : 1;
    const int sideStride = (nZen + 1) * nElem;
    const int batch = sideCount * sideStride;
    const size_t lowCount = (size_t)batch * nLow;
    const size_t fullCount = (size_t)batch * nFull;
    const bool timing = gpu_timing_enabled();
    const double tStart = timing ? gpu_now_ms() : 0.0;
    double tPack = 0.0, tEnsure = 0.0, tH2d = 0.0, tForward = 0.0;
    double tMemset = 0.0, tPad = 0.0, tInverse = 0.0, tD2h = 0.0, tAdd = 0.0;

    GpuWorkspace &ws = g_gpuWorkspace;
    ws.hFftLow.resize(lowCount);
    std::vector<GpuComplex> &hLow = ws.hFftLow;
    for (int side = 0; side < sideCount; ++side)
    {
        const Arr2D &src = (side == 0) ? low : *low2;
        for (int t = 0; t <= nZen; ++t)
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                {
                    int b = side * sideStride + (t * nElem) + r * 4 + c;
                    for (int p = 0; p < nLow; ++p)
                    {
                        GpuComplex z;
                        z.x = (GpuReal)src(p, t, r, c);
                        z.y = (GpuReal)0.0;
                        hLow[(size_t)b * nLow + p] = z;
                    }
                }
    }
    if (timing) tPack = gpu_now_ms() - tStart;

    bool ok = false;

    do
    {
        double t0 = timing ? gpu_now_ms() : 0.0;
        if (!ensure_fft_workspace(ws, nLow, nFull, batch)) break;
        if (timing) tEnsure = gpu_now_ms() - t0;
        t0 = timing ? gpu_now_ms() : 0.0;
        if (cudaMemcpy(ws.fftLow, hLow.data(), lowCount * sizeof(GpuComplex),
                       cudaMemcpyHostToDevice) != cudaSuccess) break;
        if (timing) tH2d = gpu_now_ms() - t0;

        t0 = timing ? gpu_now_ms() : 0.0;
        if (gpu_cufft_exec(ws.fftPlanLow, ws.fftLow, ws.fftLow, CUFFT_FORWARD) != CUFFT_SUCCESS) break;
        if (timing && cudaDeviceSynchronize() != cudaSuccess) break;
        if (timing) tForward = gpu_now_ms() - t0;
        t0 = timing ? gpu_now_ms() : 0.0;
        if (cudaMemset(ws.fftFull, 0, fullCount * sizeof(GpuComplex)) != cudaSuccess) break;
        if (timing) tMemset = gpu_now_ms() - t0;

        t0 = timing ? gpu_now_ms() : 0.0;
        int block = gpu_block_size();
        int grid = (int)((lowCount + block - 1) / block);
        GpuReal scale = (GpuReal)(1.0 / (double)nLow);
        fft_phi_pad_kernel<<<grid, block>>>(ws.fftLow, ws.fftFull, nLow, nFull, batch, scale);
        if (cudaGetLastError() != cudaSuccess) break;
        if (timing && cudaDeviceSynchronize() != cudaSuccess) break;
        if (timing) tPad = gpu_now_ms() - t0;
        t0 = timing ? gpu_now_ms() : 0.0;
        if (gpu_cufft_exec(ws.fftPlanFull, ws.fftFull, ws.fftFull, CUFFT_INVERSE) != CUFFT_SUCCESS) break;
        if (timing && cudaDeviceSynchronize() != cudaSuccess) break;
        if (timing) tInverse = gpu_now_ms() - t0;

        t0 = timing ? gpu_now_ms() : 0.0;
        ws.hFftFull.resize(fullCount);
        std::vector<GpuComplex> &hFull = ws.hFftFull;
        if (cudaMemcpy(hFull.data(), ws.fftFull, fullCount * sizeof(GpuComplex),
                       cudaMemcpyDeviceToHost) != cudaSuccess) break;
        if (timing) tD2h = gpu_now_ms() - t0;

        t0 = timing ? gpu_now_ms() : 0.0;
        const int addTasks = sideCount * nFull;
    #pragma omp parallel for schedule(static) if(addTasks * (nZen + 1) >= 8192)
        for (int task = 0; task < addTasks; ++task)
        {
            const int side = task / nFull;
            const int p = task - side * nFull;
            Arr2D &out = (side == 0) ? dst : *dst2;
            for (int t = 0; t <= nZen; ++t)
            {
                double *cell = out.RawCell(p, t);
                const int base = side * sideStride + t * nElem;
                for (int k = 0; k < nElem; ++k)
                    cell[k] += hFull[(size_t)(base + k) * nFull + p].x;
            }
        }
        if (timing) tAdd = gpu_now_ms() - t0;

        ok = true;
    } while (false);

    if (timing)
        std::fprintf(stderr,
                     "GPU timing fft_phi nLow=%d nFull=%d batch=%d sides=%d pack=%.3fms ensure=%.3fms h2d=%.3fms fwd=%.3fms memset=%.3fms pad=%.3fms inv=%.3fms d2h=%.3fms add=%.3fms total=%.3fms ok=%d\n",
                     nLow, nFull, batch, sideCount, tPack, tEnsure, tH2d, tForward,
                     tMemset, tPad, tInverse, tD2h, tAdd,
                     gpu_now_ms() - tStart, ok ? 1 : 0);

    return ok;
}

static bool fft_upsample_phi_arr2d(const Arr2D &low,
                                   int nLow,
                                   int nFull,
                                   int nZen,
                                   Arr2D &dst)
{
    return fft_upsample_phi_arr2d_impl(low, nullptr, nLow, nFull, nZen,
                                      dst, nullptr);
}

static bool fft_upsample_phi_arr2d_pair(const Arr2D &low,
                                        const Arr2D &low2,
                                        int nLow,
                                        int nFull,
                                        int nZen,
                                        Arr2D &dst,
                                        Arr2D &dst2)
{
    return fft_upsample_phi_arr2d_impl(low, &low2, nLow, nFull, nZen,
                                      dst, &dst2);
}

static bool fft_upsample_theta_arr2d_impl(const Arr2D &low,
                                          const Arr2D *low2,
                                          int nAz,
                                          int nThetaLow,
                                          int nThetaFull,
                                          Arr2D &dst,
                                          Arr2D *dst2)
{
    if (nAz <= 0 || nThetaLow <= 0 || nThetaFull <= 0)
        return false;

    const int nElem = 16;
    const int sideCount = (low2 && dst2) ? 2 : 1;
    const int nThetaLowPts = nThetaLow + 1;
    const int nThetaFullPts = nThetaFull + 1;
    const int nLow = 2 * nThetaLow;
    const int nFull = 2 * nThetaFull;
    const int sideStride = nAz * nElem;
    const int batch = sideCount * sideStride;
    const size_t lowCount = (size_t)batch * nLow;
    const size_t fullCount = (size_t)batch * nFull;
    const bool timing = gpu_timing_enabled();
    const double tStart = timing ? gpu_now_ms() : 0.0;

    GpuWorkspace &ws = g_gpuWorkspace;
    ws.hFftLow.resize(lowCount);
    std::vector<GpuComplex> &hLow = ws.hFftLow;
    for (int side = 0; side < sideCount; ++side)
    {
        const Arr2D &src = (side == 0) ? low : *low2;
        for (int p = 0; p < nAz; ++p)
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                {
                    int b = side * sideStride + p * nElem + r * 4 + c;
                    for (int t = 0; t < nLow; ++t)
                    {
                        int srcT = (t <= nThetaLow) ? t : (nLow - t);
                        GpuComplex z;
                        z.x = (GpuReal)src(p, srcT, r, c);
                        z.y = (GpuReal)0.0;
                        hLow[(size_t)b * nLow + t] = z;
                    }
                }
    }

    bool ok = false;
    do
    {
        if (!ensure_fft_workspace(ws, nLow, nFull, batch)) break;
        if (cudaMemcpy(ws.fftLow, hLow.data(), lowCount * sizeof(GpuComplex),
                       cudaMemcpyHostToDevice) != cudaSuccess) break;
        if (gpu_cufft_exec(ws.fftPlanLow, ws.fftLow, ws.fftLow, CUFFT_FORWARD) != CUFFT_SUCCESS) break;
        if (cudaMemset(ws.fftFull, 0, fullCount * sizeof(GpuComplex)) != cudaSuccess) break;

        int block = gpu_block_size();
        int grid = (int)((lowCount + block - 1) / block);
        GpuReal scale = (GpuReal)(1.0 / (double)nLow);
        fft_phi_pad_kernel<<<grid, block>>>(ws.fftLow, ws.fftFull, nLow, nFull, batch, scale);
        if (cudaGetLastError() != cudaSuccess) break;
        if (gpu_cufft_exec(ws.fftPlanFull, ws.fftFull, ws.fftFull, CUFFT_INVERSE) != CUFFT_SUCCESS) break;

        ws.hFftFull.resize(fullCount);
        std::vector<GpuComplex> &hFull = ws.hFftFull;
        if (cudaMemcpy(hFull.data(), ws.fftFull, fullCount * sizeof(GpuComplex),
                       cudaMemcpyDeviceToHost) != cudaSuccess) break;

        for (int side = 0; side < sideCount; ++side)
        {
            Arr2D &out = (side == 0) ? dst : *dst2;
            for (int p = 0; p < nAz; ++p)
                for (int t = 0; t < nThetaFullPts; ++t)
                {
                    double *cell = out.RawCell(p, t);
                    const int base = side * sideStride + p * nElem;
                    for (int k = 0; k < nElem; ++k)
                        cell[k] += hFull[(size_t)(base + k) * nFull + t].x;
                }
        }
        ok = true;
    } while (false);

    if (timing)
        std::fprintf(stderr,
                     "GPU timing fft_theta_even nLowPts=%d nFullPts=%d extLow=%d extFull=%d batch=%d sides=%d total=%.3fms ok=%d\n",
                     nThetaLowPts, nThetaFullPts, nLow, nFull, batch, sideCount,
                     gpu_now_ms() - tStart, ok ? 1 : 0);

    return ok;
}

static bool fft_upsample_theta_arr2d(const Arr2D &low,
                                     int nAz,
                                     int nThetaLow,
                                     int nThetaFull,
                                     Arr2D &dst)
{
    return fft_upsample_theta_arr2d_impl(low, nullptr, nAz, nThetaLow,
                                        nThetaFull, dst, nullptr);
}

static bool fft_upsample_theta_arr2d_pair(const Arr2D &low,
                                          const Arr2D &low2,
                                          int nAz,
                                          int nThetaLow,
                                          int nThetaFull,
                                          Arr2D &dst,
                                          Arr2D &dst2)
{
    return fft_upsample_theta_arr2d_impl(low, &low2, nAz, nThetaLow,
                                        nThetaFull, dst, &dst2);
}

bool HandlerPO::TryHandleOrientationsWithPackingWork(const std::vector<PreparedOrientation>&prepared,
    Arr2D&localM,Arr2D&localM_noshadow,GpuPackingWork&work,bool&used)
{
    used=false;
    if(prepared.empty()||prepared.size()>static_cast<size_t>(std::numeric_limits<int>::max()))return true;
    const int count=static_cast<int>(prepared.size());
    if(g_gpuPackingWork||g_gpuMultiWorker||g_gpuFftLowDirect||g_gpuPackCacheToken
        ||m_sphere.nAzimuth<=0||m_sphere.nZenith<0
        ||ComputeNoShadow()||IsFftEnabled()||gpu_multi_device_count(count)!=1
        ||SelectGpuOrientationBatchSize(prepared,0,count)!=count)return true;
    bool hasBeams=false;
    // Eligibility only: leave the established whole-orientation CPU fallback
    // untouched, and never enter it with an outstanding analytic operation.
    for(const auto&orientation:prepared)for(const auto&beam:orientation.beams){
        hasBeams=true;
        if(!beam.edgeData.valid||beam.edgeData.nVertices<=0||beam.edgeData.nVertices>32)return true;
    }
    if(!hasBeams)return true;
    PackingWorkState state(work,0,count);
    struct Guard{PackingWorkState*previous;explicit Guard(PackingWorkState&s):previous(g_gpuPackingWork){g_gpuPackingWork=&s;}
        ~Guard(){g_gpuPackingWork=previous;}}guard(state);
    const bool ok=HandleOrientationsToLocalGpu(prepared,0,count,localM,localM_noshadow);
    used=state.begun;
    if(ok&&(!state.begun||!state.finished))throw std::runtime_error("GPU packing hook did not execute exactly once");
    return ok;
}

bool HandlerPO::TryHandleOrientationsToLocalGpuPaired(const std::vector<PreparedOrientation> &prepared,
                                                      int start, int count, int pairedDepth,
                                                      Arr2D &localM, Arr2D &localLower, bool &used)
{
    used = false;
    if (start < 0 || count <= 0 || start > (int)prepared.size() - count || pairedDepth <= 0)
        return true;
    // Only the plain single-device direct call: no packing hook, no pack
    // cache, no FFT, no multi-device split, no no-shadow output.
    if (!isCoh || g_gpuPaired || g_gpuPackingWork || g_gpuMultiWorker || g_gpuFftLowDirect
        || g_gpuPackCacheToken != 0 || ComputeNoShadow() || IsFftEnabled()
        || m_sphere.nAzimuth <= 0 || m_sphere.nZenith < 0
        || gpu_multi_device_count(count) != 1)
        return true;
    // An orientation with a beam outside the CUDA aperture representation is
    // evaluated on the CPU by the plain call; keep such batches on two passes.
    for (int i = start; i < start + count; ++i)
        for (const PreparedBeam &beam : prepared[i].beams)
            if (!beam.edgeData.valid || beam.edgeData.nVertices <= 0 || beam.edgeData.nVertices > 32)
                return true;
    PairedPassState state(pairedDepth, localLower);
    struct Guard
    {
        PairedPassState *previous;
        explicit Guard(PairedPassState &s) : previous(g_gpuPaired) { g_gpuPaired = &s; }
        ~Guard() { g_gpuPaired = previous; }
    } guard(state);
    Arr2D unusedNoShadow(0, 0, 0, 0);
    const bool ok = HandleOrientationsToLocalGpu(prepared, start, count, localM, unusedNoShadow);
    used = state.used;
    return ok;
}

bool HandlerPO::HandleOrientationsToLocalGpu(const std::vector<PreparedOrientation> &prepared,
                                             Arr2D &localM,
                                             Arr2D &localM_noshadow)
{
    return HandleOrientationsToLocalGpu(prepared, 0, (int)prepared.size(),
                                        localM, localM_noshadow);
}

bool HandlerPO::HandleOrientationsToLocalGpuOnDevice(
                                             const std::vector<PreparedOrientation> &prepared,
                                             int start,
                                             int count,
                                             int device,
                                             Arr2D &localM,
                                             Arr2D &localM_noshadow,
                                             double scale,
                                             double waveIndex,
                                             unsigned long long cacheToken)
{
    int savedDevice = 0;
    if (cudaGetDevice(&savedDevice) != cudaSuccess
        || cudaSetDevice(device) != cudaSuccess)
        return false;
    struct DeviceGuard
    {
        int saved;
        bool previousWorker;
        unsigned long long previousCacheToken;
        DeviceGuard(int value, unsigned long long token)
            : saved(value),
              previousWorker(g_gpuMultiWorker),
              previousCacheToken(g_gpuPackCacheToken)
        {
            g_gpuMultiWorker = true;
            g_gpuPackCacheToken = token;
        }
        ~DeviceGuard()
        {
            g_gpuMultiWorker = previousWorker;
            g_gpuPackCacheToken = previousCacheToken;
            cudaSetDevice(saved);
        }
    } guard(savedDevice, cacheToken);
    return HandleOrientationsToLocalGpu(prepared, start, count,
                                        localM, localM_noshadow,
                                        scale, waveIndex);
}

bool HandlerPO::HandleOrientationsToLocalGpuCached(
                                             const std::vector<PreparedOrientation> &prepared,
                                             int start,
                                             int count,
                                             Arr2D &localM,
                                             Arr2D &localM_noshadow,
                                             double scale,
                                             double waveIndex,
                                             unsigned long long cacheToken)
{
    struct CacheTokenGuard
    {
        unsigned long long previous;
        explicit CacheTokenGuard(unsigned long long token)
            : previous(g_gpuPackCacheToken)
        {
            g_gpuPackCacheToken = token;
        }
        ~CacheTokenGuard()
        {
            g_gpuPackCacheToken = previous;
        }
    } guard(cacheToken);
    return HandleOrientationsToLocalGpu(prepared, start, count,
                                        localM, localM_noshadow,
                                        scale, waveIndex);
}

bool HandlerPO::HandleOrientationsToLocalGpuFftPhi(const std::vector<PreparedOrientation> &prepared,
                                                   int start,
                                                   int count,
                                                   Arr2D &localM,
                                                   Arr2D &localM_noshadow,
                                                   double scale,
                                                   double waveIndex)
{
    auto failFft = [](const char *where) {
        if (gpu_fft_debug_enabled())
            std::fprintf(stderr, "GPU FFT failed at %s\n", where);
        return false;
    };
    if (!isCoh)
        return HandleOrientationsToLocalGpu(prepared, start, count,
                                            localM, localM_noshadow,
                                            scale, waveIndex);

    const int nFull = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    const bool computeNoShadow = ComputeNoShadow();
    int factor = choose_fft_phi_factor(nFull, m_fftPhiFactor);
    if (factor <= 1 || nFull < 32)
    {
        m_fftStatistics->RecordCall(nFull, nFull, 1);
        return HandleOrientationsToLocalGpu(prepared, start, count,
                                            localM, localM_noshadow,
                                            scale, waveIndex);
    }

    int nLow = nFull / factor;
    if (nLow < 16) nLow = std::min(nFull, 16);
    if (nLow >= nFull)
    {
        m_fftStatistics->RecordCall(nFull, nFull, 1);
        return HandleOrientationsToLocalGpu(prepared, start, count,
                                            localM, localM_noshadow,
                                            scale, waveIndex);
    }
    m_fftStatistics->RecordCall(nFull, nLow, factor);

    int thetaFactor = gpu_fft_theta_factor();
    int nZenLow = nZen;
    if (thetaFactor > 1)
    {
        if (m_sphere.isNonUniform || nZen < 32 || (nZen % thetaFactor) != 0)
            thetaFactor = 1;
        else
            nZenLow = std::max(2, nZen / thetaFactor);
    }

    static bool printed = false;
    if (!printed)
    {
        std::fprintf(stderr,
                     "GPU FFT angular interpolation: direct Nphi=%d, output Nphi=%d (factor=%d), "
                     "direct Ntheta=%d, output Ntheta=%d (factor=%d). "
                     "This is angular Fourier interpolation, not aperture pFFT/FMM.\n",
                     nLow, nFull, factor, nZenLow + 1, nZen + 1, thetaFactor);
        printed = true;
    }

    ScatteringRange fullSphere = m_sphere;
    ScatteringRange lowSphere = fullSphere;
    lowSphere.nAzimuth = nLow;
    lowSphere.azinuthStep = M_2PI / nLow;
    lowSphere.nZenith = nZenLow;
    lowSphere.zenithStep = (lowSphere.zenithEnd - lowSphere.zenithStart) / nZenLow;
    lowSphere.ComputeSphereDirections(*m_incidentLight);

    Arr2D lowM(nLow + 1, nZenLow + 1, 4, 4); lowM.ClearArr();
    Arr2D lowMns(computeNoShadow ? nLow + 1 : 0,
                 computeNoShadow ? nZenLow + 1 : 0,
                 computeNoShadow ? 4 : 0,
                 computeNoShadow ? 4 : 0);
    if (computeNoShadow)
        lowMns.ClearArr();

    struct FftLowDirectGuard
    {
        HandlerPO *handler;
        ScatteringRange savedSphere;
        bool savedFft;
        bool savedLowDirect;

        FftLowDirectGuard(HandlerPO *h, const ScatteringRange &low)
            : handler(h),
              savedSphere(h->m_sphere),
              savedFft(h->m_fftEnabled),
              savedLowDirect(g_gpuFftLowDirect)
        {
            g_gpuFftLowDirect = true;
            handler->m_fftEnabled = false;
            handler->m_sphere = low;
        }

        ~FftLowDirectGuard()
        {
            handler->m_sphere = savedSphere;
            handler->m_fftEnabled = savedFft;
            g_gpuFftLowDirect = savedLowDirect;
        }
    } lowGuard(this, lowSphere);
    bool ok = HandleOrientationsToLocalGpu(prepared, start, count, lowM, lowMns,
                                           scale, waveIndex);
    if (!ok)
        return failFft("low-direct");

    bool doCheck = (gpu_fft_check_enabled() || m_fftTolerance > 0.0)
        && factor > 1;
    if (!doCheck)
    {
        if (!computeNoShadow)
        {
            const Arr2D *phiSource = &lowM;
            Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
            if (thetaFactor > 1)
            {
                if (!fft_upsample_theta_arr2d(lowM, nLow, nZenLow, nZen, thetaM))
                    return failFft("theta-upsample-full-only");
                phiSource = &thetaM;
            }
            if (!fft_upsample_phi_arr2d(*phiSource, nLow, nFull, nZen, localM))
                return failFft("phi-upsample-full-only");
        }
        else if (gpu_fft_pair_enabled())
        {
            const Arr2D *phiSource = &lowM;
            const Arr2D *phiSourceNs = &lowMns;
            Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
            Arr2D thetaMns(nLow + 1, nZen + 1, 4, 4); thetaMns.ClearArr();
            if (thetaFactor > 1)
            {
                if (!fft_upsample_theta_arr2d_pair(lowM, lowMns, nLow, nZenLow,
                                                   nZen, thetaM, thetaMns))
                    return failFft("theta-upsample-pair");
                phiSource = &thetaM;
                phiSourceNs = &thetaMns;
            }
            if (!fft_upsample_phi_arr2d_pair(*phiSource, *phiSourceNs, nLow, nFull, nZen,
                                             localM, localM_noshadow))
                return failFft("phi-upsample-pair");
        }
        else
        {
            const Arr2D *phiSource = &lowM;
            const Arr2D *phiSourceNs = &lowMns;
            Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
            Arr2D thetaMns(nLow + 1, nZen + 1, 4, 4); thetaMns.ClearArr();
            if (thetaFactor > 1)
            {
                if (!fft_upsample_theta_arr2d_pair(lowM, lowMns, nLow, nZenLow,
                                                   nZen, thetaM, thetaMns))
                    return failFft("theta-upsample-split");
                phiSource = &thetaM;
                phiSourceNs = &thetaMns;
            }
            if (!fft_upsample_phi_arr2d(*phiSource, nLow, nFull, nZen, localM))
                return failFft("phi-upsample-full-split");
            if (!fft_upsample_phi_arr2d(*phiSourceNs, nLow, nFull, nZen, localM_noshadow))
                return failFft("phi-upsample-noshadow-split");
        }
        return true;
    }

    Arr2D fftM(nFull + 1, nZen + 1, 4, 4); fftM.ClearArr();
    Arr2D fftMns(nFull + 1, nZen + 1, 4, 4); fftMns.ClearArr();
    if (!computeNoShadow)
    {
        const Arr2D *phiSource = &lowM;
        Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
        if (thetaFactor > 1)
        {
            if (!fft_upsample_theta_arr2d(lowM, nLow, nZenLow, nZen, thetaM))
                return false;
            phiSource = &thetaM;
        }
        if (!fft_upsample_phi_arr2d(*phiSource, nLow, nFull, nZen, fftM))
            return false;
    }
    else if (gpu_fft_pair_enabled())
    {
        const Arr2D *phiSource = &lowM;
        const Arr2D *phiSourceNs = &lowMns;
        Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
        Arr2D thetaMns(nLow + 1, nZen + 1, 4, 4); thetaMns.ClearArr();
        if (thetaFactor > 1)
        {
            if (!fft_upsample_theta_arr2d_pair(lowM, lowMns, nLow, nZenLow,
                                               nZen, thetaM, thetaMns))
                return false;
            phiSource = &thetaM;
            phiSourceNs = &thetaMns;
        }
        if (!fft_upsample_phi_arr2d_pair(*phiSource, *phiSourceNs, nLow, nFull, nZen,
                                         fftM, fftMns))
            return false;
    }
    else
    {
        const Arr2D *phiSource = &lowM;
        const Arr2D *phiSourceNs = &lowMns;
        Arr2D thetaM(nLow + 1, nZen + 1, 4, 4); thetaM.ClearArr();
        Arr2D thetaMns(nLow + 1, nZen + 1, 4, 4); thetaMns.ClearArr();
        if (thetaFactor > 1)
        {
            if (!fft_upsample_theta_arr2d_pair(lowM, lowMns, nLow, nZenLow,
                                               nZen, thetaM, thetaMns))
                return false;
            phiSource = &thetaM;
            phiSourceNs = &thetaMns;
        }
        if (!fft_upsample_phi_arr2d(*phiSource, nLow, nFull, nZen, fftM))
            return false;
        if (!fft_upsample_phi_arr2d(*phiSourceNs, nLow, nFull, nZen, fftMns))
            return false;
    }

    if (doCheck)
    {
        int nCheck = std::min(nFull, nLow * 2);
        ScatteringRange checkSphere = fullSphere;
        checkSphere.nAzimuth = nCheck;
        checkSphere.azinuthStep = M_2PI / nCheck;
        checkSphere.ComputeSphereDirections(*m_incidentLight);

        Arr2D checkLowM(nCheck + 1, nZen + 1, 4, 4); checkLowM.ClearArr();
        Arr2D checkLowMns(nCheck + 1, nZen + 1, 4, 4); checkLowMns.ClearArr();
        m_sphere = checkSphere;
        bool checkOk = HandleOrientationsToLocalGpu(prepared, start, count,
                                                    checkLowM, checkLowMns,
                                                    scale, waveIndex);
        m_sphere = fullSphere;
        if (!checkOk)
            return false;

        Arr2D checkM(nFull + 1, nZen + 1, 4, 4); checkM.ClearArr();
        Arr2D checkMns(nFull + 1, nZen + 1, 4, 4); checkMns.ClearArr();
        if (!computeNoShadow)
        {
            if (!fft_upsample_phi_arr2d(checkLowM, nCheck, nFull, nZen, checkM))
                return false;
        }
        else if (gpu_fft_pair_enabled())
        {
            if (!fft_upsample_phi_arr2d_pair(checkLowM, checkLowMns, nCheck,
                                             nFull, nZen, checkM, checkMns))
                return false;
        }
        else
        {
            if (!fft_upsample_phi_arr2d(checkLowM, nCheck, nFull, nZen, checkM))
                return false;
            if (!fft_upsample_phi_arr2d(checkLowMns, nCheck, nFull, nZen, checkMns))
                return false;
        }
        const FftCheckResult fullCheck = report_fft_check(
            fftM, checkM, nFull, nZen, "full");
        double estimatedError = fullCheck.EstimatedRelativeError();
        if (computeNoShadow)
        {
            const FftCheckResult noShadowCheck = report_fft_check(
                fftMns, checkMns, nFull, nZen, "no-shadow");
            estimatedError = std::max(
                estimatedError, noShadowCheck.EstimatedRelativeError());
        }
        const bool refine = m_fftTolerance > 0.0
            && estimatedError > m_fftTolerance;
        m_fftStatistics->RecordValidation(estimatedError, refine);
        if (refine)
        {
            fftM = checkM;
            if (computeNoShadow)
                fftMns = checkMns;
            std::fprintf(stderr,
                         "GPU FFT validation exceeded tolerance: estimate=%.6g, "
                         "tolerance=%.6g; using doubled direct Nphi=%d result.\n",
                         estimatedError, m_fftTolerance, nCheck);
        }
    }

    if (gpu_fft_adaptive_phi_enabled())
    {
        const double threshold = gpu_fft_adaptive_phi_threshold();
        const int maxRows = gpu_fft_adaptive_phi_max_rows();
        std::vector<int> rows = detect_fft_phi_spike_rows(fftM, nFull, nZen,
                                                          threshold, maxRows);
        if (!rows.empty())
        {
            ScatteringRange savedSphere = m_sphere;
            ScatteringRange rowSphere = fullSphere;
            rowSphere.isNonUniform = true;
            rowSphere.thetaValues.clear();
            rowSphere.thetaValues.reserve(rows.size());
            for (int t : rows)
                rowSphere.thetaValues.push_back(fullSphere.GetZenith(t));
            rowSphere.nAzimuth = nFull;
            rowSphere.azinuthStep = M_2PI / nFull;
            rowSphere.nZenith = (int)rowSphere.thetaValues.size() - 1;
            rowSphere.zenithStart = rowSphere.thetaValues.front();
            rowSphere.zenithEnd = rowSphere.thetaValues.back();
            rowSphere.zenithStep = rowSphere.nZenith > 0
                ? (rowSphere.zenithEnd - rowSphere.zenithStart) / rowSphere.nZenith
                : 0.0;
            rowSphere.ComputeSphereDirections(*m_incidentLight);

            Arr2D directM(nFull + 1, rows.size(), 4, 4); directM.ClearArr();
            Arr2D directMns(nFull + 1, rows.size(), 4, 4); directMns.ClearArr();
            m_sphere = rowSphere;
            bool refineOk = HandleOrientationsToLocalGpu(prepared, start, count,
                                                         directM, directMns,
                                                         scale, waveIndex);
            m_sphere = savedSphere;
            if (!refineOk)
                return false;

            for (size_t i = 0; i < rows.size(); ++i)
            {
                copy_arr2d_theta_row(directM, (int)i, nFull, fftM, rows[i]);
                if (computeNoShadow)
                    copy_arr2d_theta_row(directMns, (int)i, nFull, fftMns, rows[i]);
            }

            std::fprintf(stderr,
                         "GPU FFT adaptive phi: refined %zu/%d theta rows at full Nphi=%d (threshold=%.3g):",
                         rows.size(), nZen + 1, nFull, threshold);
            for (int t : rows)
                std::fprintf(stderr, " %.6gdeg", RadToDeg(fullSphere.GetZenith(t)));
            std::fprintf(stderr, "\n");
        }
    }

    add_arr2d_inplace(fftM, nFull, nZen, localM);
    if (computeNoShadow)
        add_arr2d_inplace(fftMns, nFull, nZen, localM_noshadow);

    return true;
}

bool HandlerPO::HandleOrientationsToLocalGpuFftPhiMultiK(
                                                   const std::vector<PreparedOrientation> &prepared,
                                                   int start,
                                                   int count,
                                                   const std::vector<double> &scales,
                                                   double waveIndex,
                                                   std::vector<Arr2D> &localMs)
{
    auto failFft = [](const char *where) {
        if (gpu_fft_debug_enabled())
            std::fprintf(stderr, "GPU FFT multik failed at %s\n", where);
        return false;
    };
    if (!gpu_multik_full_enabled())
        return failFft("disabled");
    if (!isCoh || ComputeNoShadow())
        return failFft("unsupported-mode");
    if (gpu_fft_check_enabled() || m_fftTolerance > 0.0
        || gpu_fft_adaptive_phi_enabled())
        return failFft("check-or-adaptive-enabled");

    const int nFull = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    int factor = choose_fft_phi_factor(nFull, m_fftPhiFactor);
    if (factor <= 1 || nFull < 32)
    {
        m_fftStatistics->RecordCall(nFull, nFull, 1);
        return HandleOrientationsToLocalGpuMultiK(prepared, start, count,
                                                 scales, waveIndex, localMs);
    }

    int nLow = nFull / factor;
    if (nLow < 16) nLow = std::min(nFull, 16);
    if (nLow >= nFull)
    {
        m_fftStatistics->RecordCall(nFull, nFull, 1);
        return HandleOrientationsToLocalGpuMultiK(prepared, start, count,
                                                 scales, waveIndex, localMs);
    }
    m_fftStatistics->RecordCall(nFull, nLow, factor);

    int thetaFactor = gpu_fft_theta_factor();
    int nZenLow = nZen;
    if (thetaFactor > 1)
    {
        if (m_sphere.isNonUniform || nZen < 32 || (nZen % thetaFactor) != 0)
            thetaFactor = 1;
        else
            nZenLow = std::max(2, nZen / thetaFactor);
    }

    static bool printed = false;
    if (!printed)
    {
        std::fprintf(stderr,
                     "GPU FFT multik angular interpolation: direct Nphi=%d, output Nphi=%d (factor=%d), "
                     "direct Ntheta=%d, output Ntheta=%d (factor=%d).\n",
                     nLow, nFull, factor, nZenLow + 1, nZen + 1,
                     thetaFactor);
        printed = true;
    }

    ScatteringRange fullSphere = m_sphere;
    ScatteringRange lowSphere = fullSphere;
    lowSphere.nAzimuth = nLow;
    lowSphere.azinuthStep = M_2PI / nLow;
    lowSphere.nZenith = nZenLow;
    lowSphere.zenithStep = (lowSphere.zenithEnd - lowSphere.zenithStart) / nZenLow;
    lowSphere.ComputeSphereDirections(*m_incidentLight);

    std::vector<Arr2D> lowMs;
    lowMs.reserve(scales.size());
    for (size_t s = 0; s < scales.size(); ++s)
    {
        lowMs.push_back(Arr2D(nLow + 1, nZenLow + 1, 4, 4));
        lowMs.back().ClearArr();
    }

    bool savedFft = m_fftEnabled;
    m_fftEnabled = false;
    m_sphere = lowSphere;
    bool ok = HandleOrientationsToLocalGpuMultiK(prepared, start, count,
                                                 scales, waveIndex, lowMs);
    m_sphere = fullSphere;
    m_fftEnabled = savedFft;
    if (!ok)
        return failFft("low-direct-multik");

    const bool timing = gpu_timing_enabled();
    const double tStart = timing ? gpu_now_ms() : 0.0;
    for (size_t s = 0; s < scales.size(); ++s)
    {
        const Arr2D *phiSource = &lowMs[s];
        Arr2D thetaM(nLow + 1, nZen + 1, 4, 4);
        if (thetaFactor > 1)
        {
            thetaM.ClearArr();
            if (!fft_upsample_theta_arr2d(lowMs[s], nLow, nZenLow, nZen,
                                          thetaM))
                return failFft("theta-upsample");
            phiSource = &thetaM;
        }
        if (!fft_upsample_phi_arr2d(*phiSource, nLow, nFull, nZen,
                                    localMs[s]))
            return failFft("phi-upsample");
    }
    if (timing)
        std::fprintf(stderr,
                     "GPU timing fft_multik sizes=%zu nLow=%d nFull=%d nZenLow=%d nZen=%d total=%.3fms\n",
                     scales.size(), nLow, nFull, nZenLow, nZen,
                     gpu_now_ms() - tStart);

    return true;
}

bool HandlerPO::HandleOrientationsToLocalGpuMultiK(const std::vector<PreparedOrientation> &prepared,
                                                   int start,
                                                   int count,
                                                   const std::vector<double> &scales,
                                                   double waveIndex,
                                                   std::vector<Arr2D> &localMs)
{
    auto failMultiK = [](const char *where) {
        if (gpu_fft_debug_enabled())
            std::fprintf(stderr, "GPU multik failed at %s\n", where);
        return false;
    };
    if (!gpu_multik_full_enabled())
        return failMultiK("disabled");
    if (!isCoh || ComputeNoShadow() || m_fftEnabled)
        return failMultiK("unsupported-mode");
    if (count <= 0 || scales.empty())
        return true;
    if (localMs.size() < scales.size())
        return failMultiK("local-output-size");

    const int nOrient = count;
    const int nSizes = (int)scales.size();
    const int nAz = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    const int gridCount = nAz * (nZen + 1);
    size_t nBeams = 0;
    for (int oi = 0; oi < nOrient; ++oi)
    {
        const PreparedOrientation &po = prepared[start + oi];
        for (const PreparedBeam &pb : po.beams)
        {
            if (!pb.edgeData.valid || pb.edgeData.nVertices <= 0 || pb.edgeData.nVertices > 32)
                return failMultiK("bad-edge-data");
            ++nBeams;
        }
    }
    if (nBeams == 0)
        return true;

    const bool timing = gpu_timing_enabled();
    const double tStart = timing ? gpu_now_ms() : 0.0;
    double tPack = 0.0, tEnsure = 0.0, tGrid = 0.0;
    double tCopy = 0.0, tKernel = 0.0, tD2h = 0.0, tAdd = 0.0;

    GpuWorkspace &ws = g_gpuWorkspace;
    double t0 = timing ? gpu_now_ms() : 0.0;
    ws.hBeams.resize(nBeams);
    ws.hWeights.assign(nOrient, 0.0);
    ws.hScales.resize(nSizes);
    ws.hBeamOffsets.assign(nOrient + 1, 0);
    size_t nAbsPaths = 0;
    for (int oi = 0; oi < nOrient; ++oi)
        for (const PreparedBeam &pb : prepared[start + oi].beams)
            nAbsPaths += pb.absorptionPaths.size();
    ws.hAbsPaths.clear();
    ws.hAbsPaths.reserve(nAbsPaths);
    for (int s = 0; s < nSizes; ++s)
        ws.hScales[s] = (GpuReal)scales[s];

    size_t bi = 0;
    for (int oi = 0; oi < nOrient; ++oi)
    {
        ws.hBeamOffsets[oi] = (int)bi;
        const PreparedOrientation &po = prepared[start + oi];
        ws.hWeights[oi] = po.sinZenith;
        for (const PreparedBeam &pb : po.beams)
        {
            GpuBeam &gb = ws.hBeams[bi++];
            pack_prepared_gpu_beam<GpuBeam, 32>(
                pb, oi, 1.0, 1.0, false, waveIndex,
                1.0, AbsorptionCoefficient(), gb);
            gb.absOffset = (int)ws.hAbsPaths.size();
            gb.absCount = (int)pb.absorptionPaths.size();
            for (double path : pb.absorptionPaths)
                ws.hAbsPaths.push_back(path);
        }
    }
    ws.hBeamOffsets[nOrient] = (int)bi;
    if (timing) tPack = gpu_now_ms() - t0;

    const size_t mCount = (size_t)nSizes * gridCount * 16;
    // Multi-size Mueller output is larger than the single-size batch planner
    // assumes. Decline the fused path before allocation if it would consume
    // the configured VRAM reserve; the caller can use the per-size path.
    size_t freeBytes = 0, totalBytes = 0;
    auto growth = [](size_t need, size_t cap, size_t bytes) -> size_t {
        return need > cap ? need * bytes : 0;
    };
    const size_t required =
        growth(nBeams, ws.beamCap, sizeof(GpuBeam))
        + growth(ws.hWeights.size(), ws.weightsCap, sizeof(GpuReal))
        + growth(ws.hScales.size(), ws.scalesCap, sizeof(GpuReal))
        + growth(ws.hAbsPaths.size(), ws.absPathsCap, sizeof(double))
        + growth(ws.hBeamOffsets.size(), ws.beamOffsetsCap, sizeof(int))
        + growth((size_t)nZen + 1, ws.sinThetaCap, sizeof(GpuReal))
        + growth((size_t)nZen + 1, ws.cosThetaCap, sizeof(GpuReal))
        + growth(nAz, ws.sinPhiCap, sizeof(GpuReal))
        + growth(nAz, ws.cosPhiCap, sizeof(GpuReal))
        + growth((size_t)gridCount * 3, ws.vfCap, sizeof(GpuReal))
        + growth(mCount, ws.mCap, sizeof(GpuReal));
    if (cudaMemGetInfo(&freeBytes, &totalBytes) != cudaSuccess
        || required > (size_t)(freeBytes * gpu_memory_fraction()))
        return failMultiK("memory-budget");
    // This path repacks the shared beam buffer in unscaled coordinates.
    ws.packedCacheValid = false;
    t0 = timing ? gpu_now_ms() : 0.0;
    if (!ensure_device_capacity(ws.beams, ws.beamCap, nBeams)) return failMultiK("alloc-beams");
    if (!ensure_device_capacity(ws.weights, ws.weightsCap, ws.hWeights.size())) return failMultiK("alloc-weights");
    if (!ensure_device_capacity(ws.scales, ws.scalesCap, ws.hScales.size())) return failMultiK("alloc-scales");
    if (!ensure_device_capacity(ws.absPaths, ws.absPathsCap, ws.hAbsPaths.size())) return failMultiK("alloc-abs-paths");
    if (!ensure_device_capacity(ws.beamOffsets, ws.beamOffsetsCap, ws.hBeamOffsets.size())) return failMultiK("alloc-offsets");
    if (!ensure_device_capacity(ws.sinTheta, ws.sinThetaCap, (size_t)nZen + 1)) return failMultiK("alloc-sintheta");
    if (!ensure_device_capacity(ws.cosTheta, ws.cosThetaCap, (size_t)nZen + 1)) return failMultiK("alloc-costheta");
    if (!ensure_device_capacity(ws.sinPhi, ws.sinPhiCap, (size_t)nAz)) return failMultiK("alloc-sinphi");
    if (!ensure_device_capacity(ws.cosPhi, ws.cosPhiCap, (size_t)nAz)) return failMultiK("alloc-cosphi");
    if (!ensure_device_capacity(ws.vf, ws.vfCap, (size_t)gridCount * 3)) return failMultiK("alloc-vf");
    if (!ensure_device_capacity(ws.m, ws.mCap, mCount)) return failMultiK("alloc-mueller");
    if (timing) tEnsure = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    const double gridSignature = gpu_grid_signature(m_sphere, nZen);
    // Adaptive theta subsets must not rely on a floating weighted-sum signature.
    if (m_sphere.isNonUniform || ws.gridNAz != nAz || ws.gridNZen != nZen || fabs(ws.gridSignature - gridSignature) > 1e-12)
    {
        std::vector<GpuReal> hSinTheta(nZen + 1), hCosTheta(nZen + 1);
        for (int t = 0; t <= nZen; ++t)
        {
            // By default, round only the sine and cosine. Rounding the
            // angle first moved FP32 directions by up to 2e-7 rad (near 180 deg).
            const GpuGridRadians theta = gpu_theta(m_sphere, t);
            hSinTheta[t] = (GpuReal)sin(theta);
            hCosTheta[t] = (GpuReal)cos(theta);
        }
        std::vector<GpuReal> hSinPhi(nAz), hCosPhi(nAz);
        for (int p = 0; p < nAz; ++p)
        {
            const GpuGridRadians phi = p * m_sphere.azinuthStep;
            hSinPhi[p] = (GpuReal)sin(phi);
            hCosPhi[p] = (GpuReal)cos(phi);
        }
        std::vector<GpuReal> hVf((size_t)gridCount * 3);
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t <= nZen; ++t)
            {
                int grid = p * (nZen + 1) + t;
                Point3d &v = m_sphere.vf[p][t];
                hVf[grid * 3 + 0] = v.x;
                hVf[grid * 3 + 1] = v.y;
                hVf[grid * 3 + 2] = v.z;
            }
        if (cudaMemcpy(ws.sinTheta, hSinTheta.data(), hSinTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-sintheta");
        if (cudaMemcpy(ws.cosTheta, hCosTheta.data(), hCosTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-costheta");
        if (cudaMemcpy(ws.sinPhi, hSinPhi.data(), hSinPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-sinphi");
        if (cudaMemcpy(ws.cosPhi, hCosPhi.data(), hCosPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-cosphi");
        if (cudaMemcpy(ws.vf, hVf.data(), hVf.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-vf");
        ws.gridNAz = nAz;
        ws.gridNZen = nZen;
        ws.gridSignature = gridSignature;
    }
    if (timing) tGrid = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    if (cudaMemcpy(ws.beams, ws.hBeams.data(), ws.hBeams.size() * sizeof(GpuBeam), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-beams");
    if (cudaMemcpy(ws.weights, ws.hWeights.data(), ws.hWeights.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-weights");
    if (cudaMemcpy(ws.scales, ws.hScales.data(), ws.hScales.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-scales");
    if (!ws.hAbsPaths.empty()
        && cudaMemcpy(ws.absPaths, ws.hAbsPaths.data(),
                      ws.hAbsPaths.size() * sizeof(double),
                      cudaMemcpyHostToDevice) != cudaSuccess)
        return failMultiK("copy-abs-paths");
    if (cudaMemcpy(ws.beamOffsets, ws.hBeamOffsets.data(), ws.hBeamOffsets.size() * sizeof(int), cudaMemcpyHostToDevice) != cudaSuccess) return failMultiK("copy-offsets");
    if (cudaMemset(ws.m, 0, mCount * sizeof(GpuReal)) != cudaSuccess) return failMultiK("memset-m");
    if (timing) tCopy = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    int block = gpu_block_size();
    long long total = (long long)nSizes * nOrient * gridCount;
    int kernelGrid = (int)((total + block - 1) / block);
    // The optional cache must fit beside the already allocated diffraction
    // workspace. If it cannot, keep the identical on-the-fly FP64 calculation.
    const size_t phaseCount = (size_t)nSizes * nBeams;
    size_t phaseFree = 0, phaseTotal = 0;
    bool cachePhase = gpu_multik_phase_cache_enabled();
    if (cachePhase && phaseCount > ws.phasedJonesCap)
    {
        cachePhase = cudaMemGetInfo(&phaseFree, &phaseTotal) == cudaSuccess
            && phaseCount <= (size_t)(phaseFree * gpu_memory_fraction())
                                / sizeof(GpuPhasedJones);
        if (cachePhase)
        {
            cachePhase = ensure_device_capacity(ws.phasedJones,
                ws.phasedJonesCap, phaseCount);
            if (!cachePhase)
                cudaGetLastError(); // Optional allocation failure is recoverable.
        }
    }
    if (cachePhase)
    {
        prepare_multik_jones_kernel<<<(phaseCount + block - 1) / block, block>>>(
            ws.beams, nBeams, ws.scales, nSizes, m_waveIndex,
            ws.hAbsPaths.empty() ? nullptr : ws.absPaths,
            (GpuReal)AbsorptionCoefficient(), ws.phasedJones);
        if (!gpu_report_cuda_error(cudaGetLastError(), "multik phase preparation"))
            return failMultiK("prepare-phases");
        diffraction_grid_mueller_multik_kernel<true><<<kernelGrid, block>>>(
        ws.beams, ws.phasedJones, nBeams,
        ws.beamOffsets, ws.sinTheta, ws.cosTheta, ws.sinPhi,
        ws.cosPhi, ws.vf, ws.weights, ws.scales,
        ws.hAbsPaths.empty() ? nullptr : ws.absPaths,
        nAz, nZen, nOrient, nSizes,
        m_waveIndex, m_wi2, gpu_effective_eps1(m_eps1), m_eps2,
        real(m_complWave), imag(m_complWave),
        real(m_invComplWave), imag(m_invComplWave),
        m_legacySign ? 1 : 0, (GpuReal)AbsorptionCoefficient(), ws.m);
    }
    else
    {
        diffraction_grid_mueller_multik_kernel<false><<<kernelGrid, block>>>(
        ws.beams, nullptr, nBeams,
        ws.beamOffsets, ws.sinTheta, ws.cosTheta, ws.sinPhi,
        ws.cosPhi, ws.vf, ws.weights, ws.scales,
        ws.hAbsPaths.empty() ? nullptr : ws.absPaths,
        nAz, nZen, nOrient, nSizes,
        m_waveIndex, m_wi2, gpu_effective_eps1(m_eps1), m_eps2,
        real(m_complWave), imag(m_complWave),
        real(m_invComplWave), imag(m_invComplWave),
        m_legacySign ? 1 : 0, (GpuReal)AbsorptionCoefficient(), ws.m);
    }
    cudaError_t err = cudaGetLastError();
    if (!gpu_report_cuda_error(err, "multik diffraction kernel launch"))
        return failMultiK("kernel-launch");
    if (timing)
    {
        err = cudaDeviceSynchronize();
        if (!gpu_report_cuda_error(err, "multik diffraction kernel sync"))
            return failMultiK("kernel-sync");
        tKernel = gpu_now_ms() - t0;
    }

    t0 = timing ? gpu_now_ms() : 0.0;
    ws.hM.resize(mCount);
    if (cudaMemcpy(ws.hM.data(), ws.m, mCount * sizeof(GpuReal), cudaMemcpyDeviceToHost) != cudaSuccess)
        return failMultiK("copy-m-host");
    if (timing) tD2h = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    for (int s = 0; s < nSizes; ++s)
    {
        const size_t sizeBase = (size_t)s * gridCount * 16;
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t <= nZen; ++t)
            {
                int grid = p * (nZen + 1) + t;
                const GpuReal *m = &ws.hM[sizeBase + (size_t)grid * 16];
                double *cell = localMs[s].RawCell(p, t);
                for (int k = 0; k < 16; ++k)
                    cell[k] += m[k];
            }
    }
    if (timing)
    {
        tAdd = gpu_now_ms() - t0;
        std::fprintf(stderr,
                     "GPU timing multik orient=%d sizes=%d beams=%zu nAz=%d nZen=%d pack=%.3fms ensure=%.3fms grid=%.3fms copy=%.3fms kernels=%.3fms d2h=%.3fms add=%.3fms total=%.3fms\n",
                     nOrient, nSizes, nBeams, nAz, nZen, tPack, tEnsure,
                     tGrid, tCopy, tKernel, tD2h, tAdd, gpu_now_ms() - tStart);
    }
    return true;
}

#include "GpuBeamReuse.inc"

bool HandlerPO::HandleOrientationsToLocalGpu(const std::vector<PreparedOrientation> &prepared,
                                             int start,
                                             int count,
                                             Arr2D &localM,
                                             Arr2D &localM_noshadow,
                                             double scale,
                                             double waveIndex)
{
    // Take the transfer once. Nested aperture-fallback calls are ordinary
    // independent batches and must never publish an incomplete packet.
    auto* transfer=GpuBeamReuse::pending;
    GpuBeamReuse::pending=nullptr;
    const auto* replay=transfer && transfer->read ? transfer->packet : nullptr;
    auto failDirect = [](const char *where) {
        if (gpu_fft_debug_enabled())
            std::fprintf(stderr, "GPU direct failed at %s\n", where);
        return false;
    };
    // Paired-depth request of TryHandleOrientationsToLocalGpuPaired, consumed
    // by this call only: nested calls (CPU aperture fallback) are plain ones.
    // While paired->used is false, nothing has been accumulated.
    PairedPassState *const paired = g_gpuPaired;
    g_gpuPaired = nullptr;
    if (start < 0 || count < 0 || start > (int)prepared.size())
        return failDirect("bad-range");
    const int nOrient = std::min(count, (int)prepared.size() - start);
    const int nAz = m_sphere.nAzimuth;
    const int nZen = m_sphere.nZenith;
    const int gridCount = nAz * (nZen + 1);
    if (nOrient == 0 || gridCount == 0)
        return true;
    const bool quadrature=!m_quadraturePhi.empty();
    if (quadrature && (nAz!=1 || int(m_quadraturePhi.size())!=gridCount || paired))
        return failDirect("invalid-azimuth-quadrature");
    const bool computeNoShadow = ComputeNoShadow();

    const bool prism=prepared[start].prismFrame!=nullptr;
    if(prism && (!isCoh || computeNoShadow || quadrature))return failDirect("invalid-prism-grid");
    // The regular two-pass paired-depth fallback preserves the same
    // incident and detector sample in both depths.
    if(prism && paired)return true;
    if (!paired && !g_gpuMultiWorker && !g_gpuFftLowDirect)
    {
        const int nDevices = gpu_multi_device_count(nOrient);
        if (nDevices > 1)
        {
            int savedDevice = 0;
            cudaGetDevice(&savedDevice);
            static bool printedMulti = false;
            if (!printedMulti || gpu_multi_debug_enabled())
            {
                std::fprintf(stderr,
                             "GPU multi-device: using %d visible CUDA devices for %d orientations in this batch "
                             "(disable with MBS_GPU_MULTI=0, cap with MBS_GPU_MULTI_MAX=N).\n",
                             nDevices, nOrient);
                printedMulti = true;
            }

            std::vector<Arr2D> partialM;
            std::vector<Arr2D> partialMns;
            partialM.reserve(nDevices);
            partialMns.reserve(nDevices);
            for (int i = 0; i < nDevices; ++i)
            {
                partialM.emplace_back(nAz + 1, nZen + 1, 4, 4);
                partialM.back().ClearArr();
                if (computeNoShadow)
                {
                    partialMns.emplace_back(nAz + 1, nZen + 1, 4, 4);
                    partialMns.back().ClearArr();
                }
                else
                {
                    partialMns.emplace_back(0, 0, 0, 0);
                }
            }

            std::vector<std::future<bool>> jobs;
            jobs.reserve(nDevices);
            for (int dev = 0; dev < nDevices; ++dev)
            {
                const int begin = start + (nOrient * dev) / nDevices;
                const int end = start + (nOrient * (dev + 1)) / nDevices;
                const int subCount = end - begin;
                jobs.push_back(std::async(std::launch::async,
                    [this, &prepared, &partialM, &partialMns, dev, begin, subCount,
                     scale, waveIndex]() -> bool {
                        if (subCount <= 0)
                            return true;
                        int savedWorkerDevice = 0;
                        cudaGetDevice(&savedWorkerDevice);
                        if (cudaSetDevice(dev) != cudaSuccess)
                            return false;
                        struct MultiWorkerGuard
                        {
                            int savedDevice;
                            explicit MultiWorkerGuard(int device)
                                : savedDevice(device)
                            {
                                g_gpuMultiWorker = true;
                            }
                            ~MultiWorkerGuard()
                            {
                                g_gpuMultiWorker = false;
                                cudaSetDevice(savedDevice);
                            }
                        } guard(savedWorkerDevice);
                        bool ok = this->HandleOrientationsToLocalGpu(
                            prepared, begin, subCount, partialM[dev],
                            partialMns[dev], scale, waveIndex);
                        return ok;
                    }));
            }

            bool ok = true;
            for (auto &job : jobs)
                ok = job.get() && ok;
            cudaSetDevice(savedDevice);
            if (!ok)
                return false;

            for (int dev = 0; dev < nDevices; ++dev)
            {
                add_arr2d_inplace(partialM[dev], nAz, nZen, localM);
                if (computeNoShadow)
                    add_arr2d_inplace(partialMns[dev], nAz, nZen, localM_noshadow);
            }
            return true;
        }
    }

    GpuWorkspace &ws = g_gpuWorkspace;
    // A paired packing is never cached and never reused as a plain one: the
    // paired entry point requires g_gpuPackCacheToken == 0, and the cache
    // below is only marked valid for a nonzero token.
    const int warpBeamsMode = gpu_warp_beams_mode();
    const int block = gpu_block_size();
    const bool wideVoltaGrid = warpBeamsMode < 0 && isCoh && !paired
        && !computeNoShadow && !g_gpuFftLowDirect && gpu_wide_volta_grid(block, gridCount);
    const auto denseGridFor = [&](size_t beams) {
        return isCoh && !computeNoShadow
            && static_cast<long long>(nOrient) * gridCount <= 8192
            && beams / static_cast<size_t>(nOrient) >= 2048;
    };
    // One trace may be reused across angular grids. Crossing the layout
    // threshold requires fresh packing even when the beam token matches.
    // In particular CUDA 12.0 switches from split beam4+8 to unsplit warp
    // packing on short, dense grids. The two offset tables are incompatible.
    const bool reusePacked = replay || (!paired && g_gpuPackCacheToken != 0
        && ws.packedCacheValid
        && ws.packedWideVoltaGrid == wideVoltaGrid
        && ws.packedCacheToken == g_gpuPackCacheToken
        && ws.packedStart == start
        && ws.packedOrientCount == nOrient
        && ws.packedDenseCoherentGrid == denseGridFor(ws.packedBeamCount)
        && ws.packedScale == scale
        && ws.packedWaveIndex == waveIndex);

    const bool timing = gpu_timing_enabled();
    const double tStart = timing ? gpu_now_ms() : 0.0;
    double tCount = 0.0, tPack = 0.0, tEnsure = 0.0, tGrid = 0.0;
    double tCopy = 0.0, tKernel = 0.0, tD2h = 0.0, tAdd = 0.0;
    double tPackLoop=0;
    const GpuUploadTimings uploadBefore=ws.uploadBudget.timings;

    std::vector<int> compactVertexCounts(
        reusePacked ? 0 : (size_t)nOrient * 9, 0);
    size_t nBeams = reusePacked ? ws.packedBeamCount : 0;
    size_t nBeams4 = reusePacked ? ws.packedBeam4Count : 0;
    size_t nBeams8 = reusePacked ? ws.packedBeam8Count : 0;
    size_t nBeamsLarge = reusePacked ? ws.packedLargeBeamCount : 0;
    bool allBeam8 = reusePacked ? ws.packedAllBeam8 : true;
    bool compactAllAtLeast3 = reusePacked
        ? ws.packedCompactAllAtLeast3 : true;
    int maxBeamVertices = reusePacked ? ws.packedMaxBeamVertices : 0;
    if(replay) {
        nBeams4=replay->count4;
        nBeams8=replay->count8;
        nBeamsLarge=replay->large;
        nBeams=nBeams8+nBeamsLarge;
        allBeam8=!nBeamsLarge;
        compactAllAtLeast3=true;
        maxBeamVertices=replay->vertices;
    }
    // Paired pass: the same counts restricted to the lower-depth beams; slot 0
    // of each orientation counts its lower generic (more than 8 vertices) beams.
    std::vector<int> pairedLowerCounts(paired ? (size_t)nOrient * 9 : 0, 0);
    if (!reusePacked)
    {
        for (int oi = 0; oi < nOrient; ++oi)
        {
            const PreparedOrientation &po = prepared[start + oi];
            for (const PreparedBeam &pb : po.beams)
            {
                if (paired && pb.edgeData.valid && pb.edgeData.nVertices > 0
                    && pb.edgeData.nVertices <= 32
                    && paired_lower_beam(pb, paired->depth))
                {
                    const int nv = pb.edgeData.nVertices;
                    ++pairedLowerCounts[(size_t)oi * 9 + (nv > 8 ? 0 : nv)];
                    ++paired->lowerBeams;
                }
                if (!pb.edgeData.valid || pb.edgeData.nVertices <= 0
                    || pb.edgeData.nVertices > 32)
                {
                    // The paired entry point checks every beam first, so this
                    // is not reached in a paired call; decline it untouched.
                    if (paired)
                        return true;
                    // The quadrature caller checks every aperture before
                    // submission. The rectangular CPU fallback needs a full
                    // scattering sphere and cannot consume flattened rows.
                    if (quadrature) return failDirect("invalid-quadrature-aperture");
                    // The fixed-size CUDA aperture representation cannot cover
                    // every clipped polygon. Keep the ENTIRE orientation on
                    // CPU: adding a single beam's Mueller matrix would lose its
                    // coherent cross terms with the other beams.
                    const int bad = start + oi;
                    std::fprintf(stderr,
                        "GPU aperture fallback: orientation-in-chunk=%d "
                        "edge-valid=%d prepared-vertices=%d source-vertices=%d; "
                        "complete coherent orientation evaluated on CPU\n",
                        bad, (int)pb.edgeData.valid, pb.edgeData.nVertices,
                        pb.fallback ? pb.fallback->beam.nVertices : -1);
                    if (oi > 0 && !HandleOrientationsToLocalGpu(
                            prepared, start, oi, localM, localM_noshadow,
                            scale, waveIndex))
                        return false;

                    std::vector<Arr2DC> cpuJ, cpuJns;
                    cpuJ.emplace_back(nAz + 1, nZen + 1, 2, 2);
                    cpuJ.back().ClearArr();
                    if (computeNoShadow)
                    {
                        cpuJns.emplace_back(nAz + 1, nZen + 1, 2, 2);
                        cpuJns.back().ClearArr();
                    }
                    PreparedOrientation scaledOrientation;
                    const PreparedOrientation *cpuSource = &prepared[bad];
                    if (scale != 1.0 || waveIndex != 0.0)
                    {
                        scaledOrientation = prepared[bad];
                        for (PreparedBeam &beam : scaledOrientation.beams)
                            beam.Scale(scale, waveIndex > 0.0 ? waveIndex : m_waveIndex,
                                       m_cAbs);
                        cpuSource = &scaledOrientation;
                    }
                    const PreparedOrientation &cpuOrientation = *cpuSource;
                    HandleBeamsToLocal(cpuOrientation, localM, cpuJ,
                                       computeNoShadow ? &cpuJns : nullptr);
                    AddToMuellerLocal(cpuJ, cpuOrientation.sinZenith,
                                      localM, nAz, nZen);
                    if (computeNoShadow)
                        AddToMuellerLocal(cpuJns, cpuOrientation.sinZenith,
                                          localM_noshadow, nAz, nZen);
                    const int remaining = nOrient - oi - 1;
                    return remaining == 0 || HandleOrientationsToLocalGpu(
                        prepared, bad + 1, remaining, localM, localM_noshadow,
                        scale, waveIndex);
                }
                maxBeamVertices = std::max(
                    maxBeamVertices, pb.edgeData.nVertices);
                if (pb.edgeData.nVertices > 8)
                {
                    allBeam8 = false;
                    ++nBeamsLarge;
                }
                else
                {
                    if (pb.edgeData.nVertices < 3)
                        compactAllAtLeast3 = false;
                    if (pb.edgeData.nVertices <= 4)
                        ++nBeams4;
                    ++nBeams8;
                    ++compactVertexCounts[(size_t)oi * 9
                                          + pb.edgeData.nVertices];
                }
                ++nBeams;
            }
        }
    }
    if (nBeams == 0)
        return true;
    if (timing) tCount = gpu_now_ms() - tStart;

    double t0 = timing ? gpu_now_ms() : 0.0;
    const bool scaleOnPack = (fabs(scale - 1.0) > 1e-15);
    const double scale2 = scale * scale;
    // The direct kernels reuse every packed coordinate for all scattering
    // directions. Store k*r once on the host so the hot beam-grid loop can
    // evaluate phases with k=1 without changing physical area or prefactors.
    const double packedPhaseScale = m_waveIndex;
    const GpuReal diffractionWaveIndex = 1.0;
    const GpuReal diffractionWi2 = 1.0;
    // Compact packing is valid only when the kernel selected below consumes
    // GpuBeam8. Keep the packing and kernel decisions coupled so diagnostic
    // overrides cannot pack one representation and launch the other.
    const int requestedFusedMueller = gpu_fused_mueller_mode();
    const int requestedStageMueller = gpu_stage_mueller_mode();
    const int requestedNoVertexCache = gpu_no_vertex_cache_mode();
    const int requestedNoAtomics = gpu_no_atomics_mode();
    const bool denseCoherentGrid = denseGridFor(nBeams);
    // CUDA 12.0 produced wrong partial fields for dense joined rosettes on
    // sm_86. Keep the warp packing and launch in agreement on that toolchain.
    constexpr int compilerVersion = 100 * __CUDACC_VER_MAJOR__ + __CUDACC_VER_MINOR__;
    constexpr bool segmentedFieldsSupported = compilerVersion >= 1208;
    const bool denseCuda120Warp = compilerVersion == 1200 && denseCoherentGrid
        && requestedStageMueller != 1 && warpBeamsMode < 0;
    // On wide FP64 V100 grids, one direction per thread plus separate
    // triangle/quad buckets is faster than a warp reducing each direction.
    // Select it before packing, only for the measured mixed layout.
    const bool voltaThread = wideVoltaGrid && requestedStageMueller != 1
        && compactAllAtLeast3 && nBeams4 > 0 && nBeams8 > nBeams4 && nBeamsLarge > 0
        && nBeams / static_cast<size_t>(nOrient) >= 4096 && gpu_compact_beam4_split_enabled();
    const bool warpBeamsEnabled = denseCuda120Warp || (!voltaThread && gpu_warp_beams_enabled());
    const bool canUseBeam8 = gpu_compact_beams_enabled()
        && !computeNoShadow
        && requestedNoAtomics != 0
        && requestedFusedMueller != 0
        // Compact staged output has a warp kernel only. The scalar staged
        // kernel reads GpuBeam, including on consumer GPUs whose default is
        // not warp-based; packing GpuBeam8 there leaves ws.beams invalid.
        && (requestedStageMueller != 1 || (allBeam8 && warpBeamsEnabled))
        && requestedNoVertexCache != 1;
    const bool packBeam8 = allBeam8 && canUseBeam8;
    const bool packMixedBeam8 = !allBeam8 && canUseBeam8
                             && requestedStageMueller != 1
                             && nBeams8 > 0 && nBeamsLarge > 0;
    const bool splitBeam4 = (packBeam8 || packMixedBeam8)
                         && gpu_compact_beam4_split_enabled()
                         && requestedStageMueller != 1
                         && !warpBeamsEnabled && nBeams4 > 0;
    const bool fixedBeam34 = splitBeam4 && compactAllAtLeast3;
    // The paired pass has a kernel only for the coherent split beam4+8
    // thread-reduction layout (with or without generic beams). With
    // canUseBeam8 and no no-shadow output the kernel selection below takes
    // fusedMueller, no staged output and no vertex-cache override; a warp
    // or segmented launch is excluded here. Any other layout declines the
    // batch before packing, and the caller runs the two plain passes.
    const bool pairedWarpBeams = warpBeamsMode >= 0 ? warpBeamsMode != 0 : warpBeamsEnabled;
    // Batches with generic (over 8 vertex) beams also keep the two passes:
    // the paired kernel's generic variants have not been run against FP64.
    const bool pairedPack = paired && isCoh && !computeNoShadow && splitBeam4
        && nBeamsLarge == 0
        && !pairedWarpBeams && !(segmentedFieldsSupported && denseCoherentGrid);
    if (paired && !pairedPack)
        return true;
    // A paired packing overwrites the host staging buffers that a cached plain
    // packing describes; drop that cache before any of them is touched, so a
    // later decline cannot leave it marked valid over different contents.
    if (pairedPack)
        ws.packedCacheValid = false;
    GpuUploadVector<GpuBeam> &hBeams = ws.hBeams;
    GpuUploadVector<GpuBeam4> &hBeams4 = ws.hBeams4;
    GpuUploadVector<GpuBeam8> &hBeams8 = ws.hBeams8;
    std::vector<GpuReal> &hWeights = ws.hWeights;
    std::vector<int> &hBeamOffsets = ws.hBeamOffsets;
    std::vector<int> &hBeamOffsets4 = ws.hBeamOffsets4;
    std::vector<int> &hBeamOffsets4Quad = ws.hBeamOffsets4Quad;
    std::vector<int> &hBeamOffsets8 = ws.hBeamOffsets8;
    if (!reusePacked)
    {
        if (splitBeam4)
        {
            hBeams4.resize(nBeams4);
            hBeams8.resize(nBeams8 - nBeams4);
            if (packMixedBeam8)
                hBeams.resize(nBeamsLarge);
        }
        else if (packBeam8)
            hBeams8.resize(nBeams);
        else if (packMixedBeam8)
        {
            hBeams8.resize(nBeams8);
            hBeams.resize(nBeamsLarge);
        }
        else
            hBeams.resize(nBeams);
        hWeights.assign(nOrient, 0.0);
        hBeamOffsets.assign(nOrient + 1, 0);
        if (splitBeam4)
        {
            hBeamOffsets4.assign(nOrient + 1, 0);
            if (fixedBeam34)
                hBeamOffsets4Quad.assign(nOrient, 0);
            hBeamOffsets8.assign(nOrient + 1, 0);
        }
        else if (packMixedBeam8)
            hBeamOffsets8.assign(nOrient + 1, 0);

        const bool beamStats = gpu_beam_stats_enabled();
        size_t statVertexHist[33] = {};
        size_t statExternal = 0, statInternal = 0;
        size_t statEdgesX = 0, statEdgesY = 0;
        size_t statMinBeams = (size_t)-1, statMaxBeams = 0;
        size_t bi = 0;
        size_t bi4 = 0;
        size_t bi8 = 0;
        size_t biLarge = 0;
        for (int oi = 0; oi < nOrient; ++oi)
        {
            hBeamOffsets[oi] = (int)(packMixedBeam8 ? biLarge : bi);
            if (splitBeam4)
            {
                hBeamOffsets4[oi] = (int)bi4;
                if (fixedBeam34)
                    hBeamOffsets4Quad[oi] = (int)(bi4
                        + compactVertexCounts[(size_t)oi * 9 + 1]
                        + compactVertexCounts[(size_t)oi * 9 + 2]
                        + compactVertexCounts[(size_t)oi * 9 + 3]);
                hBeamOffsets8[oi] = (int)bi8;
            }
            else if (packMixedBeam8)
                hBeamOffsets8[oi] = (int)bi8;
            const PreparedOrientation &po = prepared[start + oi];
            hWeights[oi] = po.sinZenith;
            if (beamStats)
            {
                const size_t beamsInOrient = po.beams.size();
                statMinBeams = std::min(statMinBeams, beamsInOrient);
                statMaxBeams = std::max(statMaxBeams, beamsInOrient);
            }
            if (beamStats)
            {
                for (const PreparedBeam &pb : po.beams)
                {
                    ++statVertexHist[pb.edgeData.nVertices];
                    if (pb.isExternal)
                        ++statExternal;
                    else
                        ++statInternal;
                    for (int e = 0; e < pb.edgeData.nVertices; ++e)
                    {
                        statEdgesX += pb.edgeData.edge_valid_x[e] ? 1 : 0;
                        statEdgesY += pb.edgeData.edge_valid_y[e] ? 1 : 0;
                    }
                }
            }
            const int *vertexCounts =
                &compactVertexCounts[(size_t)oi * 9];
            if (splitBeam4)
            {
                size_t compactCount = 0;
                for (int nv = 1; nv <= 4; ++nv)
                {
                    bi4 += vertexCounts[nv];
                    compactCount += vertexCounts[nv];
                }
                for (int nv = 5; nv <= 8; ++nv)
                {
                    bi8 += vertexCounts[nv];
                    compactCount += vertexCounts[nv];
                }
                if (packMixedBeam8)
                    biLarge += po.beams.size() - compactCount;
            }
            else if (packMixedBeam8)
            {
                size_t compactCount = 0;
                for (int nv = 1; nv <= 8; ++nv)
                    compactCount += vertexCounts[nv];
                bi8 += compactCount;
                biLarge += po.beams.size() - compactCount;
            }
            bi += po.beams.size();
        }
        hBeamOffsets[nOrient] = (int)(packMixedBeam8 ? biLarge : bi);
        if (splitBeam4)
        {
            hBeamOffsets4[nOrient] = (int)bi4;
            hBeamOffsets8[nOrient] = (int)bi8;
        }
        else if (packMixedBeam8)
            hBeamOffsets8[nOrient] = (int)bi8;

        // Paired pass: inside each bucket range of an orientation the lower
        // beams come first (in the same vertex-count order as a plain
        // packing of the lower set), then the extra beams in the same order.
        // beamOffsets4Quad becomes the first lower quad; pairedSplit holds
        // the end of the lower beam4 range, the first extra quad, the end of
        // the lower beam8 range and the end of the lower generic range.
        if (pairedPack)
        {
            ws.hPairedSplit.assign((size_t)nOrient * 4, 0);
            for (int oi = 0; oi < nOrient; ++oi)
            {
                const int *lowerCounts = &pairedLowerCounts[(size_t)oi * 9];
                const int *allCounts = &compactVertexCounts[(size_t)oi * 9];
                const int lowerQuad = hBeamOffsets4[oi]
                    + lowerCounts[1] + lowerCounts[2] + lowerCounts[3];
                const int lowerEnd4 = lowerQuad + lowerCounts[4];
                int *split = &ws.hPairedSplit[(size_t)oi * 4];
                split[0] = lowerEnd4;
                split[1] = lowerEnd4 + (allCounts[1] - lowerCounts[1])
                    + (allCounts[2] - lowerCounts[2])
                    + (allCounts[3] - lowerCounts[3]);
                split[2] = hBeamOffsets8[oi] + lowerCounts[5] + lowerCounts[6]
                    + lowerCounts[7] + lowerCounts[8];
                split[3] = packMixedBeam8 ? hBeamOffsets[oi] + lowerCounts[0] : 0;
                if (fixedBeam34)
                    hBeamOffsets4Quad[oi] = lowerQuad;
            }
        }

        if(g_gpuPackingWork){
            if(g_gpuPackingWork->begun||g_gpuPackingWork->start!=start||g_gpuPackingWork->count!=nOrient)
                throw std::runtime_error("GPU packing hook changed batch identity");
            g_gpuPackingWork->begun=true;g_gpuPackingWork->work->BeforePacking();
        }
        const double packLoopStarted=timing ? gpu_now_ms():0;
        int pairedLayoutError = 0;
#pragma omp parallel for schedule(static) if(nOrient > 1 && nBeams >= 4096 && !g_gpuMultiWorker)
        for (int oi = 0; oi < nOrient; ++oi)
        {
            size_t out = (size_t)hBeamOffsets[oi];
            size_t out8 = packMixedBeam8 ? (size_t)hBeamOffsets8[oi] : 0;
            const PreparedOrientation &po = prepared[start + oi];
            if (pairedPack)
            {
                // Two cursor sets: lower beams and extra beams. The beams are
                // selected by index in one pass; no PreparedBeam is copied.
                const int *allCounts = &compactVertexCounts[(size_t)oi * 9];
                const int *lowerCounts = &pairedLowerCounts[(size_t)oi * 9];
                const int *split = &ws.hPairedSplit[(size_t)oi * 4];
                size_t lower[9] = {}, extra[9] = {};
                lower[1] = (size_t)hBeamOffsets4[oi];
                extra[1] = (size_t)split[0];
                lower[5] = (size_t)hBeamOffsets8[oi];
                extra[5] = (size_t)split[2];
                for (int nv = 2; nv <= 8; ++nv)
                {
                    if (nv == 5)
                        continue;
                    lower[nv] = lower[nv - 1] + lowerCounts[nv - 1];
                    extra[nv] = extra[nv - 1] + (allCounts[nv - 1] - lowerCounts[nv - 1]);
                }
                size_t lowerLarge = out;
                size_t extraLarge = out + lowerCounts[0];
                for (const PreparedBeam &pb : po.beams)
                {
                    const int nv = pb.edgeData.nVertices;
                    size_t *cursor = paired_lower_beam(pb, paired->depth) ? lower : extra;
                    if (nv <= 4)
                        pack_prepared_gpu_compact_beam(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams4[cursor[nv]++]);
                    else if (nv <= 8)
                        pack_prepared_gpu_compact_beam(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams8[cursor[nv]++]);
                    else
                        pack_prepared_gpu_beam<GpuBeam, 32>(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams[cursor == lower ? lowerLarge++ : extraLarge++]);
                }
                // Every range must end exactly where the next one starts.
                const bool layoutOk = lower[4] == (size_t)split[0]
                    && extra[4] == (size_t)hBeamOffsets4[oi + 1]
                    && lower[8] == (size_t)split[2]
                    && extra[8] == (size_t)hBeamOffsets8[oi + 1]
                    && (!fixedBeam34 || (lower[3] == (size_t)hBeamOffsets4Quad[oi]
                                         && extra[3] == (size_t)split[1]))
                    && (!packMixedBeam8 || (lowerLarge == (size_t)split[3]
                                            && extraLarge == (size_t)hBeamOffsets[oi + 1]));
                if (!layoutOk)
                {
#pragma omp atomic write
                    pairedLayoutError = 1;
                }
            }
            else if (splitBeam4)
            {
                size_t cursor[9] = {};
                cursor[1] = (size_t)hBeamOffsets4[oi];
                for (int nv = 2; nv <= 4; ++nv)
                    cursor[nv] = cursor[nv - 1]
                        + compactVertexCounts[(size_t)oi * 9 + nv - 1];
                cursor[5] = (size_t)hBeamOffsets8[oi];
                for (int nv = 6; nv <= 8; ++nv)
                    cursor[nv] = cursor[nv - 1]
                        + compactVertexCounts[(size_t)oi * 9 + nv - 1];
                for (const PreparedBeam &pb : po.beams)
                {
                    const int nv = pb.edgeData.nVertices;
                    if (nv <= 4)
                        pack_prepared_gpu_compact_beam(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams4[cursor[nv]++]);
                    else if (nv <= 8)
                        pack_prepared_gpu_compact_beam(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams8[cursor[nv]++]);
                    else
                        pack_prepared_gpu_beam<GpuBeam, 32>(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams[out++]);
                }
            }
            else if (packBeam8 || packMixedBeam8)
            {
                // Stable bucket cursors retain the previous vertex-count
                // ordering while replacing eight complete list scans with a
                // single packing pass.
                size_t cursor[9] = {};
                cursor[1] = packBeam8 ? out : out8;
                for (int nv = 2; nv <= 8; ++nv)
                    cursor[nv] = cursor[nv - 1]
                        + compactVertexCounts[(size_t)oi * 9 + nv - 1];
                for (const PreparedBeam &pb : po.beams)
                {
                    const int nv = pb.edgeData.nVertices;
                    if (nv <= 8)
                    {
                        pack_prepared_gpu_compact_beam(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams8[cursor[nv]++]);
                    }
                    else
                    {
                        pack_prepared_gpu_beam<GpuBeam, 32>(
                            pb, oi, scale, scale2, scaleOnPack, waveIndex,
                            packedPhaseScale, AbsorptionCoefficient(),
                            hBeams[out++]);
                    }
                }
            }
            else
            {
                for (const PreparedBeam &pb : po.beams)
                {
                    pack_prepared_gpu_beam<GpuBeam, 32>(
                        pb, oi, scale, scale2, scaleOnPack, waveIndex,
                        packedPhaseScale, AbsorptionCoefficient(),
                        hBeams[out++]);
                }
            }
        }
        if(timing)tPackLoop=gpu_now_ms()-packLoopStarted;
        if (pairedLayoutError)
        {
            // Internal inconsistency of the paired layout: nothing has been
            // uploaded or accumulated yet, so decline and let the caller run
            // the two plain passes.
            std::fprintf(stderr, "GPU paired-depth pass: packing layout mismatch; "
                                 "using two separate passes for this batch\n");
            return true;
        }
        if(g_gpuPackingWork){g_gpuPackingWork->work->AfterPacking();g_gpuPackingWork->finished=true;}
        if (beamStats)
        {
            std::fprintf(stderr,
                         "GPU beam stats orient=%d beams=%zu beams/orient min=%zu mean=%.3f max=%zu external=%zu internal=%zu valid_edges_x/beams=%.3f valid_edges_y/beams=%.3f vertices:",
                         nOrient, nBeams,
                         statMinBeams == (size_t)-1 ? 0 : statMinBeams,
                         nBeams == 0 ? 0.0 : (double)nBeams / (double)nOrient,
                         statMaxBeams, statExternal, statInternal,
                         nBeams == 0 ? 0.0 : (double)statEdgesX / (double)nBeams,
                         nBeams == 0 ? 0.0 : (double)statEdgesY / (double)nBeams);
            for (int nv = 1; nv <= 32; ++nv)
                if (statVertexHist[nv] != 0)
                    std::fprintf(stderr, " %d:%zu", nv, statVertexHist[nv]);
            std::fprintf(stderr, "\n");
        }
    }
    if (timing) tPack = gpu_now_ms() - t0;

    const size_t jCount = (size_t)nOrient * gridCount * 8;
    const size_t mCount = (size_t)gridCount * 16;
    const int noAtomicsMode = gpu_no_atomics_mode();
    bool noAtomics = false;
    if (noAtomicsMode >= 0)
    {
        noAtomics = (noAtomicsMode != 0);
    }
    else if (!computeNoShadow)
    {
        // For full-only output the fused orientation-grid kernel avoids
        // large Jones buffers and a second Mueller pass. Short production
        // probes are consistently faster than the beam-grid atomics path.
        noAtomics = true;
    }
    else
    {
        size_t freeBytes = 0, totalBytes = 0;
        bool preferAtomics = false;
        if (cudaMemGetInfo(&freeBytes, &totalBytes) == cudaSuccess && freeBytes > 0)
        {
            const size_t jonesBytes =
                jCount * sizeof(GpuReal) * (computeNoShadow ? 2 : 1);
            const size_t muellerBytes =
                mCount * sizeof(GpuReal) * (computeNoShadow ? 2 : 1);
            const size_t beamBytes =
                (splitBeam4
                    ? nBeams4 * sizeof(GpuBeam4)
                        + (nBeams8 - nBeams4) * sizeof(GpuBeam8)
                        + nBeamsLarge * sizeof(GpuBeam)
                    : packMixedBeam8
                    ? nBeams8 * sizeof(GpuBeam8) + nBeamsLarge * sizeof(GpuBeam)
                    : nBeams * (packBeam8 ? sizeof(GpuBeam8) : sizeof(GpuBeam)))
                + hWeights.size() * sizeof(GpuReal)
                + hBeamOffsets.size() * sizeof(int)
                + (splitBeam4 ? hBeamOffsets4.size() * sizeof(int) : 0)
                + (fixedBeam34 ? hBeamOffsets4Quad.size() * sizeof(int) : 0)
                + ((splitBeam4 || packMixedBeam8)
                    ? hBeamOffsets8.size() * sizeof(int) : 0);
            const size_t gridBytes =
                ((size_t)nZen + 1) * 2 * sizeof(GpuReal)
                + (size_t)nAz * 2 * sizeof(GpuReal)
                + (size_t)gridCount * 3 * sizeof(GpuReal);
            const size_t needBytes =
                jonesBytes + muellerBytes + beamBytes + gridBytes + (128ULL << 20);
            preferAtomics = needBytes < (size_t)(freeBytes * gpu_memory_fraction());
        }
        noAtomics = !preferAtomics;
    }
    const int fusedMuellerMode = gpu_fused_mueller_mode();
    const bool fusedMueller = prism || !isCoh || (noAtomics && ((fusedMuellerMode >= 0)
        ? (fusedMuellerMode != 0)
        : true));
    const int stageMuellerMode = gpu_stage_mueller_mode();
    const bool stageMueller = !prism && isCoh && fusedMueller && !computeNoShadow && ((stageMuellerMode >= 0)
        ? (stageMuellerMode != 0)
        : false);
    const int noVertexCacheMode = gpu_no_vertex_cache_mode();
    const bool noVertexCache = (noVertexCacheMode >= 0)
        ? (noVertexCacheMode != 0)
        : false;
    const bool useBeam8 = packBeam8 && fusedMueller && !computeNoShadow
        && !noVertexCache;
    const bool useMixedBeam8 = packMixedBeam8 && fusedMueller && !computeNoShadow
        && !stageMueller && !noVertexCache;
    const bool autoIncoherentWarp = !isCoh
        && (long long)nOrient * gridCount <= 200000
        && nBeams >= (size_t)nOrient * 32;
    const bool preferWarpBeams = warpBeamsMode >= 0
        ? warpBeamsMode != 0
        : (isCoh ? warpBeamsEnabled : autoIncoherentWarp);
    const bool useWarpBeams = !prism && (useBeam8 || useMixedBeam8)
        && preferWarpBeams;
    t0 = timing ? gpu_now_ms() : 0.0;
    if (useBeam8)
    {
        if (splitBeam4)
        {
            if (!ensure_device_capacity(ws.beams4, ws.beam4Cap, nBeams4)) return failDirect("alloc-beams4");
            if (!ensure_device_capacity(ws.beams8, ws.beam8Cap, nBeams8 - nBeams4)) return failDirect("alloc-beams8");
        }
        else if (!ensure_device_capacity(ws.beams8, ws.beam8Cap, nBeams)) return failDirect("alloc-beams8");
    }
    else if (useMixedBeam8)
    {
        if (splitBeam4)
        {
            if (!ensure_device_capacity(ws.beams4, ws.beam4Cap, nBeams4)) return failDirect("alloc-beams4");
            if (!ensure_device_capacity(ws.beams8, ws.beam8Cap, nBeams8 - nBeams4)) return failDirect("alloc-beams8");
        }
        else if (!ensure_device_capacity(ws.beams8, ws.beam8Cap, nBeams8)) return failDirect("alloc-beams8");
        if (!ensure_device_capacity(ws.beams, ws.beamCap, nBeamsLarge)) return failDirect("alloc-beams");
    }
    else if (!ensure_device_capacity(ws.beams, ws.beamCap, nBeams)) return failDirect("alloc-beams");
    if(prism) {
        ws.hPrismFrames.resize(nOrient);
        for(int i=0;i<nOrient;++i) {
            const auto* frame=prepared[start+i].prismFrame;
            if(!frame)return failDirect("missing-prism-frame");
            ws.hPrismFrames[i]=*frame;
        }
        if(!ensure_device_capacity(ws.prismFrames,ws.prismFrameCap,size_t(nOrient)))
            return failDirect("alloc-prism");
        if(cudaMemcpy(ws.prismFrames,ws.hPrismFrames.data(),sizeof(PrismAzimuth::Frame)*nOrient,
                      cudaMemcpyHostToDevice)!=cudaSuccess)return failDirect("copy-prism");
    }
    if (!ensure_device_capacity(ws.weights, ws.weightsCap, hWeights.size())) return failDirect("alloc-weights");
    if (!ensure_device_capacity(ws.beamOffsets, ws.beamOffsetsCap, hBeamOffsets.size())) return failDirect("alloc-offsets");
    if (splitBeam4 && !ensure_device_capacity(ws.beamOffsets4, ws.beamOffsets4Cap, hBeamOffsets4.size())) return failDirect("alloc-offsets4");
    if (fixedBeam34 && !ensure_device_capacity(ws.beamOffsets4Quad, ws.beamOffsets4QuadCap, hBeamOffsets4Quad.size())) return failDirect("alloc-offsets4-quad");
    if ((splitBeam4 || useMixedBeam8) && !ensure_device_capacity(ws.beamOffsets8, ws.beamOffsets8Cap, hBeamOffsets8.size())) return failDirect("alloc-offsets8");
    if (!ensure_device_capacity(ws.sinTheta, ws.sinThetaCap, (size_t)nZen + 1)) return failDirect("alloc-sintheta");
    if (!ensure_device_capacity(ws.cosTheta, ws.cosThetaCap, (size_t)nZen + 1)) return failDirect("alloc-costheta");
    if (!ensure_device_capacity(ws.sinPhi, ws.sinPhiCap, (size_t)nAz)) return failDirect("alloc-sinphi");
    if (!ensure_device_capacity(ws.cosPhi, ws.cosPhiCap, quadrature ? (size_t)gridCount*2 : (size_t)nAz)) return failDirect("alloc-cosphi");
    if (!ensure_device_capacity(ws.vf, ws.vfCap, (size_t)gridCount * 3)) return failDirect("alloc-vf");
    if (!fusedMueller && !ensure_device_capacity(ws.j, ws.jCap, jCount)) return failDirect("alloc-jones");
    if (!fusedMueller && computeNoShadow && !ensure_device_capacity(ws.jNoShadow, ws.jNoShadowCap, jCount)) return failDirect("alloc-jones-ns");
    if (!ensure_device_capacity(ws.m, ws.mCap, mCount)) return failDirect("alloc-mueller");
    if (stageMueller && !ensure_device_capacity(ws.mOrient, ws.mOrientCap, (size_t)nOrient * gridCount * 16)) return failDirect("alloc-orient-mueller");
    if (computeNoShadow && !ensure_device_capacity(ws.mNoShadow, ws.mNoShadowCap, mCount)) return failDirect("alloc-mueller-ns");
    if (pairedPack && !ensure_device_capacity(ws.pairedSplit, ws.pairedSplitCap, ws.hPairedSplit.size())) return failDirect("alloc-paired-split");
    if (pairedPack && !ensure_device_capacity(ws.mPairedLower, ws.mPairedLowerCap, mCount)) return failDirect("alloc-paired-mueller");
    if (timing) tEnsure = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    const double gridSignature = quadrature ? 0. : gpu_grid_signature(m_sphere, nZen);
    if (quadrature || ws.gridNAz != nAz || ws.gridNZen != nZen || fabs(ws.gridSignature - gridSignature) > 1e-12)
    {
        std::vector<GpuReal> hSinTheta(nZen + 1), hCosTheta(nZen + 1);
        for (int t = 0; t <= nZen; ++t)
        {
            // By default, round only the sine and cosine. Rounding the
            // angle first moved FP32 directions by up to 2e-7 rad (near 180 deg).
            const GpuGridRadians theta = gpu_theta(m_sphere, t);
            hSinTheta[t] = (GpuReal)sin(theta);
            hCosTheta[t] = (GpuReal)cos(theta);
        }
        std::vector<GpuReal> hSinPhi(nAz), hCosPhi(quadrature ? 2*gridCount : nAz);
        std::vector<GpuReal> hVf(gridCount * 3);
        if (quadrature)
        {
            // Match ScatteringRange::ComputeSphereDirections at both
            // coordinate singularities. The incident basis is not a
            // direction-dependent azimuth basis at the poles.
            for (int t=0;t<gridCount;++t)
            {
                const double phi=m_quadraturePhi[t], theta=m_sphere.GetZenith(t);
                const double s=sin(phi), c=cos(phi);
                const GpuGridRadians angle=phi;
                hCosPhi[2*t]=(GpuReal)sin(angle);
                hCosPhi[2*t+1]=(GpuReal)cos(angle);
                const Point3d v=PoleMueller::IsForward(theta) ? m_incidentLight->polarizationBasis :
                    (PoleMueller::IsBackward(theta) ? -m_incidentLight->polarizationBasis : Point3d(-s,c,0));
                hVf[3*t]=v.x;
                hVf[3*t+1]=v.y;
                hVf[3*t+2]=v.z;
            }
        }
        else
        {
            for (int p = 0; p < nAz; ++p)
            {
                const GpuGridRadians phi = p * m_sphere.azinuthStep;
                hSinPhi[p] = (GpuReal)sin(phi);
                hCosPhi[p] = (GpuReal)cos(phi);
            }
            for (int p = 0; p < nAz; ++p)
                for (int t = 0; t <= nZen; ++t)
                {
                    int grid = p * (nZen + 1) + t;
                    Point3d &v = m_sphere.vf[p][t];
                    hVf[grid * 3 + 0] = v.x;
                    hVf[grid * 3 + 1] = v.y;
                    hVf[grid * 3 + 2] = v.z;
                }
        }

        if (cudaMemcpy(ws.sinTheta, hSinTheta.data(), hSinTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        if (cudaMemcpy(ws.cosTheta, hCosTheta.data(), hCosTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        if (cudaMemcpy(ws.sinPhi, hSinPhi.data(), hSinPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        if (cudaMemcpy(ws.cosPhi, hCosPhi.data(), hCosPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        if (cudaMemcpy(ws.vf, hVf.data(), hVf.size() * sizeof(GpuReal), cudaMemcpyHostToDevice) != cudaSuccess) return false;
        // A quadrature grid must never hit the rectangular cache.
        ws.gridNAz = quadrature ? -1 : nAz;
        ws.gridNZen = nZen;
        ws.gridSignature = gridSignature;
    }
    const GpuReal *gridSinPhi=quadrature ? nullptr : ws.sinPhi;
    if (timing) tGrid = gpu_now_ms() - t0;

    GpuBeamReuse::Binding binding(ws);
    if(transfer) {
        const bool compatible=fixedBeam34 && isCoh && (useBeam8 || useMixedBeam8)
            && !paired && !quadrature && !computeNoShadow && !useWarpBeams
            && !wideVoltaGrid && nBeams/size_t(nOrient)<2048 && !stageMueller && !noVertexCache
            && !g_gpuPackCacheToken && scale==1. && waveIndex==0.
            && start==0 && size_t(nOrient)==prepared.size();
        if(replay && (!compatible || replay->wave!=m_waveIndex))
            return failDirect("incompatible-replay");
        if(compatible) {
            if(!replay) {
                auto& b=*transfer->packet;
                b.count4=nBeams4; b.count8=nBeams8; b.large=nBeamsLarge;
                b.vertices=maxBeamVertices; b.wave=m_waveIndex;
            }
            binding.Bind(*transfer,nOrient);
        }
    }

    t0 = timing ? gpu_now_ms() : 0.0;
    // Metadata is pageable and must be submitted before the larger pinned
    // transfers. The default stream orders the uploads, diffraction and
    // blocking result copy. Drain on failure before any host slot is reused.
    struct DirectUpload {
        bool async, pending;
        ~DirectUpload(){ if(pending) cudaStreamSynchronize(0); }
        cudaError_t operator()(void *to,const void *from,size_t bytes) {
            if(!bytes)return cudaSuccess;
            if(!async)return cudaMemcpy(to,from,bytes,cudaMemcpyHostToDevice);
            pending=true;
            return cudaMemcpyAsync(to,from,bytes,cudaMemcpyHostToDevice,0);
        }
    } upload{fixedBeam34 && isCoh && !pairedPack && !g_gpuPackCacheToken,false};
    if (!reusePacked)
    {
        ws.packedCacheValid = false;
        if (upload(ws.weights, hWeights.data(), hWeights.size() * sizeof(GpuReal)) != cudaSuccess) return failDirect("copy-weights");
        if (upload(ws.beamOffsets, hBeamOffsets.data(), hBeamOffsets.size() * sizeof(int)) != cudaSuccess) return failDirect("copy-offsets");
        if (splitBeam4 && upload(ws.beamOffsets4, hBeamOffsets4.data(), hBeamOffsets4.size() * sizeof(int)) != cudaSuccess) return failDirect("copy-offsets4");
        if (fixedBeam34 && upload(ws.beamOffsets4Quad, hBeamOffsets4Quad.data(), hBeamOffsets4Quad.size() * sizeof(int)) != cudaSuccess) return failDirect("copy-offsets4-quad");
        if ((splitBeam4 || useMixedBeam8) && upload(ws.beamOffsets8, hBeamOffsets8.data(), hBeamOffsets8.size() * sizeof(int)) != cudaSuccess) return failDirect("copy-offsets8");
        if (pairedPack && upload(ws.pairedSplit, ws.hPairedSplit.data(), ws.hPairedSplit.size() * sizeof(int)) != cudaSuccess) return failDirect("copy-paired-split");
        if (useBeam8)
        {
            if (splitBeam4)
            {
                if (upload(ws.beams4, hBeams4.data(), hBeams4.size() * sizeof(GpuBeam4)) != cudaSuccess) return false;
                if (!hBeams8.empty()
                    && upload(ws.beams8, hBeams8.data(),
                                  hBeams8.size() * sizeof(GpuBeam8)) != cudaSuccess)
                    return false;
            }
            else if (upload(ws.beams8, hBeams8.data(), hBeams8.size() * sizeof(GpuBeam8)) != cudaSuccess) return false;
        }
        else if (useMixedBeam8)
        {
            if (splitBeam4)
            {
                if (upload(ws.beams4, hBeams4.data(), hBeams4.size() * sizeof(GpuBeam4)) != cudaSuccess) return false;
                if (!hBeams8.empty()
                    && upload(ws.beams8, hBeams8.data(),
                                  hBeams8.size() * sizeof(GpuBeam8)) != cudaSuccess)
                    return false;
            }
            else if (upload(ws.beams8, hBeams8.data(), hBeams8.size() * sizeof(GpuBeam8)) != cudaSuccess) return false;
            if (upload(ws.beams, hBeams.data(), hBeams.size() * sizeof(GpuBeam)) != cudaSuccess) return false;
        }
        else if (upload(ws.beams, hBeams.data(), hBeams.size() * sizeof(GpuBeam)) != cudaSuccess) return false;
        if (g_gpuPackCacheToken != 0 && !pairedPack)
        {
            ws.packedCacheToken = g_gpuPackCacheToken;
            ws.packedStart = start;
            ws.packedOrientCount = nOrient;
            ws.packedBeamCount = nBeams;
            ws.packedBeam4Count = nBeams4;
            ws.packedBeam8Count = nBeams8;
            ws.packedLargeBeamCount = nBeamsLarge;
            ws.packedMaxBeamVertices = maxBeamVertices;
            ws.packedAllBeam8 = allBeam8;
            ws.packedCompactAllAtLeast3 = compactAllAtLeast3;
            ws.packedWideVoltaGrid = wideVoltaGrid;
            ws.packedDenseCoherentGrid = denseCoherentGrid;
            ws.packedScale = scale;
            ws.packedWaveIndex = waveIndex;
            ws.packedCacheValid = true;
        }
    }
    if (!fusedMueller && cudaMemset(ws.j, 0, jCount * sizeof(GpuReal)) != cudaSuccess) return failDirect("memset-j");
    if (!fusedMueller && computeNoShadow && cudaMemset(ws.jNoShadow, 0, jCount * sizeof(GpuReal)) != cudaSuccess) return failDirect("memset-j-ns");
    if (cudaMemset(ws.m, 0, mCount * sizeof(GpuReal)) != cudaSuccess) return failDirect("memset-m");
    if (computeNoShadow && cudaMemset(ws.mNoShadow, 0, mCount * sizeof(GpuReal)) != cudaSuccess) return failDirect("memset-m-ns");
    if (pairedPack && cudaMemset(ws.mPairedLower, 0, mCount * sizeof(GpuReal)) != cudaSuccess) return failDirect("memset-paired-m");
    if (timing) tCopy = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    const int warpsPerBlock = block / 32;
    const bool useWarpGrid3D = useWarpBeams && gpu_warp_grid_3d_enabled()
        && nOrient <= 65535 && nAz <= 65535;
    const int threadThetaTile = 16;
    const int threadPhiTile = std::max(1, block / threadThetaTile);
    const long long threadGridActual =
        (long long)(nZen + 1) * nAz;
    const long long threadGridPadded =
        (long long)((nZen + threadThetaTile) / threadThetaTile)
        * threadThetaTile
        * ((nAz + threadPhiTile - 1) / threadPhiTile)
        * threadPhiTile;
    const int threadGrid3DMode = gpu_thread_grid_3d_mode();
    const bool threadGridPaddingOk =
        threadGridPadded * 100 <= threadGridActual * 115;
    const bool useThreadGrid3D = (useBeam8 || useMixedBeam8)
        && !useWarpBeams && !stageMueller
        && (threadGrid3DMode == 1
            || (threadGrid3DMode < 0 && block == 64
                && threadGridPaddingOk))
        && nOrient <= 65535 && nAz <= 65535;
    const dim3 warpGrid3D(
        (unsigned int)((nZen + warpsPerBlock) / warpsPerBlock),
        (unsigned int)nAz, (unsigned int)nOrient);
    const dim3 threadBlock3D(
        (unsigned int)threadThetaTile,
        (unsigned int)threadPhiTile, 1u);
    const dim3 threadGrid3D(
        (unsigned int)((nZen + threadThetaTile) / threadThetaTile),
        (unsigned int)((nAz + threadPhiTile - 1) / threadPhiTile),
        (unsigned int)nOrient);
    const dim3 incoherentCompactBlock = useThreadGrid3D
        ? threadBlock3D : dim3((unsigned int)block, 1u, 1u);
    const long long incoherentWarpThreads =
        (long long)nOrient * gridCount * 32;
    const dim3 incoherentWarpGrid = useWarpGrid3D
        ? warpGrid3D
        : dim3((unsigned int)((incoherentWarpThreads + block - 1) / block));
    long long diffractionTotal = (long long)((fusedMueller || noAtomics)
        ? nOrient : (int)nBeams) * gridCount;
    int diffractionGrid = (int)((diffractionTotal + block - 1) / block);
    int segments=0;
    // A few directions leave the scalar fused kernel with only a few blocks,
    // even if one orientation contains tens of thousands of apertures.
    if (!prism && segmentedFieldsSupported && denseCoherentGrid && (useBeam8 || useMixedBeam8)
        && splitBeam4 && fixedBeam34 && !stageMueller && !useWarpBeams) {
        const size_t cells=static_cast<size_t>(diffractionTotal);
        const size_t perOrientation=nBeams/nOrient;
        const int standard=BeamSegmentPlan::Standard(cells,perOrientation);
        int target=standard;
#if defined(MBS_GPU_PHASE_DS) && defined(MBS_GPU_FLOAT)
        if (!warpBeamsEnabled && warpBeamsMode<0 && block==64 && !pairedPack) {
            const int wide=BeamSegmentPlan::Consumer(cells,perOrientation);
            if (wide>standard) {
                const size_t elements=cells*wide*8;
                if (elements<=ws.jCap)
                    target=wide;
                else {
                    size_t available=0,total=0;
                    if (cudaMemGetInfo(&available,&total)==cudaSuccess &&
                        available*gpu_memory_fraction()>=(256ULL<<20)+(elements-ws.jCap)*sizeof(GpuReal))
                        target=wide;
                }
            }
        }
#endif
        // Allocation pressure must still allow the old segmented route.
        if (target>standard) {
            if (ensure_device_capacity(ws.j,ws.jCap,cells*target*8)) segments=target;
            else cudaGetLastError();
        }
        if (!segments && standard>=4) {
            if (ensure_device_capacity(ws.j,ws.jCap,cells*standard*8)) segments=standard;
            else cudaGetLastError();
        }
    }
    if (pairedPack && !(fusedMueller && !stageMueller && !useWarpBeams && segments == 0
                        && (useBeam8 || useMixedBeam8) && !noVertexCache))
    {
        // The early check above should make this unreachable. Nothing has
        // been accumulated and the pack cache is not valid: decline.
        std::fprintf(stderr, "GPU paired-depth pass: kernel selection mismatch; "
                             "using two separate passes for this batch\n");
        return true;
    }
    if(prism) {
        const int* offsets4=splitBeam4?ws.beamOffsets4:nullptr;
        const int* offsets8=(splitBeam4||useMixedBeam8)?ws.beamOffsets8:useBeam8?ws.beamOffsets:nullptr;
        auto kernel=useBeam8 ? &prism_azimuth_kernel<false> : &prism_azimuth_kernel<true>;
        kernel<<<diffractionGrid,block>>>(
            ws.beams4,offsets4,ws.beams8,offsets8,ws.beams,ws.beamOffsets,
            ws.prismFrames,ws.sinTheta,ws.cosTheta,gridSinPhi,ws.cosPhi,ws.vf,ws.weights,
            nAz,nZen+1,nOrient,diffractionWaveIndex,diffractionWi2,
            gpu_effective_eps1(m_eps1),m_eps2,real(m_complWave),imag(m_complWave),
            real(m_invComplWave),imag(m_invComplWave),m_legacySign?1:0,ws.m);
    }
    else
    if (pairedPack)
    {
        const dim3 pairedGrid = useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid);
        const dim3 pairedBlock = useThreadGrid3D ? threadBlock3D : dim3((unsigned int)block);
        const int *offsetsLarge = useMixedBeam8 ? ws.beamOffsets : nullptr;
        const int *offsetsQuad = fixedBeam34 ? ws.beamOffsets4Quad : nullptr;
        typedef decltype(&diffraction_grid_mueller_paired_kernel<false, false, false>) PairedKernel;
        PairedKernel kernel = nullptr;
        if (useThreadGrid3D)
        {
            if (fixedBeam34)
                kernel = useMixedBeam8 ? &diffraction_grid_mueller_paired_kernel<true, true, true>
                                       : &diffraction_grid_mueller_paired_kernel<true, true, false>;
            else
                kernel = useMixedBeam8 ? &diffraction_grid_mueller_paired_kernel<true, false, true>
                                       : &diffraction_grid_mueller_paired_kernel<true, false, false>;
        }
        else
        {
            if (fixedBeam34)
                kernel = useMixedBeam8 ? &diffraction_grid_mueller_paired_kernel<false, true, true>
                                       : &diffraction_grid_mueller_paired_kernel<false, true, false>;
            else
                kernel = useMixedBeam8 ? &diffraction_grid_mueller_paired_kernel<false, false, true>
                                       : &diffraction_grid_mueller_paired_kernel<false, false, false>;
        }
        kernel<<<pairedGrid, pairedBlock>>>(
            ws.beams4, ws.beamOffsets4, offsetsQuad,
            ws.beams8, ws.beamOffsets8,
            ws.beams, offsetsLarge, ws.pairedSplit,
            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
            ws.vf, ws.weights, nAz, nZen, nOrient,
            diffractionWaveIndex, diffractionWi2,
            gpu_effective_eps1(m_eps1), m_eps2,
            real(m_complWave), imag(m_complWave),
            real(m_invComplWave), imag(m_invComplWave),
            m_legacySign ? 1 : 0, ws.m, ws.mPairedLower);
    }
    else if (fusedMueller)
    {
        if (segments) {
            const dim3 segmentedGrid(diffractionGrid,segments);
            diffraction_grid_mueller_mixed8_kernel<true,true,false,true><<<segmentedGrid,block>>>(
                ws.beams4,ws.beamOffsets4,ws.beamOffsets4Quad,ws.beams8,ws.beamOffsets8,
                ws.beams, useMixedBeam8 ? ws.beamOffsets : nullptr,
                ws.sinTheta,ws.cosTheta,gridSinPhi,ws.cosPhi,ws.vf,ws.weights,
                nAz,nZen,nOrient,diffractionWaveIndex,diffractionWi2,gpu_effective_eps1(m_eps1),m_eps2,
                real(m_complWave),imag(m_complWave),real(m_invComplWave),imag(m_invComplWave),
                m_legacySign ? 1 : 0,ws.j);
            if (!gpu_report_cuda_error(cudaGetLastError(),"segmented Jones diffraction")) return false;
            sum_beam_segments_kernel<<<diffractionGrid,block>>>(ws.j,ws.weights,gridCount,nOrient,segments,ws.m);
            if (timing) std::fprintf(stderr,"coherent beam segments=%d beams=%zu directions=%d orientations=%d\n",
                                     segments,nBeams,gridCount,nOrient);
        }
        else if (!isCoh)
        {
            if (useWarpBeams)
            {
                if (useBeam8)
                {
                    if (splitBeam4 && fixedBeam34)
                        diffraction_grid_mueller_incoherent_warp_kernel<true, false, true><<<incoherentWarpGrid, block>>>(
                            ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                            ws.beams8, ws.beamOffsets8, nullptr, nullptr,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                            nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    else if (splitBeam4)
                        diffraction_grid_mueller_incoherent_warp_kernel<true, false, false><<<incoherentWarpGrid, block>>>(
                            ws.beams4, ws.beamOffsets4, nullptr,
                            ws.beams8, ws.beamOffsets8, nullptr, nullptr,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                            nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    else
                        diffraction_grid_mueller_incoherent_warp_kernel<false, false, false><<<incoherentWarpGrid, block>>>(
                            nullptr, nullptr, nullptr,
                            ws.beams8, ws.beamOffsets, nullptr, nullptr,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                            nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                }
                else if (splitBeam4 && fixedBeam34)
                    diffraction_grid_mueller_incoherent_warp_kernel<true, true, true><<<incoherentWarpGrid, block>>>(
                        ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                        nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
                else if (splitBeam4)
                    diffraction_grid_mueller_incoherent_warp_kernel<true, true, false><<<incoherentWarpGrid, block>>>(
                        ws.beams4, ws.beamOffsets4, nullptr,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                        nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
                else
                    diffraction_grid_mueller_incoherent_warp_kernel<false, true, false><<<incoherentWarpGrid, block>>>(
                        nullptr, nullptr, nullptr,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, useWarpGrid3D ? 1 : 0,
                        nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
            }
            else if (useBeam8)
            {
                if (splitBeam4)
                {
                    if (fixedBeam34)
                        diffraction_grid_mueller_incoherent_compact_kernel<true, false, true><<<
                            useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                            incoherentCompactBlock>>>(
                            ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                            ws.beams8, ws.beamOffsets8, nullptr, nullptr,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    else
                        diffraction_grid_mueller_incoherent_compact_kernel<true, false, false><<<
                            useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                            incoherentCompactBlock>>>(
                            ws.beams4, ws.beamOffsets4, nullptr,
                            ws.beams8, ws.beamOffsets8, nullptr, nullptr,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                }
                else
                    diffraction_grid_mueller_incoherent_compact_kernel<false, false, false><<<
                        useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                        incoherentCompactBlock>>>(
                        nullptr, nullptr, nullptr,
                        ws.beams8, ws.beamOffsets, nullptr, nullptr,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
            }
            else if (useMixedBeam8)
            {
                if (splitBeam4 && fixedBeam34)
                    diffraction_grid_mueller_incoherent_compact_kernel<true, true, true><<<
                        useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                        incoherentCompactBlock>>>(
                        ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
                else if (splitBeam4)
                    diffraction_grid_mueller_incoherent_compact_kernel<true, true, false><<<
                        useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                        incoherentCompactBlock>>>(
                        ws.beams4, ws.beamOffsets4, nullptr,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
                else
                    diffraction_grid_mueller_incoherent_compact_kernel<false, true, false><<<
                        useThreadGrid3D ? threadGrid3D : dim3((unsigned int)diffractionGrid),
                        incoherentCompactBlock>>>(
                        nullptr, nullptr, nullptr,
                        ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                        ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.m);
            }
            else if (computeNoShadow)
            {
                diffraction_grid_mueller_incoherent_kernel<true><<<diffractionGrid, block>>>(
                    ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta,
                    gridSinPhi, ws.cosPhi, ws.vf, ws.weights,
                    nAz, nZen, nOrient,
                    diffractionWaveIndex, diffractionWi2,
                    gpu_effective_eps1(m_eps1), m_eps2,
                    real(m_complWave), imag(m_complWave),
                    real(m_invComplWave), imag(m_invComplWave),
                    m_legacySign ? 1 : 0, ws.m, ws.mNoShadow);
            }
            else
            {
                diffraction_grid_mueller_incoherent_kernel<false><<<diffractionGrid, block>>>(
                    ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta,
                    gridSinPhi, ws.cosPhi, ws.vf, ws.weights,
                    nAz, nZen, nOrient,
                    diffractionWaveIndex, diffractionWi2,
                    gpu_effective_eps1(m_eps1), m_eps2,
                    real(m_complWave), imag(m_complWave),
                    real(m_invComplWave), imag(m_invComplWave),
                    m_legacySign ? 1 : 0, ws.m, nullptr);
            }
        }
        else if (computeNoShadow)
        {
            diffraction_grid_mueller_kernel<<<diffractionGrid, block>>>(
                ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                ws.vf, ws.weights, nAz, nZen, nOrient,
                diffractionWaveIndex, diffractionWi2,
                gpu_effective_eps1(m_eps1), m_eps2, real(m_complWave), imag(m_complWave),
                real(m_invComplWave), imag(m_invComplWave), m_legacySign ? 1 : 0,
                ws.m, ws.mNoShadow);
        }
        else
        {
            if (stageMueller)
            {
                if (useBeam8 && useWarpBeams)
                {
                    if (useWarpGrid3D)
                    {
                        diffraction_grid_mueller_full8_warp_stage_kernel<true><<<warpGrid3D, block>>>(
                            ws.beams8, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.mOrient);
                    }
                    else
                    {
                        const long long warpThreads =
                            (long long)nOrient * gridCount * 32;
                        const int warpGrid =
                            (int)((warpThreads + block - 1) / block);
                        diffraction_grid_mueller_full8_warp_stage_kernel<false><<<warpGrid, block>>>(
                            ws.beams8, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.mOrient);
                    }
                }
                else
                {
                    diffraction_grid_mueller_orient_kernel<<<diffractionGrid, block>>>(
                        ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta,
                        gridSinPhi, ws.cosPhi, ws.vf, ws.weights,
                        nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2,
                        real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave),
                        m_legacySign ? 1 : 0, ws.mOrient);
                }
                const long long reduceWarps = ((long long)gridCount + 1) / 2;
                const long long reduceThreads = reduceWarps * 32;
                const int reduceGrid =
                    (int)((reduceThreads + block - 1) / block);
                reduce_mueller_orient_warp_kernel<<<reduceGrid, block>>>(
                    ws.mOrient, nOrient, gridCount, ws.m);
            }
            else if (useBeam8)
            {
                if (useWarpBeams)
                {
                    if (useWarpGrid3D)
                    {
                        diffraction_grid_mueller_full8_warp_kernel<true><<<warpGrid3D, block>>>(
                            ws.beams8, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    }
                    else
                    {
                        const long long warpThreads =
                            (long long)nOrient * gridCount * 32;
                        const int warpGrid =
                            (int)((warpThreads + block - 1) / block);
                        diffraction_grid_mueller_full8_warp_kernel<false><<<warpGrid, block>>>(
                            ws.beams8, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    }
                }
                else
                {
                    if (useThreadGrid3D)
                    {
                        if (splitBeam4)
                        {
                            if (fixedBeam34)
                                diffraction_grid_mueller_full48_kernel<true, true><<<threadGrid3D, threadBlock3D>>>(
                                    ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                                    ws.beams8, ws.beamOffsets8,
                                    ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                    ws.vf, ws.weights, nAz, nZen, nOrient,
                                    diffractionWaveIndex, diffractionWi2,
                                    gpu_effective_eps1(m_eps1), m_eps2,
                                    real(m_complWave), imag(m_complWave),
                                    real(m_invComplWave), imag(m_invComplWave),
                                    m_legacySign ? 1 : 0, ws.m);
                            else
                                diffraction_grid_mueller_full48_kernel<true, false><<<threadGrid3D, threadBlock3D>>>(
                                    ws.beams4, ws.beamOffsets4, nullptr,
                                    ws.beams8, ws.beamOffsets8,
                                    ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                    ws.vf, ws.weights, nAz, nZen, nOrient,
                                    diffractionWaveIndex, diffractionWi2,
                                    gpu_effective_eps1(m_eps1), m_eps2,
                                    real(m_complWave), imag(m_complWave),
                                    real(m_invComplWave), imag(m_invComplWave),
                                    m_legacySign ? 1 : 0, ws.m);
                        }
                        else
                            diffraction_grid_mueller_full8_kernel<true><<<threadGrid3D, threadBlock3D>>>(
                                ws.beams8, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                    }
                    else
                    {
                        if (splitBeam4)
                        {
                            if (fixedBeam34)
                                diffraction_grid_mueller_full48_kernel<false, true><<<diffractionGrid, block>>>(
                                    ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                                    ws.beams8, ws.beamOffsets8,
                                    ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                    ws.vf, ws.weights, nAz, nZen, nOrient,
                                    diffractionWaveIndex, diffractionWi2,
                                    gpu_effective_eps1(m_eps1), m_eps2,
                                    real(m_complWave), imag(m_complWave),
                                    real(m_invComplWave), imag(m_invComplWave),
                                    m_legacySign ? 1 : 0, ws.m);
                            else
                                diffraction_grid_mueller_full48_kernel<false, false><<<diffractionGrid, block>>>(
                                    ws.beams4, ws.beamOffsets4, nullptr,
                                    ws.beams8, ws.beamOffsets8,
                                    ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                    ws.vf, ws.weights, nAz, nZen, nOrient,
                                    diffractionWaveIndex, diffractionWi2,
                                    gpu_effective_eps1(m_eps1), m_eps2,
                                    real(m_complWave), imag(m_complWave),
                                    real(m_invComplWave), imag(m_invComplWave),
                                    m_legacySign ? 1 : 0, ws.m);
                        }
                        else
                            diffraction_grid_mueller_full8_kernel<false><<<diffractionGrid, block>>>(
                                ws.beams8, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                    }
                }
            }
            else if (useMixedBeam8)
            {
                if (useWarpBeams)
                {
                    if (useWarpGrid3D)
                    {
                        diffraction_grid_mueller_mixed8_warp_kernel<true><<<warpGrid3D, block>>>(
                            ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    }
                    else
                    {
                        const long long warpThreads =
                            (long long)nOrient * gridCount * 32;
                        const int warpGrid =
                            (int)((warpThreads + block - 1) / block);
                        diffraction_grid_mueller_mixed8_warp_kernel<false><<<warpGrid, block>>>(
                            ws.beams8, ws.beamOffsets8, ws.beams, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                    }
                }
                else
                {
                    if (splitBeam4)
                    {
                        if (fixedBeam34)
                            {
                                if (useThreadGrid3D)
                                    diffraction_grid_mueller_mixed8_kernel<true, true, true><<<threadGrid3D, threadBlock3D>>>(
                                ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                                ws.beams8, ws.beamOffsets8,
                                ws.beams, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                                else
                                    diffraction_grid_mueller_mixed8_kernel<true, true><<<diffractionGrid, block>>>(
                                ws.beams4, ws.beamOffsets4, ws.beamOffsets4Quad,
                                ws.beams8, ws.beamOffsets8,
                                ws.beams, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                            }
                        else
                            {
                                if (useThreadGrid3D)
                                    diffraction_grid_mueller_mixed8_kernel<true, false, true><<<threadGrid3D, threadBlock3D>>>(
                                ws.beams4, ws.beamOffsets4, nullptr,
                                ws.beams8, ws.beamOffsets8,
                                ws.beams, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                                else
                                    diffraction_grid_mueller_mixed8_kernel<true, false><<<diffractionGrid, block>>>(
                                ws.beams4, ws.beamOffsets4, nullptr,
                                ws.beams8, ws.beamOffsets8,
                                ws.beams, ws.beamOffsets,
                                ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                                ws.vf, ws.weights, nAz, nZen, nOrient,
                                diffractionWaveIndex, diffractionWi2,
                                gpu_effective_eps1(m_eps1), m_eps2,
                                real(m_complWave), imag(m_complWave),
                                real(m_invComplWave), imag(m_invComplWave),
                                m_legacySign ? 1 : 0, ws.m);
                            }
                    }
                    else
                        {
                            if (useThreadGrid3D)
                                diffraction_grid_mueller_mixed8_kernel<false, false, true><<<threadGrid3D, threadBlock3D>>>(
                            nullptr, nullptr, nullptr,
                            ws.beams8, ws.beamOffsets8,
                            ws.beams, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                            else
                                diffraction_grid_mueller_mixed8_kernel<false, false><<<diffractionGrid, block>>>(
                            nullptr, nullptr, nullptr,
                            ws.beams8, ws.beamOffsets8,
                            ws.beams, ws.beamOffsets,
                            ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                            ws.vf, ws.weights, nAz, nZen, nOrient,
                            diffractionWaveIndex, diffractionWi2,
                            gpu_effective_eps1(m_eps1), m_eps2,
                            real(m_complWave), imag(m_complWave),
                            real(m_invComplWave), imag(m_invComplWave),
                            m_legacySign ? 1 : 0, ws.m);
                        }
                }
            }
            else if (noVertexCache)
            {
                diffraction_grid_mueller_full_nocache_kernel<<<diffractionGrid, block>>>(
                    ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                    ws.vf, ws.weights, nAz, nZen, nOrient,
                    diffractionWaveIndex, diffractionWi2,
                    gpu_effective_eps1(m_eps1), m_eps2, real(m_complWave), imag(m_complWave),
                    real(m_invComplWave), imag(m_invComplWave), m_legacySign ? 1 : 0,
                    ws.m);
            }
            else
            {
                if (maxBeamVertices <= 4)
                {
                    diffraction_grid_mueller_full_kernel<4><<<diffractionGrid, block>>>(
                        ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2, real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave), m_legacySign ? 1 : 0,
                        ws.m);
                }
                else if (maxBeamVertices <= 8)
                {
                    diffraction_grid_mueller_full_kernel<8><<<diffractionGrid, block>>>(
                        ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2, real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave), m_legacySign ? 1 : 0,
                        ws.m);
                }
                else
                {
                    diffraction_grid_mueller_full_kernel<32><<<diffractionGrid, block>>>(
                        ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi,
                        ws.vf, ws.weights, nAz, nZen, nOrient,
                        diffractionWaveIndex, diffractionWi2,
                        gpu_effective_eps1(m_eps1), m_eps2, real(m_complWave), imag(m_complWave),
                        real(m_invComplWave), imag(m_invComplWave), m_legacySign ? 1 : 0,
                        ws.m);
                }
            }
        }
    }
    else if (noAtomics)
    {
        diffraction_grid_kernel<<<diffractionGrid, block>>>(
            ws.beams, ws.beamOffsets, ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi, ws.vf,
            nAz, nZen, nOrient, diffractionWaveIndex, diffractionWi2,
            gpu_effective_eps1(m_eps1), m_eps2,
            real(m_complWave), imag(m_complWave),
            real(m_invComplWave), imag(m_invComplWave),
            m_legacySign ? 1 : 0, ws.j, computeNoShadow ? ws.jNoShadow : nullptr);
    }
    else
    {
        diffraction_kernel<<<diffractionGrid, block>>>(
            ws.beams, (int)hBeams.size(), ws.sinTheta, ws.cosTheta, gridSinPhi, ws.cosPhi, ws.vf,
            nAz, nZen, diffractionWaveIndex, diffractionWi2,
            gpu_effective_eps1(m_eps1), m_eps2,
            real(m_complWave), imag(m_complWave),
            real(m_invComplWave), imag(m_invComplWave),
            m_legacySign ? 1 : 0, ws.j, computeNoShadow ? ws.jNoShadow : nullptr);
    }
    cudaError_t err = cudaGetLastError();
    if (!gpu_report_cuda_error(err, "diffraction kernel launch"))
        return failDirect("diffraction-launch");

    if (!fusedMueller)
    {
        long long muellerTotal = (long long)nOrient * gridCount;
        int muellerGrid = (int)((muellerTotal + block - 1) / block);
        mueller_batch_kernel<<<muellerGrid, block>>>(ws.j, computeNoShadow ? ws.jNoShadow : nullptr, ws.weights,
                                                     nOrient, gridCount,
                                                     ws.m, computeNoShadow ? ws.mNoShadow : nullptr);
        err = cudaGetLastError();
        if (!gpu_report_cuda_error(err, "mueller kernel launch"))
            return failDirect("mueller-launch");
    }
    if (timing)
    {
        err = cudaDeviceSynchronize();
        if (!gpu_report_cuda_error(err, "mueller kernel sync"))
            return failDirect("kernel-sync");
        tKernel = gpu_now_ms() - t0;
    }

    t0 = timing ? gpu_now_ms() : 0.0;
    ws.hM.resize(mCount);
    if (computeNoShadow)
        ws.hMNoShadow.resize(mCount);
    std::vector<GpuReal> &hM = ws.hM;
    std::vector<GpuReal> &hMns = ws.hMNoShadow;
    if (cudaMemcpy(hM.data(), ws.m, mCount * sizeof(GpuReal), cudaMemcpyDeviceToHost) != cudaSuccess) return failDirect("copy-m-host");
    upload.pending=false;
    if (computeNoShadow && cudaMemcpy(hMns.data(), ws.mNoShadow, mCount * sizeof(GpuReal), cudaMemcpyDeviceToHost) != cudaSuccess) return failDirect("copy-m-ns-host");
    if (pairedPack)
    {
        ws.hMPairedLower.resize(mCount);
        if (cudaMemcpy(ws.hMPairedLower.data(), ws.mPairedLower, mCount * sizeof(GpuReal), cudaMemcpyDeviceToHost) != cudaSuccess)
            return failDirect("copy-paired-m-host");
    }
    if (timing) tD2h = gpu_now_ms() - t0;

    t0 = timing ? gpu_now_ms() : 0.0;
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t <= nZen; ++t)
        {
            int grid = p * (nZen + 1) + t;
            const GpuReal *m = &hM[grid * 16];
            double *cell = localM.RawCell(p, t);
            for (int k = 0; k < 16; ++k)
                cell[k] += m[k];
            if (computeNoShadow)
            {
                const GpuReal *mn = &hMns[grid * 16];
                double *cellNs = localM_noshadow.RawCell(p, t);
                for (int k = 0; k < 16; ++k)
                    cellNs[k] += mn[k];
            }
        }
    if (pairedPack)
    {
        Arr2D &lowerM = *paired->lower;
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t <= nZen; ++t)
            {
                const GpuReal *m = &ws.hMPairedLower[(size_t)(p * (nZen + 1) + t) * 16];
                double *cell = lowerM.RawCell(p, t);
                for (int k = 0; k < 16; ++k)
                    cell[k] += m[k];
            }
        paired->used = true;
    }
    if (timing)
    {
        tAdd = gpu_now_ms() - t0;
        if (pairedPack)
            std::fprintf(stderr,
                         "GPU timing paired shared pass depth=%d orient=%d beams=%zu lower_beams=%zu\n",
                         paired->depth, nOrient, nBeams, paired->lowerBeams);
        std::fprintf(stderr,
                     "GPU timing diffract path=%s reduction=%s layout=%s block=%d orient=%d beams=%zu nAz=%d nZen=%d count=%.3fms pack=%.3fms ensure=%.3fms grid=%.3fms copy=%.3fms kernels=%.3fms d2h=%.3fms add=%.3fms total=%.3fms pinned_bytes=%zu\n",
                     splitBeam4 ? (useMixedBeam8
                             ? "beam4+8+generic" : "beam4+8")
                         : (useBeam8 ? "beam8"
                             : (useMixedBeam8 ? "mixed-beam8" : "generic")),
                     useWarpBeams ? "warp" : "thread",
                     (useWarpGrid3D || useThreadGrid3D) ? "3d" : "flat",
                     block, nOrient, nBeams, nAz, nZen, tCount, tPack, tEnsure,
                     tGrid, tCopy, tKernel, tD2h, tAdd, gpu_now_ms() - tStart, ws.uploadBudget.used);
        const auto &upload=ws.uploadBudget.timings;
        const double unregistration=upload.unregisterMs-uploadBefore.unregisterMs;
        const double resizing=upload.resizeMs-uploadBefore.resizeMs;
        std::fprintf(stderr,
            "GPU upload timing orient=%d beams=%zu unregister=%.3fms resize=%.3fms register=%.3fms "
            "packing_loop=%.3fms pack_layout=%.3fms unregister_calls=%zu resize_calls=%zu growth_calls=%zu "
            "register_calls=%zu register_failures=%zu reserve_calls=%zu capacity_bytes=%zu pinned_bytes=%zu pinned_limit_bytes=%zu\n",
            nOrient,nBeams,unregistration,resizing,upload.registerMs-uploadBefore.registerMs,
            tPackLoop,std::max(0.0,tPack-unregistration-resizing-tPackLoop),
            upload.unregisterCalls-uploadBefore.unregisterCalls,upload.resizeCalls-uploadBefore.resizeCalls,
            upload.growthCalls-uploadBefore.growthCalls,upload.registerCalls-uploadBefore.registerCalls,
            upload.registerFailures-uploadBefore.registerFailures,upload.reserveCalls-uploadBefore.reserveCalls,
            ws.hBeams.capacity_bytes()+ws.hBeams4.capacity_bytes()+ws.hBeams8.capacity_bytes(),
            ws.uploadBudget.used,ws.uploadBudget.limit);
    }

    return true;
}

bool HandlerPO::DiffractThetasGpu(const std::vector<PreparedOrientation> &prepared,
                                  const double *theta_rads,
                                  int nPoints,
                                  std::vector<double> &m11_out)
{
    if (nPoints <= 0)
        return true;

    const int nOrient = (int)prepared.size();
    const int nAz = m_sphere.nAzimuth;
    if (nOrient == 0 || nAz <= 0)
        return true;

    size_t nBeams = 0;
    for (int oi = 0; oi < nOrient; ++oi)
    {
        for (const PreparedBeam &pb : prepared[oi].beams)
        {
            if (!pb.edgeData.valid || pb.edgeData.nVertices <= 0 || pb.edgeData.nVertices > 32)
                return false;
            ++nBeams;
        }
    }

    m11_out.assign(nPoints, 0.0);
    if (nBeams == 0)
        return true;

    GpuWorkspace &ws = g_gpuWorkspace;
    ws.hBeams.resize(nBeams);
    ws.hWeights.assign(nOrient, 0.0);

    size_t bi = 0;
    for (int oi = 0; oi < nOrient; ++oi)
    {
        ws.hWeights[oi] = prepared[oi].sinZenith;
        for (const PreparedBeam &pb : prepared[oi].beams)
        {
            GpuBeam &b = ws.hBeams[bi++];
            b.nVertices = pb.edgeData.nVertices;
            b.nEdgeX = 0;
            b.nEdgeY = 0;
            b.isExternal = pb.isExternal ? 1 : 0;
            b.orientation = oi;
            for (int e = 0; e < b.nVertices; ++e)
            {
                b.x[e] = pb.edgeData.x[e];
                b.y[e] = pb.edgeData.y[e];
                b.slope_yx[e] = pb.edgeData.slope_yx[e];
                b.slope_xy[e] = pb.edgeData.slope_xy[e];
                const bool validX = pb.edgeData.edge_valid_x[e];
                const bool validY = pb.edgeData.edge_valid_y[e];
                if (validX)
                    b.edge_valid_x[b.nEdgeX++] = (unsigned char)e;
                if (validY)
                    b.edge_valid_y[b.nEdgeY++] = (unsigned char)e;
            }
            b.bdx = (GpuReal)(pb.bdx * pb.horAx + pb.bdy * pb.horAy + pb.bdz * pb.horAz);
            b.bdy = (GpuReal)(pb.bdx * pb.verAx + pb.bdy * pb.verAy + pb.bdz * pb.verAz);
            b.bdz = 0.0;
            b.horAx = pb.horAx; b.horAy = pb.horAy; b.horAz = pb.horAz;
            b.verAx = pb.verAx; b.verAy = pb.verAy; b.verAz = pb.verAz;
            b.cenx = pb.cenx; b.ceny = pb.ceny; b.cenz = pb.cenz;
            b.beam_area = pb.beam_area;
            b.pNTx = pb.pNTx; b.pNTy = pb.pNTy; b.pNTz = pb.pNTz;
            b.pNPx = pb.pNPx; b.pNPy = pb.pNPy; b.pNPz = pb.pNPz;
            b.pnxDTx = pb.pnxDTx; b.pnxDTy = pb.pnxDTy; b.pnxDTz = pb.pnxDTz;
            b.pnxDPx = pb.pnxDPx; b.pnxDPy = pb.pnxDPy; b.pnxDPz = pb.pnxDPz;
            b.jp00r = pb.jp00r; b.jp00i = pb.jp00i;
            b.jp01r = pb.jp01r; b.jp01i = pb.jp01i;
            b.jp10r = pb.jp10r; b.jp10i = pb.jp10i;
            b.jp11r = pb.jp11r; b.jp11i = pb.jp11i;
        }
    }

    std::vector<GpuReal> hSinTheta(nPoints), hCosTheta(nPoints);
    for (int t = 0; t < nPoints; ++t)
    {
        double theta = theta_rads[t];
        if (theta <= 1e-14)
            theta = 1e-6;
        else if (theta >= M_PI - 1e-14)
            theta = M_PI - 1e-6;
        hSinTheta[t] = (GpuReal)sin(theta);
        hCosTheta[t] = (GpuReal)cos(theta);
    }

    std::vector<GpuReal> hSinPhi(nAz), hCosPhi(nAz);
    for (int p = 0; p < nAz; ++p)
    {
        const GpuGridRadians phi = p * m_sphere.azinuthStep;
        hSinPhi[p] = (GpuReal)sin(phi);
        hCosPhi[p] = (GpuReal)cos(phi);
    }

    const int gridCount = nAz * nPoints;
    std::vector<GpuReal> hVf((size_t)gridCount * 3);
    for (int p = 0; p < nAz; ++p)
    {
        GpuReal cp = hCosPhi[p], sp = hSinPhi[p];
        for (int t = 0; t < nPoints; ++t)
        {
            GpuReal dz = -hCosTheta[t];
            GpuReal vfx, vfy, vfz;
            if (dz >= 1.0 - 1e-15) { vfx = 0.0; vfy = -1.0; vfz = 0.0; }
            else if (dz <= -1.0 + 1e-15) { vfx = 0.0; vfy = 1.0; vfz = 0.0; }
            else { vfx = -sp; vfy = cp; vfz = 0.0; }
            int grid = p * nPoints + t;
            hVf[grid * 3 + 0] = vfx;
            hVf[grid * 3 + 1] = vfy;
            hVf[grid * 3 + 2] = vfz;
        }
    }

    if (!ensure_device_capacity(ws.beams, ws.beamCap, ws.hBeams.size())) return false;
    if (!ensure_device_capacity(ws.weights, ws.weightsCap, ws.hWeights.size())) return false;
    if (!ensure_device_capacity(ws.sinTheta, ws.sinThetaCap, (size_t)nPoints)) return false;
    if (!ensure_device_capacity(ws.cosTheta, ws.cosThetaCap, (size_t)nPoints)) return false;
    if (!ensure_device_capacity(ws.sinPhi, ws.sinPhiCap, (size_t)nAz)) return false;
    if (!ensure_device_capacity(ws.cosPhi, ws.cosPhiCap, (size_t)nAz)) return false;
    if (!ensure_device_capacity(ws.vf, ws.vfCap, hVf.size())) return false;
    if (!ensure_device_capacity(ws.m, ws.mCap, (size_t)nPoints)) return false;

    cudaError_t errTheta = cudaMemcpy(ws.beams, ws.hBeams.data(), ws.hBeams.size() * sizeof(GpuBeam), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-beams")) return false;
    errTheta = cudaMemcpy(ws.weights, ws.hWeights.data(), ws.hWeights.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-weights")) return false;
    errTheta = cudaMemcpy(ws.sinTheta, hSinTheta.data(), hSinTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-sintheta")) return false;
    errTheta = cudaMemcpy(ws.cosTheta, hCosTheta.data(), hCosTheta.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-costheta")) return false;
    errTheta = cudaMemcpy(ws.sinPhi, hSinPhi.data(), hSinPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-sinphi")) return false;
    errTheta = cudaMemcpy(ws.cosPhi, hCosPhi.data(), hCosPhi.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-cosphi")) return false;
    errTheta = cudaMemcpy(ws.vf, hVf.data(), hVf.size() * sizeof(GpuReal), cudaMemcpyHostToDevice);
    if (!gpu_report_cuda_error(errTheta, "theta copy-vf")) return false;
    errTheta = cudaMemset(ws.m, 0, (size_t)nPoints * sizeof(GpuReal));
    if (!gpu_report_cuda_error(errTheta, "theta memset-m")) return false;

    int block = gpu_block_size();
    long long total = (long long)nBeams * gridCount;
    cudaDeviceProp prop;
    int maxGridX = 2147483647;
    int dev = 0;
    if (cudaGetDevice(&dev) == cudaSuccess
        && cudaGetDeviceProperties(&prop, dev) == cudaSuccess
        && prop.maxGridSize[0] > 0)
        maxGridX = prop.maxGridSize[0];
    const long long maxBlocksPerLaunch =
        std::min<long long>(maxGridX, 2147483000LL);
    const long long maxWorkPerLaunch = maxBlocksPerLaunch * block;
    for (long long startIdx = 0; startIdx < total; startIdx += maxWorkPerLaunch)
    {
        const long long remaining = total - startIdx;
        const int launchGrid =
            (int)std::min(maxBlocksPerLaunch,
                          (remaining + block - 1) / block);
        theta_m11_kernel<<<launchGrid, block>>>(
            ws.beams, (int)nBeams, ws.weights,
            ws.sinTheta, ws.cosTheta, ws.sinPhi, ws.cosPhi, ws.vf,
            nAz, nPoints, m_waveIndex, m_wi2, gpu_effective_eps1(m_eps1), m_eps2,
            real(m_complWave), imag(m_complWave),
            real(m_invComplWave), imag(m_invComplWave),
            m_legacySign ? 1 : 0, startIdx, ws.m);

        errTheta = cudaGetLastError();
        if (!gpu_report_cuda_error(errTheta, "theta m11 kernel launch"))
            return false;
        errTheta = cudaDeviceSynchronize();
        if (!gpu_report_cuda_error(errTheta, "theta m11 kernel sync"))
            return false;
    }

    std::vector<GpuReal> hM11(nPoints);
    errTheta = cudaMemcpy(hM11.data(), ws.m, (size_t)nPoints * sizeof(GpuReal), cudaMemcpyDeviceToHost);
    if (!gpu_report_cuda_error(errTheta, "theta copy-m11-host"))
        return false;
    for (int i = 0; i < nPoints; ++i)
        m11_out[i] = hM11[i];

    ws.gridNAz = -1;
    ws.gridNZen = -1;
    ws.gridSignature = 0.0;
    return true;
}

#include "GpuResidentPrepare.cuh"

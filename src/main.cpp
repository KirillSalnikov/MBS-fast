#include <iostream>
#include <fstream>
#include <assert.h>
#include <float.h>
#include <string>
#include <sys/stat.h>
#include <cstdlib>
#include <thread>
#include <set>
#include <algorithm>
#include <sstream>
#include <iomanip>
#include <cerrno>
#include <cstring>
#include <cctype>
#include <stdexcept>
#include <vector>
#include <memory>
#include <new>
#include <limits>
#include "math/RotationSymmetry.h"
#include <sys/types.h>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>

#ifdef USE_MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#include "HexagonalAggregate.h"
#include "ConcaveHexagonal.h"
#include "CertainAggregate.h"
#include "Bullet.h"
#include "BulletRosette.h"
#include "global.h"
#include "TracerGO.h"
#include "TracerPOTotal.h"
#include "ArgPP.h"
#include "Tracks.h"
#include "HandlerPOTotal.h"
#include "HandlerTotalGO.h"
#include "HandlerTracksGO.h"
#include "Droxtal.h"
#include "GpuSupport.h"
#include "CliOptions.h"
#include "RuntimeInfo.h"
#include "RunConfig.h"
#include "FullAuto.h"
#include "WorkerProtocol.h"
#include "WorkerMemoryStage.h"
#include "HostMemoryReserve.h"
#include "PersistentWorkerMemory.h"
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include "PreparedReuse.h"
#include "TraceCachePolicy.h"
#include "DevTimeline.h"
#ifdef USE_CUDA
#include "cuda/GpuTraceCapacity.h"
#endif
#include <sys/prctl.h>
#include <map>
#include <csignal>

#ifdef _OUTPUT_NRG_CONV
ofstream energyFile("energy.dat", ios::out);
double SSconfined=0;
int bcount=0;
#endif

using namespace std;
using namespace chrono;
using ::complex;

int DefaultPhysicalCoreCount()
{
#ifdef __linux__
    std::ifstream cpuinfo("/proc/cpuinfo");
    std::string line;
    std::set<std::string> cores;
    std::string physicalId = "0";
    std::string coreId;
    while (std::getline(cpuinfo, line))
    {
        if (line.compare(0, 12, "physical id") == 0)
        {
            size_t pos = line.find(':');
            if (pos != std::string::npos)
                physicalId = line.substr(pos + 1);
        }
        else if (line.compare(0, 7, "core id") == 0)
        {
            size_t pos = line.find(':');
            if (pos != std::string::npos)
            {
                coreId = line.substr(pos + 1);
                cores.insert(physicalId + ":" + coreId);
            }
        }
    }
    if (!cores.empty())
        return (int)cores.size();
#endif
    unsigned int n = std::thread::hardware_concurrency();
    return n > 1 ? (int)((n + 1) / 2) : 1;
}

void ConfigureDefaultOpenMP()
{
#ifdef _OPENMP
    if (std::getenv("OMP_NUM_THREADS") != nullptr)
        return;
    int cores = std::max(1, DefaultPhysicalCoreCount());
    omp_set_num_threads(cores);
    setenv("OMP_NUM_THREADS", std::to_string(cores).c_str(), 0);
#endif
}

void ConfigureOpenMPThreads(int threads)
{
#ifdef _OPENMP
    omp_set_num_threads(threads);
    setenv("OMP_NUM_THREADS", std::to_string(threads).c_str(), 1);
#else
    (void)threads;
    std::cerr << "WARNING: --threads ignored: OpenMP is not enabled in this build." << std::endl;
#endif
}

void ApplyBeamCutoffOptions(const ArgPP &args, Handler *handler)
{
    HandlerPO *po = dynamic_cast<HandlerPO *>(handler);
    const std::string profile = args.IsCatched("cutoff_profile")
        ? args.GetStringValue("cutoff_profile", 0)
        : ((args.IsCatched("beam_cutoff") || args.IsCatched("beam_cutoff_j")
            || args.IsCatched("beam_cutoff_area")
            || args.IsCatched("beam_cutoff_importance") || args.IsCatched("r")
            || args.IsCatched("trace_cutoff") || args.IsCatched("trace_cutoff_j")
            || args.IsCatched("trace_cutoff_area")
            || args.IsCatched("trace_cutoff_importance"))
            ? "custom" : "legacy-default");
    if (po)
        po->m_cutoffProfileName = profile;
    if (HandlerGO *go = dynamic_cast<HandlerGO *>(handler))
        go->cutoffProfileName = profile;
    if (profile == "off")
    {
        handler->m_targetEps = 0.0;
        handler->m_beamCutoffJRel = 0.0;
        handler->m_beamCutoffAreaRel = 0.0;
        handler->m_beamCutoffImportanceRel = 0.0;
    }
    else if (profile == "safe" || profile == "balanced" || profile == "fast" || profile == "fast-trace")
    {
        handler->m_targetEps = 0.0;
        handler->m_beamCutoffJRel = 0.0;
        handler->m_beamCutoffAreaRel = 0.0;
        handler->m_beamCutoffImportanceRel = profile == "safe" ? 1e-10
            : (profile == "balanced" ? 1e-8 : 1e-6);
    }
    if (args.IsCatched("beam_cutoff"))
        handler->m_targetEps = args.GetDoubleValue("beam_cutoff", 0);
    if (args.IsCatched("beam_cutoff_j"))
        handler->m_beamCutoffJRel = args.GetDoubleValue("beam_cutoff_j", 0);
    if (args.IsCatched("beam_cutoff_area"))
        handler->m_beamCutoffAreaRel = args.GetDoubleValue("beam_cutoff_area", 0);
    if (args.IsCatched("beam_cutoff_importance"))
        handler->m_beamCutoffImportanceRel = args.GetDoubleValue("beam_cutoff_importance", 0);
}

void ApplyPOOutputOptions(const ArgPP &args, HandlerPO *handler, double wave)
{
    if (!handler)
        return;
    handler->SetFullOnly(!args.IsCatched("noshadow_output"));
    handler->m_writeTextReports = !args.IsCatched("no_text_reports");
    handler->m_otPhaseAverage = args.IsCatched("ot_phase_avg");
    if (args.IsCatched("ot_phase_shift"))
        handler->m_otFarReferencePath =
            args.GetDoubleValue("ot_phase_shift", 0) * wave;
    if (args.IsCatched("ot_ping"))
        handler->m_otPingDistance = args.GetDoubleValue("ot_ping", 0);
}

void ApplyFftOptions(const RunConfig &config, HandlerPO *handler)
{
    if (!handler)
        return;
    handler->SetFftEnabled(config.useFft);
    handler->SetFftPhiFactor(config.fftFactor);
    handler->SetFftTolerance(config.fftTolerance);
}

// Keep the native worker and the printed profile in agreement. On joined
// rosettes a CPU trace with a GPU prefilter otherwise round-trips the facet
// candidates on practically every split. CUDA diffraction stays enabled.
static bool UseGpuTracePrefilter(const ArgPP &args, bool useGpu,
                                 const RuntimeEnvironmentSnapshot &environment)
{
    if (!useGpu || args.IsCatched("no_gpu_trace")) return false;
    if (args.IsCatched("gpu_trace")) return true;
    if (args.IsCatched("rosette_joined") && !args.IsCatched("incoh") &&
        args.IsCatched("po_trace_backend") && args.GetStringValue("po_trace_backend") == "cpu" &&
        !args.IsCatched("no_trace_prefilter") && !args.IsCatched("trace_prefilter_stats"))
    {
        for (const auto &entry : environment.active)
            if (entry.first.find("MBS_GPU_TRACE_") == 0) return true;
        return false;
    }
    return true;
}

void ApplyTraceCutoffOptions(const ArgPP &args, Scattering *scattering,
                             bool gpuTraceEnabled)
{
    scattering->SetSurfaceShadow(args.IsCatched("po_shadow_model")
        && args.GetStringValue("po_shadow_model") == "surface");
    const std::string profile = args.IsCatched("cutoff_profile")
        ? args.GetStringValue("cutoff_profile", 0)
        : ((args.IsCatched("beam_cutoff") || args.IsCatched("beam_cutoff_j")
            || args.IsCatched("beam_cutoff_area")
            || args.IsCatched("beam_cutoff_importance") || args.IsCatched("r")
            || args.IsCatched("trace_cutoff") || args.IsCatched("trace_cutoff_j")
            || args.IsCatched("trace_cutoff_area")
            || args.IsCatched("trace_cutoff_importance"))
            ? "custom" : "legacy-default");
    scattering->m_cutoffProfileName = profile;
    if (profile == "off")
    {
        scattering->restriction = std::numeric_limits<double>::infinity();
        scattering->m_traceCutoffJRel = 0.0;
        scattering->m_traceCutoffAreaRel = 0.0;
        scattering->m_traceCutoffImportanceRel = 0.0;
    }
    else if (profile == "legacy-default")
    {
        // Keep the historical weak-beam termination cost, but express it
        // relative to the strongest incident branch.  The old absolute test
        // was proportional to particle area and changed under a uniform
        // particle/wavelength rescale.
        scattering->m_traceCutoffJRel = 1e-7;
        scattering->m_traceCutoffAreaRel = 0.0;
        scattering->m_traceCutoffImportanceRel = 0.0;
    }
    else if (profile == "safe" || profile == "balanced" || profile == "fast" || profile == "fast-trace")
    {
        scattering->m_traceCutoffJRel = 0.0;
        scattering->m_traceCutoffAreaRel = 0.0;
        scattering->m_traceCutoffImportanceRel = profile == "safe" ? 1e-12
            : (profile == "balanced" ? 1e-10 : 1e-8);
        if (profile == "fast-trace")
            scattering->m_traceCutoffImportanceRel = 1e-6;
        scattering->restriction = profile == "safe" ? 1e8
            : (profile == "balanced" ? 1e5 : 1e3);
    }
    if (args.IsCatched("r"))
        scattering->restriction = args.GetDoubleValue("r", 0);
    if (args.IsCatched("trace_cutoff"))
    {
        double eps = args.GetDoubleValue("trace_cutoff", 0);
        scattering->m_traceCutoffJRel = eps;
        scattering->m_traceCutoffAreaRel = eps;
    }
    if (args.IsCatched("trace_cutoff_j"))
        scattering->m_traceCutoffJRel = args.GetDoubleValue("trace_cutoff_j", 0);
    if (args.IsCatched("trace_cutoff_area"))
        scattering->m_traceCutoffAreaRel = args.GetDoubleValue("trace_cutoff_area", 0);
    if (args.IsCatched("trace_cutoff_importance"))
        scattering->m_traceCutoffImportanceRel = args.GetDoubleValue("trace_cutoff_importance", 0);
    if (args.IsCatched("trace_max_beams"))
        scattering->m_traceMaxBeams = args.GetIntValue("trace_max_beams", 0);
    if (args.IsCatched("trace_limit_retries"))
        scattering->m_traceLimitRetries = args.GetIntValue(
            "trace_limit_retries", 0);
    if (args.IsCatched("trace_retry_factor"))
        scattering->m_traceRetryFactor = args.GetDoubleValue(
            "trace_retry_factor", 0);
    scattering->m_gpuTracePrefilter = gpuTraceEnabled;
    if (args.IsCatched("trace_prefilter"))
        scattering->m_traceCpuProjectedPrefilter = true;
    if (args.IsCatched("no_trace_prefilter"))
        scattering->m_traceCpuProjectedPrefilter = false;
    if (args.IsCatched("trace_prefilter_margin"))
        scattering->m_traceCpuProjectedPrefilterMargin =
            args.GetDoubleValue("trace_prefilter_margin", 0);
    if (args.IsCatched("trace_prefilter_stats"))
        scattering->m_tracePrefilterStats = true;
}

enum class ParticleType : int
{
    Hexagonal = 1,
    Bullet = 2,
    BulletRosette = 3,
    Droxtal = 4,
    ConcaveHexagonal = 10,
    TiltedHexagonal = 11,
    HexagonalAggregate = 12,
    CertainAggregate = 999
};


static std::unique_ptr<Particle> CreateConfiguredParticle(const ArgPP& args,
        const ::complex& refrIndex,double wave,std::string& additionalSummary)
{
    Particle *particle = nullptr;
    std::unique_ptr<Particle> particleOwner;


    additionalSummary += "Particle: ";

    if (args.IsCatched("pf"))
    {
        std::string filename = args.GetStringValue("pf", 0);
        particleOwner.reset(new Particle());
        particle = particleOwner.get();
        particle->SetFromFile(filename);
        particle->SetRefractiveIndex(refrIndex);

        double origDMax = particle->MaximalDimention();
        additionalSummary += "from file: " + filename + "\n";
        additionalSummary += "\tOriginal Dmax: " + std::to_string(origDMax);

        if (args.IsCatched("rs"))
        {
//            std::string dimension = args.GetStringValue("resize", 0);
            double newSize = args.GetDoubleValue("rs", 0);

//            if (dimension == "d")
//            {
                particle->Resize(newSize);
//            }
//            else if (dimension == "v")
//            {
//                double oldV = particle->Volume();
//                double ratio = newSize/oldV;
//                ratio = pow(ratio, 1.0/3);
//                particle->Scale(ratio);
//            }
        }

        double newDMax = particle->MaximalDimention();
        additionalSummary += ", new Dmax: " + std::to_string(newDMax)
                + ", resize factor: " + std::to_string(newDMax/origDMax) + '\n';
    }
    else
    {
        ParticleType type = (ParticleType)args.GetIntValue("p", 0);
        double height;
        double diameter;

        double sup;
        int num;

        switch (type)
        {
        case ParticleType::Hexagonal:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            particleOwner.reset(new Hexagonal(refrIndex, diameter, height));
            particle = particleOwner.get();
            break;
        case ParticleType::Bullet:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = (diameter*sqrt(3)*tan(DegToRad(62)))/4;
            particleOwner.reset(new Bullet(refrIndex, diameter, height, sup));
            particle = particleOwner.get();
            break;
        case ParticleType::BulletRosette:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = (args.GetArgNumber("p") == 4)
                    ? args.GetDoubleValue("p", 3)
                    : diameter*sqrt(3)*tan(DegToRad(62))/4;
            particleOwner.reset(new BulletRosette(refrIndex, diameter, height, sup, args.IsCatched("rosette_joined")));
            particle = particleOwner.get();
            break;
        case ParticleType::Droxtal:
            sup = args.GetDoubleValue(
                "p", args.GetArgNumber("p") == 2 ? 1 : 3);
            particleOwner.reset(new Droxtal(
                refrIndex, DegToRad(32.35), DegToRad(71.81), sup));
            particle = particleOwner.get();
            break;
//		case ParticleType::TiltedHexagonal:
//			sup = parser.argToValue<double>(vec[3]);
//			particle = new TiltedHexagonal(r, hh, ri, sup);
//			break;
        case ParticleType::ConcaveHexagonal:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            sup = args.GetDoubleValue("p", 3);
            particleOwner.reset(new ConcaveHexagonal(
                refrIndex, diameter, height, sup));
            particle = particleOwner.get();
            break;
        case ParticleType::HexagonalAggregate:
            height = args.GetDoubleValue("p", 1);
            diameter = args.GetDoubleValue("p", 2);
            num = args.GetIntValue("p", 3);
            particleOwner.reset(new HexagonalAggregate(
                refrIndex, diameter, height, num));
            particle = particleOwner.get();
            break;
        case ParticleType::CertainAggregate:
            sup = args.GetDoubleValue("p", 1);
            particleOwner.reset(new CertainAggregate(refrIndex, sup));
            particle = particleOwner.get();
            break;
        default:
            assert(false && "ERROR! Incorrect type of particle.");
            break;
        }
    }

    if (args.IsCatched("k_eq"))
    {
        double targetKEq = args.GetDoubleValue("k_eq", 0);
        if (targetKEq <= 0)
        {
            std::cerr << "ERROR: --k_eq must be positive." << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }
        if (wave <= 0)
        {
            std::cerr << "ERROR: --k_eq requires positive wavelength (-w)." << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }

        double currentVolume = particle->Volume();
        double currentReq = (currentVolume > 0)
            ? pow(3.0 * currentVolume / (4.0 * M_PI), 1.0 / 3.0)
            : 0.0;
        if (currentReq <= DBL_EPSILON)
        {
            std::cerr << "ERROR: cannot apply --k_eq because current equivalent radius is zero.\n"
                      << "  Fix: use a closed particle with nonzero volume, or remove --k-eq."
                      << std::endl;
            throw std::runtime_error("cannot apply --k-eq to this particle");
        }

        double targetReq = targetKEq * wave / (2.0 * M_PI);
        double ratio = targetReq / currentReq;
        double oldDMax = particle->MaximalDimention();
        particle->Resize(oldDMax * ratio);
        additionalSummary += "\tResized by k_eq: target " + std::to_string(targetKEq)
                + ", old r_eq: " + std::to_string(currentReq)
                + ", new Dmax: " + std::to_string(particle->MaximalDimention())
                + ", resize factor: " + std::to_string(ratio) + "\n";
    }

    return particleOwner;
}


static bool persistentWorker = false;

static int FinishWithCode(int code)
{
#ifdef USE_MPI
    int initialized = 0;
    int finalized = 0;
    MPI_Initialized(&initialized);
    if (initialized)
        MPI_Finalized(&finalized);
    if (initialized && !finalized && !persistentWorker)
        MPI_Finalize();
#endif
    return code;
}

class MpiFinalizeGuard
{
public:
    ~MpiFinalizeGuard()
    {
        FinishWithCode(0);
    }
};

static void PrintCommandLineError(const std::string &msg)
{
    std::cerr << "\nERROR: " << msg;
    if (msg.find("Fix:") == std::string::npos)
        std::cerr << "\n  Fix: correct the command using the generated help below.";
    std::cerr << "\n\n"
              << "Run with --help for common options or --help-debug for the full flag list.\n"
              << "Minimal example:\n"
              << "  mbs_po --method po --particle 1 100 70 \\\n"
              << "      --refractive-index 1.31 0 --wavelength-um 0.532 \\\n"
              << "      --max-reflections 8 --orientation-diffraction-sampling 2 \\\n"
              << "      --scattering-grid 0 180 600 180 --close --output out\n";
}

void SetArgRules(ArgPP &parser)
{
    RegisterCliOptions(parser);
}

void PrintHelp()
{
    PrintGeneratedHelp(false);
}

void PrintDebugHelp()
{
    PrintGeneratedHelp(true);
}

void PrintVersion()
{
#ifndef MBS_GIT_DESCRIBE
#define MBS_GIT_DESCRIBE "unknown"
#endif
#if defined(USE_CUDA) && \
    ((defined(MBS_GPU_FP32) && defined(MBS_GPU_FP64)) || \
     (!defined(MBS_GPU_FP32) && !defined(MBS_GPU_FP64)))
#error "CUDA host code requires exactly one GPU precision profile"
#endif
    std::cout << "MBS-fast " << MBS_GIT_DESCRIBE << "\n";
#ifdef USE_CUDA
    std::cout << "backend-build: CUDA";
#ifdef MBS_GPU_BUILD_ARCH
    std::cout << " sm_" << MBS_GPU_BUILD_ARCH;
#endif
#if defined(MBS_GPU_FP32) || defined(MBS_GPU_FLOAT)
    std::cout << " fp32-diffraction-storage trace-geometry-fp64";
#ifdef MBS_GPU_PHASE_DS
    std::cout << " phase-build-double-single phase-trig-double-single phase-trig-fallback-fp64 moments-double-single reduction-double-single";
#if !defined(MBS_GPU_LOCAL_PHASE_EDGES) && !defined(MBS_GPU_DS_LEGACY_PHASE)
    // Fused vertex-phase arithmetic (docs/DS_FUSED_PHASE.md); a distinct
    // token keeps it from being bridged to checkpoints of the previous kernel.
    std::cout << " vertex-phase-fused";
#ifdef MBS_GPU_PO_CONTOUR
    std::cout << " aperture-contour-v1";
#endif
#endif
#elif defined(MBS_GPU_PHASE_FP32)
    std::cout << " phase-build-mixed phase-trig-fp32";
#elif defined(MBS_GPU_PHASE_REDUCED)
    std::cout << " phase-build-fp64 phase-trig-reduced-fp32 phase-fallback-fp64";
#else
    std::cout << " phase-build-fp64 phase-trig-fp64";
#endif
#elif defined(MBS_GPU_FP64)
    std::cout << " fp64-diffraction-storage trace-geometry-fp64 phase-build-fp64 phase-trig-fp64";
#else
    std::cout << " unknown-precision";
#endif
#ifdef MBS_GPU_FAST_MATH
    std::cout << " fast-math";
#else
    std::cout << " precise-math";
#endif
    std::cout << "\n";
#else
    std::cout << "backend-build: CPU double\n";
#endif
#if defined(__clang__)
    std::cout << "compiler: Clang " << __clang_version__ << "\n";
#elif defined(__GNUC__)
    std::cout << "compiler: GCC " << __VERSION__ << "\n";
#else
    std::cout << "compiler: unknown\n";
#endif
#ifdef _OPENMP
    std::cout << "openmp: enabled (_OPENMP=" << _OPENMP << ")\n";
#else
    std::cout << "openmp: disabled\n";
#endif
#ifdef USE_MPI
    std::cout << "mpi: enabled\n";
#else
    std::cout << "mpi: disabled\n";
#endif
}

static int RoundUpToMultiple(int value, int multiple)
{
    if (value <= 0 || multiple <= 1)
        return value;
    return ((value + multiple - 1) / multiple) * multiple;
}

static int MirrorSafePhiCount(ArgPP &parser, int nphi)
{
    if (nphi <= 0)
        return nphi;
    const bool fftRequested = parser.IsCatched("fft")
        || parser.IsCatched("fft_factor")
        || parser.IsCatched("fft_tolerance");
    if ((parser.IsCatched("mirror_gamma") && !parser.IsCatched("haar_alpha")) || fftRequested)
    {
        int rounded = RoundUpToMultiple(nphi, 6);
        if (rounded != nphi)
        {
            std::cerr << "WARNING: "
                      << (parser.IsCatched("mirror_gamma") ? "--mirror-gamma" : "--fft")
                      << " requires N_phi divisible by 6 for exact phi-sector "
                      << "mapping; using N_phi=" << rounded
                      << " instead of " << nphi << std::endl;
        }
        return rounded;
    }
    if (nphi % 6 != 0)
    {
        std::cerr << "WARNING: N_phi=" << nphi
                  << " is not divisible by 6. This is allowed for direct "
                  << "calculation, but exact hexagonal phi-sector reuse "
                  << "requires N_phi % 6 == 0." << std::endl;
    }
    return nphi;
}

static void SetRangeNphi(ArgPP &parser, ScatteringRange &range, int nphi)
{
    nphi = MirrorSafePhiCount(parser, nphi);
    if (nphi > 0)
    {
        range.nAzimuth = nphi;
        range.azinuthStep = 2.0 * M_PI / nphi;
    }
}

static void MakeMirrorGammaRangeConsistent(ArgPP &parser, Particle *particle,
                                           AngleRange &gamma)
{
    if (!parser.IsCatched("mirror_gamma"))
        return;

    if (!parser.IsCatched("g"))
    {
        gamma.min = 0.0;
        gamma.max = 0.5 * particle->GetSymmetry().gamma;
        gamma.norm = gamma.max - gamma.min;
        gamma.step = gamma.norm / gamma.number;
        std::cout << "Gamma mirror symmetry: random gamma range reduced to 0.."
                  << RadToDeg(gamma.max) << " deg" << std::endl;
    }

    if (gamma.number % 2 != 0)
    {
        int old = gamma.number;
        gamma.number += 1;
        gamma.step = gamma.norm / gamma.number;
        std::cerr << "WARNING: --mirror_gamma works best with an even number "
                  << "of gamma points in the half-domain; using "
                  << gamma.number << " instead of " << old << std::endl;
    }
}

/// Apply --nphi override if present (highest priority for N_phi)
void ApplyNphiOverride(ArgPP &parser, ScatteringRange &range)
{
    if (parser.IsCatched("nphi"))
    {
        int nphi = parser.GetIntValue("nphi", 0);
        SetRangeNphi(parser, range, nphi);
    }
}

void ApplyAbsorptionPointOption(ArgPP &parser, Handler *handler)
{
    if (!parser.IsCatched("abs_points"))
        return;

    std::string value = parser.GetStringValue("abs_points", 0);
    int n = 1;

    if (value == "all")
    {
        n = -1;
    }
    else
    {
        try
        {
            n = std::stoi(value);
        }
        catch (...)
        {
            n = 0;
        }
    }

    if (n == 0 || n < -1)
    {
        std::cerr << "WARNING: --abs_points must be positive or 'all'; using 1 (center)." << std::endl;
        n = 1;
    }

    handler->SetAbsorptionPointCount(n);
}

ScatteringRange SetConus(ArgPP &parser)
{
    ScatteringRange range(0, M_PI, 1, 1); // placeholder

    if (parser.GetArgNumber("grid") == 3)
    {
        double radius = parser.GetDoubleValue("grid", 0);
        int nAz = MirrorSafePhiCount(parser, parser.GetDoubleValue("grid", 1));
        int nZen = parser.GetDoubleValue("grid", 2);
        range = ScatteringRange(M_PI - DegToRad(radius), M_PI, nAz, nZen);
    }
    else if (parser.GetArgNumber("grid") == 4)
    {
        double zenStart = parser.GetDoubleValue("grid", 0);
        double zenEnd = parser.GetDoubleValue("grid", 1);

        if (zenStart < zenEnd)
        {
            int nAz = MirrorSafePhiCount(parser, parser.GetDoubleValue("grid", 2));
            int nZen = parser.GetDoubleValue("grid", 3);
            range = ScatteringRange(DegToRad(zenStart), DegToRad(zenEnd), nAz, nZen);
        }
        else
        {
            std::cerr << "ERROR!!!!!!! In \"grid\" arg 1 must be less than arg 2";
            exit(1);
        }
    }
    else if (parser.IsCatched("grid"))
    {
        std::cerr << "ERROR!!!!!!! Wrong \"grid\" argument number";
        exit(1);
    }
    // else: no --grid → use placeholder (0, pi, 1, 1), will be overwritten by --auto_tgrid or --tgrid

    // Apply non-uniform theta grid if --tgrid is specified
    if (parser.IsCatched("tgrid"))
    {
        std::string tgridFile = parser.GetStringValue("tgrid", 0);
        if (!range.LoadThetaGrid(tgridFile))
        {
            std::cerr << "ERROR: Cannot load theta grid from file: " << tgridFile << std::endl;
            exit(1);
        }
        // If --tgrid without --grid, set default N_phi=48
        if (!parser.IsCatched("grid"))
        {
            SetRangeNphi(parser, range, 48);
        }
        std::cout << "Non-uniform theta grid: " << (range.nZenith + 1)
                  << " points from " << RadToDeg(range.zenithStart)
                  << " to " << RadToDeg(range.zenithEnd) << " deg" << std::endl;
    }

    return range;
}

// (ParseMultigridFile removed — multigrid now takes Dmin Dmax N directly)

/// Generate auto theta grid based on size parameter x = pi * D / lambda
void ApplyAutoThetaGrid(ScatteringRange &range, double D, double wave)
{
    if (wave <= 0 || D <= 0) return;

    double x = M_PI * D / wave;
    double peak_width_deg = 180.0 / x; // diffraction peak half-width in degrees

    std::vector<double> thetas; // in degrees

    // Adaptive grid with 4 zones:
    // 1. Fine: resolve forward diffraction peak (Δθ = peak_width/10)
    // 2. Transition: gradual coarsening (geometric spacing)
    // 3. Medium: side scattering (Δθ = 1°)
    // 4. Coarse: backscattering where Mueller oscillates slowly (Δθ = 2°)

    // Zone 1: Forward peak [0, fine_end]
    // Fine step: resolve peak with at least 20 points across half-width
    double fine_step = std::max(0.002, std::min(peak_width_deg / 20.0, 0.5));
    // Extend fine zone to capture side lobes (important for Q_sca integration)
    double fine_end = std::min(10.0 * peak_width_deg, 20.0);
    // For small x (<30): peak is wide, fine zone covers more
    if (x < 30) fine_end = std::min(15.0 * peak_width_deg, 40.0);

    for (double t = 0; t <= fine_end + 1e-9; t += fine_step)
        thetas.push_back(t);

    // Zone 2: Transition [fine_end, transition_end] — geometric spacing
    double transition_end = std::max(fine_end + 1.0, 20.0);
    if (x < 30) transition_end = std::max(fine_end + 1.0, 40.0);

    if (fine_end < transition_end)
    {
        // Geometric spacing with max step ≤ 1°
        double t = fine_end;
        double step = fine_step;
        while (t < transition_end - 1e-9)
        {
            step = std::min(step * 1.3, 1.0); // grow by 30% per step, max 1°
            t += step;
            if (t > transition_end) t = transition_end;
            thetas.push_back(t);
        }
    }

    // Zone 3: generic side-scattering seed. Particle-specific halo/rainbow
    // angles must be discovered by --auto-theta-grid, not embedded here.
    double medium_step = (x < 100) ? 0.5 : 1.0;
    for (double t = transition_end + medium_step;
         t <= 120.0 + 1e-9; t += medium_step)
        thetas.push_back(t);

    // Zone 4: Side/back [120°, 175°] — 1° step
    for (double t = 121.0; t <= 175.0 + 1e-9; t += 1.0)
        thetas.push_back(t);

    // Zone 5: Near-backscattering [175°, 180°] — 0.25° step (LDR, depolarization)
    for (double t = 175.25; t <= 180.0 + 1e-9; t += 0.25)
        thetas.push_back(t);

    // Remove duplicates and sort
    std::sort(thetas.begin(), thetas.end());
    std::vector<double> unique_thetas;
    unique_thetas.push_back(thetas[0]);
    for (size_t i = 1; i < thetas.size(); ++i)
    {
        if (thetas[i] - unique_thetas.back() > 0.001)
            unique_thetas.push_back(thetas[i]);
    }

    // Convert to radians and load into range
    range.thetaValues.clear();
    for (double t : unique_thetas)
        range.thetaValues.push_back(DegToRad(t));

    range.isNonUniform = true;
    range.nZenith = (int)range.thetaValues.size() - 1;
    range.zenithStart = range.thetaValues.front();
    range.zenithEnd = range.thetaValues.back();
    range.zenithStep = (range.zenithEnd - range.zenithStart) / range.nZenith;

    std::cout << "Auto theta grid: x=" << x << ", peak_width=" << peak_width_deg
              << " deg, " << range.thetaValues.size() << " points" << std::endl;
}

static int RoundUpGridMultiple(int value, int multiple)
{
    return ((std::max(value, 1) + multiple - 1) / multiple) * multiple;
}

static bool HasCanonicalDiffractionOrientation(const ArgPP &args)
{
    return args.IsCatched("diffraction_sampling")
        || args.IsCatched("orientation_diffraction_sampling");
}

static bool HasDiffractionOrientation(const ArgPP &args)
{
    return HasCanonicalDiffractionOrientation(args) || args.IsCatched("oldauto");
}

static bool HasCanonicalDiffractionScattering(const ArgPP &args)
{
    return args.IsCatched("diffraction_sampling")
        || args.IsCatched("scattering_diffraction_sampling");
}

static double OrientationDiffractionSampling(const ArgPP &args)
{
    return args.IsCatched("orientation_diffraction_sampling")
        ? args.GetDoubleValue("orientation_diffraction_sampling", 0)
        : args.GetDoubleValue("diffraction_sampling", 0);
}

static double ScatteringDiffractionSampling(const ArgPP &args)
{
    return args.IsCatched("scattering_diffraction_sampling")
        ? args.GetDoubleValue("scattering_diffraction_sampling", 0)
        : args.GetDoubleValue("diffraction_sampling", 0);
}

static double DiffractionAngularScale(double maxEdge, double wave)
{
    if (!(maxEdge > 0.0) || !(wave > 0.0))
        throw std::invalid_argument(
            "diffraction sampling requires positive maximum edge length and wavelength");
    return 0.69 * wave / maxEdge;
}

static int DiffractionIntervalCount(double extent, double step,
                                    const char *axis)
{
    if (!(extent >= 0.0) || !(step > 0.0))
        throw std::invalid_argument("invalid diffraction-grid extent or step");
    const double count = std::ceil(extent / step);
    if (count > (double)std::numeric_limits<int>::max())
        throw std::overflow_error(std::string("diffraction sampling produces too many ")
                                  + axis + " intervals");
    return std::max(1, (int)count);
}

static ScatteringRange MakeDiffractionStepGrid(double step)
{
    if (!(step > 0.0))
        throw std::invalid_argument("diffraction scattering step must be positive");
    const int nTheta = DiffractionIntervalCount(M_PI, step, "theta");
    const int rawPhi = DiffractionIntervalCount(M_2PI, step, "phi");
    if (rawPhi > std::numeric_limits<int>::max() - 5)
        throw std::overflow_error("diffraction sampling leaves no room to round the phi grid");
    const int nPhi = RoundUpGridMultiple(
        std::max(12, rawPhi), 6);
    if ((long long)nPhi * ((long long)nTheta + 1)
        > std::numeric_limits<int>::max())
        throw std::overflow_error("diffraction scattering grid exceeds the supported 32-bit cell count");
    return ScatteringRange(0.0, M_PI, nPhi, nTheta);
}

static std::vector<int> MakeLatitudePhiGrid(const ScatteringRange &range,
                                            double step)
{
    if (!(step > 0.0))
        throw std::invalid_argument("latitude phi step must be positive");
    std::vector<int> rowNphi(range.nZenith + 1, 12);
    for (int t = 0; t <= range.nZenith; ++t)
    {
        const double circumference = M_2PI * std::fabs(std::sin(range.GetZenith(t)));
        const int rawPhi = DiffractionIntervalCount(circumference, step, "latitude phi");
        if (rawPhi > std::numeric_limits<int>::max() - 5)
            throw std::overflow_error("latitude phi sampling cannot be rounded safely");
        int nPhi = RoundUpGridMultiple(std::max(12, rawPhi), 6);
        rowNphi[t] = std::min(range.nAzimuth, nPhi);
    }
    return rowNphi;
}

std::vector<double> GenerateLogSizes(double minValue, double maxValue, int count)
{
    if (count < 1)
        count = 1;
    std::vector<double> values;
    values.reserve(count);
    if (count == 1)
    {
        values.push_back(maxValue);
        return values;
    }
    double logMin = std::log(minValue);
    double logMax = std::log(maxValue);
    for (int i = 0; i < count; ++i)
    {
        double v = std::exp(logMin + (logMax - logMin) * i / (count - 1));
        values.push_back(v);
    }
    values.back() = maxValue;
    return values;
}

std::vector<unsigned int> BuildOwenAverageSeeds(const ArgPP &args)
{
    static const unsigned int defaults[] = {
        7u, 123u, 777u, 2026u, 9001u,
        42u, 314159u, 271828u, 1618033u, 112358u
    };

    std::vector<unsigned int> seeds;
    if (args.IsCatched("owen_seeds"))
    {
        unsigned n = args.GetArgNumber("owen_seeds");
        for (unsigned i = 0; i < n; ++i)
            seeds.push_back((unsigned int)std::max(0, args.GetIntValue("owen_seeds", i)));
        return seeds;
    }

    if (!args.IsCatched("owen_avg"))
    {
        int defaultCount = 5;
        if (const char *env = std::getenv("MBS_AUTOFULL_DEFAULT_OWEN_AVG"))
        {
            char *end = nullptr;
            long parsed = std::strtol(env, &end, 10);
            if (end && *end == '\0')
                defaultCount = (int)parsed;
        }
        if (defaultCount <= 0)
            return seeds;
        int count = std::max(1, defaultCount);
        seeds.reserve(count);
        for (int i = 0; i < count; ++i)
        {
            if (i < (int)(sizeof(defaults) / sizeof(defaults[0])))
                seeds.push_back(defaults[i]);
            else
                seeds.push_back((unsigned int)(2654435761u * (unsigned int)(i + 1) + 1013904223u));
        }
        return seeds;
    }

    int count = std::max(1, args.GetIntValue("owen_avg", 0));
    seeds.reserve(count);
    for (int i = 0; i < count; ++i)
    {
        if (i < (int)(sizeof(defaults) / sizeof(defaults[0])))
            seeds.push_back(defaults[i]);
        else
            seeds.push_back((unsigned int)(2654435761u * (unsigned int)(i + 1) + 1013904223u));
    }
    return seeds;
}

std::vector<double> ReadSizeList(const std::string &fileName)
{
    std::ifstream in(fileName.c_str());
    if (!in)
        throw std::runtime_error("cannot open size list: " + fileName);

    std::vector<double> values;
    std::string line;
    int lineNo = 0;
    while (std::getline(in, line))
    {
        ++lineNo;
        std::istringstream ss(line);
        std::string first;
        if (!(ss >> first))
            continue;
        if (!first.empty() && first[0] == '#')
            continue;

        char *end = nullptr;
        errno = 0;
        double value = std::strtod(first.c_str(), &end);
        if (errno != 0 || end == first.c_str() || (end && *end != '\0')
            || !std::isfinite(value) || value <= 0.0)
        {
            std::ostringstream msg;
            msg << "bad positive finite size in " << fileName << ":" << lineNo
                << "\n  Fix: use one finite k_eq value greater than zero per line.";
            throw std::runtime_error(msg.str());
        }
        if (std::find(values.begin(), values.end(), value) != values.end())
        {
            std::ostringstream msg;
            msg << "duplicate size " << value << " in " << fileName << ":"
                << lineNo
                << "\n  Fix: keep each k_eq value once so output names remain unique.";
            throw std::runtime_error(msg.str());
        }
        values.push_back(value);
    }

    if (values.empty())
        throw std::runtime_error("empty size list: " + fileName);
    return values;
}

std::string SizeLabel(double value)
{
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(6) << value;
    std::string s = ss.str();
    while (!s.empty() && s.back() == '0')
        s.pop_back();
    if (!s.empty() && s.back() == '.')
        s.pop_back();
    for (char &c : s)
    {
        if (c == '.')
            c = 'p';
        else if (c == '-')
            c = 'm';
    }
    return s.empty() ? "0" : s;
}

struct SerialSizeScan
{
    std::vector<double> xValues;
    std::vector<std::string> labels;
    std::string description;
};

SerialSizeScan BuildSerialSizeScan(const ArgPP &args, Particle *particle,
                                   double wave)
{
    SerialSizeScan scan;
    if (!(wave > 0.0))
        throw std::runtime_error(
            "serial size scan requires a positive wavelength.\n"
            "  Fix: pass --wavelength-um with a value greater than zero.");

    if (args.IsCatched("multigrid"))
    {
        const double dMin = args.GetDoubleValue("multigrid", 0);
        const double dMax = args.GetDoubleValue("multigrid", 1);
        const int count = args.GetIntValue("multigrid", 2);
        const std::vector<double> sizes = GenerateLogSizes(dMin, dMax, count);
        scan.xValues.reserve(sizes.size());
        scan.labels.reserve(sizes.size());
        for (double d : sizes)
        {
            scan.xValues.push_back(M_PI * d / wave);
            scan.labels.push_back("D" + SizeLabel(d));
        }
        scan.description = "Dmax " + std::to_string(dMin) + ".."
            + std::to_string(dMax);
        return scan;
    }

    std::vector<double> sizes;
    if (args.IsCatched("multikeq_list"))
        sizes = ReadSizeList(args.GetStringValue("multikeq_list", 0));
    else if (args.IsCatched("multikeq"))
        sizes = GenerateLogSizes(args.GetDoubleValue("multikeq", 0),
                                 args.GetDoubleValue("multikeq", 1),
                                 args.GetIntValue("multikeq", 2));
    else
        throw std::logic_error("BuildSerialSizeScan called without a size scan");

    const double volume = particle->Volume();
    const double req = volume > 0.0
        ? std::pow(3.0 * volume / (4.0 * M_PI), 1.0 / 3.0) : 0.0;
    const double kRef = 2.0 * M_PI * req / wave;
    const double xRef = M_PI * particle->MaximalDimention() / wave;
    if (!(kRef > 0.0) || !(xRef > 0.0))
        throw std::runtime_error(
            "k_eq scan cannot scale a particle with zero volume or Dmax.\n"
            "  Fix: use a closed, nondegenerate particle geometry.");

    scan.xValues.reserve(sizes.size());
    scan.labels.reserve(sizes.size());
    for (double k : sizes)
    {
        scan.xValues.push_back(xRef * (k / kRef));
        scan.labels.push_back("keq" + SizeLabel(k));
    }
    scan.description = "k_eq " + SizeLabel(sizes.front()) + ".."
        + SizeLabel(sizes.back());
    return scan;
}

std::string ShellQuote(const std::string &s)
{
    std::string out = "'";
    for (char c : s)
    {
        if (c == '\'')
            out += "'\\''";
        else
            out += c;
    }
    out += "'";
    return out;
}

std::vector<std::string> SplitCommaList(const std::string &value)
{
    std::vector<std::string> out;
    std::string item;
    std::stringstream ss(value);
    while (std::getline(ss, item, ','))
    {
        item.erase(std::remove_if(item.begin(), item.end(),
                   [](unsigned char c) { return std::isspace(c); }), item.end());
        if (!item.empty())
            out.push_back(item);
    }
    return out;
}

std::vector<std::string> VisibleGpuDeviceList(const ArgPP &args)
{
    if (args.IsCatched("gpu_devices"))
        return SplitCommaList(args.GetStringValue("gpu_devices", 0));

    const char *visible = std::getenv("CUDA_VISIBLE_DEVICES");
    if (visible && *visible)
        return SplitCommaList(visible);

    std::vector<std::string> devices;
    for (int i = 0; i < 64; ++i)
    {
        std::string path = "/dev/nvidia" + std::to_string(i);
        if (access(path.c_str(), F_OK) == 0)
            devices.push_back(std::to_string(i));
    }
    return devices;
}

long long ReadMemAvailableMb()
{
    std::ifstream f("/proc/meminfo");
    std::string name;
    long long value = 0;
    std::string unit;
    while (f >> name >> value >> unit)
        if (name == "MemAvailable:")
            return value / 1024;
    return 0;
}

bool EnsureDirectoryRecursive(const std::string &path)
{
    if (path.empty())
        return false;

    std::string current;
    size_t pos = 0;
    if (path[0] == '/')
    {
        current = "/";
        pos = 1;
    }

    while (pos <= path.size())
    {
        size_t next = path.find('/', pos);
        std::string part = path.substr(pos, next == std::string::npos
                                             ? std::string::npos
                                             : next - pos);
        if (!part.empty())
        {
            if (current.empty() || current == "/")
                current += part;
            else
                current += "/" + part;

            if (mkdir(current.c_str(), 0755) != 0 && errno != EEXIST)
                return false;
        }
        if (next == std::string::npos)
            break;
        pos = next + 1;
    }
    return true;
}

double EnvDoubleMain(const char *name, double fallback)
{
    const char *value = std::getenv(name);
    if (!value || !*value)
        return fallback;
    char *end = nullptr;
    double parsed = std::strtod(value, &end);
    return (end && *end == '\0' && parsed > 0.0) ? parsed : fallback;
}

bool FlagMatches(const std::string &arg, const std::string &name)
{
    std::string token;
    if (arg.size() > 2 && arg[0] == '-' && arg[1] == '-')
        token = arg.substr(2);
    else if (arg.size() == 2 && arg[0] == '-')
        token = arg.substr(1);
    else
        return false;
    const CliOptionSpec *spec = FindCliOptionSpec(token);
    return spec ? spec->key == name : token == name;
}

std::string ExpandOutputTemplate(const ArgPP &args, std::string path)
{
    size_t percent = 0;
    while ((percent = path.find('%', percent)) != std::string::npos)
    {
        const size_t end = path.find('_', percent + 1);
        if (end == std::string::npos)
            throw std::runtime_error("unterminated output placeholder");

        std::string placeholder = path.substr(percent + 1, end - percent - 1);
        size_t digitCount = 0;
        while (digitCount < placeholder.size()
               && std::isdigit(static_cast<unsigned char>(placeholder[digitCount])))
            ++digitCount;
        size_t valueIndex = 0;
        if (digitCount != 0)
        {
            valueIndex = static_cast<size_t>(std::strtoul(
                placeholder.substr(0, digitCount).c_str(), nullptr, 10));
            placeholder.erase(0, digitCount);
        }
        const CliOptionSpec *spec = FindCliOptionSpec(placeholder);
        if (!spec)
            throw std::runtime_error("unknown output placeholder");

        const std::string value = args.GetStringValue(spec->key, valueIndex);
        path.replace(percent, end - percent, value);
        percent += value.size();
    }
    return path;
}

int ParallelMultigridRemoveCount(const std::string &arg)
{
    struct Item { const char *name; int values; };
    static const Item items[] = {
        {"multigrid", 3}, {"multikeq", 3}, {"multikeq_list", 1}, {"multigrid_parallel", 1},
        {"multigrid_threads", 1}, {"rs", 1}, {"k_eq", 1},
        {"threads", 1}, {"gpu_devices", 1}, {"multikeq_shared_batches", 0},
        {"multikeq_batch_ratio", 1}, {"o", 1}
    };
    for (const Item &item : items)
    {
        if (FlagMatches(arg, item.name))
            return item.values;
    }
    return -1;
}

std::string ParallelBatchLabel(bool byKEq,
                               const std::vector<double> &batch,
                               int batchIndex)
{
    if (batch.empty())
        return "batch" + std::to_string(batchIndex + 1);
    if (batch.size() == 1)
        return std::string(byKEq ? "keq" : "D") + SizeLabel(batch.front());
    double minValue = *std::min_element(batch.begin(), batch.end());
    double maxValue = *std::max_element(batch.begin(), batch.end());
    return std::string(byKEq ? "keq" : "D") + SizeLabel(minValue)
        + "_to_" + SizeLabel(maxValue)
        + "_batch" + std::to_string(batchIndex + 1);
}

bool WriteParallelSizeList(const std::string &path,
                           const std::vector<double> &batch)
{
    std::ofstream out(path.c_str(), std::ios::out | std::ios::trunc);
    if (!out.is_open())
        return false;
    out << std::setprecision(17);
    for (double value : batch)
        out << value << '\n';
    return true;
}

std::vector<std::vector<double>> BuildParallelBatches(
    const std::vector<double> &sizes,
    bool byKEq,
    bool useGpu,
    int jobs,
    bool sharedKeqRequested,
    double maxKeqRatio)
{
    std::vector<std::vector<double>> batches;
    if (sizes.empty())
        return batches;

    bool sharedKeqBatches = sharedKeqRequested;
    if (std::getenv("MBS_PARALLEL_SHARED_KEQ"))
        sharedKeqBatches = std::atoi(std::getenv("MBS_PARALLEL_SHARED_KEQ")) != 0;
    sharedKeqBatches = sharedKeqBatches && byKEq && useGpu
        && sizes.size() > (size_t)std::max(1, jobs);

    if (!sharedKeqBatches)
    {
        batches.reserve(sizes.size());
        for (double value : sizes)
            batches.push_back(std::vector<double>(1, value));
        return batches;
    }

    maxKeqRatio = std::max(1.0, maxKeqRatio);
    std::vector<double> sorted = sizes;
    std::sort(sorted.begin(), sorted.end());

    std::vector<double> current;
    for (double value : sorted)
    {
        if (!current.empty())
        {
            double kmin = current.front();
            double ratio = kmin > 0.0 ? value / kmin : 1.0;
            if (ratio > maxKeqRatio)
            {
                batches.push_back(current);
                current.clear();
            }
        }
        current.push_back(value);
    }
    if (!current.empty())
        batches.push_back(current);
    return batches;
}

int RunParallelMultigrid(int argc, const char *argv[], const ArgPP &args, bool useGpu)
{
    bool byD = args.IsCatched("multigrid");
    bool byKEqRange = args.IsCatched("multikeq");
    bool byKEqList = args.IsCatched("multikeq_list");
    bool byKEq = byKEqRange || byKEqList;
    if (byD == byKEq)
    {
        std::cerr << "ERROR: --multigrid_parallel requires exactly one of --multigrid, --multikeq, or --multikeq_list." << std::endl;
        return 1;
    }
    if (byD && !args.IsCatched("pf"))
    {
        std::cerr << "ERROR: parallel --multigrid currently requires --pf, because it resizes file particles with --rs." << std::endl;
        return 1;
    }

    std::vector<std::string> gpuDevices = useGpu ? VisibleGpuDeviceList(args) : std::vector<std::string>();
    int jobs = args.IsCatched("multigrid_parallel")
        ? args.GetIntValue("multigrid_parallel", 0)
        : 1;
    if (jobs < 0)
    {
        std::cerr << "ERROR: --multigrid_parallel must be >= 0 (0 = auto)." << std::endl;
        return 1;
    }
    if (jobs == 0)
        jobs = useGpu ? std::max(1, (int)gpuDevices.size())
                      : std::max(1, DefaultPhysicalCoreCount());
    int childThreads = args.IsCatched("multigrid_threads")
        ? args.GetIntValue("multigrid_threads", 0)
        : (args.IsCatched("threads")
            ? args.GetIntValue("threads", 0)
            : (useGpu ? 1 : std::max(1, DefaultPhysicalCoreCount() / jobs)));
    if (childThreads < 1)
    {
        std::cerr << "ERROR: --multigrid_threads must be >= 1." << std::endl;
        return 1;
    }

    std::vector<double> sizes;
    if (byKEqList)
    {
        try
        {
            sizes = ReadSizeList(args.GetStringValue("multikeq_list", 0));
        }
        catch (const std::exception &ex)
        {
            std::cerr << "ERROR: " << ex.what() << std::endl;
            return 1;
        }
    }
    else
    {
        std::string key = byKEq ? "multikeq" : "multigrid";
        double minValue = args.GetDoubleValue(key, 0);
        double maxValue = args.GetDoubleValue(key, 1);
        int count = args.GetIntValue(key, 2);
        if (minValue <= 0 || maxValue <= 0)
        {
            std::cerr << "ERROR: multigrid sizes must be positive." << std::endl;
            return 1;
        }
        sizes = GenerateLogSizes(minValue, maxValue, count);
    }

    std::string baseOut = args.IsCatched("o")
        ? ExpandOutputTemplate(args, args.GetStringValue("o", 0))
        : "multigrid_parallel";
    if (!EnsureDirectoryRecursive(baseOut))
    {
        std::cerr << "ERROR: could not create output root '" << baseOut
                  << "': " << strerror(errno) << std::endl;
        return 1;
    }

    std::vector<std::string> baseArgs;
    baseArgs.reserve(argc + 8);
    baseArgs.push_back(argv[0]);
    for (int i = 1; i < argc; ++i)
    {
        std::string a(argv[i]);
        int skip = ParallelMultigridRemoveCount(a);
        if (skip >= 0)
        {
            i += skip;
            continue;
        }
        baseArgs.push_back(a);
    }

    const double memFraction = std::max(0.10, std::min(0.95,
        EnvDoubleMain("MBS_PARALLEL_MEM_FRACTION", 0.70)));
    const long long memAvailableMb = ReadMemAvailableMb();
    const long long childMemBudgetMb = (useGpu && jobs > 0 && memAvailableMb > 0)
        ? std::max(512LL, (long long)((double)memAvailableMb * memFraction / jobs))
        : 0;
    double sharedKeqMaxRatio = args.IsCatched("multikeq_batch_ratio")
        ? args.GetDoubleValue("multikeq_batch_ratio", 0)
        : EnvDoubleMain("MBS_PARALLEL_KEQ_BATCH_RATIO", 1.05);
    if (sharedKeqMaxRatio < 1.0)
    {
        std::cerr << "ERROR: --multikeq_batch_ratio must be >= 1." << std::endl;
        return 1;
    }

    std::vector<std::vector<double>> batches =
        BuildParallelBatches(sizes, byKEq, useGpu, jobs,
                             args.IsCatched("multikeq_shared_batches"),
                             sharedKeqMaxRatio);

    std::cout << "Parallel multigrid: " << sizes.size() << " "
              << (byKEq ? "k_eq" : "Dmax") << " sizes, jobs=" << jobs
              << ", batches=" << batches.size()
              << ", child_threads=" << childThreads
              << (useGpu ? " (--gpu)" : "") << std::endl;
    if (byKEq && batches.size() < sizes.size())
        std::cout << "Parallel multigrid shared k_eq batches: child processes "
                  << "reuse one oldauto trace for all sizes in their batch; "
                  << "max kmax/kmin=" << sharedKeqMaxRatio
                  << std::endl;
    if (useGpu)
    {
        std::cout << "GPU scheduler devices:";
        if (gpuDevices.empty())
            std::cout << " none detected; children will use default CUDA selection";
        for (const std::string &device : gpuDevices)
            std::cout << " " << device;
        std::cout << std::endl;
        if (childMemBudgetMb > 0)
        {
            std::cout << "GPU scheduler RAM budget: MemAvailable="
                      << memAvailableMb << " MB, jobs=" << jobs
                      << ", fraction=" << memFraction
                      << ", child_budget=" << childMemBudgetMb
                      << " MB" << std::endl;
        }
    }
    std::cout << "Output root: " << baseOut << std::endl;

    struct RunningChild { pid_t pid; std::string label; };
    std::vector<RunningChild> running;
    int failures = 0;
    size_t nextGpu = 0;
    std::set<std::string> usedLabels;
    int jobIndex = 0;

    auto waitOne = [&]() {
        int status = 0;
        pid_t pid = wait(&status);
        if (pid <= 0)
            return;
        auto it = std::find_if(running.begin(), running.end(),
            [pid](const RunningChild &c) { return c.pid == pid; });
        std::string label = (it == running.end()) ? std::to_string(pid) : it->label;
        if (it != running.end())
            running.erase(it);
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0)
        {
            ++failures;
            std::cerr << "Parallel multigrid child failed: " << label
                      << " status=" << status << std::endl;
        }
        else
        {
            std::cout << "Parallel multigrid child done: " << label << std::endl;
        }
    };

    for (const std::vector<double> &batch : batches)
    {
        while ((int)running.size() >= jobs)
            waitOne();

        const std::string baseLabel = ParallelBatchLabel(byKEq, batch, jobIndex);
        std::string label = baseLabel;
        if (usedLabels.count(label) != 0)
            label = baseLabel + "_job" + std::to_string(jobIndex + 1);
        while (usedLabels.count(label) != 0)
            label = baseLabel + "_job" + std::to_string(++jobIndex + 1);
        usedLabels.insert(label);
        ++jobIndex;

        std::vector<std::string> child = baseArgs;
        child.push_back("--threads");
        child.push_back(std::to_string(childThreads));
        if (byKEq && batch.size() > 1)
        {
            const std::string batchListPath = baseOut + "/" + label + "_keq.txt";
            if (!WriteParallelSizeList(batchListPath, batch))
            {
                std::cerr << "ERROR: could not write k_eq batch list '"
                          << batchListPath << "': " << strerror(errno)
                          << std::endl;
                ++failures;
                continue;
            }
            child.push_back("--multikeq_list");
            child.push_back(batchListPath);
        }
        else if (byKEq)
        {
            child.push_back("--k_eq");
            child.push_back(std::to_string(batch.front()));
        }
        else
        {
            child.push_back("--rs");
            child.push_back(std::to_string(batch.front()));
        }
        child.push_back("-o");
        child.push_back(baseOut + "/" + label);

        if (byKEq && batch.size() > 1)
        {
            const double kmin = *std::min_element(batch.begin(), batch.end());
            const double kmax = *std::max_element(batch.begin(), batch.end());
            const double ratio = kmin > 0.0 ? kmax / kmin : 1.0;
            std::cout << "Batch " << label << ": k_eq " << kmin << ".."
                      << kmax << ", n_sizes=" << batch.size()
                      << ", reference=max, kmax/kmin=" << ratio
                      << ". Child oldauto log reports the actual reference grid."
                      << std::endl;
        }

        std::string childGpuDevice;
        if (useGpu && !gpuDevices.empty())
        {
            childGpuDevice = gpuDevices[nextGpu % gpuDevices.size()];
            ++nextGpu;
        }

        std::cout << "Starting " << label;
        if (!childGpuDevice.empty())
            std::cout << " [CUDA_VISIBLE_DEVICES=" << childGpuDevice << "]";
        std::cout << ":";
        for (const std::string &s : child)
            std::cout << " " << ShellQuote(s);
        std::cout << std::endl;

        pid_t pid = fork();
        if (pid < 0)
        {
            std::cerr << "ERROR: fork failed: " << std::strerror(errno) << std::endl;
            ++failures;
            continue;
        }
        if (pid == 0)
        {
            if (!childGpuDevice.empty())
            {
                setenv("CUDA_VISIBLE_DEVICES", childGpuDevice.c_str(), 1);
                setenv("MBS_GPU_SLOT", childGpuDevice.c_str(), 1);
            }
            if (childMemBudgetMb > 0 && std::getenv("MBS_HOST_MEM_BUDGET_MB") == nullptr)
                setenv("MBS_HOST_MEM_BUDGET_MB",
                       std::to_string(childMemBudgetMb).c_str(), 1);
            std::string logPath = baseOut + "/" + label + ".run.log";
            int fd = open(logPath.c_str(), O_CREAT | O_WRONLY | O_TRUNC, 0644);
            if (fd >= 0)
            {
                dup2(fd, STDOUT_FILENO);
                dup2(fd, STDERR_FILENO);
                close(fd);
            }
            std::vector<char*> execArgs;
            execArgs.reserve(child.size() + 1);
            for (std::string &s : child)
                execArgs.push_back(const_cast<char*>(s.c_str()));
            execArgs.push_back(nullptr);
            execvp(execArgs[0], execArgs.data());
            std::cerr << "ERROR: exec failed: " << std::strerror(errno) << std::endl;
            _exit(127);
        }
        running.push_back({pid, label});
    }

    while (!running.empty())
        waitOne();

    if (failures)
        std::cerr << "Parallel multigrid finished with " << failures << " failed child process(es)." << std::endl;
    else
        std::cout << "Parallel multigrid finished successfully." << std::endl;
    return failures ? 1 : 0;
}

AngleRange GetRange(const ArgPP &parser, const std::string &key,
                    Particle *particle)
{
    int number;
    double min, max;

    if (key == "b")
    {
        number = parser.GetIntValue("random", 0);

        if (parser.IsCatched("b"))
        {
            min = DegToRad(parser.GetDoubleValue(key, 0));
            max = DegToRad(parser.GetDoubleValue(key, 1));
        }
        else
        {
            min = 0;
            max = particle->GetSymmetry().beta;
        }
    }
    else if (key == "g")
    {
        number = parser.GetIntValue("random", 1);

        if (parser.IsCatched("g"))
        {
            min = DegToRad(parser.GetDoubleValue(key, 0));
            max = DegToRad(parser.GetDoubleValue(key, 1));
        }
        else
        {
            min = 0;
            max = particle->GetSymmetry().gamma;
        }
    }
    else
    {
        cerr << "Error! " << __FUNCTION__;
        throw std::exception();
    }

    return AngleRange(min, max, number);
}

static std::string PreparedRecipe(const ArgPP& args,bool memoryProfile=false){
    // Observation coordinates and output destinations cannot affect a beam.
    const std::set<std::string> omit={"o","close","log","no_text_reports","profile_phases","grid","tgrid","nphi","trace_cache_mb","po_prepare_threads","threads","chunk","orientation_pipeline","orientation_prefix_output","phi_subrules",
        // These files/threads affect the control estimator after beam
        // preparation. In fullauto each angular packet has another weight
        // file; including its path discarded otherwise identical CPU traces.
        // Keep the control mode, geometry, material, pruning, depth, sampling
        // and backend in the key, including particle-file contents.
        "analytic_control_weights","analytic_mean_cache","analytic_mean_reference","analytic_mean_threads"};
    std::ostringstream key;
    for(const auto& spec:GetCliOptionSpecs())if(args.IsCatched(spec.key)&&!omit.count(spec.key)){
        if(memoryProfile&&(spec.key=="sobol_offset"||spec.key=="orientation_prefix_output"))continue;
        key<<spec.key.size()<<':'<<spec.key;
        // The memory model may cross Sobol blocks; cached beams must not.
        if(memoryProfile&&spec.key=="sobol_seed")continue;
        if(spec.key=="pf"){
            WorkerMemoryStage::AppendPreparedParticleIdentity(key,args.GetStringValue(spec.key));
        }else for(unsigned i=0;i<args.GetArgNumber(spec.key);++i){const auto value=args.GetStringValue(spec.key,i);key<<value.size()<<':'<<value;}
    }
    key<<FormatRuntimeEnvironmentReport(QueryRuntimeEnvironmentSnapshot());return key.str();
}

int RunCalculation(int argc, const char* argv[])
{
    ConfigureDefaultOpenMP();
    Tracks trackGroups;

    int mpi_rank = 0, mpi_size = 1;

    std::string additionalSummary;

    // Build command line string for logging
    std::string cmdLine;
    for (int i = 0; i < argc; ++i) {
        if (i > 0) cmdLine += " ";
        cmdLine += argv[i];
    }
    additionalSummary = "Command: " + cmdLine + "\n";

    if (argc <= 1)
    {
        PrintHelp();
        PrintCommandLineError("no command-line options were provided.");
        return FinishWithCode(2);
    }

    // Check --help before full parse (avoids required arg errors)
    for (int i = 1; i < argc; ++i) {
        std::string a(argv[i]);
        if (a == "--help" || a == "-h") { PrintHelp(); return FinishWithCode(0); }
        if (a == "--help-debug") { PrintDebugHelp(); return FinishWithCode(0); }
        if (a == "--version") { PrintVersion(); return FinishWithCode(0); }
    }

#if defined(USE_CUDA) && defined(MBS_GPU_DEFAULT_ON)
    const bool defaultGpu = true;
#else
    const bool defaultGpu = false;
#endif
#ifdef USE_CUDA
    const bool cudaCompiled = true;
#else
    const bool cudaCompiled = false;
#endif

    ArgPP args;
    SetArgRules(args);
    RunConfig config;
    try
    {
        DevTimeline::Mark("m_parse_begin");
        args.Parse(argc, argv);
        config = RunConfig::FromCommandLine(args, defaultGpu, cudaCompiled);
        DevTimeline::Mark("m_parse_end");
    }
    catch (const std::bad_alloc &)
    {
        std::cerr << "ERROR: calculation failed: host memory allocation was denied"
                  << "\n  Fix: reduce --orientation-chunk or the theta/phi grid, "
                     "run fewer concurrent jobs, or increase "
                     "MBS_HOST_MEM_BUDGET_MB."
                  << std::endl;
        return 1;
    }
    catch (const std::exception &ex)
    {
        PrintCommandLineError(ex.what());
        return FinishWithCode(2);
    }

    for (const std::string &warning : config.warnings)
        std::cerr << "WARNING: " << warning << std::endl;

    if (config.threads > 0)
    {
        ConfigureOpenMPThreads(config.threads);
    }

    const std::string traceMode=args.IsCatched("po_trace_backend")?args.GetStringValue("po_trace_backend"):"";
    const bool packetHybrid=traceMode=="packet-hybrid";
    const bool hybridTrace=packetHybrid||traceMode=="hybrid";
    const bool explicitCache = args.IsCatched("trace_cache_mb");
    const auto resources = QueryRuntimeMemorySnapshot();
    const char* hostBudget = std::getenv("MBS_HOST_MEM_BUDGET_MB");
    bool traceBufferPool = false;
#ifdef USE_CUDA
    traceBufferPool = GpuConvexQueue::Capacity::BufferPoolEnabled()
        || (packetHybrid && !std::getenv("MBS_GPU_TRACE_BUFFER_POOL"));
#endif
    const auto cacheLimits = TraceCachePolicy::Resolve(
        persistentWorker, explicitCache, explicitCache ? args.GetIntValue("trace_cache_mb") : 0,
        resources.ramAvailableKb, hostBudget != nullptr, hostBudget ? std::atoll(hostBudget) : 0,
        traceBufferPool);
    // MBSDEV_TRACE_CACHE_MIB: development measurement of the host prepared-beam
    // cache size only (no MBS_ prefix: not in run signatures).
    const char* devCacheMib = std::getenv("MBSDEV_TRACE_CACHE_MIB");
    const long long cacheMb = devCacheMib ? std::atoll(devCacheMib) : cacheLimits.hostMiB;
    PreparedReuse::Configure(size_t(cacheMb) * 1024 * 1024);
#ifdef USE_CUDA
    GpuConvexQueue::SetCacheLimit(size_t(cacheLimits.gpuRawMiB) * 1024 * 1024);
    std::cout << "Trace caches: host_prepared_MiB=" << cacheMb
              << " gpu_raw_MiB=" << cacheLimits.gpuRawMiB
              << " explicit_limit=" << (explicitCache ? 1 : 0)
              << " trace_buffer_pool=" << (traceBufferPool ? 1 : 0) << std::endl;
#endif
    const bool useGpu = config.useGpu;
    const bool useFft = config.useFft;

    if (args.IsCatched("fullauto"))
    {
        try {
            std::string shapeSummary;
            auto shape=CreateConfiguredParticle(args,::complex(config.refractiveReal,config.refractiveImag),config.wavelengthUm,shapeSummary);
            const bool checkBodyMirror=config.method==RunMethod::PhysicalOptics
                && (!args.IsCatched("fullauto_mirror") || args.GetStringValue("fullauto_mirror")!="off")
                && (!args.IsCatched("fullauto_symmetry_checks") || args.GetStringValue("fullauto_symmetry_checks")!="off");
            return FullAuto::Run(args,config,argc,argv,shape->MaximumEdgeLength(),shape->MaximalDimention(),shape->Volume(),
                config.geometry==GeometryClassification::Nonconvex ||
                (config.geometry!=GeometryClassification::Convex && shape->isConcave),checkBodyMirror && shape->HasBodyXZMirror());
        }
        catch (const std::exception& error)
        {
            PrintCommandLineError(error.what());
            return 2;
        }
    }

#ifdef USE_MPI
    int mpiInitialized=0;MPI_Initialized(&mpiInitialized);
    if(!mpiInitialized)MPI_Init(&argc, const_cast<char***>(&argv));
    MpiFinalizeGuard mpiFinalizeGuard;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
    if (mpi_rank == 0 && mpi_size > 1)
        std::cout << "MPI: " << mpi_size << " processes" << std::endl;
#endif
    if (mpi_rank == 0 && config.adaptive.loadedFromFile)
        std::cout << DescribeAdaptiveConvergenceLimits(config.adaptive);

    const RuntimeEnvironmentSnapshot runtimeEnvironment =
        QueryRuntimeEnvironmentSnapshot();
    // Use the caller's environment, before mapping --po-trace-backend to
    // internal MBS_GPU_TRACE_* variables (including disabled switches).
    const bool gpuTraceEnabled = UseGpuTracePrefilter(args, useGpu, runtimeEnvironment);
    if (!runtimeEnvironment.experimental.empty()
        && !args.IsCatched("allow_experimental_environment"))
    {
        if (mpi_rank == 0)
        {
            std::cerr << "ERROR: result-affecting experimental MBS_* environment variables are active:";
            for (const std::string &name : runtimeEnvironment.experimental)
                std::cerr << ' ' << name;
            std::cerr << "\n  Fix: unset them for a reproducible production run, or pass "
                         "--allow-experimental-environment to acknowledge and log them."
                      << std::endl;
        }
        return 2;
    }
    if(!traceMode.empty()) {
        const bool resident=traceMode!="cpu";
        for(const char* name:{"MBS_GPU_TRACE_CONVEX_QUEUE","MBS_GPU_TRACE_CONVEX_LEVELS","MBS_GPU_TRACE_CONVEX_DIRECT"})
            setenv(name,resident?"1":"0",1);
        setenv("MBS_GPU_TRACE_HYBRID",hybridTrace?"1":"0",1);
        if(packetHybrid){
            // Native workers restore the request environment between commands.
            // Respect explicit capacity, scheduling and thread overrides.
            setenv("MBS_GPU_TRACE_DEEP_CAPACITY","1",0);
            setenv("MBS_GPU_TRACE_CONVEX_SCHEDULE","split8",0);
            setenv("MBS_GPU_TRACE_BUFFER_POOL","1",0);
            setenv("MBS_GPU_RESIDENT_FACET_CONTROL","1",0);
            setenv("MBS_GPU_HYBRID_GPU_THREADS","1",0);
            if(args.IsCatched("analytic_facet_average"))setenv("MBS_GPU_HYBRID_PRODUCER_CUDA","0",0);
        }
        additionalSummary+="PO tracing backend requested: "+traceMode+" (unsupported cases retain CPU preparation)\n";
    }
    additionalSummary += FormatRuntimeEnvironmentReport(runtimeEnvironment);

    if (mpi_size > 1
        && (config.orientation == OrientationMode::Fixed
            || config.orientation == OrientationMode::File))
    {
        if (mpi_rank == 0)
            std::cerr << "ERROR: " << OrientationModeName(config.orientation)
                      << " does not partition work across MPI ranks and would race on output files.\n"
                      << "  Fix: run this orientation mode with one MPI rank, or use a supported averaged mode such as --sobol or --euler-grid."
                      << std::endl;
        return 2;
    }

    RenameConsole("MBS");

    if (args.IsCatched("multigrid_parallel")
        || (config.method == RunMethod::GeometricalOptics
            && (args.IsCatched("multigrid")
                || args.IsCatched("multikeq")
                || args.IsCatched("multikeq_list"))))
    {
        if (mpi_size > 1)
        {
            if (mpi_rank == 0)
                std::cerr << "ERROR: process-parallel size scans cannot run inside a multi-rank MPI job.\n"
                          << "  Fix: launch this command directly with --scan-jobs N, or remove "
                             "--scan-jobs and use one supported serial PO scan path."
                          << std::endl;
            return 2;
        }
        return RunParallelMultigrid(argc, argv, args, useGpu);
    }

    GpuDeviceInfo gpuInfo;
    if (useGpu)
    {
        std::string gpuError;
        DevTimeline::Mark("m_gpu_check_begin");
        const bool gpuReady = CheckGpuRuntime(gpuInfo, gpuError);
        DevTimeline::Mark("m_gpu_check_end");
        if (!gpuReady)
        {
            std::cerr << "ERROR: CUDA GPU backend is unavailable: "
                      << gpuError << "\n"
                      << "  Fix: verify that nvidia-smi sees the GPU and that the CUDA "
                      << "runtime libraries are available, or select --backend cpu."
                      << std::endl;
            return 1;
        }

        std::cout << "GPU backend: " << FormatGpuInfo(gpuInfo)
                  << (defaultGpu && config.backend == RunBackend::Auto ? " (default)" : "")
                  << std::endl;
        additionalSummary += "GPU backend: " + FormatGpuInfo(gpuInfo) + "\n";
        const char *partitionValue = std::getenv("MBS_GPU_TRACE_PARTITION");
        const bool gpuTracePartition = partitionValue != nullptr
            && partitionValue[0] == '1' && partitionValue[1] == '\0';
        const char *exactValue = std::getenv("MBS_GPU_TRACE_EXACT_HIT");
        const bool gpuTraceExact = exactValue != nullptr
            && exactValue[0] == '1' && exactValue[1] == '\0';
        const std::string gpuTraceMode = !gpuTraceEnabled
            ? "disabled"
            : gpuTracePartition
                ? "experimental (CUDA ordering, exact hit and polygon partition; CPU optics)"
                : gpuTraceExact
                    ? "experimental (CUDA ordering and exact hit; polygon splitting on CPU)"
                    : "automatic (CUDA ordering/prefilter, exact splitting on CPU)";
        std::cout << "GPU trace profile: " << gpuTraceMode << std::endl;
        additionalSummary += "GPU trace profile: " + gpuTraceMode + "\n";
    }
    additionalSummary += FormatRuntimeResourceReport("startup", useGpu);

    try
    {

    double re = config.refractiveReal;
    double im = config.refractiveImag;
    double wave = config.wavelengthUm;
    int ringPoints = args.IsCatched("ring_points") ? args.GetIntValue("ring_points", 0) : 3;
    if (ringPoints < 1)
    {
        std::cerr << "WARNING: --ring_points must be >= 1; using 3." << std::endl;
        ringPoints = 3;
    }

    if (wave <= 0)
    {
        std::cerr << "WARNING: wavelength is not positive; r_eq is reported but k_eq is set to 0." << std::endl;
    }

    // Enable absorption automatically when Im(ri) != 0
    bool isAbs = args.IsCatched("abs") || (im != 0);
    ::complex refrIndex = ::complex(re, isAbs ? im : 0);

    // TODO: AggregateBuilder

    DevTimeline::Mark("m_particle_begin");
    std::unique_ptr<Particle> particleOwner = CreateConfiguredParticle(args,refrIndex,wave,additionalSummary);
    Particle* particle = particleOwner.get();
    DevTimeline::Mark("m_particle_end");

    additionalSummary += "\tRefractive index: " + to_string(re);

    if (fabs(im) > 64.0*DBL_EPSILON)
    {
        additionalSummary +=  " + i\n";
    }

    additionalSummary += "\n";

    double particleArea = particle->Area();
    double particleVolume = particle->Volume();
    double rEq = (particleVolume > 0)
        ? pow(3.0 * particleVolume / (4.0 * M_PI), 1.0 / 3.0)
        : 0.0;
    double kEq = (wave > 0) ? (2.0 * M_PI * rEq / wave) : 0.0;
    additionalSummary += "\tArea:" + to_string(particleArea) + "\n";
    additionalSummary += "\tVolume:" + to_string(particleVolume) + "\n";
    additionalSummary += "\tr_eq:" + to_string(rEq) + "\n";
    additionalSummary += "\tk_eq:" + to_string(kEq)
            + " (2*pi*r_eq/lambda)\n\n";

    // Geometry files must describe the same effective classification that is
    // used by tracing, including an explicit user override.
    if (config.geometry == GeometryClassification::Nonconvex)
        particle->isConcave = true;
    else if (config.geometry == GeometryClassification::Convex)
        particle->isConcave = false;
    if (args.IsCatched("save_geometry"))
        additionalSummary += "Saved particle geometry: "
            + args.GetStringValue("save_geometry", 0) + "\n";

    int reflNum = config.maxReflections;
    additionalSummary += "Number of secondary reflections: " + to_string(reflNum) + "\n";
    if (args.IsCatched("r"))
        additionalSummary += "Beam area restriction ratio: "
            + std::to_string(args.GetDoubleValue("r", 0)) + "\n";

    string dirName;
    if (args.IsCatched("o"))
    {
        dirName = args.GetStringValue("o");
    }
    else
    {
        // Auto-generate unique output name: results/run_YYYYMMDD_HHMMSS
        time_t now = time(nullptr);
        struct tm *t = localtime(&now);
        char ts[20];
        strftime(ts, sizeof(ts), "%Y%m%d_%H%M%S", t);
        string outDir = "results";
        mkdir(outDir.c_str(), 0755);
        dirName = outDir + "/run_" + ts;
        cout << "Output: " << dirName << endl;
    }
    dirName = ExpandOutputTemplate(args, dirName);

    // Create the output folder on rank 0, then make success or failure
    // collective before any rank enters the calculation.
    {
        string dir;
        string setupError;
        int setupOk = 1;
        if (mpi_rank == 0)
        {
            try
            {
                struct stat st;
                if (args.IsCatched("checkpoint") && stat(dirName.c_str(), &st) == 0
                    && S_ISDIR(st.st_mode))
                {
                    string fullDir = dirName;
                    size_t slash = fullDir.rfind('/');
                    dirName = (slash == string::npos) ? fullDir : fullDir.substr(slash + 1);
                    dir = fullDir + "/";
                    cout << "Checkpoint resume: reusing output folder " << fullDir << endl;
                }
                else
                {
                    const size_t slash = dirName.rfind('/');
                    if (slash != string::npos)
                    {
                        const string parent = slash == 0 ? "/" : dirName.substr(0, slash);
                        if (!EnsureDirectoryRecursive(parent))
                            throw std::runtime_error(
                                "cannot create output parent directory '" + parent
                                + "': " + std::strerror(errno)
                                + "\n  Fix: choose a writable --output path or create its parent directory.");
                    }
                    dir = CreateFolder(dirName);
                    struct stat created;
                    if (stat(dir.c_str(), &created) != 0 || !S_ISDIR(created.st_mode))
                        throw std::runtime_error(
                            "cannot create output directory '" + dir + "'.\n"
                            "  Fix: choose a writable --output path and verify free space and permissions.");
                }
                if (args.IsCatched("save_geometry"))
                {
                    const std::string geometryPath =
                        args.GetStringValue("save_geometry", 0);
                    particle->Output(geometryPath);
                    cout << "Saved particle geometry: " << geometryPath << endl;
                }
            }
            catch (const std::exception &ex)
            {
                setupOk = 0;
                setupError = ex.what();
            }
        }
#ifdef USE_MPI
        if (mpi_size > 1)
        {
            MPI_Bcast(&setupOk, 1, MPI_INT, 0, MPI_COMM_WORLD);
            int errorLen = mpi_rank == 0 ? (int)setupError.size() : 0;
            MPI_Bcast(&errorLen, 1, MPI_INT, 0, MPI_COMM_WORLD);
            setupError.resize(errorLen);
            if (errorLen > 0)
                MPI_Bcast(&setupError[0], errorLen, MPI_CHAR, 0, MPI_COMM_WORLD);
            if (setupOk)
            {
                int dirLen = mpi_rank == 0 ? (int)dir.size() : 0;
                MPI_Bcast(&dirLen, 1, MPI_INT, 0, MPI_COMM_WORLD);
                dir.resize(dirLen);
                if (dirLen > 0)
                    MPI_Bcast(&dir[0], dirLen, MPI_CHAR, 0, MPI_COMM_WORLD);
                int nameLen = mpi_rank == 0 ? (int)dirName.size() : 0;
                MPI_Bcast(&nameLen, 1, MPI_INT, 0, MPI_COMM_WORLD);
                dirName.resize(nameLen);
                if (nameLen > 0)
                    MPI_Bcast(&dirName[0], nameLen, MPI_CHAR, 0, MPI_COMM_WORLD);
            }
        }
#endif
        if (!setupOk)
            throw std::runtime_error(setupError);
        dirName = dir + dirName;
    }

    bool isOutputGroups = args.IsCatched("gr");
    additionalSummary += "Wavelength (um): " + to_string(wave) + "\n";

    if (args.IsCatched("tr"))
    {
        string trackFileName = args.GetStringValue("tr");
        trackGroups.ImportTracks(particle->nFacets, trackFileName);
        trackGroups.shouldComputeTracksOnly = !args.IsCatched("all");
        trackGroups.shouldOutputGroups = args.IsCatched("gr");
    }
    else
    {

    }

    int nTheta = 1;
    if (args.IsCatched("grid"))
    {
        int gridArgs = args.GetArgNumber("grid");
        nTheta = (gridArgs == 3)
            ? (int)args.GetDoubleValue("grid", 2)
            : (int)args.GetDoubleValue("grid", 3);
    }

    additionalSummary += "Method: ";

    if (config.method == RunMethod::PhysicalOptics)
    {
        additionalSummary += "Physical optics";
        additionalSummary += ", shadow model: ";
        additionalSummary += args.IsCatched("po_shadow_model")
            ? args.GetStringValue("po_shadow_model") : "projected";

        if (args.IsCatched("karczewski"))
        {
            cout << "Note: --karczewski does not affect M11 (same Frobenius norm as RotateJones)." << endl;
            cout << "      Experimental flag for M33/M34/M44 research only." << endl;
        }

        if (args.IsCatched("extinction_only"))
        {
            if (mpi_size != 1)
                throw std::runtime_error("--extinction-only supports one MPI rank with OpenMP threads.");
            std::vector<double> diameters;
            if (args.IsCatched("multigrid") || args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
            {
                SerialSizeScan scan = BuildSerialSizeScan(args, particle, wave);
                for (double x : scan.xValues) diameters.push_back(x * wave / M_PI);
            }
            else diameters.push_back(particle->MaximalDimention());
            const double reference = *std::min_element(diameters.begin(), diameters.end());
            particle->Resize(reference);
            TracerPOTotal tracer(particle, reflNum, dirName);
            tracer.m_scattering->m_wave = wave;
            tracer.m_summary = additionalSummary;
            ApplyTraceCutoffOptions(args, tracer.m_scattering, false);
            HandlerPO handler(particle, &tracer.m_incidentLight, 0, wave);
            handler.isCoh = true;
            handler.SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, &handler);
            ApplyBeamCutoffOptions(args, &handler);
            handler.m_keepIntegralRayBudget = true;
            handler.m_writeTextReports = !args.IsCatched("no_text_reports");
            tracer.SetHandler(&handler);
            tracer.TraceExtinctionOnly(args.GetIntValue("hammersley", 0), diameters);
        }
        else if (args.IsCatched("fixed"))
        {
            additionalSummary += ", fixed orientation\n\n";

            ScatteringRange bsCone = SetConus(args);

            double beta  = args.GetDoubleValue("fixed", 0);
            double gamma = args.GetDoubleValue("fixed", 1);

            TracerPO tracer(particle, reflNum, dirName);
            tracer.m_summary = additionalSummary;
            ApplyTraceCutoffOptions(args, tracer.m_scattering, gpuTraceEnabled);

            HandlerPO *handler = new HandlerPO(particle, &tracer.m_incidentLight,
                                               nTheta, wave);
            std::unique_ptr<HandlerPO> handlerOwner(handler);
            if (args.IsCatched("r"))
            {
                tracer.m_scattering->restriction = args.GetDoubleValue("r", 0);
            }

            handler->isCoh = !args.IsCatched("incoh");
            handler->SetGpuEnabled(useGpu);
            ApplyFftOptions(config, handler);
            ApplyPOOutputOptions(args, handler, wave);
            handler->m_legacySign = args.IsCatched("legacy_sign");
            handler->useKarczewski = args.IsCatched("karczewski");
            handler->outputJones = args.IsCatched("jones");
            ApplyNphiOverride(args, bsCone);
            handler->SetScatteringSphere(bsCone);
            handler->SetTracks(&trackGroups);
            handler->SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, handler);
            ApplyBeamCutoffOptions(args, handler);

            if (args.IsCatched("log"))
            {
                tracer.m_logTime = args.GetIntValue("log");
            }

            tracer.shadowOff = args.IsCatched("shadow_off");
            tracer.SetIsOutputGroups(isOutputGroups);
            tracer.SetHandler(handler);
            tracer.TraceFixed(beta, gamma);
        }
        else if (HasDiffractionOrientation(args))
        {
            if (args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
            {
                double KmaxRef = 0.0;
                if (args.IsCatched("multikeq_list"))
                {
                    std::vector<double> listed = ReadSizeList(args.GetStringValue("multikeq_list", 0));
                    KmaxRef = *std::max_element(listed.begin(), listed.end());
                }
                else
                {
                    KmaxRef = args.GetDoubleValue("multikeq", 1);
                }
                if (KmaxRef <= 0 || wave <= 0)
                {
                    std::cerr << "ERROR: --multikeq requires positive Kmax/list max and wavelength." << std::endl;
                    return 1;
                }
                double v = particle->Volume();
                double req = (v > 0) ? pow(3.0 * v / (4.0 * M_PI), 1.0 / 3.0) : 0.0;
                if (req <= DBL_EPSILON)
                {
                    std::cerr << "ERROR: cannot apply --multikeq because current equivalent radius is zero." << std::endl;
                    return 1;
                }
                double targetReq = KmaxRef * wave / (2.0 * M_PI);
                double ratio = targetReq / req;
                particle->Resize(particle->MaximalDimention() * ratio);
                additionalSummary += "\tShared multikeq reference resize: k_eq="
                    + std::to_string(KmaxRef)
                    + ", Dmax=" + std::to_string(particle->MaximalDimention())
                    + ", resize factor=" + std::to_string(ratio) + "\n";
            }
            else if (args.IsCatched("multigrid"))
            {
                double DmaxRef = args.GetDoubleValue("multigrid", 1);
                if (DmaxRef <= 0)
                {
                    std::cerr << "ERROR: --multigrid requires positive Dmax." << std::endl;
                    return 1;
                }
                double oldD = particle->MaximalDimention();
                particle->Resize(DmaxRef);
                additionalSummary += "\tShared multigrid reference resize: Dmax="
                    + std::to_string(DmaxRef)
                    + ", resize factor=" + std::to_string(particle->MaximalDimention() / oldD)
                    + "\n";
            }

            const double particleDmax = particle->MaximalDimention();
            const double maxEdge = particle->MaximumEdgeLength();
            const double diffractionScale = DiffractionAngularScale(maxEdge, wave);
            const double delta_theta_deg = RadToDeg(diffractionScale);
            const bool canonicalSampling = HasCanonicalDiffractionOrientation(args);
            const double orientationSampling = canonicalSampling
                ? OrientationDiffractionSampling(args) : 0.0;
            const int legacyDiv = canonicalSampling ? 1 : args.GetIntValue("oldauto", 0);
            const double orient_step = canonicalSampling
                ? delta_theta_deg / orientationSampling
                : delta_theta_deg / ringPoints;

            // Get symmetry from particle
            double betaSym_deg = RadToDeg(particle->GetSymmetry().beta);
            double gammaSym_deg = RadToDeg(particle->GetSymmetry().gamma);
            bool mirrorGamma = args.IsCatched("mirror_gamma");
            double gammaRange_deg = mirrorGamma ? 0.5 * gammaSym_deg : gammaSym_deg;

            // Full grid: N = sym_range / step
            const int N_beta_full = DiffractionIntervalCount(
                betaSym_deg, orient_step, "beta");
            const int N_gamma_full = DiffractionIntervalCount(
                gammaRange_deg, orient_step, "gamma");
            int N_beta = canonicalSampling
                ? N_beta_full
                : (int)(((long long)N_beta_full + legacyDiv - 1) / legacyDiv);
            int N_gamma = canonicalSampling
                ? N_gamma_full
                : (int)(((long long)N_gamma_full + legacyDiv - 1) / legacyDiv);
            if (N_beta < 3) N_beta = 3;
            if (N_gamma < 3) N_gamma = 3;
            if ((long long)N_beta * N_gamma > std::numeric_limits<int>::max())
                throw std::overflow_error("diffraction orientation grid exceeds the supported 32-bit count");
            if (mirrorGamma && (N_gamma % 2 != 0))
            {
                int old = N_gamma;
                ++N_gamma;
                std::cerr << "WARNING: --mirror-gamma rounded diffraction gamma "
                          << "points to an even half-domain count: "
                          << old << " -> " << N_gamma << std::endl;
            }

            // N_phi priority: --nphi > --grid > default 360.
            // --grid has two forms: radius Nphi Ntheta, or theta1 theta2 Nphi Ntheta.
            int N_phi = 360;
            if (args.IsCatched("nphi"))
            {
                N_phi = args.GetIntValue("nphi", 0);
            }
            else if (args.IsCatched("grid"))
            {
                int gridArgs = args.GetArgNumber("grid");
                N_phi = (gridArgs == 3)
                    ? (int)args.GetDoubleValue("grid", 1)
                    : (int)args.GetDoubleValue("grid", 2);
            }
            N_phi = MirrorSafePhiCount(args, N_phi);

            cout << (canonicalSampling
                ? "=== diffraction sampling ===" : "=== legacy diffraction grid ===") << endl;
            cout << "  Dmax_particle=" << particleDmax
                 << " um, lmax_edge=" << maxEdge
                 << " um, lambda=" << wave << " um" << endl;
            cout << "  Diffraction scale xi: " << delta_theta_deg << " deg" << endl;
            if (canonicalSampling)
                cout << "  Orientation sampling q=" << orientationSampling
                     << ", target step xi/q=" << orient_step << " deg" << endl;
            else
                cout << "  Legacy orientation base step: " << orient_step
                     << " deg (ring-points=" << ringPoints << ")" << endl;
            cout << "  Orientation grid: " << N_beta << " x " << N_gamma
                 << " = " << (long long)N_beta * N_gamma << " orientations" << endl;
            if (!canonicalSampling)
                cout << "  Legacy grid-count divisor: " << legacyDiv << endl;
            if (mirrorGamma)
                cout << "  Gamma mirror symmetry: using 0.." << gammaRange_deg
                     << " deg instead of 0.." << gammaSym_deg << " deg" << endl;
            cout << "  n=" << reflNum << endl;

            additionalSummary += canonicalSampling
                ? ", diffraction sampling q=" + to_string(orientationSampling) + "\n\n"
                : ", legacy diffraction grid divisor=" + to_string(legacyDiv) + "\n\n";
            if (mirrorGamma)
                additionalSummary += "\tGamma mirror symmetry: 0.."
                    + to_string(gammaRange_deg) + " deg\n";

            // Build conus
            const bool canonicalScattering = HasCanonicalDiffractionScattering(args);
            const bool legacyScattering = args.IsCatched("diffraction_limit_grid");
            const bool automaticScattering = canonicalScattering || legacyScattering;
            const double scatteringSampling = canonicalScattering
                ? ScatteringDiffractionSampling(args) : 0.0;
            const double scatteringStep = canonicalScattering
                ? diffractionScale / scatteringSampling
                : (legacyScattering
                    ? diffractionScale * args.GetDoubleValue("diffraction_limit_grid", 0)
                    : diffractionScale);
            ScatteringRange conus = automaticScattering
                ? MakeDiffractionStepGrid(scatteringStep)
                : ((args.IsCatched("grid") || args.IsCatched("tgrid"))
                    ? SetConus(args) : ScatteringRange(0, M_PI, N_phi, 1));

            if (canonicalScattering)
            {
                cout << "  Scattering sampling q=" << scatteringSampling
                     << ", target step xi/q=" << RadToDeg(scatteringStep)
                     << " deg, N_theta=" << conus.nZenith
                     << ", N_phi(eq)=" << conus.nAzimuth << endl;
                additionalSummary += "\tScattering diffraction sampling q="
                    + to_string(scatteringSampling)
                    + ", target step=" + to_string(RadToDeg(scatteringStep))
                    + " deg, N_theta=" + to_string(conus.nZenith)
                    + ", N_phi(eq)=" + to_string(conus.nAzimuth) + "\n";
            }
            else if (legacyScattering)
                cout << "  Legacy scattering grid: N_theta=" << conus.nZenith
                     << ", N_phi(eq)=" << conus.nAzimuth << endl;
            else
                cout << "  N_phi=" << N_phi << endl;

            // Apply theta grid (only if no explicit --grid or --tgrid)
            if (args.IsCatched("tgrid") || args.IsCatched("grid")
                || automaticScattering) {
                // tgrid or grid already loaded in SetConus above
            } else {
                ApplyAutoThetaGrid(conus, particleDmax, wave);
            }

            // Set N_phi (only if --grid didn't set it explicitly)
            if (!args.IsCatched("grid") && !automaticScattering) {
                SetRangeNphi(args, conus, N_phi);
            }

            TracerPOTotal *tracer = new TracerPOTotal(particle, reflNum, dirName);
            std::unique_ptr<TracerPOTotal> tracerOwner(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
            tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
            tracer->shadowOff = args.IsCatched("shadow_off");
            trackGroups.push_back(TrackGroup());
            HandlerPOTotal *handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                         nTheta, wave);
            std::unique_ptr<HandlerPOTotal> handlerOwner(handler);

            cout << additionalSummary;
            tracer->m_summary = additionalSummary;

            handler->isCoh = !args.IsCatched("incoh");
            handler->SetGpuEnabled(useGpu);
            ApplyFftOptions(config, handler);
            ApplyPOOutputOptions(args, handler, wave);
            handler->m_legacySign = args.IsCatched("legacy_sign");
            handler->useKarczewski = args.IsCatched("karczewski");
            ApplyNphiOverride(args, conus);
            handler->SetScatteringSphere(conus);
            handler->SetTracks(&trackGroups);
            handler->SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, handler);
            ApplyBeamCutoffOptions(args, handler);

            tracer->SetIsOutputGroups(isOutputGroups);
            tracer->SetHandler(handler);

            // Use --random with computed N_beta, N_gamma
            AngleRange betaRange(0, particle->GetSymmetry().beta, N_beta);
            AngleRange gammaRange(0, DegToRad(gammaRange_deg), N_gamma);

            if (args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
            {
                std::vector<double> kSizes;
                std::string rangeText;
                if (args.IsCatched("multikeq_list"))
                {
                    std::string listFile = args.GetStringValue("multikeq_list", 0);
                    kSizes = ReadSizeList(listFile);
                    double Kmin = *std::min_element(kSizes.begin(), kSizes.end());
                    double Kmax = *std::max_element(kSizes.begin(), kSizes.end());
                    rangeText = std::to_string(Kmin) + ".." + std::to_string(Kmax)
                        + " from " + listFile;
                }
                else
                {
                    double Kmin = args.GetDoubleValue("multikeq", 0);
                    double Kmax = args.GetDoubleValue("multikeq", 1);
                    int nSizes = args.GetIntValue("multikeq", 2);
                    if (Kmin <= 0 || Kmax <= 0)
                    {
                        std::cerr << "ERROR: --multikeq values must be positive." << std::endl;
                        return 1;
                    }
                    kSizes = GenerateLogSizes(Kmin, Kmax, nSizes);
                    rangeText = std::to_string(Kmin) + ".." + std::to_string(Kmax);
                }
                if (kSizes.empty())
                {
                    std::cerr << "ERROR: --multikeq has no sizes." << std::endl;
                    return 1;
                }
                double currentVolumeForMulti = particle->Volume();
                double currentReqForMulti = (currentVolumeForMulti > 0)
                    ? pow(3.0 * currentVolumeForMulti / (4.0 * M_PI), 1.0 / 3.0)
                    : 0.0;
                double kRef = (wave > 0 && currentReqForMulti > 0)
                    ? (2.0 * M_PI * currentReqForMulti / wave) : 0.0;
                double xRef = M_PI * particle->MaximalDimention() / wave;
                if (kRef <= 0 || xRef <= 0)
                {
                    std::cerr << "ERROR: --multikeq requires positive wavelength and particle volume." << std::endl;
                    return 1;
                }
                std::vector<double> xSizes;
                std::vector<std::string> labels;
                xSizes.reserve(kSizes.size());
                labels.reserve(kSizes.size());
                for (double k : kSizes)
                {
                    xSizes.push_back(xRef * (k / kRef));
                    labels.push_back("keq" + SizeLabel(k));
                }
                std::cout << "Shared oldauto multikeq: k_eq " << rangeText
                          << " (" << kSizes.size() << " sizes), reference k_eq="
                          << kRef << std::endl;
                tracer->TraceRandomMultiSize(betaRange, gammaRange, xSizes, labels);
            }
            else if (args.IsCatched("multigrid"))
            {
                double Dmin = args.GetDoubleValue("multigrid", 0);
                double Dmax_mg = args.GetDoubleValue("multigrid", 1);
                int nSizes = args.GetIntValue("multigrid", 2);
                if (Dmin <= 0 || Dmax_mg <= 0)
                {
                    std::cerr << "ERROR: --multigrid values must be positive." << std::endl;
                    return 1;
                }
                std::vector<double> dSizes = GenerateLogSizes(Dmin, Dmax_mg, nSizes);
                double Dref = particle->MaximalDimention();
                double xRef = M_PI * Dref / wave;
                std::vector<double> xSizes;
                std::vector<std::string> labels;
                xSizes.reserve(dSizes.size());
                labels.reserve(dSizes.size());
                for (double d : dSizes)
                {
                    xSizes.push_back(xRef * (d / Dref));
                    labels.push_back("D" + SizeLabel(d));
                }
                std::cout << "Shared oldauto multigrid: D " << Dmin << ".." << Dmax_mg
                          << " (" << dSizes.size() << " log sizes), reference Dmax="
                          << Dref << std::endl;
                tracer->TraceRandomMultiSize(betaRange, gammaRange, xSizes, labels);
            }
            else
            {
                if (args.IsCatched("latitude_phi_grid"))
                {
                    std::vector<int> rowNphi = MakeLatitudePhiGrid(conus, scatteringStep);
                    tracer->TraceGridVariablePhi(betaRange, gammaRange,
                                                 rowNphi, conus.nAzimuth);
                }
                else
                    tracer->TraceRandom(betaRange, gammaRange);
            }
        }
        else if (args.IsCatched("random"))
        {
            // Warn if --auto/--adaptive also specified (random takes priority)
            if (args.IsCatched("auto") || args.IsCatched("autofull")
                || args.IsCatched("oldautofull") || args.IsCatched("adaptive"))
                std::cerr << "WARNING: --random overrides --auto/--adaptive. Use --sobol instead." << std::endl;
            additionalSummary += ", random orientation\n\n";
            AngleRange beta = GetRange(args, "b", particle);
            AngleRange gamma = GetRange(args, "g", particle);
            MakeMirrorGammaRangeConsistent(args, particle, gamma);

            HandlerPO *handler;

            if (args.IsCatched("point"))
            {
                std::cerr << "ERROR: --point is not supported in the optimized PO --random path. "
                          << "Use --grid with a narrow backscatter cone or remove --point." << std::endl;
                exit(1);
//                 TracerBackScatterPoint tracer(particle, reflNum, dirName);
//                 tracer.m_scattering->m_wave = wave;
//                 ApplyTraceCutoffOptions(args, tracer.m_scattering);
//                 if (args.IsCatched("r"))
//                 {
//                     tracer.m_scattering->restriction = args.GetDoubleValue("r", 0);
//                 }
//                 cout << additionalSummary;
//                 tracer.m_summary = additionalSummary;

//                 handler = new HandlerBackScatterPoint(particle, &tracer.m_incidentLight,
//                                                       nTheta, wave);
//                 double normIndex = gamma.step/gamma.norm;
// //                handler->isCoh = !args.IsCatched("incoh");
//              handler->m_legacySign = args.IsCatched("legacy_sign");
//                 handler->SetNormIndex(normIndex);
//                 handler->SetTracks(&trackGroups);
//                 trackGroups.shouldComputeTracksOnly = !args.IsCatched("all");
//                 handler->SetAbsorptionAccounting(isAbs);

//                 if (args.IsCatched("filter"))
//                 {
//                     handler->SetBackScatteringConus(DegToRad(args.GetDoubleValue("filter")));
//                 }

//                 if (args.IsCatched("log"))
//                 {
//                     tracer.m_logTime = args.GetIntValue("log");
//                 }
//                 tracer.SetIsOutputGroups(isOutputGroups);
//                 tracer.SetHandler(handler);
//                 tracer.TraceRandom(beta, gamma);
            }
            else
            {
                TracerPO *tracer;
                std::unique_ptr<TracerPO> tracerOwner;
                std::unique_ptr<HandlerPO> handlerOwner;
                ScatteringRange conus = SetConus(args);

                if (args.IsCatched("all"))
                {
                    tracer = new TracerPOTotal(particle, reflNum, dirName);
                    tracerOwner.reset(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
                    tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
                    if (args.IsCatched("r"))
                    {
                        tracer->m_scattering->restriction = args.GetDoubleValue("r", 0);
                    }
                    tracer->shadowOff = args.IsCatched("shadow_off");

                    trackGroups.push_back(TrackGroup());
                    handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                                 nTheta, wave);
                    handlerOwner.reset(handler);
                    handler->normIndexGamma = gamma.step/gamma.norm;

                    if (args.IsCatched("filter"))
                    {
                        handler->SetBackScatteringConus(DegToRad(args.GetDoubleValue("filter")));
                    }
                }
                else
                {
                    // Use TracerPOTotal for OpenMP + batched sincos acceleration
                    tracer = new TracerPOTotal(particle, reflNum, dirName);
                    tracerOwner.reset(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
                    tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
                    tracer->shadowOff = args.IsCatched("shadow_off");
                    if (args.IsCatched("r"))
                    {
                        tracer->m_scattering->restriction = args.GetDoubleValue("r", 0);
                    }

                    trackGroups.push_back(TrackGroup());
                    handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                                 nTheta, wave);
                    handlerOwner.reset(handler);

                    if (args.IsCatched("filter"))
                    {
                        handler->SetBackScatteringConus(DegToRad(args.GetDoubleValue("filter")));
                    }
                }

                cout << additionalSummary;
                tracer->m_summary = additionalSummary;

                handler->isCoh = !args.IsCatched("incoh");
                handler->SetGpuEnabled(useGpu);
                ApplyFftOptions(config, handler);
                ApplyPOOutputOptions(args, handler, wave);
                handler->m_legacySign = args.IsCatched("legacy_sign");
                handler->useKarczewski = args.IsCatched("karczewski");
                ApplyNphiOverride(args, conus);
                handler->SetScatteringSphere(conus);
                handler->SetTracks(&trackGroups);
                handler->SetAbsorptionAccounting(isAbs);
                ApplyAbsorptionPointOption(args, handler);
                ApplyBeamCutoffOptions(args, handler);

                if (args.IsCatched("log"))
                {
                    tracer->m_logTime = args.GetIntValue("log");
                }
                tracer->SetIsOutputGroups(isOutputGroups);
                tracer->SetHandler(handler);
                TracerPOTotal *gridTracer = dynamic_cast<TracerPOTotal*>(tracer);
                if (!gridTracer)
                    throw std::runtime_error("Euler-grid requires TracerPOTotal");
                gridTracer->m_adaptiveLimits = config.adaptive;

                // Adaptive theta grid for --random
                if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                {
                    TracerPOTotal *tpt = gridTracer;
                    if (tpt) {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        double betaSym2 = particle->GetSymmetry().beta;
                        double gammaSym2 = particle->GetSymmetry().gamma;
                        // Probe count from div16 physics estimate
                        double maxEdge2 = particle->MaximumEdgeLength();
                        double dd2 = 0.69 * wave / maxEdge2
                            * (180.0 / M_PI) / ringPoints;
                        int nb2 = std::max(1, (int)(RadToDeg(betaSym2) / dd2 / 16));
                        int ng2 = std::max(1, (int)(RadToDeg(gammaSym2) / dd2 / 16));
                        int nProbe = nb2 * ng2;
                        int p2 = 1; while (p2 * 2 <= nProbe) p2 *= 2;
                        nProbe = std::max(64, p2);
                        tpt->TraceAdaptiveTheta(nProbe, betaSym2, gammaSym2, tgridEps, 8, true);
                        // Grid is now set in handler->m_sphere. TraceRandom will use it.
                    }
                }

                if (args.IsCatched("multigrid") || args.IsCatched("multikeq")
                    || args.IsCatched("multikeq_list"))
                {
                    SerialSizeScan scan = BuildSerialSizeScan(args, particle, wave);
                    const double xRef = M_PI * particle->MaximalDimention() / wave;
                    std::cout << "Euler-grid serial scan: " << scan.description
                              << " (" << scan.xValues.size() << " sizes)"
                              << std::endl;
                    if (mpi_size == 1 && scan.xValues.size() <= 32)
                    {
                        gridTracer->TraceRandomMultiSize(
                            beta, gamma, scan.xValues, scan.labels);
                    }
                    else
                    {
                        gridTracer->TraceRandomMultiSizeIndependent(
                            beta, gamma, scan.xValues, scan.labels, xRef);
                    }
                }
                else
                {
                    tracer->TraceRandom(beta, gamma);
                }
            }

        }
        else if (args.IsCatched("montecarlo"))
        {
            additionalSummary += ", Monte Carlo method\n\n";
            // montecarlo doesn't use --random, get ranges from particle symmetry
            double betaMax = particle->GetSymmetry().beta;
            double gammaMax = particle->GetSymmetry().gamma;
            if (args.IsCatched("mirror_gamma"))
                gammaMax *= 0.5;
            int nOr = args.GetIntValue("montecarlo", 0);
            if (args.IsCatched("mirror_gamma") && (nOr % 2 != 0))
            {
                std::cerr << "WARNING: --mirror_gamma rounded montecarlo "
                          << "gamma grid count to an even half-domain count: "
                          << nOr << " -> " << (nOr + 1) << std::endl;
                ++nOr;
            }
            AngleRange beta(0, betaMax, nOr);
            AngleRange gamma(0, gammaMax, nOr);

            HandlerPO *handler;

            TracerPOTotal *tracer;
            ScatteringRange conus = SetConus(args);

            tracer = new TracerPOTotal(particle, reflNum, dirName);
            std::unique_ptr<TracerPOTotal> tracerOwner(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
            tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
            tracer->shadowOff = args.IsCatched("shadow_off");
            if (args.IsCatched("r"))
                tracer->m_scattering->restriction = args.GetDoubleValue("r", 0);
            trackGroups.push_back(TrackGroup());
            handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                         nTheta, wave);
            std::unique_ptr<HandlerPO> handlerOwner(handler);

            cout << additionalSummary;
            tracer->m_summary = additionalSummary;

            handler->isCoh = !args.IsCatched("incoh");
            handler->SetGpuEnabled(useGpu);
            ApplyFftOptions(config, handler);
            ApplyPOOutputOptions(args, handler, wave);
            handler->m_legacySign = args.IsCatched("legacy_sign");
            handler->useKarczewski = args.IsCatched("karczewski");
            ApplyNphiOverride(args, conus);
            handler->SetScatteringSphere(conus);
            handler->SetTracks(&trackGroups);
            handler->SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, handler);
            ApplyBeamCutoffOptions(args, handler);

            if (args.GetArgNumber("n") == 3 &&
                args.GetStringValue("n", 2) == "fixed")
            {
                handler->m_fixedItr = reflNum;
            }

            tracer->SetIsOutputGroups(isOutputGroups);
            tracer->SetHandler(handler);

            tracer->TraceMonteCarlo(beta, gamma, nOr);
        }
        else if (args.IsCatched("orientfile"))
        {
            additionalSummary += ", orientations from file\n\n";

            TracerPOTotal *tracer;
            ScatteringRange conus = SetConus(args);

            tracer = new TracerPOTotal(particle, reflNum, dirName);
            std::unique_ptr<TracerPOTotal> tracerOwner(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
            tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
            tracer->shadowOff = args.IsCatched("shadow_off");
            trackGroups.push_back(TrackGroup());
            HandlerPOTotal *handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                         nTheta, wave);
            std::unique_ptr<HandlerPOTotal> handlerOwner(handler);

            cout << additionalSummary;
            tracer->m_summary = additionalSummary;

            handler->isCoh = !args.IsCatched("incoh");
            handler->SetGpuEnabled(useGpu);
            ApplyFftOptions(config, handler);
            ApplyPOOutputOptions(args, handler, wave);
            handler->m_legacySign = args.IsCatched("legacy_sign");
            handler->useKarczewski = args.IsCatched("karczewski");
            ApplyNphiOverride(args, conus);
            handler->SetScatteringSphere(conus);
            handler->SetTracks(&trackGroups);
            handler->SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, handler);
            ApplyBeamCutoffOptions(args, handler);

            tracer->SetIsOutputGroups(isOutputGroups);
            tracer->SetHandler(handler);

            std::string orientFileName = args.GetStringValue("orientfile", 0);

            tracer->TraceFromFile(orientFileName, args.IsCatched("parallel_trace"),
                                  args.IsCatched("deduplicate_orientations"));

        }
        else if (args.IsCatched("sobol") || args.IsCatched("so3_quat")
              || args.IsCatched("so3_full_quat")
              || args.IsCatched("so3_rule")
              || args.IsCatched("sobol_seed")
              || args.IsCatched("sobol_ring")
              || args.IsCatched("hammersley") || args.IsCatched("lattice")
              || args.IsCatched("lattice_z")
              || args.IsCatched("euler_quad") || args.IsCatched("euler_adapt")
              || args.IsCatched("adaptive_euler")
              || args.IsCatched("adaptive") || args.IsCatched("auto")
              || args.IsCatched("autofull") || args.IsCatched("oldautofull"))
        {
            bool isOldAutoFull = args.IsCatched("oldautofull");
            bool isAuto = args.IsCatched("auto") || args.IsCatched("autofull")
                || isOldAutoFull;
            bool isAutoFull = args.IsCatched("autofull") || isOldAutoFull;
            bool isAdaptive = args.IsCatched("adaptive");
            bool isSobolSeed = args.IsCatched("sobol_seed");
            bool isSO3Quat = args.IsCatched("so3_quat");
            bool isSO3FullQuat = args.IsCatched("so3_full_quat");
            bool isSobolRing = args.IsCatched("sobol_ring");
            bool isHammersley = args.IsCatched("hammersley");
            bool isLattice = args.IsCatched("lattice") || args.IsCatched("lattice_z");
            bool isEulerQuad = args.IsCatched("euler_quad");
            bool isEulerAdapt = args.IsCatched("euler_adapt");
            bool isEulerConvergence = args.IsCatched("adaptive_euler");
            bool oldAutoFullMultiSize = isOldAutoFull
                && (args.IsCatched("multikeq") || args.IsCatched("multikeq_list")
                    || args.IsCatched("multigrid"));
            double oldAutoFullKRef = 0.0;
            double oldAutoFullDRef = 0.0;
            if (oldAutoFullMultiSize)
            {
                if (args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
                {
                    if (args.IsCatched("multikeq_list"))
                    {
                        std::vector<double> listed =
                            ReadSizeList(args.GetStringValue("multikeq_list", 0));
                        if (listed.empty())
                        {
                            std::cerr << "ERROR: --multikeq_list has no sizes." << std::endl;
                            return 1;
                        }
                        oldAutoFullKRef =
                            *std::max_element(listed.begin(), listed.end());
                    }
                    else
                    {
                        oldAutoFullKRef = args.GetDoubleValue("multikeq", 1);
                    }
                    if (oldAutoFullKRef <= 0 || wave <= 0)
                    {
                        std::cerr << "ERROR: --oldautofull multikeq requires positive Kmax/list max and wavelength." << std::endl;
                        return 1;
                    }
                    double v = particle->Volume();
                    double req = (v > 0)
                        ? pow(3.0 * v / (4.0 * M_PI), 1.0 / 3.0) : 0.0;
                    if (req <= DBL_EPSILON)
                    {
                        std::cerr << "ERROR: cannot apply --oldautofull multikeq because current equivalent radius is zero." << std::endl;
                        return 1;
                    }
                    double targetReq = oldAutoFullKRef * wave / (2.0 * M_PI);
                    double ratio = targetReq / req;
                    particle->Resize(particle->MaximalDimention() * ratio);
                    additionalSummary += "\tOldautofull multikeq reference resize: k_eq="
                        + std::to_string(oldAutoFullKRef)
                        + ", Dmax=" + std::to_string(particle->MaximalDimention())
                        + ", resize factor=" + std::to_string(ratio) + "\n";
                }
                else
                {
                    oldAutoFullDRef = args.GetDoubleValue("multigrid", 1);
                    if (oldAutoFullDRef <= 0)
                    {
                        std::cerr << "ERROR: --oldautofull multigrid requires positive Dmax." << std::endl;
                        return 1;
                    }
                    double oldD = particle->MaximalDimention();
                    particle->Resize(oldAutoFullDRef);
                    additionalSummary += "\tOldautofull multigrid reference resize: Dmax="
                        + std::to_string(oldAutoFullDRef)
                        + ", resize factor=" + std::to_string(particle->MaximalDimention() / oldD)
                        + "\n";
                }
            }
            if (isAuto)
                additionalSummary += ", joint automatic convergence\n\n";
            else if (isAdaptive)
                additionalSummary += ", adaptive Sobol\n\n";
            else if (isSO3Quat)
                additionalSummary += ", symmetry-reduced SO(3); alpha integrated by scattering azimuth\n\n";
            else if (isSO3FullQuat)
                additionalSummary += ", full SO(3) quaternion audit\n\n";
            else if (isSobolSeed)
                additionalSummary += ", Sobol nested Owen seed\n\n";
            else if (isSobolRing)
                additionalSummary += ", Sobol beta x gamma ring\n\n";
            else if (isHammersley)
                additionalSummary += ", Hammersley orientations\n\n";
            else if (isLattice)
                additionalSummary += ", rank-1 lattice orientations\n\n";
            else if (isEulerConvergence)
                additionalSummary += ", converged Euler beta/gamma quadrature\n\n";
            else if (isEulerAdapt)
                additionalSummary += ", Euler adaptive gamma quadrature\n\n";
            else if (isEulerQuad)
                additionalSummary += ", Euler high-order quadrature\n\n";
            else
                additionalSummary += ", Sobol quasi-random\n\n";

            TracerPOTotal *tracer;
            // --grid optional for --auto/--autofull/--tgrid
            const bool needsAdaptiveGrid = isAuto
                || args.IsCatched("auto_tgrid")
                || args.IsCatched("auto_phi")
                || args.IsCatched("adaptive_phi")
                || args.IsCatched("adaptive_reflections")
                || isEulerConvergence;
            double so3ScatteringStep = 0.0;
            const bool so3CanonicalScattering = isSO3Quat
                && HasCanonicalDiffractionScattering(args);
            const bool so3LegacyScattering = isSO3Quat
                && args.IsCatched("diffraction_limit_grid");
            if (so3CanonicalScattering || so3LegacyScattering
                || (isSO3Quat && args.IsCatched("latitude_phi_grid")))
            {
                const double diffractionScale = DiffractionAngularScale(
                    particle->MaximumEdgeLength(), wave);
                so3ScatteringStep = so3CanonicalScattering
                    ? diffractionScale / ScatteringDiffractionSampling(args)
                    : (so3LegacyScattering
                        ? diffractionScale
                            * args.GetDoubleValue("diffraction_limit_grid", 0)
                        : diffractionScale);
            }
            ScatteringRange conus = (so3CanonicalScattering
                                      || so3LegacyScattering)
                ? MakeDiffractionStepGrid(so3ScatteringStep)
                : ((args.IsCatched("grid") || args.IsCatched("tgrid"))
                    ? SetConus(args)
                    : (needsAdaptiveGrid
                        ? ScatteringRange(0, M_PI, 24, 32)
                        : (isSO3Quat
                            ? ScatteringRange(0, M_PI, 360, 1)
                            : ScatteringRange(0, M_PI, 1, 1))));
            if (so3CanonicalScattering)
            {
                cout << "SO(3) scattering diffraction sampling q="
                     << ScatteringDiffractionSampling(args)
                     << ", target step xi/q="
                     << RadToDeg(so3ScatteringStep)
                     << " deg, N_theta=" << conus.nZenith
                     << ", N_phi(eq)=" << conus.nAzimuth << endl;
            }

            tracer = new TracerPOTotal(particle, reflNum, dirName);
            std::unique_ptr<TracerPOTotal> tracerOwner(tracer);
            { TracerPOTotal *tpt = dynamic_cast<TracerPOTotal*>(tracer); if(tpt) { if (args.IsCatched("log")) tpt->m_logTime = args.GetIntValue("log"); tpt->SetMPI(mpi_rank, mpi_size); tpt->m_cohOrient = args.IsCatched("coh_orient"); tpt->m_saveBetas = args.IsCatched("save_betas"); tpt->m_enableCheckpoint = args.IsCatched("checkpoint"); tpt->m_fastPoleGamma = args.IsCatched("pole"); tpt->m_mirrorGamma = args.IsCatched("mirror_gamma"); tpt->m_sobolChunkSize = args.IsCatched("chunk") ? std::max(1, args.GetIntValue("chunk", 0)) : 0; tpt->m_ringPoints = ringPoints; } }
            tracer->m_adaptiveLimits = config.adaptive;
            tracer->m_analyticBackscatter = args.IsCatched("analytic_backscatter");
            tracer->m_analyticReturnOrder = args.IsCatched("analytic_return_order")
                ? args.GetIntValue("analytic_return_order",0) : 1;
            tracer->m_haarAlpha = args.IsCatched("haar_alpha") || args.IsCatched("so3_rule");
            tracer->m_pairedDepth = args.IsCatched("paired_depth")?args.GetIntValue("paired_depth"):0;
            tracer->m_orientationPrefixCounts=config.orientationPrefixCounts;
            tracer->m_phiSubrules=config.phiSubrules;
            tracer->m_haarMirrorAudit = args.IsCatched("haar_mirror_audit");
            tracer->m_haarRotationAudit = args.IsCatched("haar_rotation_audit")?args.GetStringValue("haar_rotation_audit"):"";
            tracer->m_sobolOffset = args.IsCatched("sobol_offset")
                ? static_cast<unsigned int>(args.GetIntValue("sobol_offset")) : 0;
            tracer->m_analyticFacetAverage = args.IsCatched("analytic_facet_average");
            tracer->m_analyticFacetSamples = args.IsCatched("analytic_facet_samples");
            tracer->m_analyticAzimuthGaussian = args.IsCatched("analytic_azimuth_gaussian");
            tracer->m_analyticShadowControl = args.IsCatched("analytic_shadow_control")
                ? args.GetStringValue("analytic_shadow_control",0) : "facets";
            tracer->m_analyticMeanCache=args.IsCatched("analytic_mean_cache")
                ? args.GetStringValue("analytic_mean_cache",0) : "";
            tracer->m_analyticMeanReferenceGrid=args.IsCatched("analytic_mean_reference")
                ? args.GetStringValue("analytic_mean_reference",0) : "";
            tracer->m_analyticMeanThreads=args.IsCatched("analytic_mean_threads")
                ? args.GetIntValue("analytic_mean_threads",0) : 0;
            tracer->m_analyticControlWeights=args.IsCatched("analytic_control_weights")
                ? args.GetStringValue("analytic_control_weights",0) : "";
            tracer->m_orientationPipeline=args.IsCatched("orientation_pipeline")||hybridTrace;
            tracer->m_profilePhases=args.IsCatched("profile_phases");
            tracer->m_prepareThreads=args.IsCatched("po_prepare_threads")?args.GetIntValue("po_prepare_threads"):0;
            if(cacheMb>0)tracer->SetPreparedReuseKey(PreparedRecipe(args));
            bool needsPreparedMemoryKey=persistentWorker;
#ifdef USE_CUDA
            needsPreparedMemoryKey=needsPreparedMemoryKey||GpuConvexQueue::Capacity::HintEnabled();
#endif
            if(needsPreparedMemoryKey)tracer->SetPreparedMemoryKey(PreparedRecipe(args,true));
            tracer->m_scattering->m_wave = wave;
            ApplyTraceCutoffOptions(args, tracer->m_scattering, gpuTraceEnabled);
            tracer->shadowOff = args.IsCatched("shadow_off");
            trackGroups.push_back(TrackGroup());
            HandlerPOTotal *handler = new HandlerPOTotal(particle, &tracer->m_incidentLight,
                                         nTheta, wave);
            std::unique_ptr<HandlerPOTotal> handlerOwner(handler);

            // Adaptive searches start from a small generic grid. The selected
            // N_phi is measured from the Mueller matrix, not predicted from x.

            cout << additionalSummary;
            tracer->m_summary = additionalSummary;

            handler->isCoh = !args.IsCatched("incoh");
            handler->SetGpuEnabled(useGpu);
            ApplyFftOptions(config, handler);
            ApplyPOOutputOptions(args, handler, wave);
            handler->m_legacySign = args.IsCatched("legacy_sign");
            handler->useKarczewski = args.IsCatched("karczewski");
            ApplyNphiOverride(args, conus);
            if (useFft && isAuto)
            {
                if (handler->FftPhiFactor() == 0
                    && !HandlerPO::HasNumericFftPhiFactorOverride())
                {
                    double fftEps = isAutoFull
                        ? (isOldAutoFull ? args.GetDoubleValue("oldautofull", 0)
                                         : args.GetDoubleValue("autofull", 0))
                        : args.GetDoubleValue("auto", 0);
                    int fftFactor = HandlerPO::SelectAutoFftPhiFactor(conus.nAzimuth, fftEps);
                    handler->SetFftPhiFactor(fftFactor);
                    int directPhi = fftFactor > 1
                        ? std::max(1, conus.nAzimuth / fftFactor)
                        : conus.nAzimuth;
                    cout << (isAutoFull ? "Initial auto FFT phi factor: "
                                         : "Auto FFT phi factor: ")
                         << "N_phi=" << conus.nAzimuth
                         << ", factor=" << fftFactor
                         << ", direct N_phi=" << directPhi
                         << ", eps=" << fftEps << endl;
                }
                else
                {
                    cout << "Auto FFT phi factor: using explicit CLI/environment override"
                         << endl;
                }
            }
            handler->SetScatteringSphere(conus);
            handler->SetTracks(&trackGroups);
            handler->SetAbsorptionAccounting(isAbs);
            ApplyAbsorptionPointOption(args, handler);
            ApplyBeamCutoffOptions(args, handler);

            tracer->SetIsOutputGroups(isOutputGroups);
            tracer->SetHandler(handler);

            double betaSym = particle->GetSymmetry().beta;
            double gammaSym = particle->GetSymmetry().gamma;
            if(args.IsCatched("verified_rotation")){
                Particle body=*particle;body.Rotate(0,0,0);std::vector<RotationSymmetry::Face> faces;bool eligible=!body.isAggregated;
                for(int f=0;f<body.nFacets;++f){RotationSymmetry::Face face;eligible=eligible&&body.facets[f].isVisibleIn&&body.facets[f].isVisibleOut;
                    for(int v=0;v<body.facets[f].nVertices;++v){const auto& p=body.facets[f].arr[v];face.push_back({{p.cx,p.cy,p.cz}});}faces.push_back(face);}
                const auto factors=eligible?RotationSymmetry::Detect(faces):std::array<int,2>{{1,1}};betaSym=M_PI/factors[0];gammaSym=2*M_PI/factors[1];
                cout<<"Verified body rotation factors: "<<factors[0]<<" "<<factors[1]<<endl;
            }

            if (tracer->m_analyticBackscatter)
            {
                cout << "Analytic backscatter: physical return control with verified geometric symmetry; "
                     << "all remaining paths and cross terms sampled in full MBS residual" << endl;
            }

            // Override symmetry: --sym beta_factor gamma_factor
            // e.g. --sym 2 6 means β∈[0,π/2], γ∈[0,2π/6] = 2× and 6× reduction
            // --sym 1 1 means full sphere (no symmetry reduction)
            if (args.IsCatched("sym"))
            {
                int symBeta = args.GetIntValue("sym", 0);
                int symGamma = args.GetIntValue("sym", 1);
                betaSym = M_PI / std::max(symBeta, 1);
                gammaSym = 2.0 * M_PI / std::max(symGamma, 1);
                cout << "Symmetry override: beta_sym=" << RadToDeg(betaSym)
                     << " deg (/" << symBeta << "), gamma_sym=" << RadToDeg(gammaSym)
                     << " deg (/" << symGamma << ")" << endl;
                if (isAuto)
                    std::cerr << "WARNING: --sym overrides auto-symmetry. "
                              << "Usually NOT needed with --auto (particle symmetry is auto-detected)."
                              << std::endl;
            }

            // Beam cutoff is opt-in only.  Autofull accuracy targets must not
            // silently discard beams; use --beam_cutoff* explicitly.

            if (isAuto)
            {
                double epsAdapt = isOldAutoFull
                    ? args.GetDoubleValue("oldautofull", 0)
                    : (isAutoFull
                        ? args.GetDoubleValue("autofull", 0)
                        : args.GetDoubleValue("auto", 0));
                int maxOrientUser = config.adaptive.maxOrientations;
                if (isAutoFull)
                    tracer->m_owenAverageSeeds = BuildOwenAverageSeeds(args);
                if (!tracer->m_owenAverageSeeds.empty())
                {
                    std::cout << "Autofull final Owen averaging seeds:";
                    for (unsigned int seed : tracer->m_owenAverageSeeds)
                        std::cout << ' ' << seed;
                    std::cout << std::endl;
                }
                if (isOldAutoFull)
                    std::cout << "Oldautofull: final orientation averaging uses"
                              << " regular oldauto beta/gamma grid" << std::endl;
                if (isOldAutoFull && args.IsCatched("mirror_gamma"))
                {
                    gammaSym *= 0.5;
                    std::cout << "Oldautofull mirror gamma: using 0.."
                              << RadToDeg(gammaSym)
                              << " deg half-domain for final regular grid"
                              << std::endl;
                }
                else if (!isOldAutoFull && args.IsCatched("mirror_gamma"))
                {
                    std::cerr << "WARNING: --mirror_gamma with --autofull/Sobol "
                              << "projects an irregular orientation set. Use "
                              << "--oldautofull for regular oldauto-style "
                              << "mirror averaging." << std::endl;
                }
                tracer->TraceAutoConverged(
                    epsAdapt, betaSym, gammaSym, maxOrientUser,
                    isAutoFull, isOldAutoFull, conus,
                    !args.IsCatched("nphi"),
                    !args.IsCatched("grid") && !args.IsCatched("tgrid"));
                if (oldAutoFullMultiSize)
                {
                    if (!tracer->m_lastOldAutoFullGridValid)
                    {
                        std::cerr << "ERROR: --oldautofull did not produce a regular final grid for multigrid/multikeq." << std::endl;
                        return 1;
                    }

                    std::cout << std::endl
                              << "Oldautofull shared multi-size: reusing tuned"
                              << " reference grid n=" << tracer->m_lastOldAutoFullN
                              << ", N_phi=" << tracer->m_lastOldAutoFullNphi
                              << ", beta/gamma="
                              << tracer->m_lastOldAutoFullNBeta
                              << " x " << tracer->m_lastOldAutoFullNGamma
                              << " (adaptively converged)" << std::endl;

                    std::vector<double> xSizes;
                    std::vector<std::string> labels;
                    if (args.IsCatched("multikeq") || args.IsCatched("multikeq_list"))
                    {
                        std::vector<double> kSizes;
                        std::string rangeText;
                        if (args.IsCatched("multikeq_list"))
                        {
                            std::string listFile = args.GetStringValue("multikeq_list", 0);
                            kSizes = ReadSizeList(listFile);
                            if (kSizes.empty())
                            {
                                std::cerr << "ERROR: --multikeq_list has no sizes." << std::endl;
                                return 1;
                            }
                            double Kmin = *std::min_element(kSizes.begin(), kSizes.end());
                            double Kmax = *std::max_element(kSizes.begin(), kSizes.end());
                            rangeText = std::to_string(Kmin) + ".."
                                + std::to_string(Kmax) + " from " + listFile;
                        }
                        else
                        {
                            double Kmin = args.GetDoubleValue("multikeq", 0);
                            double Kmax = args.GetDoubleValue("multikeq", 1);
                            int nSizes = args.GetIntValue("multikeq", 2);
                            if (Kmin <= 0 || Kmax <= 0)
                            {
                                std::cerr << "ERROR: --multikeq values must be positive." << std::endl;
                                return 1;
                            }
                            kSizes = GenerateLogSizes(Kmin, Kmax, nSizes);
                            rangeText = std::to_string(Kmin) + ".."
                                + std::to_string(Kmax);
                        }

                        double currentVolumeForMulti = particle->Volume();
                        double currentReqForMulti = (currentVolumeForMulti > 0)
                            ? pow(3.0 * currentVolumeForMulti / (4.0 * M_PI), 1.0 / 3.0)
                            : 0.0;
                        double kRef = (wave > 0 && currentReqForMulti > 0)
                            ? (2.0 * M_PI * currentReqForMulti / wave) : 0.0;
                        double xRef = M_PI * particle->MaximalDimention() / wave;
                        if (kRef <= 0 || xRef <= 0)
                        {
                            std::cerr << "ERROR: --oldautofull multikeq requires positive wavelength and particle volume." << std::endl;
                            return 1;
                        }
                        xSizes.reserve(kSizes.size());
                        labels.reserve(kSizes.size());
                        for (double k : kSizes)
                        {
                            xSizes.push_back(xRef * (k / kRef));
                            labels.push_back("keq" + SizeLabel(k));
                        }
                        std::cout << "Shared oldautofull multikeq: k_eq "
                                  << rangeText << " (" << kSizes.size()
                                  << " sizes), reference k_eq=" << kRef
                                  << std::endl;
                    }
                    else
                    {
                        double Dmin = args.GetDoubleValue("multigrid", 0);
                        double Dmax_mg = args.GetDoubleValue("multigrid", 1);
                        int nSizes = args.GetIntValue("multigrid", 2);
                        if (Dmin <= 0 || Dmax_mg <= 0)
                        {
                            std::cerr << "ERROR: --multigrid values must be positive." << std::endl;
                            return 1;
                        }
                        std::vector<double> dSizes =
                            GenerateLogSizes(Dmin, Dmax_mg, nSizes);
                        double Dref = particle->MaximalDimention();
                        double xRef = M_PI * Dref / wave;
                        xSizes.reserve(dSizes.size());
                        labels.reserve(dSizes.size());
                        for (double d : dSizes)
                        {
                            xSizes.push_back(xRef * (d / Dref));
                            labels.push_back("D" + SizeLabel(d));
                        }
                        std::cout << "Shared oldautofull multigrid: D "
                                  << Dmin << ".." << Dmax_mg << " ("
                                  << dSizes.size()
                                  << " log sizes), reference Dmax=" << Dref
                                  << std::endl;
                    }

                    const double xRefIndependent =
                        M_PI * particle->MaximalDimention() / wave;
                    tracer->TraceEulerQuadratureMultiSize(
                        tracer->m_lastOldAutoFullNBeta,
                        tracer->m_lastOldAutoFullNGamma,
                        tracer->m_lastOldAutoFullBetaSym,
                        tracer->m_lastOldAutoFullGammaSym,
                        xSizes, xRefIndependent);
                }
            }
            else if (isAdaptive)
            {
                double epsAdapt = ResolveAdaptiveTolerance(
                    config.adaptive.orientationTolerance,
                    args.GetDoubleValue("adaptive", 0));
                int maxOrientUser = config.adaptive.maxOrientations;
                const bool individualSearch = args.IsCatched("auto_tgrid")
                    || args.IsCatched("auto_phi")
                    || args.IsCatched("adaptive_phi")
                    || args.IsCatched("adaptive_reflections");
                tracer->ResetConvergenceReport(
                    individualSearch ? "individual+adaptive-N"
                                     : "adaptive-orientations",
                    epsAdapt);
                const int pilot = std::min(
                    config.adaptive.maxPilotOrientations,
                    std::max(config.adaptive.minPilotOrientations, 128));
                if (args.IsCatched("adaptive_reflections"))
                    tracer->TraceAdaptiveReflections(
                        args.GetDoubleValue("adaptive_reflections", 0),
                        pilot, betaSym, gammaSym);
                if (args.IsCatched("auto_phi")
                    || args.IsCatched("adaptive_phi"))
                    tracer->TraceAdaptivePhi(
                        args.IsCatched("adaptive_phi")
                            ? args.GetDoubleValue("adaptive_phi", 0)
                            : ResolveAdaptiveTolerance(
                                config.adaptive.phiTolerance, 0.02),
                        pilot, betaSym, gammaSym);
                if (args.IsCatched("auto_tgrid"))
                {
                    tracer->TraceAdaptiveTheta(
                        pilot, betaSym, gammaSym,
                        args.GetDoubleValue("auto_tgrid", 0), 12, true);
                }
                tracer->TraceAdaptive(epsAdapt, betaSym, gammaSym, maxOrientUser);
            }
            else
            {
                bool useSobolSeed = args.IsCatched("sobol_seed");
                bool useSO3Quat = args.IsCatched("so3_quat");
                bool useSO3FullQuat = args.IsCatched("so3_full_quat");
                bool useSobolRing = args.IsCatched("sobol_ring");
                bool useHammersley = args.IsCatched("hammersley");
                bool useLattice = args.IsCatched("lattice") || args.IsCatched("lattice_z");
                bool useEulerQuad = args.IsCatched("euler_quad");
                bool useEulerAdapt = args.IsCatched("euler_adapt");
                bool useEulerConvergence = args.IsCatched("adaptive_euler");
                int nSobol = args.IsCatched("sobol") ? args.GetIntValue("sobol", 0) : 0;

                const bool individualSearch = args.IsCatched("auto_tgrid")
                    || args.IsCatched("auto_phi")
                    || args.IsCatched("adaptive_phi")
                    || args.IsCatched("adaptive_reflections");
                if (individualSearch)
                    tracer->ResetConvergenceReport("individual", 0.0);
                const int individualPilot = std::min(
                    config.adaptive.maxPilotOrientations,
                    std::max(config.adaptive.minPilotOrientations, 128));
                if (args.IsCatched("adaptive_reflections"))
                    tracer->TraceAdaptiveReflections(
                        args.GetDoubleValue("adaptive_reflections", 0),
                        individualPilot, betaSym, gammaSym);
                if (args.IsCatched("auto_phi")
                    || args.IsCatched("adaptive_phi"))
                    tracer->TraceAdaptivePhi(
                        args.IsCatched("adaptive_phi")
                            ? args.GetDoubleValue("adaptive_phi", 0)
                            : ResolveAdaptiveTolerance(
                                config.adaptive.phiTolerance, 0.02),
                        individualPilot, betaSym, gammaSym);

                if (useEulerConvergence)
                {
                    const double epsEuler =
                        args.GetDoubleValue("adaptive_euler", 0);
                    const int maxOrientUser =
                        config.adaptive.maxOrientations;
                    if (!individualSearch)
                        tracer->ResetConvergenceReport(
                            "adaptive-euler-grid", epsEuler);
                    if (args.IsCatched("auto_tgrid"))
                        tracer->TraceAdaptiveTheta(
                            individualPilot, betaSym, gammaSym,
                            args.GetDoubleValue("auto_tgrid", 0), 12, true);
                    int nBeta = 0;
                    int nGamma = 0;
                    tracer->TraceAdaptiveEuler(
                        epsEuler, betaSym, gammaSym, maxOrientUser,
                        nBeta, nGamma, true);
                }
                else if (args.IsCatched("so3_rule"))
                    tracer->TraceFromSO3RuleFile(args.GetStringValue("so3_rule"));
                else if (useSO3Quat)
                {
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --so3-quaternion currently runs single-size; --multigrid ignored." << std::endl;
                    int nOrient = args.GetIntValue("so3_quat", 0);
                    TracerPOTotal *so3Tracer = dynamic_cast<TracerPOTotal*>(tracer);
                    if (so3Tracer)
                        so3Tracer->m_so3MirrorAudit =
                            args.IsCatched("so3_mirror_audit");
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        tracer->TraceAdaptiveTheta(std::max(64, nOrient), betaSym, gammaSym,
                                                   tgridEps, 8, true);
                    }
                    const ScatteringRange finalSphere = handler->m_sphere;
                    std::vector<int> rowNphi(
                        finalSphere.nZenith + 1, finalSphere.nAzimuth);
                    if (args.IsCatched("latitude_phi_grid"))
                        rowNphi = MakeLatitudePhiGrid(
                            finalSphere, so3ScatteringStep);
                    tracer->TraceFromSO3Quaternion(
                        nOrient, betaSym, gammaSym, rowNphi,
                        finalSphere.nAzimuth);
                }
                else if (useSO3FullQuat)
                {
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --so3-full-quaternion currently runs single-size; --multigrid ignored." << std::endl;
                    int nOrient = args.GetIntValue("so3_full_quat", 0);
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        tracer->TraceAdaptiveTheta(std::max(64, nOrient),
                                                   M_PI, 2.0 * M_PI,
                                                   tgridEps, 8, true);
                    }
                    tracer->TraceFromSO3FullQuaternion(nOrient);
                }
                else if (useSobolSeed)
                {
                    if (args.IsCatched("sobol") || args.IsCatched("euler_quad")
                        || args.IsCatched("euler_adapt"))
                        std::cerr << "WARNING: --sobol/--euler_quad ignored because --sobol_seed is selected." << std::endl;
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --sobol_seed currently runs single-size; --multigrid ignored." << std::endl;
                    int nOrient = args.GetIntValue("sobol_seed", 0);
                    unsigned int seed = (unsigned int)std::max(0, args.GetIntValue("sobol_seed", 1));
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        tracer->TraceAdaptiveTheta(std::max(64, nOrient), betaSym, gammaSym, tgridEps, 8, true);
                    }
                    DevTimeline::Mark("m_trace_call");
                    tracer->TraceFromSobolSeed(nOrient, seed, betaSym, gammaSym);
                    if (!tracer->m_phiSubrules.empty() && mpi_rank == 0 && !tracer->m_phiSubrulesWritten)
                        throw std::runtime_error("--phi-subrules outputs were not written by this request path");
                    DevTimeline::Mark("m_trace_return");
                }
                else if (useSobolRing)
                {
                    if (args.IsCatched("sobol") || args.IsCatched("euler_quad")
                        || args.IsCatched("euler_adapt"))
                        std::cerr << "WARNING: --sobol/--euler_quad ignored because --sobol_ring is selected." << std::endl;
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --sobol_ring currently runs single-size; --multigrid ignored." << std::endl;
                    int nBeta = args.GetIntValue("sobol_ring", 0);
                    int nGamma = args.GetIntValue("sobol_ring", 1);
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        int nProbe = std::max(64, nBeta * nGamma);
                        tracer->TraceAdaptiveTheta(nProbe, betaSym, gammaSym, tgridEps, 8, true);
                    }
                    tracer->TraceFromSobolRing(nBeta, nGamma, betaSym, gammaSym);
                }
                else if (useHammersley)
                {
                    if (args.IsCatched("sobol") || args.IsCatched("euler_quad")
                        || args.IsCatched("euler_adapt")
                        || args.IsCatched("lattice"))
                        std::cerr << "WARNING: other explicit orientation rules ignored because --hammersley is selected." << std::endl;
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --hammersley currently runs single-size; --multigrid ignored." << std::endl;
                    int nOrient = args.GetIntValue("hammersley", 0);
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        tracer->TraceAdaptiveTheta(std::max(64, nOrient), betaSym, gammaSym, tgridEps, 8, true);
                    }
                    tracer->TraceFromHammersley(nOrient, betaSym, gammaSym);
                }
                else if (useLattice)
                {
                    if (args.IsCatched("sobol") || args.IsCatched("euler_quad")
                        || args.IsCatched("euler_adapt"))
                        std::cerr << "WARNING: other explicit orientation rules ignored because --lattice is selected." << std::endl;
                    bool explicitGenerator = args.IsCatched("lattice_z");
                    int nOrient = explicitGenerator
                        ? args.GetIntValue("lattice_z", 0)
                        : args.GetIntValue("lattice", 0);
                    int latticeGenerator = explicitGenerator
                        ? args.GetIntValue("lattice_z", 1) : 0;
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        tracer->TraceAdaptiveTheta(std::max(64, nOrient), betaSym, gammaSym, tgridEps, 8, true);
                    }
                    if (args.IsCatched("multigrid"))
                    {
                        double Dmin = args.GetDoubleValue("multigrid", 0);
                        double Dmax_mg = args.GetDoubleValue("multigrid", 1);
                        int nSizes = args.GetIntValue("multigrid", 2);
                        if (nSizes < 2) nSizes = 2;

                        double D_current = particle->MaximalDimention();
                        double x_ref = M_PI * D_current / wave;

                        std::vector<double> x_sizes;
                        double logMin = log(Dmin), logMax = log(Dmax_mg);
                        for (int i = 0; i < nSizes; ++i) {
                            double D_user = exp(logMin + (logMax - logMin) * i / (nSizes - 1));
                            double x = M_PI * D_user / wave;
                            x_sizes.push_back(x);
                        }

                        cout << "Multigrid: " << nSizes << " sizes, D=" << Dmin
                             << ".." << Dmax_mg << " (log), Dmax_particle=" << D_current
                             << ", x_ref=" << x_ref << endl;
                        cout << "  x range: " << x_sizes.front() << " .. " << x_sizes.back() << endl;

                        tracer->TraceLatticeMultiSize(nOrient, betaSym, gammaSym,
                                                      x_sizes, x_ref,
                                                      latticeGenerator);
                    }
                    else
                    {
                        if (explicitGenerator)
                            tracer->TraceFromLatticeGenerator(
                                nOrient, latticeGenerator, betaSym, gammaSym);
                        else
                            tracer->TraceFromLattice(nOrient, betaSym, gammaSym);
                    }
                }
                else if (useEulerAdapt)
                {
                    if (args.IsCatched("sobol") || args.IsCatched("euler_quad"))
                        std::cerr << "WARNING: --sobol/--euler_quad ignored because --euler_adapt is selected." << std::endl;
                    if (args.IsCatched("multigrid"))
                        std::cerr << "WARNING: --euler_adapt currently runs single-size; --multigrid ignored." << std::endl;
                    int nBeta = args.GetIntValue("euler_adapt", 0);
                    int nGammaMax = args.GetIntValue("euler_adapt", 1);
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        int nProbe = std::max(64, nBeta * nGammaMax);
                        tracer->TraceAdaptiveTheta(nProbe, betaSym, gammaSym, tgridEps, 8, true);
                    }
                    tracer->TraceFromEulerAdaptiveGamma(nBeta, nGammaMax,
                                                        betaSym, gammaSym);
                }
                else if (useEulerQuad)
                {
                    if (args.IsCatched("sobol"))
                        std::cerr << "WARNING: --sobol ignored because --euler_quad is selected." << std::endl;
                    int nBeta = args.GetIntValue("euler_quad", 0);
                    int nGamma = args.GetIntValue("euler_quad", 1);
                    if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                    {
                        double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                        if (tgridEps <= 0) tgridEps = 0.05;
                        int nProbe = std::max(64, nBeta * nGamma);
                        tracer->TraceAdaptiveTheta(nProbe, betaSym, gammaSym, tgridEps, 8, true);
                    }
                    if (args.IsCatched("multigrid"))
                    {
                        double Dmin = args.GetDoubleValue("multigrid", 0);
                        double Dmax_mg = args.GetDoubleValue("multigrid", 1);
                        int nSizes = args.GetIntValue("multigrid", 2);
                        if (nSizes < 2) nSizes = 2;

                        double D_current = particle->MaximalDimention();
                        double x_ref = M_PI * D_current / wave;

                        std::vector<double> x_sizes;
                        double logMin = log(Dmin), logMax = log(Dmax_mg);
                        for (int i = 0; i < nSizes; ++i) {
                            double D_user = exp(logMin + (logMax - logMin) * i / (nSizes - 1));
                            double x = M_PI * D_user / wave;
                            x_sizes.push_back(x);
                        }

                        cout << "Multigrid: " << nSizes << " sizes, D=" << Dmin
                             << ".." << Dmax_mg << " (log), Dmax_particle=" << D_current
                             << ", x_ref=" << x_ref << endl;
                        cout << "  x range: " << x_sizes.front() << " .. " << x_sizes.back() << endl;

                        tracer->TraceEulerQuadratureMultiSize(nBeta, nGamma,
                                                              betaSym, gammaSym,
                                                              x_sizes, x_ref);
                    }
                    else
                    {
                        tracer->TraceFromEulerQuadrature(nBeta, nGamma, betaSym, gammaSym);
                    }
                }
                else if (args.IsCatched("multigrid"))
                {
                    double Dmin = args.GetDoubleValue("multigrid", 0);
                    double Dmax_mg = args.GetDoubleValue("multigrid", 1);
                    int nSizes = args.GetIntValue("multigrid", 2);
                    if (nSizes < 2) nSizes = 2;

                    // Convert every requested physical Dmax directly to x.
                    // The original particle is only the shape reference; it
                    // need not already have the scan's largest Dmax.
                    double D_current = particle->MaximalDimention();
                    double x_ref = M_PI * D_current / wave;

                    std::vector<double> x_sizes;
                    double logMin = log(Dmin), logMax = log(Dmax_mg);
                    for (int i = 0; i < nSizes; ++i) {
                        double D_user = exp(logMin + (logMax - logMin) * i / (nSizes - 1));
                        double x = M_PI * D_user / wave;
                        x_sizes.push_back(x);
                    }

                    cout << "Multigrid: " << nSizes << " sizes, D=" << Dmin
                         << ".." << Dmax_mg << " (log), Dmax_particle=" << D_current
                         << ", x_ref=" << x_ref << endl;
                    cout << "  x range: " << x_sizes.front() << " .. " << x_sizes.back() << endl;

                    tracer->TraceSobolMultiSize(nSobol, betaSym, gammaSym, x_sizes, x_ref);
                }
                else if (args.IsCatched("auto_tgrid") && !args.IsCatched("grid") && !args.IsCatched("tgrid"))
                {
                    double tgridEps = args.GetDoubleValue("auto_tgrid", 0);
                    if (tgridEps <= 0) tgridEps = 0.05;
                    tracer->TraceAdaptiveTheta(nSobol, betaSym, gammaSym, tgridEps, 8);
                }
                else
                {
                    tracer->TraceFromSobol(nSobol, betaSym, gammaSym);
                }
            }

        }
        else
        {
            cout << endl << "error";
        }
    }
    else // go
    {
        additionalSummary += "Geometrical optics";

        TracerGO tracer(particle, reflNum, dirName);
        tracer.m_scattering->m_wave = wave;
        ApplyTraceCutoffOptions(args, tracer.m_scattering, false);
        if (args.IsCatched("r"))
        {
            tracer.m_scattering->restriction = args.GetDoubleValue("r", 0);
        }
        tracer.m_summary = additionalSummary;
        tracer.SetIsOutputGroups(isOutputGroups);

        if (args.IsCatched("log"))
        {
            tracer.m_logTime = args.GetIntValue("log");
        }

        HandlerGO *handler;
        std::unique_ptr<HandlerGO> handlerOwner;

        if (args.IsCatched("tr"))
        {
            handler = new HandlerTracksGO(particle, &tracer.m_incidentLight, nTheta, wave);
            handlerOwner.reset(handler);
            handler->SetTracks(&trackGroups);
        }
        else
        {
            handler = new HandlerTotalGO(particle, &tracer.m_incidentLight, nTheta, wave);
            handlerOwner.reset(handler);
        }

        tracer.m_summary = additionalSummary;
        ScatteringRange grid = SetConus(args);
        handler->fullautoOutput = args.IsCatched("go_fullauto_worker");
        handler->m_writeTextReports = !args.IsCatched("no_text_reports");
        handler->isCoh = !args.IsCatched("incoh");
            handler->m_legacySign = args.IsCatched("legacy_sign");
        ApplyNphiOverride(args, grid);
        handler->SetScatteringSphere(grid);
        handler->SetAbsorptionAccounting(isAbs);
        ApplyAbsorptionPointOption(args, handler);
        ApplyBeamCutoffOptions(args, handler);
        tracer.SetHandler(handler);

        if (args.IsCatched("fixed"))
        {
            additionalSummary += ", fixed orientation, ";
            double beta  = args.GetDoubleValue("fixed", 0);
            double gamma = args.GetDoubleValue("fixed", 1);
            additionalSummary += "zenith " + to_string(beta) + "°, azimuth " + to_string(gamma) + "°" + "\n\n";
            cout << additionalSummary;
            tracer.m_summary = additionalSummary;
            tracer.TraceFixed(beta, gamma);
        }
        else if (HasDiffractionOrientation(args))
        {
            const double particleDmax = particle->MaximalDimention();
            const double maxEdge = particle->MaximumEdgeLength();
            if (maxEdge <= 0.0 || wave <= 0.0)
            {
                std::cerr << "ERROR: GO diffraction sampling requires positive maximum edge length and wavelength." << std::endl;
                return 1;
            }

            const double diffractionScale = DiffractionAngularScale(maxEdge, wave);
            const double delta_theta_deg = RadToDeg(diffractionScale);
            const bool canonicalSampling = HasCanonicalDiffractionOrientation(args);
            const double orientationSampling = canonicalSampling
                ? OrientationDiffractionSampling(args) : 0.0;
            const int legacyDiv = canonicalSampling ? 1 : args.GetIntValue("oldauto", 0);
            const double orient_step = canonicalSampling
                ? delta_theta_deg / orientationSampling
                : delta_theta_deg / ringPoints;

            double betaSym_deg = RadToDeg(particle->GetSymmetry().beta);
            double gammaSym_deg = RadToDeg(particle->GetSymmetry().gamma);
            bool mirrorGamma = args.IsCatched("mirror_gamma");
            double gammaRange_deg = mirrorGamma ? 0.5 * gammaSym_deg : gammaSym_deg;

            const int N_beta_full = DiffractionIntervalCount(
                betaSym_deg, orient_step, "beta");
            const int N_gamma_full = DiffractionIntervalCount(
                gammaRange_deg, orient_step, "gamma");

            int N_beta = canonicalSampling
                ? N_beta_full
                : (int)(((long long)N_beta_full + legacyDiv - 1) / legacyDiv);
            int N_gamma = canonicalSampling
                ? N_gamma_full
                : (int)(((long long)N_gamma_full + legacyDiv - 1) / legacyDiv);
            if (N_beta < 3) N_beta = 3;
            if (N_gamma < 3) N_gamma = 3;
            if ((long long)N_beta * N_gamma > std::numeric_limits<int>::max())
                throw std::overflow_error("GO diffraction orientation grid exceeds the supported 32-bit count");
            if (mirrorGamma && (N_gamma % 2 != 0))
            {
                int old = N_gamma;
                ++N_gamma;
                std::cerr << "WARNING: --mirror-gamma rounded GO diffraction gamma "
                          << "points to an even half-domain count: "
                          << old << " -> " << N_gamma << std::endl;
            }

            cout << (canonicalSampling
                ? "=== GO diffraction sampling ===" : "=== GO legacy diffraction grid ===") << endl;
            cout << "  Dmax_particle=" << particleDmax
                 << " um, lmax_edge=" << maxEdge
                 << " um, lambda=" << wave << " um" << endl;
            cout << "  Diffraction scale xi: " << delta_theta_deg << " deg" << endl;
            if (canonicalSampling)
                cout << "  Orientation sampling q=" << orientationSampling
                     << ", target step xi/q=" << orient_step << " deg" << endl;
            else
                cout << "  Legacy orientation base step: " << orient_step
                     << " deg (ring-points=" << ringPoints << ")" << endl;
            cout << "  Orientation grid: " << N_beta << " x " << N_gamma
                 << " = " << (long long)N_beta * N_gamma << " orientations" << endl;
            if (!canonicalSampling)
                cout << "  Legacy grid-count divisor: " << legacyDiv << endl;
            if (mirrorGamma)
                cout << "  Gamma mirror symmetry: using 0.." << gammaRange_deg
                     << " deg instead of 0.." << gammaSym_deg << " deg" << endl;
            cout << "  n=" << reflNum << endl;

            additionalSummary += canonicalSampling
                ? ", diffraction sampling q=" + to_string(orientationSampling) + "\n\n"
                : ", legacy diffraction grid divisor=" + to_string(legacyDiv) + "\n\n";
            if (mirrorGamma)
                additionalSummary += "\tGamma mirror symmetry: 0.."
                    + to_string(gammaRange_deg) + " deg\n";

            cout << additionalSummary;
            tracer.m_summary = additionalSummary;

            AngleRange beta(0, particle->GetSymmetry().beta, N_beta);
            AngleRange gamma(0, DegToRad(gammaRange_deg), N_gamma);
            tracer.TraceRandom(beta, gamma);
        }
        else if (args.IsCatched("random"))
        {
            additionalSummary += ", random orientation, ";
            AngleRange beta = GetRange(args, "b", particle);
            AngleRange gamma = GetRange(args, "g", particle);
            MakeMirrorGammaRangeConsistent(args, particle, gamma);
            additionalSummary += "grid: " + to_string(beta.number) + "x" + to_string(gamma.number) + "\n\n";
            cout << additionalSummary;
            tracer.m_summary = additionalSummary;
            tracer.TraceRandom(beta, gamma);
        }
        else if (args.IsCatched("montecarlo"))
        {
            additionalSummary += ", Monte Carlo method, ";
            double betaMax = particle->GetSymmetry().beta;
            double gammaMax = particle->GetSymmetry().gamma;
            if (args.IsCatched("mirror_gamma"))
                gammaMax *= 0.5;
            int nOr = args.GetIntValue("montecarlo", 0);
            if (args.IsCatched("mirror_gamma") && (nOr % 2 != 0))
            {
                std::cerr << "WARNING: --mirror_gamma rounded montecarlo "
                          << "gamma grid count to an even half-domain count: "
                          << nOr << " -> " << (nOr + 1) << std::endl;
                ++nOr;
            }
            AngleRange beta(0, betaMax, nOr);
            AngleRange gamma(0, gammaMax, nOr);
            cout << additionalSummary;
            tracer.m_summary = additionalSummary;
            tracer.TraceMonteCarlo(beta, gamma, nOr);
        }
        else if (args.IsCatched("sobol") || args.IsCatched("sobol_seed"))
        {
            const bool hasSeed = args.IsCatched("sobol_seed");
            int nOr = hasSeed ? args.GetIntValue("sobol_seed", 0)
                              : args.GetIntValue("sobol", 0);
            unsigned int seed = hasSeed
                ? (unsigned int)std::max(0, args.GetIntValue("sobol_seed", 1))
                : 42u;
            double betaMax = particle->GetSymmetry().beta;
            double gammaMax = particle->GetSymmetry().gamma;
            if(args.IsCatched("sym")){betaMax=M_PI/args.GetIntValue("sym",0);gammaMax=2*M_PI/args.GetIntValue("sym",1);}

            additionalSummary += hasSeed ? ", Sobol nested Owen seed\n\n"
                                         : ", Sobol quasi-random\n\n";
            cout << additionalSummary;
            tracer.m_summary = additionalSummary;
            handler->reconstructGammaMirror=args.IsCatched("mirror_gamma");
            tracer.TraceSobol(nOr, seed, betaMax, gammaMax,
                args.IsCatched("sobol_offset")?static_cast<unsigned int>(args.GetIntValue("sobol_offset")):0u,
                args.IsCatched("mirror_gamma"),args.IsCatched("haar_mirror_audit"));
        }

    }

    }
    catch (const GpuChunkRetry::Required &ex)
    {
        std::cerr << "ERROR: calculation failed: " << ex.what() << std::endl;
        return GpuChunkRetry::ExitStatus(persistentWorker);
    }
    catch (const HostMemoryReserve::BudgetExhausted &ex)
    {
        std::cerr << "ERROR: calculation failed: " << ex.what() << std::endl;
        return persistentWorker ? WorkerProtocol::MemoryPressure : 1;
    }
    catch (const std::bad_alloc &)
    {
        std::cerr << "ERROR: calculation failed: host memory allocation was denied"
                  << "\n  Fix: reduce --orientation-chunk or the theta/phi grid, "
                     "run fewer concurrent jobs, or increase "
                     "MBS_HOST_MEM_BUDGET_MB."
                  << std::endl;
        return 1;
    }
    catch (const std::exception &ex)
    {
        std::cerr << "ERROR: calculation failed: " << ex.what();
        if (std::string(ex.what()).find("Fix:") == std::string::npos)
            std::cerr << "\n  Fix: correct the reported runtime condition and rerun the same command.";
        std::cerr << std::endl;
        return 1;
    }

    if (mpi_rank == 0)
    {
        if (!args.IsCatched("po") && !args.IsCatched("fixed")
            && !args.IsCatched("random") && !args.IsCatched("montecarlo")
            && !HasDiffractionOrientation(args) && !args.IsCatched("sobol")
            && !args.IsCatched("so3_quat")
            && !args.IsCatched("so3_full_quat")
            && !args.IsCatched("so3_rule")
            && !args.IsCatched("sobol_seed")
            && !args.IsCatched("sobol_ring")
            && !args.IsCatched("hammersley") && !args.IsCatched("lattice")
            && !args.IsCatched("lattice_z")
            && !args.IsCatched("euler_quad") && !args.IsCatched("euler_adapt")
            && !args.IsCatched("adaptive_euler")
            && !args.IsCatched("adaptive")
            && !args.IsCatched("auto") && !args.IsCatched("autofull")
            && !args.IsCatched("oldautofull"))
        {
            cerr << "\nWARNING: No computation mode specified. Nothing was computed.\n"
                 << "  Use --po for Physical Optics, or specify orientation mode:\n"
                 << "    --fixed BETA GAMMA    Fixed orientation\n"
                 << "    --random B G          Random orientation grid\n"
                 << "    --sobol N             Quasi-random orientations\n"
                 << "    --so3_quat N          Symmetry-reduced SO(3), alpha via scattering phi\n"
                 << "    --so3_full_quat N     Full SO(3) quaternion audit\n"
                 << "    --so3-rule FILE      Weighted full SO(3) Euler rule\n"
                 << "    --sobol_seed N S      Sobol with nested Owen scramble seed\n"
                 << "    --sobol_ring B G      Sobol beta x uniform gamma ring\n"
                 << "    --hammersley N        Hammersley orientations\n"
                 << "    --lattice N           Rank-1 lattice orientations\n"
                 << "    --lattice_z N Z       Rank-1 lattice with generator Z\n"
                 << "    --euler_quad B G      High-order Euler quadrature\n"
                 << "    --euler_adapt B Gmax  Gauss beta with adaptive gamma count\n"
                 << "    --diffraction-sampling Q  Diffraction-based orientation and scattering grids\n"
                 << "    --auto EPS            Full auto mode\n"
                 << "  Example: mbs_po --method po --particle 1 10 5 --refractive-index 1.3 0 "
                 << "--wavelength-um 1 --max-reflections 4 --diffraction-sampling 2\n";
        }
        cout << endl << "done";
    }

    if (!args.IsCatched("close") && mpi_rank == 0)
    {
        getchar();
    }

    return 0;
}


// A service owns one CUDA context. Every request still constructs fresh physics
// objects; only explicitly keyed caches and CUDA workspace capacities survive.
static int RunWorkerService(int fd,const char* executable) {
    persistentWorker=true;
    const pid_t parent=getppid();if(parent==1||prctl(PR_SET_PDEATHSIG,SIGTERM)!=0||getppid()!=parent)return 125;
    extern char** environ;
    std::map<std::string,std::string> original;
    for(char** e=environ;*e;++e){std::string entry=*e;auto split=entry.find('=');
        const auto name=entry.substr(0,split);
        if(name.compare(0,4,"MBS_")==0||name.compare(0,4,"OMP_")==0)original[name]=entry.substr(split+1);}
    const auto coutFlags=std::cout.flags(),cerrFlags=std::cerr.flags();
    const auto coutPrecision=std::cout.precision(),cerrPrecision=std::cerr.precision();
    unsigned long long serial=0;
    PersistentWorkerMemory::TrimPolicy trimPolicy;
    std::vector<std::string> request;
    while(WorkerProtocol::Receive(fd,request)&&!request.empty()) {
        DevTimeline::Mark("w_recv");
        const bool streamRequest=request.front()==WorkerProtocol::MemoryStreamRequestTag();
        const bool memoryRequest=streamRequest||request.front()==WorkerProtocol::MemoryRequestTag();
        std::unique_ptr<WorkerMemoryStage::Request> memoryStage;
        std::string memoryRoot,memoryLog;
        if(memoryRequest){
            try{
                WorkerMemoryStage::Require(request.size()>=(streamRequest?7u:6u),"incomplete memory request");
                memoryRoot=request[1];uint64_t outputBytes=0;
                if(streamRequest){size_t used=0;outputBytes=std::stoull(request[2],&used);
                    WorkerMemoryStage::Require(used==request[2].size()&&outputBytes>0&&outputBytes<=WorkerProtocol::MaximumStreamBytes,"invalid output estimate");}
                request.erase(request.begin(),request.begin()+(streamRequest?3:2));
                if(request[0].compare(0,memoryRoot.size()+1,memoryRoot+"/")==0)memoryLog=request[0].substr(memoryRoot.size()+1);
                if(streamRequest){
                    const bool received=WorkerProtocol::ReceiveStreamFiles(fd,
                        [&](const WorkerProtocol::StreamFile& file,const WorkerProtocol::StreamReader& reader){memoryStage->WriteStream(file,reader);},
                        [&](uint64_t inputs,uint32_t){memoryStage.reset(new WorkerMemoryStage::Request(memoryRoot,inputs,outputBytes,true));});
                    WorkerMemoryStage::Require(received,"invalid or truncated memory input stream");
                }else{
                    std::vector<WorkerProtocol::File> inputs;WorkerMemoryStage::Require(WorkerProtocol::ReceiveFiles(fd,inputs),"invalid memory inputs");
                    memoryStage.reset(new WorkerMemoryStage::Request(memoryRoot,inputs));
                }
                memoryStage->PrepareLog(request[0]);
                bool outputFound=false;
                for(size_t i=3;i<request.size();++i)if(request[i]=="--output"||request[i]=="-o"){
                    WorkerMemoryStage::Require(i+1<request.size()&&memoryStage->Contains(request[i+1]),"output path is outside logical root");outputFound=true;}
                WorkerMemoryStage::Require(outputFound,"memory request must specify output");
                for(auto& word:request){memoryStage->PreparePath(word);word=memoryStage->Rewrite(word);}
            }catch(const std::exception& error){
                std::vector<WorkerProtocol::File> diagnostic;
                if(WorkerProtocol::RelativeFilePath(memoryLog))diagnostic.push_back({memoryLog,std::string("ERROR: ")+error.what()+"\n"});
                if(streamRequest)WorkerProtocol::ReplyMemoryStreamSmall(fd,125,diagnostic);else WorkerProtocol::ReplyMemory(fd,125,diagnostic);break;
            }
        }
        if(request.size()<4){WorkerProtocol::Reply(fd,125);break;}
        std::vector<std::string> names;
        for(char** e=environ;*e;++e){std::string name(*e);name=name.substr(0,name.find('='));
            if(name.compare(0,4,"MBS_")==0||name.compare(0,4,"OMP_")==0)names.push_back(name);}
        for(const auto& name:names)unsetenv(name.c_str());
        for(const auto& entry:original)setenv(entry.first.c_str(),entry.second.c_str(),1);
        setenv("MBS_GPU_BLOCK",request[1].c_str(),1);
        if(request[2]=="auto")unsetenv("MBS_GPU_WARP_BEAMS");
        else setenv("MBS_GPU_WARP_BEAMS",request[2]=="warp"?"1":"0",1);
        std::cout.flush();std::cerr.flush();fflush(nullptr);
        int log=open(request[0].c_str(),O_WRONLY|O_CREAT|O_TRUNC,0644);
        if(log<0||dup2(log,1)<0||dup2(log,2)<0){if(log>=0)close(log);if(streamRequest)WorkerProtocol::ReplyMemoryStreamSmall(fd,125,{});else if(memoryRequest)WorkerProtocol::ReplyMemory(fd,125,{});else WorkerProtocol::Reply(fd,125);break;}close(log);
        std::cout.clear();std::cerr.clear();std::cout.flags(coutFlags);std::cerr.flags(cerrFlags);
        std::cout.precision(coutPrecision);std::cerr.precision(cerrPrecision);
        std::cout<<"Persistent worker: pid="<<getpid()<<" request="<<++serial<<std::endl;
        if(streamRequest)std::cout<<"Worker memory staging: backend="<<memoryStage->Backend()<<" declared_bytes="<<memoryStage->Budget()<<std::endl;
        std::vector<const char*> args{executable};for(size_t i=3;i<request.size();++i)args.push_back(request[i].c_str());
        args.push_back(nullptr);
        int rc=0;
        DevTimeline::Mark("w_calc_begin");
        {WorkerMemoryStage::IdentityScope identity(memoryStage.get());rc=RunCalculation(int(args.size()-1),args.data());}
        DevTimeline::Mark("w_calc_end");
#if defined(__GLIBC__)
        // Physics objects have been destroyed. Keep a bounded amount of
        // reusable arena memory between short requests. Pressure still forces
        // immediate cleanup before the next request checks its RAM budget.
        const auto memory=QueryRuntimeMemorySnapshot();
        const auto trimStarted=std::chrono::steady_clock::now();
        const double trimNow=std::chrono::duration<double>(trimStarted.time_since_epoch()).count();
        const char* trimReason=trimPolicy.Decide(memory,trimNow,
            PersistentWorkerMemory::ProcessBudgetKb(),HostMemoryReserve::ReserveKb(memory.ramTotalKb));
        if(trimReason){
            malloc_trim(0);
            const auto after=QueryRuntimeMemorySnapshot();
            const double trimSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-trimStarted).count();
            trimPolicy.Trimmed(trimNow,after.processRssKb);
            std::cout<<"Persistent worker memory: rss_before_trim_kib="<<memory.processRssKb
                <<" rss_after_trim_kib="<<after.processRssKb<<" trim_reason="<<trimReason
                <<" trim_seconds="<<trimSeconds<<std::endl;
        }
#endif
        std::cout.flush();std::cerr.flush();fflush(nullptr);
        DevTimeline::Mark("w_trimmed");
        if(memoryRequest){
            // Close the two references to stdout.log before unlinking the RAM
            // tree. Otherwise an idle persistent worker would retain its pages.
            const int quiet=open("/dev/null",O_WRONLY|O_CLOEXEC);
            if(quiet>=0){dup2(quiet,1);dup2(quiet,2);close(quiet);}
            if(streamRequest){
                std::vector<WorkerProtocol::StreamFile> files;
                try{files=memoryStage->CollectStream();}
                catch(const std::exception& error){
                    const int collectStatus=dynamic_cast<const WorkerMemoryStage::CapacityExceeded*>(&error)
                        ?WorkerProtocol::StagingCapacity:125;
                    std::vector<WorkerProtocol::File> diagnostic;
                    if(WorkerProtocol::RelativeFilePath(memoryLog))diagnostic.push_back({memoryLog,std::string("ERROR: ")+error.what()+"\n"});
                    memoryStage.reset();WorkerProtocol::ReplyMemoryStreamSmall(fd,collectStatus,diagnostic);break;
                }
                DevTimeline::Mark("w_collected");
                bool sent=false;
                try{sent=WorkerProtocol::ReplyMemoryStream(fd,rc,files,[&](const WorkerProtocol::StreamFile& file,const WorkerProtocol::StreamWriter& writer){memoryStage->StreamFile(file.path,writer);});}
                catch(const std::exception&){sent=false;} // A partial frame cannot receive a second status/diagnostic frame.
                DevTimeline::Mark("w_replied");
                memoryStage.reset();DevTimeline::Mark("w_stage_freed");if(!sent||rc!=0)break;continue;
            }
            int replyCode=rc;std::vector<WorkerProtocol::File> files;
            try{files=memoryStage->Collect();}
            catch(const std::exception& error){replyCode=125;
                if(WorkerProtocol::RelativeFilePath(memoryLog))files.push_back({memoryLog,std::string("ERROR: ")+error.what()+"\n"});}
            memoryStage.reset();
            if(!WorkerProtocol::ReplyMemory(fd,replyCode,files)||replyCode!=0)break;
        }else if(!WorkerProtocol::Reply(fd,rc)||rc!=0)break; // Never reuse a failed CUDA/physics state.
    }
    close(fd);persistentWorker=false;return FinishWithCode(0);
}
// A T-matrix has its own grid and output contract. Dispatch before MPI,
// FullAuto configuration and CUDA initialization. Keep the caller's working
// directory for relative output paths and never pass arguments to a shell.
static int RunTMatrix(int argc, const char* argv[]) {
    for (const char* key : {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "MV2_COMM_WORLD_SIZE"}) {
        const char* value = std::getenv(key);
        if (value && std::atoi(value) > 1) {
            std::cerr << "--tmatrix needs a single process. Use --threads for OpenMP.\n";
            return 2;
        }
    }
    char executable[4096];
    const ssize_t len = readlink("/proc/self/exe", executable, sizeof(executable));
    std::string path = len > 0 && len < ssize_t(sizeof(executable))
        ? std::string(executable, len) : std::string(argv[0]);
    std::string script;
    for (int level = 0; level < 3; ++level) {
        const size_t slash = path.rfind('/');
        if (slash == std::string::npos) break;
        path.resize(slash);
        const std::string candidate = path + "/experiments/po_tmatrix/cli.py";
        if (access(candidate.c_str(), R_OK) == 0) {
            script = candidate;
            break;
        }
    }
    if (script.empty()) {
        std::cerr << "Missing experiments/po_tmatrix/cli.py. Run the binary from its MBS-fast build tree.\n";
        return 2;
    }
    std::vector<std::string> args{"python3", script};
#ifdef USE_CUDA
    args.push_back("cuda");
#else
    args.push_back("cpu");
#endif
    for (int i = 2; i < argc; ++i) args.emplace_back(argv[i]);
    std::vector<char*> command;
    for (auto& arg : args) command.push_back(const_cast<char*>(arg.c_str()));
    command.push_back(nullptr);
    execvp(command.front(), command.data());
    std::cerr << "Could not start python3 for --tmatrix: " << std::strerror(errno) << "\n";
    return 127;
}

int main(int argc,const char* argv[]) {
    if (argc >= 2 && std::string(argv[1]) == "--tmatrix")
        return RunTMatrix(argc, argv);
    if(argc==3&&std::string(argv[1])=="--fullauto-worker-server") {
        char* end=nullptr;long fd=std::strtol(argv[2],&end,10);
        if(!end||*end||fd<3||fd>1048576)return 125;
        return RunWorkerService(int(fd),argv[0]);
    }
    return RunCalculation(argc,argv);
}

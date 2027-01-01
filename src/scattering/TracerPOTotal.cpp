#include "ReturnedBeams.h"
#include "ScatteringConvex.h"
#include "Bullet.h"
#include "Droxtal.h"
#include "BulletRosette.h"
#include "ConcaveHexagonal.h"
#include "ScatteringNonConvex.h"
#include "PreparedReuse.h"
#include "DevTimeline.h"
#include "PreparedMemoryProfile.h"
#include "HostMemoryReserve.h"
#include "TracerPOTotal.h"
#include "HandlerPOTotal.h"
#include "HandlerPO.h"
#include "PoleMueller.h"
#include "BeamCache.h"
#include "IntegralCharacteristics.h"
#include "OrientationFile.h"
#include "AnalyticBackscatter.h"
#include "AnalyticFacetAverage.h"
#include "ResidentFacetControl.h"
#include "GpuChunkRetry.h"
#include "CpuTraceSchedule.h"
#include "AnalyticAzimuthGaussian.h"
#include "AzimuthFourier.h"
#include "cuda/GpuAnalyticFacet.h"
#include <array>
#include "Sobol.h"
#include "HollowHaar.h"
#include "PrismBands.h"
#include "PrismPairControl.h"
#include "cuda/GpuSupport.h"
#ifdef USE_CUDA
#include "cuda/GpuConvexQueue.h"
#include "cuda/GpuBeamReuse.h"
#include "cuda/GpuTraceCapacity.h"
#include "BigIntegerUtils.hh"
#endif

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <utility>
#include <chrono>
#include <iomanip>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <stdexcept>
#include <future>
#include <condition_variable>
#include <deque>
#include <algorithm>
#include <iterator>
#include <limits>
#include <atomic>
#include <exception>
#include <new>
#include <memory>
#include <mutex>
#include <sys/stat.h>
#include <cerrno>

#if defined(__GNUC__)
#define MBS_MAYBE_UNUSED __attribute__((unused))
#else
#define MBS_MAYBE_UNUSED
#endif

static matrix MirrorGammaMuellerMatrix(const matrix &src, const matrix &mirror)
{
    static const double parity[4] = { 1.0, 1.0, -1.0, -1.0 };
    matrix out(4, 4);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            out[i][j] = 0.5 * (src[i][j] + parity[i] * parity[j] * mirror[i][j]);
    return out;
}

static long long ReadMeminfoKb(const char *key)
{
    std::ifstream f("/proc/meminfo");
    std::string name;
    long long value = 0;
    std::string unit;
    while (f >> name >> value >> unit)
    {
        if (name == key)
            return value;
    }
    return 0;
}

static long long ReadProcessStatusKb(const char* key)
{
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line))
    {
        if (line.compare(0,std::strlen(key),key) == 0)
        {
            long long kb = 0;
            std::sscanf(line.c_str()+std::strlen(key), " %lld", &kb);
            return kb;
        }
    }
    return 0;
}

static long long ReadProcessRssKb() { return ReadProcessStatusKb("VmRSS:"); }

static double EnvDouble(const char *name, double fallback)
{
    const char *value = std::getenv(name);
    if (!value || !*value)
        return fallback;
    char *end = nullptr;
    double parsed = std::strtod(value, &end);
    return (end && *end == '\0' && parsed > 0.0) ? parsed : fallback;
}

static int EnvInt(const char *name, int fallback)
{
    const char *value = std::getenv(name);
    if (!value || !*value)
        return fallback;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    return (end && *end == '\0' && parsed > 0) ? (int)parsed : fallback;
}

static bool EnvEnabled(const char *name)
{
    const char *value = std::getenv(name);
    return value && *value && std::strcmp(value, "0") != 0;
}

static std::string SizeFileLabel(double value)
{
    std::ostringstream out;
    out << std::setprecision(12) << value;
    std::string label = out.str();
    for (char &c : label)
    {
        if (c == '.')
            c = 'p';
        else if (c == '-')
            c = 'm';
        else if (c == '+')
            c = 'p';
    }
    return label;
}

class ParallelExceptionState
{
public:
    ParallelExceptionState() : m_failed(false) {}

    bool Failed() const
    {
        return m_failed.load(std::memory_order_relaxed);
    }

    void Capture()
    {
        bool expected = false;
        if (m_failed.compare_exchange_strong(
                expected, true, std::memory_order_relaxed))
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            m_error = std::current_exception();
        }
    }

    void Rethrow()
    {
        std::exception_ptr error;
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            error = m_error;
        }
        if (error)
            std::rethrow_exception(error);
    }

private:
    std::atomic<bool> m_failed;
    mutable std::mutex m_mutex;
    std::exception_ptr m_error;
};

static long long HostMemoryBudgetOverrideKb()
{
    const char *value = std::getenv("MBS_HOST_MEM_BUDGET_MB");
    if (!value || !*value)
        return 0;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    return (end && *end == '\0' && parsed > 0)
        ? (long long)parsed * 1024LL
        : 0;
}

static long long EffectiveMemAvailableMb()
{
    long long availableKb = ReadMeminfoKb("MemAvailable:");
    long long availableMb = availableKb > 0 ? availableKb / 1024 : 2048;
    long long overrideKb = HostMemoryBudgetOverrideKb();
    if (overrideKb > 0)
        availableMb = std::min(availableMb, overrideKb / 1024);
    return std::max(1LL, availableMb);
}

static long long Arr2DStorageKb(int nAz, int nZen, int rows, int cols,
                                bool complexValues)
{
    const long long nPhi = (long long)std::max(0, nAz) + 1LL;
    const long long nTheta = (long long)std::max(0, nZen) + 1LL;
    const long long cells = nPhi * nTheta;
    const long long scalarBytes = complexValues ? (long long)sizeof(::complex)
                                                : (long long)sizeof(double);
    const long long dataBytes = cells * (long long)rows * (long long)cols
        * scalarBytes;
    const long long pointerBytes = nPhi * (long long)sizeof(void **)
        + cells * (long long)sizeof(void *);
    return (dataBytes + pointerBytes + 1023LL) / 1024LL;
}

static long long EstimateOldautoTransientGridKb(int nAz, int nZen,
                                                bool computeNoShadow,
                                                bool coherent,
                                                bool gpuEnabled)
{
    const long long realGridKb = Arr2DStorageKb(nAz, nZen, 4, 4, false);
    const long long jonesGridKb = Arr2DStorageKb(nAz, nZen, 2, 2, true);
    long long transientKb = 0;

    if (gpuEnabled)
    {
        // betaM and localM are allocated after the chunk decision.  The global
        // M/M_noshadow arrays are already reflected in VmRSS at this point.
        transientKb += 2LL * realGridKb;
        if (computeNoShadow)
            transientKb += 2LL * realGridKb;
    }
    else
    {
        transientKb += realGridKb;
        if (computeNoShadow)
            transientKb += realGridKb;
        if (coherent)
        {
            transientKb += jonesGridKb;
            if (computeNoShadow)
                transientKb += jonesGridKb;
        }
    }

    const double safety = EnvDouble("MBS_OLDAUTO_GRID_MEM_SAFETY", 1.25);
    return (long long)std::ceil((double)transientKb
                                * std::max(1.0, std::min(4.0, safety)));
}

static int HostMemoryAwareGammaChunk(int requested,
                                     bool noBeamCutoff,
                                     int nAz,
                                     int nZen,
                                     bool computeNoShadow,
                                     bool coherent,
                                     bool gpuEnabled,
                                     long long *totalKbOut,
                                     long long *availableKbOut,
                                     long long *rssKbOut,
                                     long long *budgetKbOut,
                                     long long *gridKbOut)
{
    const long long totalKb = ReadMeminfoKb("MemTotal:");
    const long long availableKb = ReadMeminfoKb("MemAvailable:");
    const long long rssKb = ReadProcessRssKb();
    if (totalKbOut) *totalKbOut = totalKb;
    if (availableKbOut) *availableKbOut = availableKb;
    if (rssKbOut) *rssKbOut = rssKb;
    if (gridKbOut) *gridKbOut = 0;

    if (totalKb <= 0 || availableKb <= 0)
    {
        if (budgetKbOut) *budgetKbOut = 0;
        return std::max(1, requested);
    }

    const double fraction = EnvDouble("MBS_HOST_MEM_FRACTION",
                                      noBeamCutoff ? 0.90 : 0.55);
    const long long reserveKb =
        (long long)EnvInt("MBS_HOST_MEM_RESERVE_MB", 4096) * 1024LL;
    const long long freeBudgetKb = std::max(0LL, availableKb - reserveKb);
    const double expandableFraction = std::max(0.05, std::min(0.95, fraction));
    const long long expandableKb =
        (long long)(expandableFraction * (double)freeBudgetKb);
    const long long processCeilingKb = std::max(256LL * 1024LL,
        totalKb > reserveKb ? totalKb - reserveKb : totalKb / 2);
    long long budgetKb = std::max(256LL * 1024LL,
        std::min(processCeilingKb, rssKb + expandableKb));
    const long long overrideKb = HostMemoryBudgetOverrideKb();
    if (overrideKb > 0)
        budgetKb = std::min(budgetKb, overrideKb);
    if (budgetKbOut) *budgetKbOut = budgetKb;

    const int mbPerGamma = EnvInt("MBS_OLDAUTO_BYTES_PER_GAMMA_MB",
                                  noBeamCutoff ? 64 : 128);
    const long long perGammaKb = std::max(1, mbPerGamma) * 1024LL;
    const long long gridTransientKb = EstimateOldautoTransientGridKb(
        nAz, nZen, computeNoShadow, coherent, gpuEnabled);
    if (gridKbOut) *gridKbOut = gridTransientKb;
    const long long remainingKb = budgetKb - rssKb - gridTransientKb;
    int byMemory = (int)std::max(1LL, remainingKb / perGammaKb);
    return std::max(1, std::min(requested, byMemory));
}

static void ApplyMirrorGammaMueller(Arr2D &arr, int nAz, int nZen)
{
    Arr2D mirrored(nAz + 1, nZen + 1, 4, 4);
    mirrored.ClearArr();
    for (int p = 0; p < nAz; ++p)
    {
        int pm = (p == 0) ? 0 : (nAz - p);
        for (int t = 0; t <= nZen; ++t)
            mirrored.insert(p, t, MirrorGammaMuellerMatrix(arr(p, t), arr(pm, t)));
    }
    arr = mirrored;
}

static bool OldautoGammaStaggerEnabled()
{
    const char *env = std::getenv("MBS_OLDAUTO_GAMMA_STAGGER");
    if (!env || !*env)
        return false;
    return env[0] == '1' && env[1] == '\0';
}

static double OldautoGammaAngle(const AngleRange &gammaRange, int nGamma,
                                int gammaIndex, int betaIndex,
                                bool stagger)
{
    double unit = gammaIndex + 0.5;
    if (stagger && nGamma > 1)
    {
        // Deterministic Cranley-Patterson shift per beta ring.  This keeps the
        // midpoint rule in gamma but prevents every beta ring from sampling the
        // same periodic phase, which can alias narrow specular events.
        const double golden = 0.6180339887498948482;
        double shift = std::fmod((betaIndex + 0.5) * golden, 1.0);
        unit += shift;
        unit -= std::floor(unit / nGamma) * nGamma;
    }
    return gammaRange.min + unit * gammaRange.step;
}

static bool OldautoBetaMidpointEnabled()
{
    const char *env = std::getenv("MBS_OLDAUTO_BETA_MIDPOINT");
    if (!env || !*env)
        return true;
    return !(env[0] == '0' && env[1] == '\0');
}

static int OldautoBetaCount(const AngleRange &betaRange, bool midpoint)
{
    return midpoint ? betaRange.number : betaRange.number + 1;
}

static double OldautoBetaAngle(const AngleRange &betaRange, int betaIndex,
                               bool midpoint)
{
    return betaRange.min + (betaIndex + (midpoint ? 0.5 : 0.0))
        * betaRange.step;
}

static bool SharedFftGlobalRefineEnabled()
{
    const char *env = std::getenv("MBS_FFT_GLOBAL_REFINE");
    if (!env || !*env)
        return false;
    return env[0] == '1' && env[1] == '\0';
}

static double SharedFftGlobalRefineThreshold()
{
    const char *env = std::getenv("MBS_FFT_GLOBAL_REFINE_THRESHOLD");
    if (!env || !*env)
        return 0.04;
    char *end = nullptr;
    double value = std::strtod(env, &end);
    if (!end || *end != '\0' || value <= 0.0)
        return 0.04;
    return value;
}

static int ReadEnvInt(const char *name, int fallback, int minValue, int maxValue)
{
    const char *env = std::getenv(name);
    if (!env || !*env)
        return fallback;
    char *end = nullptr;
    long value = std::strtol(env, &end, 10);
    if (!end || *end != '\0')
        return fallback;
    if (value < minValue)
        return minValue;
    if (value > maxValue)
        return maxValue;
    return (int)value;
}

static double ReadEnvDouble(const char *name, double fallback,
                            double minValue, double maxValue)
{
    const char *env = std::getenv(name);
    if (!env || !*env)
        return fallback;
    char *end = nullptr;
    double value = std::strtod(env, &end);
    if (!end || *end != '\0' || !std::isfinite(value))
        return fallback;
    if (value < minValue)
        return minValue;
    if (value > maxValue)
        return maxValue;
    return value;
}

static int RoundUpToMultiple(int value, int step)
{
    if (step <= 1)
        return value;
    return ((value + step - 1) / step) * step;
}

static int RoundDownToMultiple(int value, int step)
{
    if (step <= 1)
        return value;
    return std::max(step, (value / step) * step);
}

static bool AutoFullThetaZonesEnabled()
{
    const char *env = std::getenv("MBS_AUTOFULL_THETA_ZONES");
    if (!env || !*env)
        return false;
    return !(env[0] == '0' && env[1] == '\0');
}

static bool AutoFullRowOrientEnabled()
{
    const char *env = std::getenv("MBS_AUTOFULL_ROW_ORIENT");
    if (!env || !*env)
        return false;
    return !(env[0] == '0' && env[1] == '\0');
}

static int AutoFullThetaZone(double thetaDeg)
{
    const double forwardMax =
        ReadEnvDouble("MBS_AUTOFULL_ZONE_FORWARD_DEG", 20.0, 0.0, 90.0);
    const double backwardMin =
        ReadEnvDouble("MBS_AUTOFULL_ZONE_BACKWARD_DEG", 150.0, 90.0, 180.0);
    if (thetaDeg <= forwardMax)
        return 0;
    if (thetaDeg >= backwardMin)
        return 2;
    return 1;
}

static const char *AutoFullThetaZoneName(int zone)
{
    if (zone < 0)
        return "mixed";
    if (zone == 0)
        return "forward";
    if (zone == 2)
        return "backward";
    return "middle";
}

static double AutoFullThetaZoneOrientFactor(int zone)
{
    if (zone == 0)
        return ReadEnvDouble("MBS_AUTOFULL_ZONE_FORWARD_ORIENT_FACTOR",
                             0.5, 0.015625, 1.0);
    if (zone == 2)
        return ReadEnvDouble("MBS_AUTOFULL_ZONE_BACKWARD_ORIENT_FACTOR",
                             1.0, 0.015625, 1.0);
    return ReadEnvDouble("MBS_AUTOFULL_ZONE_MIDDLE_ORIENT_FACTOR",
                         0.875, 0.015625, 1.0);
}

static double AutoFullRowOrientSafetyFactor(int zone)
{
    if (zone == 0)
        return ReadEnvDouble("MBS_AUTOFULL_ROW_ORIENT_FORWARD_SAFETY",
                             0.75, 0.0, 1.0);
    if (zone == 2)
        return ReadEnvDouble("MBS_AUTOFULL_ROW_ORIENT_BACKWARD_SAFETY",
                             0.0, 0.0, 1.0);
    return ReadEnvDouble("MBS_AUTOFULL_ROW_ORIENT_MIDDLE_SAFETY",
                         0.5, 0.0, 1.0);
}

static bool AutoFullBackscatterConeControlEnabled()
{
    const char *env = std::getenv("MBS_AUTOFULL_BACK_CONE_CONTROL");
    if (!env || !*env)
        return false;
    return !(env[0] == '0' && env[1] == '\0');
}

static double AutoFullBackscatterConeMinDeg()
{
    return ReadEnvDouble("MBS_AUTOFULL_BACK_CONE_DEG", 170.0, 120.0, 180.0);
}

static int AutoFullThetaZoneOrientLimit(int nOrient, int zone)
{
    if (!AutoFullThetaZonesEnabled())
        return nOrient;
    const double factor = AutoFullThetaZoneOrientFactor(zone);
    int raw = (int)std::floor(nOrient * factor + 0.5);
    raw = std::max(64, std::min(raw, nOrient));
    int limit = RoundDownToMultiple(raw, 16);
    return std::max(64, std::min(limit, nOrient));
}

struct AutoFullOldautoOrientEstimate
{
    int div = 1;
    int nBetaFull = 1;
    int nGammaFull = 1;
    int nBeta = 1;
    int nGamma = 1;
    int total = 1;
};

static int ClampOrientCount(long long value)
{
    if (value < 1)
        return 1;
    if (value > std::numeric_limits<int>::max())
        return std::numeric_limits<int>::max();
    return (int)value;
}

static int CeilDivInt(int value, int div)
{
    if (div < 1)
        div = 1;
    return (value + div - 1) / div;
}

static AutoFullOldautoOrientEstimate AutoFullOldautoEstimate(
    double betaSym, double gammaSym, double wave, double maxEdge,
    int ringPoints, int div)
{
    AutoFullOldautoOrientEstimate est;
    est.div = std::max(1, div);
    const double deltaDeg = (maxEdge > 0.0)
        ? 0.69 * wave / maxEdge * (180.0 / M_PI)
        : 180.0;
    const double orientStep = deltaDeg / std::max(1, ringPoints);
    const double betaDeg = RadToDeg(betaSym);
    const double gammaDeg = RadToDeg(gammaSym);
    est.nBetaFull = std::max(1, (int)std::ceil(betaDeg / orientStep));
    est.nGammaFull = std::max(1, (int)std::ceil(gammaDeg / orientStep));
    est.nBeta = std::max(3, CeilDivInt(est.nBetaFull, est.div));
    est.nGamma = std::max(3, CeilDivInt(est.nGammaFull, est.div));
    est.total = ClampOrientCount((long long)est.nBeta * est.nGamma);
    return est;
}

static MBS_MAYBE_UNUSED AutoFullOldautoOrientEstimate AutoFullOldautoEstimateForTarget(
    double betaSym, double gammaSym, double wave, double maxEdge,
    int ringPoints, int targetOrient, bool evenGamma)
{
    AutoFullOldautoOrientEstimate best;
    bool haveBest = false;
    int bestActualTotal = 0;

    for (int div = 1; div <= 4096; ++div)
    {
        AutoFullOldautoOrientEstimate est = AutoFullOldautoEstimate(
            betaSym, gammaSym, wave, maxEdge, ringPoints, div);
        if (evenGamma && (est.nGamma % 2 != 0))
            ++est.nGamma;
        est.total = ClampOrientCount((long long)est.nBeta * est.nGamma);
        const int actualTotal = ClampOrientCount(
            (long long)(est.nBeta + 1) * est.nGamma);

        if (actualTotal < targetOrient)
            continue;
        if (!haveBest || actualTotal < bestActualTotal)
        {
            best = est;
            bestActualTotal = actualTotal;
            haveBest = true;
        }
    }

    if (!haveBest)
    {
        best = AutoFullOldautoEstimate(betaSym, gammaSym, wave, maxEdge,
                                       ringPoints, 1);
        if (evenGamma && (best.nGamma % 2 != 0))
            ++best.nGamma;
        best.total = ClampOrientCount((long long)best.nBeta * best.nGamma);
    }
    return best;
}

static MBS_MAYBE_UNUSED int OldAutoFullFinalTargetOrient(int adaptiveTarget)
{
    const double factor = ReadEnvDouble("MBS_OLDAUTOFULL_ORIENT_FACTOR",
                                        8.0, 1.0, 64.0);
    const long long target = (long long)std::ceil(
        std::max(1, adaptiveTarget) * factor);
    return ClampOrientCount(target);
}

static MBS_MAYBE_UNUSED int OldAutoFullMinFinalNphi()
{
    return ReadEnvInt("MBS_OLDAUTOFULL_MIN_NPHI", 600, 36, 2400);
}

static double AutoFullThetaZoneCutoffMultiplier(int zone)
{
    if (zone == 0)
        return ReadEnvDouble("MBS_AUTOFULL_ZONE_FORWARD_CUTOFF_MULT",
                             1.0, 1.0, 1000.0);
    if (zone == 2)
        return ReadEnvDouble("MBS_AUTOFULL_ZONE_BACKWARD_CUTOFF_MULT",
                             1.0, 1.0, 1000.0);
    return ReadEnvDouble("MBS_AUTOFULL_ZONE_MIDDLE_CUTOFF_MULT",
                         1.0, 1.0, 1000.0);
}

static double PreparedBeamImportance(const PreparedBeam &beam)
{
    if (beam.isExternal)
        return std::numeric_limits<double>::infinity();
    const double jn = beam.rawJ.Norm();
    const double importance = jn * beam.beam_area;
    return std::isfinite(importance) && importance > 0.0 ? importance : 0.0;
}

static std::vector<PreparedOrientation> BuildPreparedSliceForThetaZone(
    const std::vector<PreparedOrientation> &prepared,
    int start,
    int count,
    double weightScale,
    double extraImportanceRel)
{
    std::vector<PreparedOrientation> out;
    out.reserve(std::max(0, count));
    for (int i = 0; i < count; ++i)
    {
        PreparedOrientation po = prepared[start + i];
        po.sinZenith *= weightScale;
        if (extraImportanceRel > 0.0)
        {
            double maxImportance = 0.0;
            for (const PreparedBeam &beam : po.beams)
                if (!beam.isExternal)
                    maxImportance = std::max(maxImportance,
                                             PreparedBeamImportance(beam));
            if (maxImportance > 0.0)
            {
                std::vector<PreparedBeam> filtered;
                filtered.reserve(po.beams.size());
                const double threshold = maxImportance * extraImportanceRel;
                for (const PreparedBeam &beam : po.beams)
                {
                    if (beam.isExternal
                        || PreparedBeamImportance(beam) >= threshold)
                    {
                        filtered.push_back(beam);
                    }
                }
                po.beams.swap(filtered);
            }
        }
        out.push_back(po);
    }
    return out;
}

static long long PreparedBeamStorageBytes(const PreparedBeam &beam)
{
    long long bytes = (long long)sizeof(PreparedBeam);
    bytes += (long long)beam.absorptionPaths.capacity()
        * (long long)sizeof(double);
    if (beam.fallback)
    {
        bytes += (long long)sizeof(PreparedBeamFallback);
#ifndef _DEBUG
        bytes += (long long)beam.fallback->beam.id.getCapacity()
            * (long long)sizeof(BigInteger::Blk);
#endif
    }
    if (beam.edgeData.HasOverflow())
        bytes += (long long)sizeof(BeamEdgeData);
    return bytes;
}

static long long PreparedOrientationStorageBytes(
    const PreparedOrientation &orientation)
{
    long long bytes = (long long)sizeof(PreparedOrientation);
    bytes += (long long)orientation.beams.capacity()
        * (long long)sizeof(PreparedBeam);
    for (const PreparedBeam &beam : orientation.beams)
    {
        bytes += PreparedBeamStorageBytes(beam)
            - (long long)sizeof(PreparedBeam);
    }
    return bytes;
}

static long long PreparedStorageBytes(
    const std::vector<PreparedOrientation> &prepared,
    long long *maximumOrientationBytes)
{
    long long bytes = (long long)prepared.capacity()
        * (long long)sizeof(PreparedOrientation);
    long long maximum = 0;
    for (const PreparedOrientation &orientation : prepared)
    {
        const long long orientationBytes =
            PreparedOrientationStorageBytes(orientation);
        bytes += orientationBytes - (long long)sizeof(PreparedOrientation);
        maximum = std::max(maximum, orientationBytes);
    }
    if (maximumOrientationBytes)
        *maximumOrientationBytes = maximum;
    return bytes;
}

static long long PreparedStorageBudgetBytes()
{
    long long availableKb = ReadMeminfoKb("MemAvailable:");
    if (availableKb <= 0)
        availableKb = 2LL * 1024LL * 1024LL;

    const long long reserveKb=HostMemoryReserve::ReserveKb(ReadMeminfoKb("MemTotal:"));
    if(availableKb<=reserveKb+16LL*1024)
        throw std::runtime_error("host RAM reserve exhausted before preparing next orientation chunk; free RAM or reduce concurrent jobs and resume the fullauto checkpoint");
    const double fraction = std::max(
        0.05, std::min(0.90, EnvDouble("MBS_HOST_MEM_FRACTION", 0.45)));
    long long budgetKb = (long long)(fraction
        * (double)std::max(0LL, availableKb - reserveKb));

    const long long overrideKb = HostMemoryBudgetOverrideKb();
    if (overrideKb > 0)
    {
        const long long rssKb = ReadProcessRssKb();
        const long long remainingKb = overrideKb - rssKb;
        if (remainingKb <= 16LL * 1024LL)
        {
            std::ostringstream error;
            error << "MBS_HOST_MEM_BUDGET_MB leaves only "
                  << std::max(0LL, remainingKb / 1024LL)
                  << " MiB after the current process RSS"
                  << "\n  Fix: increase MBS_HOST_MEM_BUDGET_MB, reduce the "
                     "scattering grid, or run fewer concurrent jobs.";
            throw HostMemoryReserve::BudgetExhausted(error.str());
        }
        budgetKb = std::min(budgetKb, remainingKb);
    }

    return std::max(16LL * 1024LL * 1024LL, budgetKb * 1024LL);
}

class PreparedChunkController
{
public:
    explicit PreparedChunkController(int maximumChunk, int residentChunks = 1,const std::string& profileKey="", int pilot=16)
        : m_maximum(std::max(1, maximumChunk)), m_residentChunks(std::max(1,residentChunks)),
          m_next(std::min(pilot, m_maximum)),
          m_safeBytesPerOrientation(0),m_profileKey(profileKey)
    {
        const auto saved=PreparedMemoryProfile::Get(m_profileKey);
        if(saved.observations>=128&&saved.safeBytes>0){
            m_safeBytesPerOrientation=saved.safeBytes;
            m_next=saved.Start(m_maximum,PreparedStorageBudgetBytes()/m_residentChunks);
            if(pilot==1) m_next=std::min(m_next,std::max(1,saved.largestChunk));
            std::cerr << "Prepared memory reuse: observations=" << saved.observations
                << " safe_KiB_per_orientation=" << saved.safeBytes/1024.
                << " initial_chunk=" << m_next << " live_RAM_guard=on" << std::endl;
        }
    }

    int Next(int remaining, long long occupiedBytes = 0) const
    {
        int next = std::min(remaining, m_next);
        if (m_safeBytesPerOrientation > 0) {
            next = int(std::min<long long>(next, PacketBudget(occupiedBytes) / m_safeBytesPerOrientation));
        }
        return std::max(1, next);
    }

    long long Update(const std::vector<PreparedOrientation> &prepared,
                     const char *label, int mpiRank, bool creditOccupied = false)
    {
        if (prepared.empty())
            return 0;

        long long maximumBytes = 0;
        const long long totalBytes = PreparedStorageBytes(
            prepared, &maximumBytes);
        const long long averageBytes = std::max(
            1LL, totalBytes / (long long)prepared.size());
        const long long observedSafe = std::max(
            (maximumBytes * 5LL + 3LL) / 4LL,
            (averageBytes * 3LL + 1LL) / 2LL);
        m_safeBytesPerOrientation = std::max(
            m_safeBytesPerOrientation, observedSafe);
        // Resident-device output has no host beam allocation. Do not learn a
        // misleading zero-cost estimate from those successful GPU chunks.
        if(maximumBytes>static_cast<long long>(sizeof(PreparedOrientation))){
            PreparedMemoryProfile::Observe(m_profileKey,observedSafe,prepared.size());
            m_lastObservedSafe=observedSafe;}

        // Only count initialized beam descriptors in the packet currently held
        // by the CUDA consumer. Reserve capacity and pointed-to allocations
        // are deliberately excluded from this lower estimate.
        long long occupiedBytes = 0;
        if (creditOccupied) {
            for (const auto &orientation : prepared)
                occupiedBytes += static_cast<long long>(orientation.beams.size()) * sizeof(PreparedBeam);
        }
        const long long budgetBytes = PacketBudget(occupiedBytes);
        const long long byMemory = budgetBytes
            / std::max(1LL, m_safeBytesPerOrientation);
        int target = (int)std::max(
            1LL, std::min((long long)m_maximum, byMemory));
        target = std::min(target, std::max(1, m_next * 2));

        if (mpiRank == 0 && (target != m_next || !m_reported))
        {
            std::ostringstream log;
            log << label << " adaptive memory: measured "
                << std::fixed << std::setprecision(2)
                << (double)totalBytes / (1024.0 * 1024.0) << " MiB / "
                << prepared.size() << " orientations, conservative "
                << (double)m_safeBytesPerOrientation / 1024.0
                << " KiB/orientation, budget "
                << (double)budgetBytes / (1024.0 * 1024.0)
                << " MiB, next chunk " << target;
            if (creditOccupied) log << ", occupied_packet_MiB=" << occupiedBytes / 1048576.0;
            std::cerr << log.str() << std::endl;
        }
        m_reported = true;
        m_next = target;
        return occupiedBytes;
    }

    // Paired depth with deferred lower lists (lowerDeferred): the lower update
    // above sees empty lists and learns nothing. Count those orientations as
    // the eager copy did, with the size just learned from their upper lists,
    // which is never smaller than a lower list of the same orientations. The
    // memory profile keeps a maximum, so only its observation count changes,
    // and it changes back to the count of the eager copy.
    void ObserveDeferredLower(size_t count)
    {
        if (count && m_lastObservedSafe > 0)
            PreparedMemoryProfile::Observe(m_profileKey, m_lastObservedSafe, count);
    }

private:
    long long PacketBudget(long long occupiedBytes) const
    {
        return PreparedMemoryProfile::PacketBudget(PreparedStorageBudgetBytes(), m_residentChunks, occupiedBytes);
    }
    int m_maximum;
    int m_residentChunks;
    int m_next;
    long long m_safeBytesPerOrientation;
    std::string m_profileKey;
    bool m_reported = false;
    long long m_lastObservedSafe = 0;
};

struct AutoFullThetaWorkKey
{
    int nPhi;
    int nOrient;
    int zone;
    double beamCutoff;
    bool directFullPhi;

    bool operator<(const AutoFullThetaWorkKey &other) const
    {
        if (nOrient != other.nOrient)
            return nOrient < other.nOrient;
        if (zone != other.zone)
            return zone < other.zone;
        if (beamCutoff != other.beamCutoff)
            return beamCutoff < other.beamCutoff;
        if (directFullPhi != other.directFullPhi)
            return directFullPhi < other.directFullPhi;
        return nPhi < other.nPhi;
    }
};

struct MuellerRowAverage
{
    double v[16];
};

static MBS_MAYBE_UNUSED std::vector<MuellerRowAverage> AverageMuellerRows(const Arr2D &arr,
                                                         int nAz,
                                                         int nZen)
{
    std::vector<MuellerRowAverage> rows(nZen + 1);
    for (int t = 0; t <= nZen; ++t)
    {
        for (int k = 0; k < 16; ++k)
            rows[t].v[k] = 0.0;
        for (int p = 0; p < nAz; ++p)
        {
            matrix m = arr(p, t);
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    rows[t].v[i * 4 + j] += m[i][j];
        }
        double inv = nAz > 0 ? 1.0 / nAz : 1.0;
        for (int k = 0; k < 16; ++k)
            rows[t].v[k] *= inv;
    }
    return rows;
}

static MBS_MAYBE_UNUSED double MuellerRowRelativeError(const MuellerRowAverage &current,
                                      const MuellerRowAverage &previous)
{
    double maxErr = 0.0;
    double c11 = current.v[0];
    double p11 = previous.v[0];
    double m11Den = std::max(std::max(std::fabs(c11), std::fabs(p11)), 1e-30);
    maxErr = std::max(maxErr, std::fabs(c11 - p11) / m11Den);

    if (std::fabs(c11) < 1e-30 || std::fabs(p11) < 1e-30)
        return maxErr;

    for (int k = 1; k < 16; ++k)
    {
        double cn = current.v[k] / c11;
        double pn = previous.v[k] / p11;
        double den = std::max(1.0, std::max(std::fabs(cn), std::fabs(pn)));
        double err = std::fabs(cn - pn) / den;
        if (std::isfinite(err))
            maxErr = std::max(maxErr, err);
    }
    return maxErr;
}

static double MuellerRowRelativeErrorValues(const double *current,
                                            const double *previous,
                                            int *worstElement)
{
    double maxErr = 0.0;
    int worst = 0;
    double c11 = current[0];
    double p11 = previous[0];
    double m11Den = std::max(std::max(std::fabs(c11), std::fabs(p11)), 1e-30);
    maxErr = std::fabs(c11 - p11) / m11Den;

    if (std::fabs(c11) >= 1e-30 && std::fabs(p11) >= 1e-30)
    {
        for (int k = 1; k < 16; ++k)
        {
            double cn = current[k] / c11;
            double pn = previous[k] / p11;
            double den = std::max(1.0, std::max(std::fabs(cn), std::fabs(pn)));
            double err = std::fabs(cn - pn) / den;
            if (std::isfinite(err) && err > maxErr)
            {
                maxErr = err;
                worst = k;
            }
        }
    }

    if (worstElement)
        *worstElement = worst;
    return maxErr;
}

static double OwenMeanScalarRelativeError(const std::vector<double> &samples)
{
    const int n = (int)samples.size();
    if (n < 2)
        return 0.0;

    double sum = 0.0;
    for (double value : samples)
        sum += value;
    const double mean = sum / n;

    double sq = 0.0;
    for (double value : samples)
    {
        const double loo = (sum - value) / (n - 1);
        const double den = std::max(std::max(std::fabs(mean), std::fabs(loo)),
                                    1e-30);
        const double err = std::fabs(mean - loo) / den;
        if (std::isfinite(err))
            sq += err * err;
    }

    return std::sqrt(sq / n) / std::sqrt((double)n);
}

static MBS_MAYBE_UNUSED double OwenMeanMuellerControlError(
    const std::vector<std::vector<double>> &seedCtrl,
    int ctrlRows,
    std::vector<double> *rowErrors,
    std::vector<int> *rowElements,
    int *worstRow,
    int *worstElement)
{
    const int seedCount = (int)seedCtrl.size();
    const int ctrlValues = ctrlRows * 16;
    if (seedCount < 2 || ctrlRows <= 0)
        return 0.0;

    std::vector<double> sum(ctrlValues, 0.0);
    for (const std::vector<double> &ctrl : seedCtrl)
    {
        if ((int)ctrl.size() < ctrlValues)
        {
            if (rowErrors)
                rowErrors->assign(ctrlRows,
                                  std::numeric_limits<double>::infinity());
            if (rowElements)
                rowElements->assign(ctrlRows, 0);
            if (worstRow)
                *worstRow = 0;
            if (worstElement)
                *worstElement = 0;
            return std::numeric_limits<double>::infinity();
        }
        for (int i = 0; i < ctrlValues; ++i)
            sum[i] += ctrl[i];
    }

    std::vector<double> mean(ctrlValues, 0.0);
    for (int i = 0; i < ctrlValues; ++i)
        mean[i] = sum[i] / seedCount;

    double maxEstimate = 0.0;
    int maxRow = 0;
    int maxElement = 0;
    if (rowErrors)
        rowErrors->assign(ctrlRows, 0.0);
    if (rowElements)
        rowElements->assign(ctrlRows, 0);

    for (int row = 0; row < ctrlRows; ++row)
    {
        double rowSq = 0.0;
        double rowWorstSeedErr = 0.0;
        int rowWorstElement = 0;
        const int base = row * 16;

        for (int s = 0; s < seedCount; ++s)
        {
            double loo[16];
            for (int e = 0; e < 16; ++e)
                loo[e] = (sum[base + e] - seedCtrl[s][base + e])
                    / (seedCount - 1);

            int element = 0;
            const double err = MuellerRowRelativeErrorValues(
                &mean[base], loo, &element);
            if (std::isfinite(err))
            {
                rowSq += err * err;
                if (err > rowWorstSeedErr)
                {
                    rowWorstSeedErr = err;
                    rowWorstElement = element;
                }
            }
        }

        const double estimate =
            std::sqrt(rowSq / seedCount) / std::sqrt((double)seedCount);
        if (rowErrors)
            (*rowErrors)[row] = estimate;
        if (rowElements)
            (*rowElements)[row] = rowWorstElement;
        if (std::isfinite(estimate) && estimate > maxEstimate)
        {
            maxEstimate = estimate;
            maxRow = row;
            maxElement = rowWorstElement;
        }
    }

    if (worstRow)
        *worstRow = maxRow;
    if (worstElement)
        *worstElement = maxElement;
    return maxEstimate;
}

static double OwenMeanMuellerSelectedRowsError(
    const std::vector<std::vector<double>> &seedCtrl,
    int ctrlRows,
    const std::vector<int> &activeRows,
    std::vector<double> *rowErrors,
    std::vector<int> *rowElements,
    int *worstRow,
    int *worstElement)
{
    const int seedCount = (int)seedCtrl.size();
    const int ctrlValues = ctrlRows * 16;
    if (seedCount < 2 || ctrlRows <= 0 || activeRows.empty())
        return 0.0;

    std::vector<double> sum(ctrlValues, 0.0);
    for (const std::vector<double> &ctrl : seedCtrl)
    {
        if ((int)ctrl.size() < ctrlValues)
        {
            if (rowErrors)
                rowErrors->assign(ctrlRows,
                                  std::numeric_limits<double>::infinity());
            if (rowElements)
                rowElements->assign(ctrlRows, 0);
            if (worstRow)
                *worstRow = activeRows.front();
            if (worstElement)
                *worstElement = 0;
            return std::numeric_limits<double>::infinity();
        }
        for (int i = 0; i < ctrlValues; ++i)
            sum[i] += ctrl[i];
    }

    std::vector<double> mean(ctrlValues, 0.0);
    for (int i = 0; i < ctrlValues; ++i)
        mean[i] = sum[i] / seedCount;

    if (rowErrors)
        rowErrors->assign(ctrlRows, 0.0);
    if (rowElements)
        rowElements->assign(ctrlRows, 0);

    double maxEstimate = 0.0;
    int maxRow = activeRows.front();
    int maxElement = 0;
    for (int row : activeRows)
    {
        if (row < 0 || row >= ctrlRows)
            continue;
        double rowSq = 0.0;
        double rowWorstSeedErr = 0.0;
        int rowWorstElement = 0;
        const int base = row * 16;
        for (int s = 0; s < seedCount; ++s)
        {
            double loo[16];
            for (int e = 0; e < 16; ++e)
                loo[e] = (sum[base + e] - seedCtrl[s][base + e])
                    / (seedCount - 1);

            int element = 0;
            const double err = MuellerRowRelativeErrorValues(
                &mean[base], loo, &element);
            if (std::isfinite(err))
            {
                rowSq += err * err;
                if (err > rowWorstSeedErr)
                {
                    rowWorstSeedErr = err;
                    rowWorstElement = element;
                }
            }
        }

        const double estimate =
            std::sqrt(rowSq / seedCount) / std::sqrt((double)seedCount);
        if (rowErrors)
            (*rowErrors)[row] = estimate;
        if (rowElements)
            (*rowElements)[row] = rowWorstElement;
        if (std::isfinite(estimate) && estimate > maxEstimate)
        {
            maxEstimate = estimate;
            maxRow = row;
            maxElement = rowWorstElement;
        }
    }

    if (worstRow)
        *worstRow = maxRow;
    if (worstElement)
        *worstElement = maxElement;
    return maxEstimate;
}

static MBS_MAYBE_UNUSED double OwenMeanMuellerControlError(
    const std::vector<std::vector<double>> &seedCtrl,
    int ctrlRows,
    int *worstRow,
    int *worstElement)
{
    return OwenMeanMuellerControlError(seedCtrl, ctrlRows, nullptr, nullptr,
                                      worstRow, worstElement);
}

static std::string MuellerElementName(int element)
{
    element = std::max(0, std::min(15, element));
    std::ostringstream ss;
    ss << 'M' << (element / 4 + 1) << (element % 4 + 1);
    return ss.str();
}

static int AutoFullPilotOrientations(double eps)
{
    int fallback = 128;
    if (eps > 0.0 && eps <= 0.0025)
        fallback = 512;
    else if (eps > 0.0 && eps <= 0.01)
        fallback = 256;
    return ReadEnvInt("MBS_AUTOFULL_PILOT_ORIENT", fallback, 32, 4096);
}

static MBS_MAYBE_UNUSED int AutoFullMaxNphi(int initialNphi)
{
    int fallback = std::max(600, RoundUpToMultiple(initialNphi, 6));
    return ReadEnvInt("MBS_AUTOFULL_MAX_NPHI", fallback, 36, 2400);
}

static MBS_MAYBE_UNUSED std::vector<int> AutoFullPhiCandidates(int maxNphi)
{
    std::vector<int> candidates;
    const char *env = std::getenv("MBS_AUTOFULL_PHI_CANDIDATES");
    if (env && *env)
    {
        std::string text(env);
        for (char &ch : text)
            if (ch == ',' || ch == ';' || ch == ':')
                ch = ' ';
        std::stringstream ss(text);
        int value = 0;
        while (ss >> value)
        {
            if (value >= 2)
                candidates.push_back(value);
        }
    }
    if (candidates.empty())
        candidates = {36, 48, 60, 72, 90, 108, 132, 156, 180,
                      216, 252, 300, 360, 420, 480, 540, 600};

    candidates.push_back(maxNphi);
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()),
                     candidates.end());
    while (!candidates.empty() && candidates.back() > maxNphi)
        candidates.pop_back();
    if (candidates.empty() || candidates.front() != 36)
        candidates.insert(candidates.begin(), 36);
    return candidates;
}

static MBS_MAYBE_UNUSED double AutoFullBoundedQualityEps(double eps)
{
    double value = eps > 0.0 ? eps : 0.01;
    return std::max(1e-4, std::min(value, 0.01));
}

static MBS_MAYBE_UNUSED double AutoFullPhiSafetyFactor()
{
    return ReadEnvDouble("MBS_AUTOFULL_PHI_SAFETY", 0.85, 0.1, 1.0);
}

static MBS_MAYBE_UNUSED bool AutoFullFullPhiValidationEnabled(double eps)
{
    const bool defaultEnabled = eps > 0.0 && eps <= 0.01;
    const char *env = std::getenv("MBS_AUTOFULL_FULL_PHI_VALIDATE");
    if (!env || !*env)
        return defaultEnabled;
    return !(env[0] == '0' && env[1] == '\0');
}

static MBS_MAYBE_UNUSED bool AutoFullStrictFullPhiFinalEnabled(double eps)
{
    const bool defaultEnabled = eps > 0.0 && eps <= 0.01;
    const char *env = std::getenv("MBS_AUTOFULL_STRICT_FULL_PHI");
    if (!env || !*env)
        return defaultEnabled;
    return !(env[0] == '0' && env[1] == '\0');
}

static MBS_MAYBE_UNUSED int AutoFullStrictMinFinalOrient(double eps)
{
    (void)eps;
    return ReadEnvInt("MBS_AUTOFULL_MIN_FINAL_ORIENT", 0, 0, 1048576);
}

static MBS_MAYBE_UNUSED int AutoFullOldautoActualOrient(const AutoFullOldautoOrientEstimate &est)
{
    return ClampOrientCount((long long)(est.nBeta + 1) * est.nGamma);
}

static MBS_MAYBE_UNUSED bool AutoFullBeamCutoffAutoEnabled()
{
    const char *env = std::getenv("MBS_AUTOFULL_BEAM_CUTOFF_AUTO");
    if (!env || !*env)
        return false;
    return !(env[0] == '0' && env[1] == '\0');
}

static MBS_MAYBE_UNUSED double AutoFullBeamCutoffSafetyFactor(int zone)
{
    if (zone == 0)
        return ReadEnvDouble("MBS_AUTOFULL_BEAM_CUTOFF_FORWARD_SAFETY",
                             0.50, 0.0, 1.0);
    if (zone == 2)
        return ReadEnvDouble("MBS_AUTOFULL_BEAM_CUTOFF_BACKWARD_SAFETY",
                             0.20, 0.0, 1.0);
    return ReadEnvDouble("MBS_AUTOFULL_BEAM_CUTOFF_MIDDLE_SAFETY",
                         0.35, 0.0, 1.0);
}

static MBS_MAYBE_UNUSED std::vector<double> AutoFullBeamCutoffCandidates(double baseCutoff)
{
    std::vector<double> candidates;
    const char *env = std::getenv("MBS_AUTOFULL_BEAM_CUTOFF_CANDIDATES");
    if (env && *env)
    {
        std::string text(env);
        for (char &ch : text)
            if (ch == ',' || ch == ';' || ch == ':')
                ch = ' ';
        std::stringstream ss(text);
        double value = 0.0;
        while (ss >> value)
        {
            if (value > 0.0 && std::isfinite(value))
                candidates.push_back(value);
        }
    }
    else if (baseCutoff > 0.0)
    {
        const double multipliers[] = {2.0, 4.0, 8.0, 16.0, 32.0};
        for (double mult : multipliers)
            candidates.push_back(baseCutoff * mult);
    }

    candidates.erase(
        std::remove_if(candidates.begin(), candidates.end(),
                       [baseCutoff](double value)
                       {
                           return !(value > baseCutoff * (1.0 + 1e-12))
                               || value > 0.25;
                       }),
        candidates.end());
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()),
                     candidates.end());
    return candidates;
}

static bool EnvFlagEnabled(const char *name, bool defaultValue)
{
    const char *value = std::getenv(name);
    if (!value || !*value)
        return defaultValue;
    return !(value[0] == '0' && value[1] == '\0');
}

static int FftPhiFactorOverrideValue()
{
    const char *value = std::getenv("MBS_FFT_PHI_FACTOR");
    if (!value || !*value)
        return 0;
    if ((value[0] == 'a' || value[0] == 'A')
        && (value[1] == 'u' || value[1] == 'U')
        && (value[2] == 't' || value[2] == 'T')
        && (value[3] == 'o' || value[3] == 'O')
        && value[4] == '\0')
        return 0;
    char *end = nullptr;
    long parsed = std::strtol(value, &end, 10);
    if (!end || *end != '\0' || parsed < 1 || parsed > 64)
        return 0;
    return (int)parsed;
}

static int AutoFullFinalAveragePhi(int nPhi, double eps)
{
    int factor = FftPhiFactorOverrideValue();
    if (factor <= 0)
        factor = HandlerPO::SelectAutoFftPhiFactor(nPhi, eps);
    if (factor <= 1 || nPhi < 32)
        return nPhi;

    int nLow = nPhi / factor;
    if (nLow < 16)
        nLow = std::min(nPhi, 16);
    if (nLow >= nPhi)
        return nPhi;
    return nLow;
}

static bool AutoFullLowPhiAverageEnabled(const HandlerPO *handler, double eps)
{
    return handler
        && handler->IsGpuEnabled()
        && handler->IsFftEnabled()
        && eps > 0.0
        && EnvFlagEnabled("MBS_AUTOFULL_FINAL_LOWPHI_AVG", false);
}

static bool AutoFullDirectFullPhiEnabled(const HandlerPO *handler)
{
    return handler
        && handler->IsGpuEnabled()
        && handler->IsFftEnabled()
        && EnvFlagEnabled("MBS_AUTOFULL_DIRECT_FULL_NPHI", true);
}

static int AutoFullVariableCalcPhi(int nPhi, double eps, int minDirectPhi,
                                   bool canUseFftAverage,
                                   bool directFullPhi)
{
    if (directFullPhi)
        return nPhi;
    if (!canUseFftAverage)
        return nPhi;
    return std::max(AutoFullFinalAveragePhi(nPhi, eps), minDirectPhi);
}

static int AutoFullLowPhiDirectFloor(int outputNphi, double eps)
{
    return std::max(2, AutoFullFinalAveragePhi(outputNphi, eps));
}

static std::vector<int> BuildThetaControlIndices(const ScatteringRange &sphere,
                                                 double eps)
{
    std::vector<int> indices;
    auto addIndex = [&](int idx)
    {
        idx = std::max(0, std::min(idx, sphere.nZenith));
        indices.push_back(idx);
    };

    const int nTheta = sphere.nZenith + 1;
    int fallbackAllRowsMax = 64;
    if (eps > 0.0 && eps <= 0.01)
        fallbackAllRowsMax = 1024;
    if (eps > 0.0 && eps <= 0.005)
        fallbackAllRowsMax = std::max(fallbackAllRowsMax, 256);
    const int allRowsMax = ReadEnvInt("MBS_AUTOFULL_ORIENT_CONTROL_ALL_MAX",
                                      fallbackAllRowsMax, 0, 1000000);
    if (EnvFlagEnabled("MBS_AUTOFULL_ORIENT_CONTROL_ALL", false)
        || nTheta <= allRowsMax)
    {
        for (int j = 0; j <= sphere.nZenith; ++j)
            addIndex(j);
        return indices;
    }

    // Controls are selected from the actual grid, not from hard-coded halo
    // angles belonging to one particle family.
    addIndex(0);
    addIndex(sphere.nZenith);
    if (sphere.nZenith >= 1)
    {
        addIndex(1);
        addIndex(sphere.nZenith - 1);
    }

    int fallbackEven = 9;
    if (sphere.nZenith + 1 >= 512)
        fallbackEven = 65;
    else if (sphere.nZenith + 1 >= 128)
        fallbackEven = 33;
    else if (sphere.nZenith + 1 >= 64)
        fallbackEven = 17;
    if (eps > 0.0 && eps <= 0.005)
        fallbackEven = std::max(fallbackEven, 129);
    int nEven = std::min(ReadEnvInt("MBS_AUTOFULL_ORIENT_CONTROL_ROWS",
                                    fallbackEven, 9, 1025),
                         sphere.nZenith + 1);
    for (int k = 0; k < nEven; ++k)
    {
        int idx = nEven > 1
            ? (int)std::lround((double)k * sphere.nZenith / (nEven - 1))
            : 0;
        addIndex(idx);
    }

    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
    return indices;
}

static std::vector<int> BuildBackscatterConeControlRows(
    const ScatteringRange &sphere,
    const std::vector<int> &ctrlIdx)
{
    std::vector<int> rows;
    if (!AutoFullBackscatterConeControlEnabled())
        return rows;
    const double minDeg = AutoFullBackscatterConeMinDeg();
    for (int row = 0; row < (int)ctrlIdx.size(); ++row)
    {
        int idx = std::max(0, std::min(ctrlIdx[row], sphere.nZenith));
        if (RadToDeg(sphere.GetZenith(idx)) >= minDeg)
            rows.push_back(row);
    }
    if ((int)rows.size() < 2)
        rows.clear();
    return rows;
}

static std::vector<double> AggregateControlRows(
    const std::vector<double> &values,
    const std::vector<int> &rows)
{
    std::vector<double> out(16, 0.0);
    if (rows.empty())
        return out;
    for (int row : rows)
    {
        const int base = row * 16;
        if (base < 0 || base + 15 >= (int)values.size())
            continue;
        for (int e = 0; e < 16; ++e)
            out[e] += values[base + e];
    }
    const double inv = 1.0 / (double)rows.size();
    for (double &value : out)
        value *= inv;
    return out;
}

static std::vector<std::vector<double>> AggregateSeedControlRows(
    const std::vector<std::vector<double>> &seedCtrl,
    const std::vector<int> &rows)
{
    std::vector<std::vector<double>> out;
    out.reserve(seedCtrl.size());
    for (const std::vector<double> &ctrl : seedCtrl)
        out.push_back(AggregateControlRows(ctrl, rows));
    return out;
}

static unsigned long long NextGpuPackCacheToken()
{
    static std::atomic<unsigned long long> token(1);
    return token.fetch_add(1,std::memory_order_relaxed);
}

static matrix AzimuthAverageOutputMatrix(const Arr2D &src,
                                         const ScatteringRange &sphere,
                                         int nAz,
                                         int localRow)
{
    matrix sum(4, 4);
    sum.Fill(0.0);
    matrix Lp(4, 4);
    Lp.Fill(0.0);
    for (int i = 0; i < 4; ++i)
        Lp[i][i] = 1.0;

    const double theta = sphere.GetZenith(localRow);
    const bool isForwardPole = PoleMueller::IsForward(theta);
    const bool isBackwardPole = PoleMueller::IsBackward(theta);

    for (int p = 0; p < nAz; ++p)
    {
        const double radAz = -p * sphere.azinuthStep;
        matrix m = src(p, localRow);
        Lp[1][1] = cos(2 * radAz);
        Lp[1][2] = sin(2 * radAz);
        Lp[2][1] = -Lp[1][2];
        Lp[2][2] = Lp[1][1];

        if (isForwardPole || isBackwardPole)
            sum += m;
        else
            sum += m * Lp;
    }
    sum /= nAz;
    if (isBackwardPole)
        PoleMueller::ApplyBackward(sum);
    else if (isForwardPole)
        PoleMueller::ApplyForward(sum);
    return sum;
}

struct PreparedProbeResult
{
    std::vector<MuellerRowAverage> rows;
    double scatteringIntegral = 0.0;
    bool usedGpu = false;
};

static PreparedProbeResult EvaluatePreparedProbe(
    HandlerPO *handler,
    const std::vector<PreparedOrientation> &prepared,
    ScatteringRange sphere,
    const Light &incidentLight,
    bool mirrorGamma)
{
    PreparedProbeResult result;
    if (!handler || prepared.empty() || sphere.nAzimuth < 1
        || sphere.nZenith < 0)
        return result;

    sphere.ComputeSphereDirections(incidentLight);
    const ScatteringRange savedSphere = handler->m_sphere;
    handler->SetScatteringSphere(sphere);

    const int nAz = sphere.nAzimuth;
    const int nZen = sphere.nZenith;
    Arr2D localM(nAz + 1, nZen + 1, 4, 4);
    localM.ClearArr();
    Arr2D localMNoShadow(nAz + 1, nZen + 1, 4, 4);
    localMNoShadow.ClearArr();

    bool usedGpu = false;
    if (handler->IsGpuEnabled())
    {
        usedGpu = true;
        for (int start = 0; start < (int)prepared.size(); )
        {
            const int batch = handler->SelectGpuOrientationBatchSize(
                prepared, start, (int)prepared.size() - start);
            const int end = std::min(start + std::max(1, batch),
                                     (int)prepared.size());
            if (!handler->HandleOrientationsToLocalGpu(
                    prepared, start, end - start, localM, localMNoShadow))
            {
                usedGpu = false;
                localM.ClearArr();
                localMNoShadow.ClearArr();
                break;
            }
            start = end;
        }
    }

    if (!usedGpu)
    {
#ifdef _OPENMP
        #pragma omp parallel
#endif
        {
            Arr2D threadM(nAz + 1, nZen + 1, 4, 4);
            threadM.ClearArr();
            Arr2D threadMNoShadow(nAz + 1, nZen + 1, 4, 4);
            threadMNoShadow.ClearArr();
            std::vector<Arr2DC> localJ;
            std::vector<Arr2DC> localJNoShadow;
            if (handler->isCoh)
            {
                Arr2DC tmp(nAz + 1, nZen + 1, 2, 2);
                tmp.ClearArr();
                localJ.push_back(tmp);
                Arr2DC tmpNoShadow(nAz + 1, nZen + 1, 2, 2);
                tmpNoShadow.ClearArr();
                localJNoShadow.push_back(tmpNoShadow);
            }

#ifdef _OPENMP
            #pragma omp for schedule(dynamic, 1)
#endif
            for (int i = 0; i < (int)prepared.size(); ++i)
            {
                if (!prepared[i].beams.empty())
                    handler->HandleBeamsToLocal(
                        prepared[i], threadM, localJ,
                        handler->isCoh ? &localJNoShadow : nullptr);
                if (handler->isCoh && !localJ.empty())
                {
                    const double weight = prepared[i].sinZenith;
                    HandlerPO::AddToMuellerLocal(localJ, weight, threadM,
                                                 nAz, nZen);
                    HandlerPO::AddToMuellerLocal(localJNoShadow, weight,
                                                 threadMNoShadow, nAz, nZen);
                    localJ[0].ClearArr();
                    localJNoShadow[0].ClearArr();
                }
            }

#ifdef _OPENMP
            #pragma omp critical
#endif
            {
                for (int p = 0; p < nAz; ++p)
                    for (int t = 0; t <= nZen; ++t)
                    {
                        localM.insert(p, t, threadM(p, t));
                        localMNoShadow.insert(p, t,
                                              threadMNoShadow(p, t));
                    }
            }
        }
    }

    if (mirrorGamma)
        ApplyMirrorGammaMueller(localM, nAz, nZen);

    result.rows.resize(nZen + 1);
    for (int t = 0; t <= nZen; ++t)
    {
        const matrix averaged = AzimuthAverageOutputMatrix(
            localM, sphere, nAz, t);
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                result.rows[t].v[r * 4 + c] = averaged[r][c];
        result.scatteringIntegral += averaged[0][0]
            * sphere.Compute2PiDcos(t);
    }
    result.usedGpu = usedGpu;

    handler->SetScatteringSphere(savedSphere);
    return result;
}

static double ProbeRowsRelativeError(
    const std::vector<MuellerRowAverage> &current,
    const std::vector<MuellerRowAverage> &previous,
    const ScatteringRange &sphere,
    double currentIntegral,
    double previousIntegral,
    double *worstThetaDeg,
    int *worstElement)
{
    double maxError = 0.0;
    int maxRow = 0;
    int maxElement = 0;
    const int rows = std::min((int)current.size(), (int)previous.size());
    for (int row = 0; row < rows; ++row)
    {
        int element = 0;
        const double error = MuellerRowRelativeErrorValues(
            current[row].v, previous[row].v, &element);
        if (std::isfinite(error) && error > maxError)
        {
            maxError = error;
            maxRow = row;
            maxElement = element;
        }
    }

    const double integralDen = std::max(
        std::max(std::fabs(currentIntegral), std::fabs(previousIntegral)),
        1e-30);
    const double integralError = std::fabs(currentIntegral - previousIntegral)
        / integralDen;
    if (std::isfinite(integralError) && integralError > maxError)
    {
        maxError = integralError;
        maxElement = 16; // Integrated M11 / Qsca criterion.
    }

    if (worstThetaDeg)
        *worstThetaDeg = rows > 0
            ? RadToDeg(sphere.GetZenith(std::min(maxRow, rows - 1))) : 0.0;
    if (worstElement)
        *worstElement = maxElement;
    return maxError;
}

static double AdaptiveThetaIntegral(
    const std::map<double, MuellerRowAverage> &values)
{
    if (values.size() < 2)
        return 0.0;
    ScatteringRange sphere(values.begin()->first,
                           values.rbegin()->first, 1,
                           (int)values.size() - 1);
    sphere.isNonUniform = true;
    sphere.thetaValues.reserve(values.size());
    for (const auto &entry : values)
        sphere.thetaValues.push_back(entry.first);
    sphere.nZenith = (int)sphere.thetaValues.size() - 1;
    sphere.zenithStart = sphere.thetaValues.front();
    sphere.zenithEnd = sphere.thetaValues.back();

    double integral = 0.0;
    int row = 0;
    for (const auto &entry : values)
    {
        integral += entry.second.v[0] * sphere.Compute2PiDcos(row);
        ++row;
    }
    return integral;
}

static double MuellerMatrixRelativeError(const matrix &current,
                                         const matrix &previous,
                                         int *worstElement)
{
    double currentValues[16];
    double previousValues[16];
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
        {
            currentValues[r * 4 + c] = current[r][c];
            previousValues[r * 4 + c] = previous[r][c];
        }
    return MuellerRowRelativeErrorValues(currentValues, previousValues,
                                         worstElement);
}

static double WriteOwenSpreadByThetaFile(
    const std::string &fileName,
    const ScatteringRange &sphere,
    const std::vector<std::vector<matrix>> &seedRows)
{
    if (seedRows.size() < 2)
        return 0.0;

    std::ofstream out(fileName.c_str(), std::ios::out);
    out << std::setprecision(17);
    out << "# theta_deg m11_pair_spread_pct max_mueller_pair_spread_pct"
        << " pair_worst_element m11_mean_error_est_pct"
        << " max_mueller_mean_error_est_pct mean_worst_element\n";

    double globalMueller = 0.0;
    double globalM11 = 0.0;
    int globalTheta = 0;
    int globalElement = 0;
    double globalMeanMueller = 0.0;
    double globalMeanM11 = 0.0;
    int globalMeanTheta = 0;
    int globalMeanElement = 0;
    std::vector<int> backConeRows;
    std::vector<char> isBackConeRow(sphere.nZenith + 1, 0);
    if (AutoFullBackscatterConeControlEnabled())
    {
        const double minDeg = AutoFullBackscatterConeMinDeg();
        for (int t = 0; t <= sphere.nZenith; ++t)
        {
            if (RadToDeg(sphere.GetZenith(t)) >= minDeg)
            {
                backConeRows.push_back(t);
                isBackConeRow[t] = 1;
            }
        }
        if ((int)backConeRows.size() < 2)
        {
            backConeRows.clear();
            std::fill(isBackConeRow.begin(), isBackConeRow.end(), 0);
        }
    }

    for (int t = 0; t <= sphere.nZenith; ++t)
    {
        double rowM11 = 0.0;
        double rowMueller = 0.0;
        int rowElement = 0;
        double rowMeanM11 = 0.0;
        double rowMeanMueller = 0.0;
        int rowMeanElement = 0;

        for (size_t a = 0; a < seedRows.size(); ++a)
            for (size_t b = a + 1; b < seedRows.size(); ++b)
            {
                const matrix &ma = seedRows[a][t];
                const matrix &mb = seedRows[b][t];
                const double den = std::max(std::max(std::fabs(ma[0][0]),
                                                     std::fabs(mb[0][0])),
                                            1e-30);
                const double m11 = std::fabs(ma[0][0] - mb[0][0]) / den;
                rowM11 = std::max(rowM11, m11);

                int element = 0;
                const double mueller =
                    MuellerMatrixRelativeError(ma, mb, &element);
                if (std::isfinite(mueller) && mueller > rowMueller)
                {
                    rowMueller = mueller;
                    rowElement = element;
                }
            }

        if (seedRows.size() >= 3)
        {
            const int seedCount = (int)seedRows.size();
            double sum[16] = {0.0};
            double mean[16] = {0.0};
            for (size_t s = 0; s < seedRows.size(); ++s)
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        sum[r * 4 + c] += seedRows[s][t][r][c];
            for (int e = 0; e < 16; ++e)
                mean[e] = sum[e] / seedCount;

            double m11Sq = 0.0;
            double muellerSq = 0.0;
            double rowWorstSeedErr = 0.0;
            for (size_t s = 0; s < seedRows.size(); ++s)
            {
                double loo[16];
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                    {
                        const int e = r * 4 + c;
                        loo[e] = (sum[e] - seedRows[s][t][r][c])
                            / (seedCount - 1);
                    }

                const double denM11 = std::max(std::max(std::fabs(mean[0]),
                                                        std::fabs(loo[0])),
                                               1e-30);
                const double m11Err = std::fabs(mean[0] - loo[0]) / denM11;
                if (std::isfinite(m11Err))
                    m11Sq += m11Err * m11Err;

                int element = 0;
                const double muellerErr =
                    MuellerRowRelativeErrorValues(mean, loo, &element);
                if (std::isfinite(muellerErr))
                {
                    muellerSq += muellerErr * muellerErr;
                    if (muellerErr > rowWorstSeedErr)
                    {
                        rowWorstSeedErr = muellerErr;
                        rowMeanElement = element;
                    }
                }
            }

            rowMeanM11 = std::sqrt(m11Sq / seedCount)
                / std::sqrt((double)seedCount);
            rowMeanMueller = std::sqrt(muellerSq / seedCount)
                / std::sqrt((double)seedCount);
        }

        const bool exactRowControlsGlobal =
            t >= (int)isBackConeRow.size() || !isBackConeRow[t];
        if (exactRowControlsGlobal && rowMueller > globalMueller)
        {
            globalMueller = rowMueller;
            globalM11 = rowM11;
            globalTheta = t;
            globalElement = rowElement;
        }
        if (exactRowControlsGlobal && rowMeanMueller > globalMeanMueller)
        {
            globalMeanMueller = rowMeanMueller;
            globalMeanM11 = rowMeanM11;
            globalMeanTheta = t;
            globalMeanElement = rowMeanElement;
        }

        out << RadToDeg(sphere.GetZenith(t)) << ' '
            << rowM11 * 100.0 << ' '
            << rowMueller * 100.0 << ' '
            << MuellerElementName(rowElement) << ' '
            << rowMeanM11 * 100.0 << ' '
            << rowMeanMueller * 100.0 << ' '
            << MuellerElementName(rowMeanElement) << '\n';
    }

    if (!backConeRows.empty())
    {
        std::vector<matrix> coneSeed;
        coneSeed.reserve(seedRows.size());
        for (size_t s = 0; s < seedRows.size(); ++s)
            coneSeed.push_back(matrix(4, 4));
        for (matrix &m : coneSeed)
            m.Fill(0.0);
        for (size_t s = 0; s < seedRows.size(); ++s)
        {
            for (int t : backConeRows)
                coneSeed[s] += seedRows[s][t];
            coneSeed[s] *= (1.0 / (double)backConeRows.size());
        }

        double coneM11 = 0.0;
        double coneMueller = 0.0;
        int coneElement = 0;
        for (size_t a = 0; a < coneSeed.size(); ++a)
            for (size_t b = a + 1; b < coneSeed.size(); ++b)
            {
                const matrix &ma = coneSeed[a];
                const matrix &mb = coneSeed[b];
                const double den = std::max(std::max(std::fabs(ma[0][0]),
                                                     std::fabs(mb[0][0])),
                                            1e-30);
                coneM11 = std::max(coneM11,
                    std::fabs(ma[0][0] - mb[0][0]) / den);
                int element = 0;
                const double err = MuellerMatrixRelativeError(ma, mb,
                                                              &element);
                if (std::isfinite(err) && err > coneMueller)
                {
                    coneMueller = err;
                    coneElement = element;
                }
            }

        double coneMeanM11 = 0.0;
        double coneMeanMueller = 0.0;
        int coneMeanElement = 0;
        if (coneSeed.size() >= 3)
        {
            const int seedCount = (int)coneSeed.size();
            double sum[16] = {0.0};
            double mean[16] = {0.0};
            for (const matrix &m : coneSeed)
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        sum[r * 4 + c] += m[r][c];
            for (int e = 0; e < 16; ++e)
                mean[e] = sum[e] / seedCount;

            double m11Sq = 0.0;
            double muellerSq = 0.0;
            double worstSeedErr = 0.0;
            for (const matrix &m : coneSeed)
            {
                double loo[16];
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                    {
                        const int e = r * 4 + c;
                        loo[e] = (sum[e] - m[r][c]) / (seedCount - 1);
                    }
                const double denM11 = std::max(std::max(std::fabs(mean[0]),
                                                        std::fabs(loo[0])),
                                               1e-30);
                const double m11Err = std::fabs(mean[0] - loo[0]) / denM11;
                if (std::isfinite(m11Err))
                    m11Sq += m11Err * m11Err;

                int element = 0;
                const double muellerErr =
                    MuellerRowRelativeErrorValues(mean, loo, &element);
                if (std::isfinite(muellerErr))
                {
                    muellerSq += muellerErr * muellerErr;
                    if (muellerErr > worstSeedErr)
                    {
                        worstSeedErr = muellerErr;
                        coneMeanElement = element;
                    }
                }
            }
            coneMeanM11 = std::sqrt(m11Sq / seedCount)
                / std::sqrt((double)seedCount);
            coneMeanMueller = std::sqrt(muellerSq / seedCount)
                / std::sqrt((double)seedCount);
        }

        if (coneMueller > globalMueller)
        {
            globalMueller = coneMueller;
            globalM11 = coneM11;
            globalTheta = backConeRows.back();
            globalElement = coneElement;
        }
        if (coneMeanMueller > globalMeanMueller)
        {
            globalMeanMueller = coneMeanMueller;
            globalMeanM11 = coneMeanM11;
            globalMeanTheta = backConeRows.back();
            globalMeanElement = coneMeanElement;
        }
        out << "# backscatter_cone theta_min_deg "
            << AutoFullBackscatterConeMinDeg()
            << " rows " << backConeRows.size()
            << " m11_pair_spread_pct " << coneM11 * 100.0
            << " max_mueller_pair_spread_pct " << coneMueller * 100.0
            << " pair_worst_element " << MuellerElementName(coneElement)
            << " m11_mean_error_est_pct " << coneMeanM11 * 100.0
            << " max_mueller_mean_error_est_pct "
            << coneMeanMueller * 100.0
            << " mean_worst_element "
            << MuellerElementName(coneMeanElement) << '\n';
    }
    out.close();

    std::cout << "Autofull final Owen spread by theta written: "
              << fileName << std::endl;
    std::cout << "Worst final Owen inter-seed theta spread: "
              << std::fixed << std::setprecision(2)
              << globalMueller * 100.0 << "% @ "
              << RadToDeg(sphere.GetZenith(globalTheta)) << "deg/"
              << MuellerElementName(globalElement)
              << " (M11 spread " << globalM11 * 100.0 << "%)"
              << std::endl;
    if (seedRows.size() >= 3)
    {
        std::cout << "Worst final Owen mean-error estimate: "
                  << std::fixed << std::setprecision(2)
                  << globalMeanMueller * 100.0 << "% @ "
                  << RadToDeg(sphere.GetZenith(globalMeanTheta)) << "deg/"
                  << MuellerElementName(globalMeanElement)
                  << " (M11 estimate " << globalMeanM11 * 100.0 << "%)"
                  << std::endl;
    }
    return seedRows.size() >= 3 ? globalMeanMueller : 0.0;
}

static void WriteAveragedRowsFile(const std::string &destName,
                                  const ScatteringRange &sphere,
                                  const std::vector<matrix> &rows,
                                  double incomingEnergy,
                                  double cExtOt,
                                  bool hasExtinctionOt,
                                  bool hasAbsorption,
                                  std::string &integralSummary,
                                  bool writeTextReports)
{
    std::ofstream outFile(destName + ".dat", std::ios::out);
    if (!outFile.is_open())
        throw std::runtime_error(
            "cannot open Mueller output '" + destName
            + ".dat'.\n  Fix: verify output permissions and free disk space.");
    outFile << std::setprecision(17);
    outFile << "ScAngle 2pi*dcos "
            << "M11 M12 M13 M14 "
            << "M21 M22 M23 M24 "
            << "M31 M32 M33 M34 "
            << "M41 M42 M43 M44";

    double cscaIntegral = 0.0;
    std::vector<double> thetaRows;
    std::vector<double> m11Rows;
    thetaRows.reserve(sphere.nZenith + 1);
    m11Rows.reserve(sphere.nZenith + 1);
    for (int t = 0; t <= sphere.nZenith; ++t)
    {
        double dcos = sphere.Compute2PiDcos(t);
        cscaIntegral += rows[t][0][0] * dcos;
        thetaRows.push_back(sphere.GetZenith(t));
        m11Rows.push_back(rows[t][0][0]);
        outFile << '\n' << RadToDeg(sphere.GetZenith(t)) << ' ' << dcos << ' ';
        outFile << rows[t];
    }
    outFile.close();
    if (!outFile)
        throw std::runtime_error(
            "failed while writing Mueller output '" + destName
            + ".dat'.\n  Fix: verify free disk space and filesystem health.");

    const std::string label =
        (destName.find("noshadow") != std::string::npos) ? "no-shadow" : "full";
    const double cScaError = EstimateAngularIntegralRelativeError(
        thetaRows, m11Rows, cscaIntegral);
    const IntegralCharacteristics characteristics = ComputeIntegralCharacteristics(
        IntegralMethod::PhysicalOptics, incomingEnergy, cscaIntegral, cExtOt,
        hasExtinctionOt, hasAbsorption, cScaError, HasFullAngularCoverage(thetaRows));
    const std::string log = FormatIntegralCharacteristicsLog(
        characteristics, label);
    WriteIntegralCharacteristicsTsv(destName, label, characteristics);
    if (writeTextReports) AppendIntegralCharacteristicsLog(destName, log);
    std::cerr << log;
    if (label == "full")
        integralSummary = log;
}

static bool AutoFullSymmetryErrorProjectionEnabled(double betaSym,
                                                   double gammaSym)
{
    const char *env = std::getenv("MBS_AUTOFULL_SYMMETRY_ERROR_PROJECT");
    if (env && *env)
        return !(env[0] == '0' && env[1] == '\0');
    (void)betaSym;
    (void)gammaSym;
    return false;
}

static bool AutoFullSymmetryOutputProjectionEnabled(double betaSym,
                                                    double gammaSym)
{
    const char *env = std::getenv("MBS_AUTOFULL_SYMMETRY_OUTPUT_PROJECT");
    if (!env || !*env)
        env = std::getenv("MBS_AUTOFULL_SYMMETRY_PROJECT");
    if (env && *env)
        return !(env[0] == '0' && env[1] == '\0');
    (void)betaSym;
    (void)gammaSym;
    return false;
}

static void ProjectRandomOrientationMuellerValues(double *v)
{
    static const int zeroElems[] = {2, 3, 6, 7, 8, 9, 12, 13};
    for (int idx : zeroElems)
        v[idx] = 0.0;
}

static void ProjectMuellerControlValues(std::vector<double> &values)
{
    const int rows = (int)values.size() / 16;
    for (int row = 0; row < rows; ++row)
        ProjectRandomOrientationMuellerValues(&values[row * 16]);
}

static void ProjectRandomOrientationMuellerSymmetry(matrix &m)
{
    // Full random-orientation hex-column averaging makes these components odd
    // under mirror/symmetry operations.  Oldauto's paired grid cancels them
    // exactly; Sobol/Owen only cancels statistically unless we project them.
    static const int zeroElems[][2] = {
        {0, 2}, {0, 3},
        {1, 2}, {1, 3},
        {2, 0}, {2, 1},
        {3, 0}, {3, 1}
    };
    for (const auto &rc : zeroElems)
        m[rc[0]][rc[1]] = 0.0;
}

static void ProjectRowsRandomOrientationMuellerSymmetry(
    std::vector<matrix> &rows)
{
    for (matrix &m : rows)
        ProjectRandomOrientationMuellerSymmetry(m);
}

static void ProjectSeedRowsRandomOrientationMuellerSymmetry(
    std::vector<std::vector<matrix>> &seedRows)
{
    for (std::vector<matrix> &rows : seedRows)
        ProjectRowsRandomOrientationMuellerSymmetry(rows);
}

static bool AutoFullRobustOwenOutputEnabled()
{
    return EnvFlagEnabled("MBS_AUTOFULL_ROBUST_OWEN_OUTPUT", false);
}

static double MedianValue(std::vector<double> values)
{
    if (values.empty())
        return 0.0;
    std::sort(values.begin(), values.end());
    const size_t n = values.size();
    if (n & 1u)
        return values[n / 2];
    return 0.5 * (values[n / 2 - 1] + values[n / 2]);
}

static void ReplaceRowsByRobustOwenMedian(
    std::vector<matrix> &rows,
    const std::vector<std::vector<matrix>> &seedRows)
{
    const int seedCount = (int)seedRows.size();
    if (seedCount < 3 || rows.empty())
        return;

    std::vector<double> values(seedCount);
    for (size_t t = 0; t < rows.size(); ++t)
    {
        matrix robust(4, 4);
        robust.Fill(0.0);
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
            {
                for (int s = 0; s < seedCount; ++s)
                    values[s] = seedRows[s][t][r][c] * seedCount;
                robust[r][c] = MedianValue(values);
            }
        rows[t] = robust;
    }
}

static int SharedFftGlobalRefineMaxRows()
{
    const char *env = std::getenv("MBS_FFT_GLOBAL_REFINE_MAX_ROWS");
    if (!env || !*env)
        return 8;
    char *end = nullptr;
    long value = std::strtol(env, &end, 10);
    if (!end || *end != '\0' || value < 0 || value > 128)
        return 8;
    return (int)value;
}

static bool SharedFftSpikeDebugEnabled()
{
    const char *env = std::getenv("MBS_FFT_SPIKE_DEBUG");
    return env && std::atoi(env) != 0;
}

static std::string SharedFftSpikeDebugPath()
{
    const char *env = std::getenv("MBS_FFT_SPIKE_DEBUG_FILE");
    if (env && *env)
        return std::string(env);
    return std::string("fft_spike_groups.csv");
}

static void AzimuthAverageOutputCell(const Arr2D &src, int nAz, int nZen,
                                     int t, double out[16])
{
    for (int k = 0; k < 16; ++k)
        out[k] = 0.0;

    const bool isPole = (t == 0 || t == nZen);
    for (int p = 0; p < nAz; ++p)
    {
        matrix m = src(p, t);
        if (isPole)
        {
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    out[r * 4 + c] += m[r][c];
            continue;
        }

        const double radAz = -p * (M_2PI / (double)nAz);
        matrix Lp(4, 4);
        Lp.Fill(0.0);
        for (int i = 0; i < 4; ++i)
            Lp[i][i] = 1.0;
        Lp[1][1] = cos(2 * radAz);
        Lp[1][2] = sin(2 * radAz);
        Lp[2][1] = -Lp[1][2];
        Lp[2][2] = Lp[1][1];
        matrix rotated = m * Lp;
        for (int r = 0; r < 4; ++r)
            for (int c = 0; c < 4; ++c)
                out[r * 4 + c] += rotated[r][c];
    }

    const double inv = 1.0 / (double)nAz;
    for (int k = 0; k < 16; ++k)
        out[k] *= inv;
}

static std::vector<int> DetectGlobalFftSpikeRows(const Arr2D &m, int nAz,
                                                 int nZen, double threshold,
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
    std::vector<std::pair<double, int>> scored;
    double prev[16], cur[16], next[16];

    for (int t = 1; t < nZen; ++t)
    {
        AzimuthAverageOutputCell(m, nAz, nZen, t - 1, prev);
        AzimuthAverageOutputCell(m, nAz, nZen, t, cur);
        AzimuthAverageOutputCell(m, nAz, nZen, t + 1, next);
        const double c11 = std::max(fabs(cur[0]), 1e-30);
        const double p11 = std::max(fabs(prev[0]), 1e-30);
        const double n11 = std::max(fabs(next[0]), 1e-30);
        double score = 0.0;
        for (int i = 0; i < nElems; ++i)
        {
            int e = elems[i];
            double yc = cur[e] / c11;
            double yn = 0.5 * (prev[e] / p11 + next[e] / n11);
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

static void WriteSpikeDebugHeader(std::ofstream &f)
{
    f << "size_index,label,theta_index,theta_deg,orient_start,orient_end,"
      << "beta_start_deg,beta_end_deg,gamma_start_deg,gamma_end_deg,"
      << "M11,M13,M14,M23,M24,M32,M42,"
      << "R13,R14,R23,R24,R32,R42\n";
}

static void WriteSpikeDebugRow(std::ofstream &f, size_t sizeIndex,
                               const std::string &label, int thetaIndex,
                               double thetaDeg, int orientStart, int orientEnd,
                               int nGamma, const AngleRange &betaRange,
                               const AngleRange &gammaRange,
                               const double avg[16])
{
    const int firstBeta = orientStart / nGamma;
    const int lastBeta = (orientEnd - 1) / nGamma;
    const int firstGamma = orientStart - firstBeta * nGamma;
    const int lastGamma = (orientEnd - 1) - lastBeta * nGamma;
    const double betaStart = betaRange.min + firstBeta * betaRange.step;
    const double betaEnd = betaRange.min + lastBeta * betaRange.step;
    const double gammaStart = gammaRange.min + (firstGamma + 0.5) * gammaRange.step;
    const double gammaEnd = gammaRange.min + (lastGamma + 0.5) * gammaRange.step;
    const double m11 = avg[0];
    const double denom = std::max(std::fabs(m11), 1e-300);
    f << sizeIndex << ','
      << label << ','
      << thetaIndex << ','
      << thetaDeg << ','
      << orientStart << ','
      << orientEnd << ','
      << RadToDeg(betaStart) << ','
      << RadToDeg(betaEnd) << ','
      << RadToDeg(gammaStart) << ','
      << RadToDeg(gammaEnd) << ','
      << avg[0] << ','
      << avg[2] << ','
      << avg[3] << ','
      << avg[6] << ','
      << avg[7] << ','
      << avg[9] << ','
      << avg[13] << ','
      << (avg[2] / denom) << ','
      << (avg[3] / denom) << ','
      << (avg[6] / denom) << ','
      << (avg[7] / denom) << ','
      << (avg[9] / denom) << ','
      << (avg[13] / denom) << '\n';
}

// ---- Checkpoint save/load for resume after crash ----
static void SaveCheckpoint(const std::string &path, const Arr2D &M, const Arr2D &M_ns,
                            double energy, double outputEnergy,
                            int completedOrient, int totalOrient,
                            unsigned long paramHash, int nAz, int nZen,
                            bool saveNoShadow)
{
    std::ofstream f(path, std::ios::binary);
    if (!f.is_open()) return;
    uint32_t magic = 0x4D425345; // "MBSE", checkpoint format v2.
    f.write((char*)&magic, 4);
    f.write((char*)&paramHash, sizeof(paramHash));
    f.write((char*)&completedOrient, sizeof(completedOrient));
    f.write((char*)&totalOrient, sizeof(totalOrient));
    f.write((char*)&energy, sizeof(energy));
    f.write((char*)&outputEnergy, sizeof(outputEnergy));
    f.write((char*)&nAz, 4);
    f.write((char*)&nZen, 4);
    const uint8_t hasNoShadow = saveNoShadow ? 1 : 0;
    f.write((char*)&hasNoShadow, 1);
    // Dump M data
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t < nZen; ++t) {
            matrix m = M(p, t);
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c) {
                    double v = m[r][c];
                    f.write((char*)&v, 8);
                }
        }
    if (saveNoShadow)
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t < nZen; ++t) {
                matrix m = M_ns(p, t);
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) {
                        double v = m[r][c];
                        f.write((char*)&v, 8);
                    }
            }
    f.close();
}

static bool LoadCheckpoint(const std::string &path, Arr2D &M, Arr2D &M_ns,
                            double &energy, double &outputEnergy,
                            int &completedOrient, int totalOrient,
                            unsigned long paramHash, bool loadNoShadow)
{
    std::ifstream f(path, std::ios::binary);
    if (!f.is_open()) return false;
    uint32_t magic; f.read((char*)&magic, 4);
    if (magic != 0x4D425345) return false;
    unsigned long storedHash; f.read((char*)&storedHash, sizeof(storedHash));
    if (storedHash != paramHash) {
        std::cerr << "Checkpoint param mismatch, ignoring" << std::endl;
        return false;
    }
    int storedCompleted, storedTotal;
    f.read((char*)&storedCompleted, sizeof(storedCompleted));
    f.read((char*)&storedTotal, sizeof(storedTotal));
    if (storedTotal != totalOrient) return false;
    f.read((char*)&energy, sizeof(energy));
    f.read((char*)&outputEnergy, sizeof(outputEnergy));
    int nAz, nZen; f.read((char*)&nAz, 4); f.read((char*)&nZen, 4);
    uint8_t hasNoShadow = 0;
    f.read((char*)&hasNoShadow, 1);
    if ((hasNoShadow != 0) != loadNoShadow)
        return false;
    // Load M
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t < nZen; ++t)
        {
            matrix m(4, 4);
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c) {
                    double v; f.read((char*)&v, 8);
                    m[r][c] = v;
                }
            M.replace(p, t, m);
        }
    if (loadNoShadow)
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t < nZen; ++t)
            {
                matrix m(4, 4);
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) {
                        double v; f.read((char*)&v, 8);
                        m[r][c] = v;
                    }
                M_ns.replace(p, t, m);
            }
    completedOrient = storedCompleted;
    f.close();
    return true;
}

static unsigned long HashParams(double wave, const Particle &particle, int nActs, int nOrient,
                                int nAz, int nZen)
{
    unsigned long h = 0;
    auto mix = [&](double v) { h ^= std::hash<double>{}(v) + 0x9e3779b9 + (h<<6) + (h>>2); };
    auto mixi = [&](int v) { h ^= std::hash<int>{}(v) + 0x9e3779b9 + (h<<6) + (h>>2); };
    const ::complex &ri = particle.GetRefractiveIndex();
    mix(wave); mix(real(ri)); mix(imag(ri)); mixi(nActs); mixi(nOrient);
    mix(particle.MaximalDimention());
    // Dmax is translation invariant. Tag the new bullet convention in the
    // previously zero slot, leaving other native checkpoint keys unchanged.
    constexpr double boxCentredBulletV1 = 1.0;
    mix(dynamic_cast<const Bullet *>(&particle) ? boxCentredBulletV1 : 0.0);
    mixi(nAz); mixi(nZen);
    return h;
}

static void MixHashDouble(unsigned long &h, double v)
{
    h ^= std::hash<double>{}(v) + 0x9e3779b9 + (h << 6) + (h >> 2);
}

static void MixHashInt(unsigned long &h, int v)
{
    h ^= std::hash<int>{}(v) + 0x9e3779b9 + (h << 6) + (h >> 2);
}

static void SaveOldautoCheckpoint(const std::string &path,
                                  const Arr2D &M, const Arr2D &M_ns,
                                  double energy, double outputEnergy,
                                  double extinctionOt, bool hasExtinctionOt,
                                  int completedBeta, int nBeta, int nGamma,
                                  unsigned long paramHash, int nAz, int nZen,
                                  bool saveNoShadow)
{
    std::string tmp = path + ".tmp";
    std::ofstream f(tmp, std::ios::binary);
    if (!f.is_open()) return;
    uint32_t magic = 0x4D425341; // "MBSA" oldauto checkpoint
    uint32_t version = 2;
    int hasExt = hasExtinctionOt ? 1 : 0;
    int hasNoShadow = saveNoShadow ? 1 : 0;
    int completedOrient = completedBeta * nGamma;
    int totalOrient = nBeta * nGamma;
    f.write((char*)&magic, 4);
    f.write((char*)&version, 4);
    f.write((char*)&paramHash, sizeof(paramHash));
    f.write((char*)&completedBeta, sizeof(completedBeta));
    f.write((char*)&nBeta, sizeof(nBeta));
    f.write((char*)&nGamma, sizeof(nGamma));
    f.write((char*)&completedOrient, sizeof(completedOrient));
    f.write((char*)&totalOrient, sizeof(totalOrient));
    f.write((char*)&energy, sizeof(energy));
    f.write((char*)&outputEnergy, sizeof(outputEnergy));
    f.write((char*)&extinctionOt, sizeof(extinctionOt));
    f.write((char*)&hasExt, sizeof(hasExt));
    f.write((char*)&hasNoShadow, sizeof(hasNoShadow));
    f.write((char*)&nAz, 4);
    f.write((char*)&nZen, 4);
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t < nZen; ++t) {
            matrix m = M(p, t);
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c) {
                    double v = m[r][c];
                    f.write((char*)&v, 8);
                }
        }
    if (saveNoShadow)
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t < nZen; ++t) {
                matrix m = M_ns(p, t);
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) {
                        double v = m[r][c];
                        f.write((char*)&v, 8);
                    }
            }
    f.close();
    if (f.good())
        std::rename(tmp.c_str(), path.c_str());
    else
        std::remove(tmp.c_str());
}

static bool LoadOldautoCheckpoint(const std::string &path,
                                  Arr2D &M, Arr2D &M_ns,
                                  double &energy, double &outputEnergy,
                                  double &extinctionOt, bool &hasExtinctionOt,
                                  int &completedBeta, int nBeta, int nGamma,
                                  unsigned long paramHash)
{
    std::ifstream f(path, std::ios::binary);
    if (!f.is_open()) return false;
    uint32_t magic = 0, version = 0;
    f.read((char*)&magic, 4);
    f.read((char*)&version, 4);
    if (magic != 0x4D425341 || version != 2) return false;
    unsigned long storedHash = 0;
    f.read((char*)&storedHash, sizeof(storedHash));
    if (storedHash != paramHash) {
        std::cerr << "Oldauto checkpoint param mismatch, ignoring" << std::endl;
        return false;
    }
    int storedCompletedBeta = 0, storedBeta = 0, storedGamma = 0;
    int completedOrient = 0, totalOrient = 0;
    f.read((char*)&storedCompletedBeta, sizeof(storedCompletedBeta));
    f.read((char*)&storedBeta, sizeof(storedBeta));
    f.read((char*)&storedGamma, sizeof(storedGamma));
    f.read((char*)&completedOrient, sizeof(completedOrient));
    f.read((char*)&totalOrient, sizeof(totalOrient));
    if (storedBeta != nBeta || storedGamma != nGamma || totalOrient != nBeta * nGamma)
        return false;
    f.read((char*)&energy, sizeof(energy));
    f.read((char*)&outputEnergy, sizeof(outputEnergy));
    f.read((char*)&extinctionOt, sizeof(extinctionOt));
    int hasExt = 0;
    f.read((char*)&hasExt, sizeof(hasExt));
    int hasNoShadow = 0;
    f.read((char*)&hasNoShadow, sizeof(hasNoShadow));
    int nAz = 0, nZen = 0;
    f.read((char*)&nAz, 4);
    f.read((char*)&nZen, 4);
    for (int p = 0; p < nAz; ++p)
        for (int t = 0; t < nZen; ++t)
        {
            matrix m(4, 4);
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c) {
                    double v = 0.0;
                    f.read((char*)&v, 8);
                    m[r][c] = v;
                }
            M.replace(p, t, m);
        }
    const bool loadNoShadow = hasNoShadow != 0 && StrArr(M_ns) > 0 && ColArr(M_ns) > 0;
    if (hasNoShadow)
        for (int p = 0; p < nAz; ++p)
            for (int t = 0; t < nZen; ++t)
            {
                matrix m(4, 4);
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c) {
                        double v = 0.0;
                        f.read((char*)&v, 8);
                        m[r][c] = v;
                    }
                if (loadNoShadow)
                    M_ns.replace(p, t, m);
            }
    if (!f.good()) return false;
    completedBeta = storedCompletedBeta;
    hasExtinctionOt = hasExt != 0;
    return completedBeta >= 0 && completedBeta <= nBeta
        && completedOrient == completedBeta * nGamma;
}
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef USE_MPI
#include <mpi.h>
#endif

using namespace std;
using ::complex;

// Helper: pack Arr2D (N x M grid of n x m matrices) into flat double array
static void Arr2DToFlat(const Arr2D &arr, int N, int M, double *buf)
{
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < M; ++j) {
            matrix m = arr(i, j);
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    buf[((i*M + j)*4 + a)*4 + b] = m[a][b];
        }
}

// Helper: unpack flat double array into Arr2D (replace mode)
static void FlatToArr2D(const double *buf, int N, int M, Arr2D &arr)
{
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < M; ++j) {
            matrix mt(4, 4);
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    mt[a][b] = buf[((i*M + j)*4 + a)*4 + b];
            arr.replace(i, j, mt);
        }
}

// Helper: MPI reduce Arr2D + energy counters, rank 0 gets result
static void MPI_ReduceMueller(HandlerPO *hp, int nAz, int nZen,
                               double &incomingEnergy, int mpi_rank)
{
#ifdef USE_MPI
    int totalDoubles = (nAz+1) * (nZen+1) * 16;
    std::vector<double> sendbuf(totalDoubles), recvbuf(totalDoubles);

    // Reduce M
    Arr2DToFlat(hp->M, nAz+1, nZen+1, sendbuf.data());
    MPI_Reduce(sendbuf.data(), recvbuf.data(), totalDoubles, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (mpi_rank == 0) FlatToArr2D(recvbuf.data(), nAz+1, nZen+1, hp->M);

    if (hp->ComputeNoShadow())
    {
        Arr2DToFlat(hp->M_noshadow, nAz+1, nZen+1, sendbuf.data());
        MPI_Reduce(sendbuf.data(), recvbuf.data(), totalDoubles, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        if (mpi_rank == 0) FlatToArr2D(recvbuf.data(), nAz+1, nZen+1, hp->M_noshadow);
    }

    // Reduce incomingEnergy
    double totalEnergy = 0;
    MPI_Reduce(&incomingEnergy, &totalEnergy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (mpi_rank == 0) incomingEnergy = totalEnergy;

    // Reduce output energy used for absorption/extinction accounting.
    double totalOutputEnergy = 0;
    MPI_Reduce(&hp->m_outputEnergy, &totalOutputEnergy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (mpi_rank == 0) hp->m_outputEnergy = totalOutputEnergy;

    double totalExtOt = 0;
    MPI_Reduce(&hp->m_extinctionCrossSectionOt, &totalExtOt, 1,
               MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (mpi_rank == 0)
    {
        hp->m_extinctionCrossSectionOt = totalExtOt;
        hp->m_hasExtinctionOt = true;
    }
#endif
}

static PreparedOrientation ScalePreparedOrientation(const PreparedOrientation &src,
                                                    double scale,
                                                    double waveIndex,
                                                    double cAbs)
{
    PreparedOrientation dst = src;
    for (PreparedBeam &pb : dst.beams)
        pb.Scale(scale, waveIndex, cAbs);
    return dst;
}

static double PreparedAbsorptionFactor(const PreparedBeam &pb, double scale,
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

static double PreparedOutputEnergy(const PreparedOrientation &po, double scale,
                                   double cAbs)
{
    const double scale2 = scale * scale;
    double energy = 0.0;
    for (const PreparedBeam &pb : po.beams)
    {
        if (pb.outputCrossSection <= 0.0 || pb.outputMueller00 == 0.0)
            continue;
        const double absorption = PreparedAbsorptionFactor(pb, scale, cAbs);
        energy += pb.outputCrossSection * scale2 * pb.outputMueller00
            * absorption * absorption * po.sinZenith;
    }
    return energy;
}

TracerPOTotal::TracerPOTotal(Particle *particle, int nActs,
                             const string &resultFileName)
    : TracerPO(particle, nActs, resultFileName)
{
}

void TracerPOTotal::ResetConvergenceReport(const std::string &mode, double eps)
{
    m_convergenceTarget = eps;
    if (m_mpiRank != 0)
        return;
    const std::string path = m_resultDirName + "_convergence.tsv";
    std::ofstream out(path.c_str(), std::ios::out);
    out << "# adaptive_mode\t" << mode << "\n";
    if (eps > 0.0)
        out << "# requested_relative_error\t" << std::setprecision(12)
            << eps << "\n";
    else
        out << "# requested_relative_error\tmixed; see target_relative_error column\n";
    out << "parameter\tsweep\tprimary\tsecondary\ttarget_relative_error"
        << "\tmax_relative_error"
        << "\tworst_theta_deg\tworst_element\tstatus\n";
}

void TracerPOTotal::RecordConvergenceStep(
    const std::string &parameter, int sweep, int primary, int secondary,
    double error, double thetaDeg, int element, const std::string &status)
{
    if (m_mpiRank != 0)
        return;
    const std::string path = m_resultDirName + "_convergence.tsv";
    std::ofstream out(path.c_str(), std::ios::out | std::ios::app);
    out << parameter << '\t' << sweep << '\t' << primary << '\t'
        << secondary << '\t' << std::setprecision(12)
        << m_convergenceTarget << '\t' << error << '\t'
        << thetaDeg << '\t' << element << '\t' << status << '\n';
}

void TracerPOTotal::TraceRandom(const AngleRange &betaRange,
                                const AngleRange &gammaRange)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO) {
        std::cerr << "Error: handler is not HandlerPO in TraceRandom" << std::endl;
        return;
    }

    m_incomingEnergy = 0;
    handlerPO->m_outputEnergy = 0;
    handlerPO->m_extinctionCrossSectionOt = 0;
    handlerPO->m_hasExtinctionOt = false;
    handlerPO->M.ClearArr();
    handlerPO->M_noshadow.ClearArr();
    handlerPO->CleanJ();

    int nGamma = gammaRange.number; // MBS-raw: same as gammaRange.number
    const bool betaMidpoint = OldautoBetaMidpointEnabled() && !m_fastPoleGamma;
    int nBeta = OldautoBetaCount(betaRange, betaMidpoint);
    int nOrientations = nBeta * nGamma;
    int betaNorm = (m_symmetry.beta < M_PI_2+64.0*DBL_EPSILON && m_symmetry.beta > M_PI_2-64.0*DBL_EPSILON) ? 1 : 2;
    double normGamma = gammaRange.number * betaNorm; // MBS-raw: normalize by gammaRange.number
    const bool gammaStagger = OldautoGammaStaggerEnabled();

    // --coh_orient: legacy mode — HandleBeams accumulates Jones coherently
    // across ALL orientations, then single AddToMueller at end.
    // No chunking, no OpenMP (matches old MBS-raw exactly).
    if (m_cohOrient) {
        m_handler->SetNormIndex(normGamma);
        vector<Beam> outBeams;
        for (int i = 0; i < nBeta; ++i) {
            double beta = OldautoBetaAngle(betaRange, i, betaMidpoint);
            double dcos;
            CalcCsBeta(betaNorm, beta, betaRange, gammaRange, normGamma, dcos);
            const bool pole = (fabs(beta) <= 64.0*DBL_EPSILON
                               || fabs(beta - M_PI) <= 64.0*DBL_EPSILON);
            const bool fastPole = pole && m_fastPoleGamma;
            const int gammaCount = fastPole ? 1 : gammaRange.number;
            const double gammaWeight = fastPole ? dcos * gammaRange.number : dcos;
            m_handler->SetSinZenith(gammaWeight);
            for (int j = 0; j < gammaCount; ++j) {
                double gamma = OldautoGammaAngle(gammaRange, nGamma, j, i,
                                                 gammaStagger && !fastPole);
                m_particle->Rotate(beta, gamma, 0);
                if (!shadowOff) m_scattering->FormShadowBeam(outBeams);
                m_scattering->ScatterLight(0, 0, outBeams);
                m_handler->HandleBeams(outBeams, gammaWeight);
                m_incomingEnergy += m_scattering->GetIncedentEnergy() * gammaWeight;
                outBeams.clear();
            }
        }
        m_handler->WriteTotalMatricesToFile(m_resultDirName);
        m_handler->WriteMatricesToFile(m_resultDirName, m_incomingEnergy);
        CalcTimer timer; timer.Start();
        OutputStatisticsPO(timer, nOrientations, m_resultDirName);
        return;
    }

    // Default: incoherent per-orientation (physically correct)
    // Loop over beta explicitly — enables per-beta Mueller saving

    if (m_mpiRank == 0)
        std::cout << "Random grid: " << nBeta << " x " << nGamma
                  << " = " << nOrientations << " orientations" << std::endl;

    CalcTimer timer;
    timer.Start();
    if (m_mpiRank == 0) OutputStartTime(timer);

    m_handler->SetNormIndex(normGamma);

    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;
    long long count = 0;
    bool oldautoCheckpoint = m_enableCheckpoint;
    if (oldautoCheckpoint && m_mpiSize > 1)
    {
        if (m_mpiRank == 0)
            std::cerr << "WARNING: --checkpoint for oldauto/random is disabled under MPI; "
                      << "use single-process runs or --save_betas for per-rank diagnostics."
                      << std::endl;
        oldautoCheckpoint = false;
    }
    std::string oldautoCkptPath = m_resultDirName + "_oldauto_checkpoint.bin";
    unsigned long oldautoParamHash = HashParams(m_scattering->m_wave, *m_particle,
        m_scattering->GetMaxReflections(), nOrientations, nAz + 1, nZen + 1);
    MixHashDouble(oldautoParamHash, betaRange.min);
    MixHashDouble(oldautoParamHash, betaRange.max);
    MixHashDouble(oldautoParamHash, betaRange.step);
    MixHashInt(oldautoParamHash, betaRange.number);
    MixHashDouble(oldautoParamHash, gammaRange.min);
    MixHashDouble(oldautoParamHash, gammaRange.max);
    MixHashDouble(oldautoParamHash, gammaRange.step);
    MixHashInt(oldautoParamHash, gammaRange.number);
    MixHashInt(oldautoParamHash, betaMidpoint ? 1 : 0);
    MixHashInt(oldautoParamHash, gammaStagger ? 1 : 0);
    MixHashInt(oldautoParamHash, m_mirrorGamma ? 1 : 0);
    MixHashInt(oldautoParamHash, shadowOff ? 1 : 0);
    MixHashInt(oldautoParamHash, m_scattering->UsesSurfaceShadow() ? 1 : 0);
    MixHashInt(oldautoParamHash, handlerPO->IsGpuEnabled() ? 1 : 0);
    MixHashInt(oldautoParamHash, handlerPO->IsFftEnabled() ? 1 : 0);
    int resumeBeta = 0;
    if (oldautoCheckpoint && m_mpiRank == 0)
    {
        if (LoadOldautoCheckpoint(oldautoCkptPath,
                                  handlerPO->M, handlerPO->M_noshadow,
                                  m_incomingEnergy, handlerPO->m_outputEnergy,
                                  handlerPO->m_extinctionCrossSectionOt,
                                  handlerPO->m_hasExtinctionOt,
                                  resumeBeta, nBeta, nGamma,
                                  oldautoParamHash))
        {
            count = (long long)resumeBeta * nGamma;
            std::ostringstream line;
            line << "*** RESUMED oldauto checkpoint: beta " << resumeBeta
                 << "/" << nBeta << ", orientations " << count
                 << "/" << nOrientations;
            std::cout << line.str() << std::endl;
            AppendTextLog(line.str() + "\n");
        }
    }
    int nThreads = 1;
#ifdef _OPENMP
    #pragma omp parallel
    {
        #pragma omp single
        nThreads = omp_get_num_threads();
    }
#endif
    int parallelTraceMinGamma = 2;
    const char *traceMinEnv = std::getenv("MBS_TRACE_MIN_GAMMA");
    if (traceMinEnv && *traceMinEnv)
    {
        char *end = nullptr;
        long value = std::strtol(traceMinEnv, &end, 10);
        if (end && *end == '\0' && value > 0)
            parallelTraceMinGamma = (int)value;
    }
    if (m_mpiRank == 0)
    {
        std::ostringstream line;
        line << "Oldauto/random Phase 1: ";
        if (nThreads > 1)
        {
            line << "gamma blocks < " << parallelTraceMinGamma
                 << " trace sequentially; larger blocks trace in parallel ("
                 << nThreads << " threads)";
        }
        else
        {
            line << "sequential tracing (1 thread)";
        }
        if (gammaStagger)
            line << "; gamma stagger enabled";
        if (betaMidpoint)
            line << "; beta midpoint enabled";
        else if (m_fastPoleGamma)
            line << "; beta endpoints enabled for --pole";
        std::cout << line.str() << std::endl;
        AppendTextLog(line.str() + "\n");
    }

    // --save_betas: create output directory
    std::string betaDir;
    if (m_saveBetas && m_mpiRank == 0) {
        betaDir = m_resultDirName + "_betas";
        mkdir(betaDir.c_str(), 0755);
    }

    double phase1_total = 0, phase2_total = 0;

    struct BetaBlock
    {
        int ib = 0;
        int gammaStart = 0;
        int gammaCount = 0;
        int gammaFullCount = 0;
        double beta = 0.0;
        double traceBeta = 0.0;
        double dcos = 0.0;
        double phase1 = 0.0;
        std::vector<PreparedOrientation> prepared;
        std::vector<double> energies;
        std::vector<double> outputEnergies;
        std::vector<int> beamCounts;
    };

    int gammaChunk = nGamma;
    const double effectiveJCutoff =
        (handlerPO->m_beamCutoffJRel >= 0) ? handlerPO->m_beamCutoffJRel
                                           : handlerPO->m_targetEps;
    const double effectiveAreaCutoff =
        (handlerPO->m_beamCutoffAreaRel >= 0) ? handlerPO->m_beamCutoffAreaRel
                                             : handlerPO->m_targetEps;
    const bool noBeamCutoff =
        effectiveJCutoff <= 0.0
        && effectiveAreaCutoff <= 0.0
        && handlerPO->m_beamCutoffImportanceRel <= 0.0
        && handlerPO->m_beamCutoff <= 0.0;
    bool autoGammaChunk = false;
    bool hostMemGuarded = false;
    bool hostMemClamped = false;
    bool hostMemConservative = false;
    long long hostMemTotalKb = 0;
    long long hostMemAvailableKb = 0;
    long long hostMemRssKb = 0;
    long long hostMemBudgetKb = 0;
    long long hostMemGridKb = 0;
    if (m_sobolChunkSize > 0)
    {
        gammaChunk = std::max(1, std::min(nGamma, m_sobolChunkSize));
    }
    else if (handlerPO->IsGpuEnabled())
    {
        int defaultChunk = nGamma;
        const char *chunkEnv = std::getenv("MBS_OLDAUTO_GAMMA_CHUNK");
        if (chunkEnv && *chunkEnv)
        {
            char *end = nullptr;
            long value = std::strtol(chunkEnv, &end, 10);
            if (end && *end == '\0' && value > 0)
                defaultChunk = (int)value;
        }
        gammaChunk = std::max(1, std::min(nGamma, defaultChunk));
        autoGammaChunk = gammaChunk < nGamma;
    }

    if (handlerPO->IsGpuEnabled())
    {
        const int requestedGammaChunk = std::max(1, std::min(nGamma, gammaChunk));
        gammaChunk = HostMemoryAwareGammaChunk(
            requestedGammaChunk,
            noBeamCutoff,
            nAz,
            nZen,
            handlerPO->ComputeNoShadow(),
            handlerPO->isCoh,
            handlerPO->IsGpuEnabled(),
            &hostMemTotalKb,
            &hostMemAvailableKb,
            &hostMemRssKb,
            &hostMemBudgetKb,
            &hostMemGridKb);
        gammaChunk = std::max(1, std::min(nGamma, gammaChunk));
        hostMemGuarded = true;
        hostMemClamped = gammaChunk < requestedGammaChunk;
        hostMemConservative = noBeamCutoff;
    }

    if (m_mpiRank == 0 && gammaChunk < nGamma)
    {
        std::ostringstream line;
        line << "Oldauto/random memory: gamma chunk=" << gammaChunk
             << "/" << nGamma << " per beta";
        if (hostMemGuarded)
        {
            line << " (GPU host-RAM guard";
            if (hostMemTotalKb > 0)
            {
                line << ", MemAvailable=" << (hostMemAvailableKb / 1024)
                     << " MB, VmRSS=" << (hostMemRssKb / 1024)
                     << " MB, grid-transient=" << (hostMemGridKb / 1024)
                     << " MB, budget=" << (hostMemBudgetKb / 1024)
                     << " MB";
                if (HostMemoryBudgetOverrideKb() > 0)
                    line << ", shared-budget=" << (HostMemoryBudgetOverrideKb() / 1024)
                         << " MB";
                if (hostMemRssKb + hostMemGridKb > hostMemBudgetKb)
                    line << ", grid dominates budget";
            }
            if (hostMemConservative)
                line << ", no-cutoff conservative mode";
            if (hostMemClamped)
                line << ", clamped requested chunk";
            else if (autoGammaChunk)
                line << ", auto chunk";
            line << "; tune with MBS_HOST_MEM_FRACTION/MBS_HOST_MEM_RESERVE_MB)";
        }
        else
            line << " (--chunk)";
        std::cout << line.str() << std::endl;
        AppendTextLog(line.str() + "\n");
    }
    m_scattering->PrepareForParallelTrace();

    auto prepareBetaBlock = [&](int ib, int gammaStart, int gammaLimit) {
        BetaBlock block;
        block.ib = ib;
        block.gammaStart = gammaStart;
        block.beta = OldautoBetaAngle(betaRange, ib, betaMidpoint);
        CalcCsBeta(betaNorm, block.beta, betaRange, gammaRange, normGamma, block.dcos);
        const bool pole = (fabs(block.beta) <= 64.0*DBL_EPSILON
                           || fabs(block.beta - M_PI) <= 64.0*DBL_EPSILON);
        const bool fastPole = pole && m_fastPoleGamma;
        block.gammaFullCount = fastPole ? 1 : nGamma;
        block.gammaCount = fastPole ? 1 : std::min(gammaLimit, nGamma - gammaStart);
        const double gammaWeight = fastPole ? block.dcos * nGamma : block.dcos;
        block.traceBeta = block.beta;
        if (pole && !fastPole && betaRange.step > 0.0)
        {
            if (fabs(block.beta) <= 64.0*DBL_EPSILON)
                block.traceBeta = block.beta + 0.5 * betaRange.step;
            else
                block.traceBeta = block.beta - 0.5 * betaRange.step;
        }

        auto tp1 = std::chrono::high_resolution_clock::now();
        block.prepared.assign(block.gammaCount, PreparedOrientation());
        block.energies.assign(block.gammaCount, 0.0);
        block.outputEnergies.assign(block.gammaCount, 0.0);
        block.beamCounts.assign(block.gammaCount, 0);

        if (nThreads > 1 && block.gammaCount >= parallelTraceMinGamma)
        {
            ParallelExceptionState parallelError;
            #pragma omp parallel
            {
                Particle localParticle = *m_particle;
                Scattering *localScatter = m_scattering->CloneFor(&localParticle, &m_incidentLight);

                HandlerPO localHandler(&localParticle, &m_incidentLight,
                                       handlerPO->nTheta, m_scattering->m_wave);
                localHandler.ConfigureForThreadLocalPrepare(*handlerPO, localScatter);

                std::vector<Beam> localBeams;

                #pragma omp for schedule(dynamic, 1)
                for (int jj = 0; jj < block.gammaCount; ++jj)
                {
                    if (parallelError.Failed())
                        continue;
                    try
                    {
                    int globalGamma = fastPole ? 0 : (block.gammaStart + jj);
                    double gamma = OldautoGammaAngle(gammaRange, nGamma,
                                                     globalGamma, ib,
                                                     gammaStagger && !fastPole);
                    localParticle.Rotate(block.traceBeta, gamma, 0);
                    bool ok = localScatter->ScatterLightWithLimitRetry(
                        0, 0, localBeams, !shadowOff);
                    block.beamCounts[jj] = (int)localBeams.size();
                    if (ok)
                    {
                        double beforeOutput = localHandler.m_outputEnergy;
                        localHandler.PrepareBeams(localBeams, gammaWeight, block.prepared[jj]);
                        block.outputEnergies[jj] = localHandler.m_outputEnergy - beforeOutput;
                    }
                    else
                    {
                        block.prepared[jj].sinZenith = gammaWeight;
                    }
                    block.energies[jj] = localScatter->GetIncedentEnergy() * gammaWeight;
                    localBeams.clear();
                    }
                    catch (...)
                    {
                        parallelError.Capture();
                    }
                }

                delete localScatter;
            }
            parallelError.Rethrow();
        }
        else
        {
            Particle localParticle = *m_particle;
            Scattering *localScatter = m_scattering->CloneFor(&localParticle, &m_incidentLight);

            HandlerPO localHandler(&localParticle, &m_incidentLight,
                                   handlerPO->nTheta, m_scattering->m_wave);
            localHandler.ConfigureForThreadLocalPrepare(*handlerPO, localScatter);

            std::vector<Beam> localBeams;
            for (int jj = 0; jj < block.gammaCount; ++jj)
            {
                int globalGamma = fastPole ? 0 : (block.gammaStart + jj);
                double gamma = OldautoGammaAngle(gammaRange, nGamma,
                                                 globalGamma, ib,
                                                 gammaStagger && !fastPole);
                localParticle.Rotate(block.traceBeta, gamma, 0);
                bool ok = localScatter->ScatterLightWithLimitRetry(
                    0, 0, localBeams, !shadowOff);
                block.beamCounts[jj] = (int)localBeams.size();
                if (ok)
                {
                    double beforeOutput = localHandler.m_outputEnergy;
                    localHandler.PrepareBeams(localBeams, gammaWeight, block.prepared[jj]);
                    block.outputEnergies[jj] = localHandler.m_outputEnergy - beforeOutput;
                }
                else
                {
                    block.prepared[jj].sinZenith = gammaWeight;
                }
                block.energies[jj] = localScatter->GetIncedentEnergy() * gammaWeight;
                localBeams.clear();
            }

            delete localScatter;
        }

        block.phase1 = std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - tp1).count();
        return block;
    };

    int myBetaStart = m_mpiRank * nBeta / m_mpiSize;
    int myBetaEnd = (m_mpiRank + 1) * nBeta / m_mpiSize;
    if (m_mpiRank == 0 && m_mpiSize > 1)
    {
        std::ostringstream line;
        line << "MPI oldauto/random: beta split across " << m_mpiSize
             << " ranks, rank0 beta range [" << myBetaStart << ", "
             << myBetaEnd << ")";
        std::cout << line.str() << std::endl;
        AppendTextLog(line.str() + "\n");
    }

    // Process beta-by-beta.  Under MPI each rank owns a disjoint beta range.
    // Inside a beta, gamma is streamed in chunks to bound per-rank memory.
    for (int ib = 0; ib < nBeta; ++ib)
    {
        if (ib < resumeBeta)
            continue;
        if (ib < myBetaStart || ib >= myBetaEnd)
            continue;

        double beta = OldautoBetaAngle(betaRange, ib, betaMidpoint);
        double dcos = 0.0;
        CalcCsBeta(betaNorm, beta, betaRange, gammaRange, normGamma, dcos);
        const bool pole = (fabs(beta) <= 64.0*DBL_EPSILON
                           || fabs(beta - M_PI) <= 64.0*DBL_EPSILON);
        const bool fastPole = pole && m_fastPoleGamma;
        const int gammaFullCount = fastPole ? 1 : nGamma;

        const bool computeNoShadow = handlerPO->ComputeNoShadow();
    // Convex tracing fixes pruning references from incident branches before
    // traversing internal paths. They do not depend on the depth cap, so a
    // pruned upper trace contains the exact pruned lower prefix too. Output
    // thresholds are recomputed separately for each depth below.
        Arr2D betaM(nAz+1, nZen+1, 4, 4); betaM.ClearArr();
        Arr2D betaM_ns(computeNoShadow ? nAz+1 : 0,
                       computeNoShadow ? nZen+1 : 0,
                       computeNoShadow ? 4 : 0,
                       computeNoShadow ? 4 : 0);
        if (computeNoShadow)
            betaM_ns.ClearArr();

        auto processBlock = [&](BetaBlock &block)
        {
            const int gammaCount = block.gammaCount;
            std::vector<PreparedOrientation> &chunkPrepared = block.prepared;

            for (int jj = 0; jj < gammaCount; ++jj)
            {
                int globalGamma = fastPole ? 0 : (block.gammaStart + jj);
                m_incomingEnergy += block.energies[jj];
                handlerPO->m_outputEnergy += block.outputEnergies[jj];
                handlerPO->m_extinctionCrossSectionOt +=
                    chunkPrepared[jj].extinctionOt;
                handlerPO->m_hasExtinctionOt = true;
                ++count;
                if (m_mpiRank == 0)
                    OutputProgress(nOrientations, count, ib*nGamma+globalGamma, 0,
                                   timer, block.beamCounts[jj]);
            }
            phase1_total += block.phase1;

            // Phase 2: diffraction (OpenMP parallel over this gamma chunk)
            auto tp2 = std::chrono::high_resolution_clock::now();

            if (handlerPO->IsGpuEnabled())
            {
                Arr2D localM(nAz+1, nZen+1, 4, 4); localM.ClearArr();
                Arr2D localM_ns(computeNoShadow ? nAz+1 : 0,
                                computeNoShadow ? nZen+1 : 0,
                                computeNoShadow ? 4 : 0,
                                computeNoShadow ? 4 : 0);
                if (computeNoShadow)
                    localM_ns.ClearArr();
                for (int gpuStart = 0; gpuStart < gammaCount; )
                {
                    int gpuBatchSize = handlerPO->SelectGpuOrientationBatchSize(
                        chunkPrepared, gpuStart, gammaCount - gpuStart);
                    int gpuEnd = std::min(gpuStart + gpuBatchSize, gammaCount);
                    bool ok = handlerPO->IsFftEnabled()
                        ? handlerPO->HandleOrientationsToLocalGpuFftPhi(
                            chunkPrepared, gpuStart, gpuEnd - gpuStart,
                            localM, localM_ns)
                        : handlerPO->HandleOrientationsToLocalGpu(
                            chunkPrepared, gpuStart, gpuEnd - gpuStart,
                            localM, localM_ns);
                    if (!ok)
                    {
                        std::cerr << "ERROR: --gpu requested but GPU diffraction backend "
                                  << "could not process oldauto/random beta block." << std::endl;
                        throw std::runtime_error("GPU diffraction backend failed");
                    }
                    gpuStart = gpuEnd;
                }
                for (int p=0;p<nAz;++p) for (int t=0;t<=nZen;++t) {
                    betaM.insert(p,t,localM(p,t));
                    if (computeNoShadow)
                        betaM_ns.insert(p,t,localM_ns(p,t));
                }
            }
            else
            {
                #pragma omp parallel
                {
                    Arr2D localM(nAz+1, nZen+1, 4, 4); localM.ClearArr();
                    Arr2D localM_ns(computeNoShadow ? nAz+1 : 0,
                                    computeNoShadow ? nZen+1 : 0,
                                    computeNoShadow ? 4 : 0,
                                    computeNoShadow ? 4 : 0);
                    if (computeNoShadow)
                        localM_ns.ClearArr();
                    std::vector<Arr2DC> localJ, localJ_ns;
                    if (handlerPO->isCoh) {
                        Arr2DC t1(nAz+1,nZen+1,2,2); t1.ClearArr(); localJ.push_back(t1);
                        if (computeNoShadow) {
                            Arr2DC t2(nAz+1,nZen+1,2,2); t2.ClearArr(); localJ_ns.push_back(t2);
                        }
                    }
                    #pragma omp for schedule(dynamic, 1)
                    for (int i = 0; i < gammaCount; ++i) {
                        if (!chunkPrepared[i].beams.empty())
                            handlerPO->HandleBeamsToLocal(chunkPrepared[i], localM, localJ,
                                                           (handlerPO->isCoh && computeNoShadow) ? &localJ_ns : nullptr);
                        if (handlerPO->isCoh && !localJ.empty()) {
                            double w = chunkPrepared[i].sinZenith;
                            HandlerPO::AddToMuellerLocal(localJ, w, localM, nAz, nZen);
                            if (computeNoShadow)
                                HandlerPO::AddToMuellerLocal(localJ_ns, w, localM_ns, nAz, nZen);
                            localJ[0].ClearArr();
                            if (computeNoShadow)
                                localJ_ns[0].ClearArr();
                        }
                    }
                    #pragma omp critical
                    { for (int p=0;p<nAz;++p) for (int t=0;t<=nZen;++t) {
                        betaM.insert(p,t,localM(p,t));
                        if (computeNoShadow)
                            betaM_ns.insert(p,t,localM_ns(p,t));
                    } }
                }
            }

            phase2_total += std::chrono::duration<double>(
                std::chrono::high_resolution_clock::now() - tp2).count();
            chunkPrepared.clear(); chunkPrepared.shrink_to_fit();
        };

        const bool pipelineTraceGpu = handlerPO->IsGpuEnabled()
            && !handlerPO->IsFftEnabled()
            && gammaChunk < gammaFullCount
            && !hostMemConservative;
        if (pipelineTraceGpu)
        {
            auto launchPrepare = [&](int start) {
                return std::async(std::launch::async, prepareBetaBlock, ib, start, gammaChunk);
            };

            int gammaStart = 0;
            std::future<BetaBlock> futureBlock = launchPrepare(gammaStart);
            gammaStart += gammaChunk;

            while (true)
            {
                BetaBlock block = futureBlock.get();
                const bool haveNext = gammaStart < gammaFullCount;
                if (haveNext)
                {
                    futureBlock = launchPrepare(gammaStart);
                    gammaStart += gammaChunk;
                }

                processBlock(block);

                if (!haveNext)
                    break;
            }
        }
        else
        {
            for (int gammaStart = 0; gammaStart < gammaFullCount; gammaStart += gammaChunk)
            {
                BetaBlock block = prepareBetaBlock(ib, gammaStart, gammaChunk);
                processBlock(block);
            }
        }

        if (m_mirrorGamma)
        {
            ApplyMirrorGammaMueller(betaM, nAz, nZen);
            if (computeNoShadow)
                ApplyMirrorGammaMueller(betaM_ns, nAz, nZen);
        }

        // Accumulate into global Mueller
        for (int p=0;p<nAz;++p) for (int t=0;t<=nZen;++t) {
            handlerPO->M.insert(p,t,betaM(p,t));
            if (computeNoShadow)
                handlerPO->M_noshadow.insert(p,t,betaM_ns(p,t));
        }

        // --save_betas: write per-beta Mueller (phi-averaged)
        if (m_saveBetas && m_mpiRank == 0)
        {
            auto &sphere = handlerPO->m_sphere;
            matrix *Lp = handlerPO->m_Lp;

            // Per-beta contribution
            std::string fname = betaDir + "/beta_" + std::to_string(ib)
                + "_" + std::to_string((int)RadToDeg(beta)) + "deg.dat";
            std::ofstream bf(fname, std::ios::out);
            bf << std::setprecision(17);
            bf << "# Per-beta Mueller: beta=" << RadToDeg(beta) << " deg, dcos=" << dcos
               << ", " << nGamma << " gamma orientations" << std::endl;
            bf << "ScAngle 2pi*dcos M11 M12 M13 M14 M21 M22 M23 M24 M31 M32 M33 M34 M41 M42 M43 M44";
            for (int iZen = 0; iZen <= nZen; ++iZen) {
                matrix Msum(4,4); Msum.Fill(0.0);
                double radZen = sphere.GetZenith(iZen);
                for (int iAz = 0; iAz < nAz; ++iAz) {
                    double radAz = -iAz * sphere.azinuthStep;
                    matrix m = betaM(iAz, iZen);
                    (*Lp)[1][1] = cos(2*radAz); (*Lp)[1][2] = sin(2*radAz);
                    (*Lp)[2][1] = -(*Lp)[1][2]; (*Lp)[2][2] = (*Lp)[1][1];
                    Msum += m * (*Lp);
                }
                Msum /= nAz;
                double _2PiDcos = sphere.Compute2PiDcos(iZen);
                bf << std::endl << RadToDeg(radZen) << ' ' << _2PiDcos << ' ';
                bf << Msum;
            }
            bf.close();

            // Also write cumulative
            std::string cfname = betaDir + "/cumul_" + std::to_string(ib)
                + "_" + std::to_string((int)RadToDeg(beta)) + "deg.dat";
            std::ofstream cf(cfname, std::ios::out);
            cf << std::setprecision(17);
            cf << "# Cumulative Mueller up to beta=" << RadToDeg(beta) << " deg"
               << " (" << (ib+1)*nGamma << "/" << nOrientations << " orientations)" << std::endl;
            cf << "ScAngle 2pi*dcos M11 M12 M13 M14 M21 M22 M23 M24 M31 M32 M33 M34 M41 M42 M43 M44";
            for (int iZen = 0; iZen <= nZen; ++iZen) {
                matrix Msum(4,4); Msum.Fill(0.0);
                double radZen = sphere.GetZenith(iZen);
                for (int iAz = 0; iAz < nAz; ++iAz) {
                    double radAz = -iAz * sphere.azinuthStep;
                    matrix m = handlerPO->M(iAz, iZen);
                    (*Lp)[1][1] = cos(2*radAz); (*Lp)[1][2] = sin(2*radAz);
                    (*Lp)[2][1] = -(*Lp)[1][2]; (*Lp)[2][2] = (*Lp)[1][1];
                    Msum += m * (*Lp);
                }
                Msum /= nAz;
                double _2PiDcos = sphere.Compute2PiDcos(iZen);
                cf << std::endl << RadToDeg(radZen) << ' ' << _2PiDcos << ' ';
                cf << Msum;
            }
            cf.close();
        }

        if (oldautoCheckpoint && m_mpiRank == 0)
        {
            SaveOldautoCheckpoint(oldautoCkptPath,
                                  handlerPO->M, handlerPO->M_noshadow,
                                  m_incomingEnergy, handlerPO->m_outputEnergy,
                                  handlerPO->m_extinctionCrossSectionOt,
                                  handlerPO->m_hasExtinctionOt,
                                  ib + 1, nBeta, nGamma,
                                  oldautoParamHash, nAz + 1, nZen + 1,
                                  handlerPO->ComputeNoShadow());
            std::ostringstream line;
            struct stat st;
            const bool haveStat = stat(oldautoCkptPath.c_str(), &st) == 0;
            line << "Oldauto checkpoint v2 saved: beta " << (ib + 1)
                 << "/" << nBeta
                 << ", orient " << ((long long)(ib + 1) * nGamma)
                 << "/" << nOrientations
                 << ", noShadow=" << (handlerPO->ComputeNoShadow() ? 1 : 0);
            if (haveStat)
                line << ", size=" << (st.st_size / (1024 * 1024)) << " MB";
            line << " -> " << oldautoCkptPath;
            std::cout << line.str() << std::endl;
            AppendTextLog(line.str() + "\n");
        }
    }

    MPI_ReduceMueller(handlerPO, nAz, nZen, m_incomingEnergy, m_mpiRank);

    EraseConsoleLine(60);
    if (m_mpiRank == 0) {
        std::ostringstream line;
        line << "Sequential tracing completed: " << count << "/" << nOrientations
             << " trace calls, phase1=" << std::fixed << std::setprecision(2)
             << phase1_total << " s";
        std::cout << line.str() << std::endl;
        AppendTextLog(line.str() + "\n");
        std::cout << "Phase 1 (tracing): " << std::fixed << std::setprecision(2) << phase1_total << " s" << std::endl;
        std::cout << "Phase 2 (diffraction, "
                  << (handlerPO->IsGpuEnabled() ? "CUDA" : "OpenMP")
                  << "): " << phase2_total << " s" << std::endl;
        std::cout << "Total: " << phase1_total + phase2_total << " s" << std::endl;
        if (m_saveBetas)
            std::cout << "Saved " << nBeta << " beta files to " << betaDir << "/" << std::endl;

        m_handler->WriteTotalMatricesToFile(m_resultDirName);
        m_handler->WriteMatricesToFile(m_resultDirName, m_incomingEnergy);
        if (handlerPO->ComputeNoShadow())
        {
            std::swap(handlerPO->M, handlerPO->M_noshadow);
            std::string nsName = m_resultDirName + "_noshadow";
            handlerPO->WriteMatricesToFile(nsName, m_incomingEnergy);
            std::swap(handlerPO->M, handlerPO->M_noshadow);
        }
        OutputStatisticsPO(timer, nOrientations, m_resultDirName);
        if (oldautoCheckpoint)
            std::remove(oldautoCkptPath.c_str());
    }
}


void TracerPOTotal::TraceMonteCarlo(const AngleRange &betaRange,
                                    const AngleRange &gammaRange,
                                    int nOrientations)
{
    // Generate random orientations, then use same chunked+OpenMP pipeline
    std::vector<std::pair<double,double>> orientations;
    std::vector<double> weights;

    unsigned int lo, hi;
    asm volatile("rdtsc" : "=a"(lo), "=d"(hi));
    srand(lo ^ hi);

    const double betaSpan = betaRange.max - betaRange.min;
    const double betaIntegral = 2.0
        * sin(0.5*(betaRange.min + betaRange.max))
        * sin(0.5*(betaRange.max - betaRange.min));
    const double betaWeightNorm = (fabs(betaIntegral) > DBL_EPSILON)
        ? betaSpan / (betaIntegral * nOrientations)
        : 0.0;

    for (int i = 0; i < nOrientations; ++i)
    {
        double beta = betaRange.min + RandomDouble(0, 1) * betaSpan;
        double gamma = gammaRange.min + RandomDouble(0, 1) * (gammaRange.max - gammaRange.min);
        orientations.push_back({beta, gamma});
        weights.push_back(sin(beta) * betaWeightNorm);
    }

    std::cout << "Monte Carlo: " << nOrientations << " orientations" << std::endl;

    CalcTimer timer;
    timer.Start();
    if (m_mpiRank == 0) OutputStartTime(timer);

    m_handler->SetNormIndex(1);

    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO) { std::cerr << "Error: not HandlerPO" << std::endl; return; }
    const bool computeNoShadow = handlerPO->ComputeNoShadow();


    m_incomingEnergy = 0;
    handlerPO->m_outputEnergy = 0;
    handlerPO->m_extinctionCrossSectionOt = 0;
    handlerPO->m_hasExtinctionOt = false;
    handlerPO->M.ClearArr();
    handlerPO->M_noshadow.ClearArr();
    handlerPO->CleanJ();

    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;

    // MPI split
    int myStart = m_mpiRank * nOrientations / m_mpiSize;
    int myEnd = (m_mpiRank + 1) * nOrientations / m_mpiSize;
    // Chunked + OpenMP (same as TraceRandom)
    std::vector<Beam> outBeams;
    for (int i = myStart; i < myEnd; ++i)
    {
        m_particle->Rotate(orientations[i].first, orientations[i].second, 0);
        if (!shadowOff) m_scattering->FormShadowBeam(outBeams);
        bool ok = m_scattering->ScatterLight(0, 0, outBeams);

        if (ok)
        {
            PreparedOrientation prepared;
            handlerPO->PrepareBeams(outBeams, weights[i], prepared);

            std::vector<Arr2DC> localJ, localJ_ns;
            if (handlerPO->isCoh) {
                Arr2DC t1(nAz+1,nZen+1,2,2); t1.ClearArr(); localJ.push_back(t1);
                Arr2DC t2(nAz+1,nZen+1,2,2); t2.ClearArr(); localJ_ns.push_back(t2);
            }
            handlerPO->HandleBeamsToLocal(prepared, handlerPO->M, localJ,
                                           handlerPO->isCoh ? &localJ_ns : nullptr);
            if (handlerPO->isCoh && !localJ.empty()) {
                HandlerPO::AddToMuellerLocal(localJ, prepared.sinZenith,
                                              handlerPO->M, nAz, nZen);
                if (computeNoShadow)
                    HandlerPO::AddToMuellerLocal(localJ_ns, prepared.sinZenith,
                                                  handlerPO->M_noshadow, nAz, nZen);
            }
        }
        m_incomingEnergy += m_scattering->GetIncedentEnergy() * weights[i];
        outBeams.clear();
    }

    MPI_ReduceMueller(handlerPO, nAz, nZen, m_incomingEnergy, m_mpiRank);

    if (m_mpiRank == 0) {
        m_handler->WriteTotalMatricesToFile(m_resultDirName);
        m_handler->WriteMatricesToFile(m_resultDirName, m_incomingEnergy);
        if (handlerPO->ComputeNoShadow())
        {
            std::swap(handlerPO->M, handlerPO->M_noshadow);
            std::string nsName = m_resultDirName + "_noshadow";
            handlerPO->WriteMatricesToFile(nsName, m_incomingEnergy);
            std::swap(handlerPO->M, handlerPO->M_noshadow);
        }
        OutputStatisticsPO(timer, nOrientations, m_resultDirName);
    }
}

void TracerPOTotal::TraceFromFile(const std::string &orientFile,
                                   bool parallelTrace, bool deduplicateOrientations)
{
    std::vector<EulerOrientationRadians> orientations =
        ReadOrientationFileDegrees(orientFile);
    const int inputOrientations = (int)orientations.size();
    std::vector<double> orientationWeights(inputOrientations, 1.0 / inputOrientations);
    if (deduplicateOrientations)
    {
        std::map<std::pair<double, double>, size_t> indices;
        std::vector<EulerOrientationRadians> unique;
        std::vector<int> multiplicities;
        for (const EulerOrientationRadians &value : orientations)
        {
            const std::pair<double, double> key(value.beta, value.gamma);
            const auto found = indices.find(key);
            if (found == indices.end())
            {
                indices[key] = unique.size();
                unique.push_back(value);
                multiplicities.push_back(1);
            }
            else
            {
                ++multiplicities[found->second];
            }
        }
        orientations.swap(unique);
        orientationWeights.clear();
        for (int count : multiplicities)
            orientationWeights.push_back((double)count / inputOrientations);
        if (m_mpiRank == 0)
            std::cout << "Exact orientation duplicates: " << inputOrientations
                      << " entries -> " << orientations.size()
                      << " traces; summed weights preserved" << std::endl;
    }
    const int nOrientations = (int)orientations.size();

    CalcTimer timer;
    timer.Start();
    OutputStartTime(timer);

    m_handler->SetNormIndex(1);

    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in TraceFromFile" << std::endl;
        throw std::exception();
    }
    const bool computeNoShadow = handlerPO->ComputeNoShadow();

    m_incomingEnergy = 0;
    handlerPO->m_outputEnergy = 0;
    handlerPO->m_extinctionCrossSectionOt = 0;
    handlerPO->m_hasExtinctionOt = false;
    handlerPO->M.ClearArr();
    handlerPO->M_noshadow.ClearArr();
    handlerPO->CleanJ();

    // Mutable tracing state is worker-local when parallel tracing is enabled.
    // Prepared orientations remain immutable during diffraction. Both stages
    // retain the same orientation weights and coherent per-particle amplitudes.
    // =========================================================================
    // Chunked streaming: process orientations in chunks to limit memory.
    // Each chunk: optional parallel tracing, then parallel diffraction.
    // Memory: O(chunkSize * beams_per_orient * sizeof(PreparedBeam)).
    //
    // Chunk size starts with a small pilot and is selected from measured
    // PreparedOrientation allocations and the current host-memory budget.
    // =========================================================================
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;

    // Start with a small pilot. After every chunk, measure the actual nested
    // PreparedBeam allocations and resize the next chunk conservatively.
    const long long availMemBytes =
        EffectiveMemAvailableMb() * 1024LL * 1024LL;
    int nThreads = 1;
    #pragma omp parallel
    {
        #pragma omp single
        nThreads = omp_get_num_threads();
    }
    PreparedChunkController memoryChunks(std::min(4096, nOrientations));

    std::cerr << "Memory: " << availMemBytes / (1024*1024) << " MB available, "
              << "adaptive prepared-orientation chunks (pilot "
              << memoryChunks.Next(nOrientations) << "), "
              << nThreads << " threads" << std::endl;

    double phase1_total = 0, phase2_total = 0;

    std::vector<Beam> outBeams;
    long long count = 0;

    // Checkpoint is opt-in because frequent binary dumps add avoidable I/O
    // overhead to ordinary orientation-file runs.
    std::string ckptPath = m_resultDirName + "_checkpoint.bin";
    unsigned long paramHash = HashParams(m_scattering->m_wave, *m_particle,
        m_scattering->GetMaxReflections(), nOrientations, nAz, nZen);
    MixHashInt(paramHash, computeNoShadow ? 1 : 0);
    MixHashInt(paramHash, m_scattering->UsesSurfaceShadow() ? 1 : 0);
    for (const auto &bg : orientations)
    {
        paramHash ^= std::hash<double>{}(bg.beta)
            + 0x9e3779b9 + (paramHash << 6) + (paramHash >> 2);
        paramHash ^= std::hash<double>{}(bg.gamma)
            + 0x9e3779b9 + (paramHash << 6) + (paramHash >> 2);
    }
    if (deduplicateOrientations)
    {
        // Equal unique nodes can represent different distributions of repeats.
        // Include their weights so a checkpoint cannot silently change the rule.
        MixHashInt(paramHash, inputOrientations);
        for (double weight : orientationWeights)
            paramHash ^= std::hash<double>{}(weight)
                + 0x9e3779b9 + (paramHash << 6) + (paramHash >> 2);
    }
    int resumeOrientation = 0;
    if (m_enableCheckpoint)
    {
        int completedOrient = 0;
        if (LoadCheckpoint(ckptPath, handlerPO->M, handlerPO->M_noshadow,
                           m_incomingEnergy, handlerPO->m_outputEnergy,
                           completedOrient, nOrientations, paramHash,
                           computeNoShadow))
        {
            resumeOrientation = completedOrient;
            count = completedOrient;
            if (m_mpiRank == 0)
                std::cout << "*** RESUMED from checkpoint: " << completedOrient
                          << "/" << nOrientations << " orientations" << std::endl;
        }
    }

    for (int iStart = resumeOrientation; iStart < nOrientations; )
    {
        const int thisChunkSize = memoryChunks.Next(nOrientations - iStart);
        const int iEnd = iStart + thisChunkSize;

        // Phase 1: trace and preprocess this chunk
        auto t_p1 = std::chrono::high_resolution_clock::now();

        std::vector<PreparedOrientation> chunkPrepared;
        try
        {
            chunkPrepared.resize(thisChunkSize);
        }
        catch (const std::bad_alloc &)
        {
            throw std::runtime_error(
                "cannot allocate the prepared-orientation pilot chunk"
                "\n  Fix: reduce --orientation-chunk, reduce the scattering "
                "grid, or raise MBS_HOST_MEM_BUDGET_MB.");
        }

        if (parallelTrace && nThreads > 1)
        {
            std::vector<double> incoming(thisChunkSize, 0.0);
            std::vector<double> outgoing(thisChunkSize, 0.0);
            ParallelExceptionState parallelError;
            #pragma omp parallel
            {
                std::unique_ptr<Particle> localParticle;
                std::unique_ptr<Scattering> localScatter;
                std::unique_ptr<HandlerPO> localHandler;
                std::vector<Beam> localBeams;
                try
                {
                    localParticle.reset(new Particle(*m_particle));
                    localScatter.reset(m_scattering->CloneFor(
                        localParticle.get(), &m_incidentLight));
                    localHandler.reset(new HandlerPO(localParticle.get(),
                        &m_incidentLight, handlerPO->nTheta, m_scattering->m_wave));
                    localHandler->ConfigureForThreadLocalPrepare(
                        *handlerPO, localScatter.get());
                }
                catch (...)
                {
                    parallelError.Capture();
                }

                #pragma omp for schedule(dynamic, 1)
                for (int i = 0; i < thisChunkSize; ++i)
                {
                    if (parallelError.Failed())
                        continue;
                    try
                    {
                        const int idx = iStart + i;
                        localParticle->Rotate(orientations[idx].beta,
                                              orientations[idx].gamma, 0);
                        if (!shadowOff)
                            localScatter->FormShadowBeam(localBeams);
                        const bool ok = localScatter->ScatterLight(0, 0, localBeams);
                        incoming[i] = localScatter->GetIncedentEnergy() * orientationWeights[idx];
                        localHandler->m_outputEnergy = 0.0;
                        if (ok)
                            localHandler->PrepareBeams(localBeams, orientationWeights[idx],
                                                       chunkPrepared[i]);
                        else
                            chunkPrepared[i].sinZenith = orientationWeights[idx];
                        outgoing[i] = localHandler->m_outputEnergy;
                        localBeams.clear();
                    }
                    catch (...)
                    {
                        parallelError.Capture();
                    }
                }
            }
            parallelError.Rethrow();
            // Match the serial orientation order for scalar diagnostic sums.
            for (int i = 0; i < thisChunkSize; ++i)
            {
                m_incomingEnergy += incoming[i];
                handlerPO->m_outputEnergy += outgoing[i];
                handlerPO->m_extinctionCrossSectionOt += chunkPrepared[i].extinctionOt;
                handlerPO->m_hasExtinctionOt = true;
                if (m_mpiRank == 0)
                    OutputProgress(nOrientations, count + 1, iStart + i, 0,
                                   timer, chunkPrepared[i].beams.size());
                ++count;
            }
        }
        else
        {
            for (int i = 0; i < thisChunkSize; ++i)
            {
                int idx = iStart + i;
                m_particle->Rotate(orientations[idx].beta, orientations[idx].gamma, 0);

                if (!shadowOff)
                    m_scattering->FormShadowBeam(outBeams);

                bool ok = m_scattering->ScatterLight(0, 0, outBeams);

                if (ok)
                    handlerPO->PrepareBeams(outBeams, orientationWeights[idx], chunkPrepared[i]);
                else
                    chunkPrepared[i].sinZenith = orientationWeights[idx];

                m_incomingEnergy += m_scattering->GetIncedentEnergy() * orientationWeights[idx];
                if (m_mpiRank == 0) OutputProgress(nOrientations, count + 1, iStart + i, 0, timer, outBeams.size());
                outBeams.clear();
                ++count;
            }
        }

        auto t_p1_end = std::chrono::high_resolution_clock::now();
        phase1_total += std::chrono::duration<double>(t_p1_end - t_p1).count();

        // Phase 2: parallel diffraction for this chunk
        auto t_p2 = std::chrono::high_resolution_clock::now();

        #pragma omp parallel
        {
            Arr2D localM(nAz + 1, nZen + 1, 4, 4);
            localM.ClearArr();
            Arr2D localM_ns(nAz + 1, nZen + 1, 4, 4); // no-shadow
            localM_ns.ClearArr();

            std::vector<Arr2DC> localJ, localJ_ns;
            if (handlerPO->isCoh)
            {
                Arr2DC tmp(nAz + 1, nZen + 1, 2, 2);
                tmp.ClearArr();
                localJ.push_back(tmp);
                Arr2DC tmp2(nAz + 1, nZen + 1, 2, 2);
                tmp2.ClearArr();
                localJ_ns.push_back(tmp2);
            }

            #pragma omp for schedule(dynamic, 1)
            for (int i = 0; i < thisChunkSize; ++i)
            {
                if (!chunkPrepared[i].beams.empty())
                {
                    handlerPO->HandleBeamsToLocal(chunkPrepared[i], localM, localJ,
                                                   handlerPO->isCoh ? &localJ_ns : nullptr);
                }

                if (handlerPO->isCoh && !localJ.empty())
                {
                    double w = chunkPrepared[i].sinZenith;
                    HandlerPO::AddToMuellerLocal(localJ, w, localM, nAz, nZen);
                    if (computeNoShadow)
                        HandlerPO::AddToMuellerLocal(
                            localJ_ns, w, localM_ns, nAz, nZen);
                    localJ[0].ClearArr();
                    localJ_ns[0].ClearArr();
                }
            }

            #pragma omp critical
            {
                for (int p = 0; p < nAz; ++p)
                    for (int t = 0; t <= nZen; ++t)
                    {
                        handlerPO->M.insert(p, t, localM(p, t));
                        if (computeNoShadow)
                            handlerPO->M_noshadow.insert(
                                p, t, localM_ns(p, t));
                    }
            }
        } // end omp parallel

        auto t_p2_end = std::chrono::high_resolution_clock::now();
        phase2_total += std::chrono::duration<double>(t_p2_end - t_p2).count();

        memoryChunks.Update(chunkPrepared, "Orientation-file", m_mpiRank);

        // Free chunk memory immediately
        chunkPrepared.clear();
        chunkPrepared.shrink_to_fit();

        // Save checkpoint after each chunk.
        if (m_enableCheckpoint && m_mpiRank == 0) {
            SaveCheckpoint(ckptPath, handlerPO->M, handlerPO->M_noshadow,
                           m_incomingEnergy, handlerPO->m_outputEnergy,
                           iEnd, nOrientations, paramHash, nAz+1, nZen+1,
                           computeNoShadow);
        }
        iStart = iEnd;
    }

    EraseConsoleLine(60);
    if (m_mpiRank == 0)
    {
        std::ostringstream line;
        line << (parallelTrace && nThreads > 1
            ? "Parallel tracing completed: " : "Sequential tracing completed: ") << count << "/" << nOrientations
             << " trace calls, phase1=" << std::fixed << std::setprecision(2)
             << phase1_total << " s";
        std::cout << line.str() << std::endl;
        AppendTextLog(line.str() + "\n");
    }
    std::cout << "Phase 1 (tracing + preprocessing): " << std::fixed
              << std::setprecision(2) << phase1_total << " s" << std::endl;

    std::cout << "Phase 2 (diffraction, OpenMP): " << std::fixed
              << std::setprecision(2) << phase2_total << " s" << std::endl;
    std::cout << "Total: " << phase1_total + phase2_total << " s" << std::endl;

    m_handler->WriteTotalMatricesToFile(m_resultDirName);
    m_handler->WriteMatricesToFile(m_resultDirName, m_incomingEnergy);

    // Write no-shadow Mueller matrix (swap M <-> M_noshadow temporarily)
    {
        HandlerPO *hp = dynamic_cast<HandlerPO*>(m_handler);
        if (hp && hp->ComputeNoShadow()) {
            std::swap(hp->M, hp->M_noshadow);
            std::string nsName = m_resultDirName + "_noshadow";
            hp->WriteMatricesToFile(nsName, m_incomingEnergy);
            std::swap(hp->M, hp->M_noshadow); // swap back
        }
    }

    OutputStatisticsPO(timer, nOrientations, m_resultDirName);

    // Remove checkpoint on successful completion.
    if (m_enableCheckpoint)
        std::remove(ckptPath.c_str());
}

void TracerPOTotal::TraceFromFileMultiSize(const std::string &orientFile,
                                            const std::vector<double> &x_sizes,
                                            double /*x_ref*/)
{
    const std::vector<EulerOrientationRadians> orientations =
        ReadOrientationFileDegrees(orientFile);
    const int nOrientations = (int)orientations.size();

    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in TraceFromFileMultiSize" << std::endl;
        throw std::exception();
    }
    // D_ref = maximal dimension of the particle as traced.
    // The particle is already set to x_ref size by the caller.
    double D_ref = m_particle->MaximalDimention();

    CalcTimer timer;
    long long count = 0;
    std::vector<Beam> outBeams;
    timer.Start();
    OutputStartTime(timer);

    double weight = 1.0 / nOrientations;

    // Phase 1: Trace and cache
    BeamCache cache;
    cache.D_ref = D_ref;
    cache.orientations.resize(nOrientations);

    auto t_cache_start = std::chrono::high_resolution_clock::now();

    for (int i = 0; i < nOrientations; ++i)
    {
        double beta  = orientations[i].beta;
        double gamma = orientations[i].gamma;

        m_particle->Rotate(beta, gamma, 0);

        if (!shadowOff)
        {
            m_scattering->FormShadowBeam(outBeams);
        }

        bool ok = m_scattering->ScatterLight(0, 0, outBeams);

        double incomingE = m_scattering->GetIncedentEnergy() * weight;

        if (ok)
        {
            handlerPO->CacheBeams(outBeams, weight, D_ref, incomingE,
                                   cache.orientations[i]);
        }
        else
        {
            cache.orientations[i].weight = weight;
            cache.orientations[i].incomingEnergy = incomingE;
            if (m_mpiRank == 0) std::cout << std::endl << "Orientation " << i
                      << " (beta=" << RadToDeg(beta) << " deg, gamma="
                      << RadToDeg(gamma) << " deg) has been skipped!!!"
                      << std::endl;
        }

        OutputProgress(nOrientations, count + 1, i, 0, timer, outBeams.size());
        outBeams.clear();
        ++count;
    }

    auto t_cache_end = std::chrono::high_resolution_clock::now();
    double cache_sec = std::chrono::duration<double>(t_cache_end - t_cache_start).count();

    EraseConsoleLine(60);
    if (m_mpiRank == 0) std::cout << "Phase 1 (tracing): 100%" << std::endl;
    if (m_mpiRank == 0) std::cout << "Cached " << cache.totalBeams() << " beams from "
              << nOrientations << " orientations in " << cache_sec << " s" << std::endl;

    // Phase 2: Compute diffraction for all sizes
    auto t_diff_start = std::chrono::high_resolution_clock::now();

    std::vector<Arr2D> results_M;
    std::vector<double> results_energy;
    handlerPO->ComputeFromCache(cache, x_sizes, results_M, results_energy);

    auto t_diff_end = std::chrono::high_resolution_clock::now();
    double diff_sec = std::chrono::duration<double>(t_diff_end - t_diff_start).count();

    std::cout << "Phase 2 (diffraction for " << x_sizes.size() << " sizes): "
              << diff_sec << " s" << std::endl;
    std::cout << "Total: " << cache_sec + diff_sec << " s" << std::endl;

    // Write results for each size
    std::string baseName = m_resultDirName;

    // Save original M, write each size's result
    Arr2D &origM = handlerPO->M;

    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        // Swap in this size's Mueller matrix
        Arr2D savedM = origM;
        origM = results_M[s];
        m_incomingEnergy = results_energy[s];

        // Write with size suffix
        std::string sizeName = baseName + "_x" + SizeFileLabel(x_sizes[s]);
        handlerPO->WriteMatricesToFile(sizeName, m_incomingEnergy);

        // Also write in HandlerPOTotal format
        // Write the azimuth-averaged format
        {
            std::ofstream outFile(sizeName + ".dat", std::ios::out);
            outFile << std::setprecision(17);
            outFile << "ScAngle 2pi*dcos "
                    "M11 M12 M13 M14 "
                    "M21 M22 M23 M24 "
                    "M31 M32 M33 M34 "
                    "M41 M42 M43 M44";

            auto &sphere = handlerPO->m_sphere;
            matrix *Lp = handlerPO->m_Lp;
            int nZen = sphere.nZenith;
            int nAz = sphere.nAzimuth;

            for (int iZen = 0; iZen <= nZen; ++iZen)
            {
                matrix Msum(4, 4);
                Msum.Fill(0.0);
                double radZen = sphere.GetZenith(iZen);

                for (int iAz = 0; iAz < nAz; ++iAz)
                {
                    double radAz = -iAz * sphere.azinuthStep;
                    matrix m = results_M[s](iAz, iZen);

                    (*Lp)[1][1] = cos(2*radAz);
                    (*Lp)[1][2] = sin(2*radAz);
                    (*Lp)[2][1] = -(*Lp)[1][2];
                    (*Lp)[2][2] = (*Lp)[1][1];

                    if (PoleMueller::IsForward(radZen)
                        || PoleMueller::IsBackward(radZen))
                        Msum += m;
                    else
                        Msum += m * (*Lp);
                }

                double _2Pi_dcos = sphere.Compute2PiDcos(iZen);

                Msum /= nAz;
                if (PoleMueller::IsBackward(radZen))
                    PoleMueller::ApplyBackward(Msum);
                else if (PoleMueller::IsForward(radZen))
                    PoleMueller::ApplyForward(Msum);
                outFile << std::endl << RadToDeg(radZen) << ' ' << _2Pi_dcos << ' ';
                outFile << Msum;
            }
            outFile.close();
        }

        // Restore
        origM = savedM;
    }

    std::cout << "Results written to " << baseName << "_x*.dat" << std::endl;
}

void TracerPOTotal::TraceRandomMultiSize(const AngleRange &betaRange,
                                          const AngleRange &gammaRange,
                                          const std::vector<double> &x_sizes,
                                          const std::vector<std::string> &labels)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in TraceRandomMultiSize" << std::endl;
        throw std::exception();
    }
    if (x_sizes.empty())
        return;
    if (x_sizes.size() > 32)
    {
        std::cerr << "ERROR: shared multikeq currently supports at most 32 sizes per run "
                  << "(got " << x_sizes.size() << "). Split the range." << std::endl;
        throw std::runtime_error("too many multikeq sizes");
    }
    if (m_mpiSize > 1)
    {
        std::cerr << "ERROR: shared multikeq cache mode is single-process only for now." << std::endl;
        throw std::runtime_error("shared multikeq does not support MPI");
    }

    int nGamma = gammaRange.number;
    const bool betaMidpoint = OldautoBetaMidpointEnabled() && !m_fastPoleGamma;
    int nBeta = OldautoBetaCount(betaRange, betaMidpoint);
    int nOrientations = nBeta * nGamma;
    int betaNorm = (m_symmetry.beta < M_PI_2 + 64.0*DBL_EPSILON
                    && m_symmetry.beta > M_PI_2 - 64.0*DBL_EPSILON) ? 1 : 2;
    double normGamma = gammaRange.number * betaNorm;
    const bool gammaStagger = OldautoGammaStaggerEnabled();
    double D_ref = m_particle->MaximalDimention();
    double x_ref = M_PI * D_ref / m_scattering->m_wave;
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;

    std::cout << "Shared multikeq: trace once on " << nBeta << " x " << nGamma
              << " = " << nOrientations << " orientations, then diffract "
              << x_sizes.size() << " sizes" << std::endl;
    std::cout << "  D_ref=" << D_ref << ", x_ref=" << x_ref
              << ", backend=" << (handlerPO->IsGpuEnabled()
                    ? (handlerPO->IsFftEnabled() ? "CUDA FFT" : "CUDA")
                    : "OpenMP") << std::endl;

    CalcTimer timer;
    timer.Start();
    OutputStartTime(timer);

    int nThreads = 1;
#ifdef _OPENMP
    #pragma omp parallel
    {
        #pragma omp single
        nThreads = omp_get_num_threads();
    }
#endif
    std::cout << "Shared multikeq Phase 1: trace/prepare with "
              << nThreads << " OpenMP threads"
              << (gammaStagger ? "; gamma stagger enabled" : "")
              << (betaMidpoint ? "; beta midpoint enabled" : "")
              << (!betaMidpoint && m_fastPoleGamma ? "; beta endpoints enabled for --pole" : "")
              << std::endl;

    auto t1 = std::chrono::high_resolution_clock::now();
    long long count = 0;
    double phase1 = 0.0;
    double phase2 = 0.0;
    const bool computeNoShadow = handlerPO->ComputeNoShadow();
    std::vector<Arr2D> results_M;
    std::vector<Arr2D> results_M_ns;
    std::vector<double> results_energy(x_sizes.size(), 0.0);
    std::vector<double> results_output_energy(x_sizes.size(), 0.0);
    std::vector<double> results_ext_ot(x_sizes.size(), 0.0);
    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        results_M.push_back(Arr2D(nAz + 1, nZen + 1, 4, 4));
        results_M.back().ClearArr();
        if (computeNoShadow)
        {
            results_M_ns.push_back(Arr2D(nAz + 1, nZen + 1, 4, 4));
            results_M_ns.back().ClearArr();
        }
    }

    int sharedBetaGroup = 1;
    if (const char *env = std::getenv("MBS_SHARED_BETA_GROUP"))
    {
        char *end = nullptr;
        long value = std::strtol(env, &end, 10);
        if (end && *end == '\0' && value > 0)
            sharedBetaGroup = (int)std::min<long>(value, nBeta);
    }
    else if (nThreads > 1 && nBeta > 1)
    {
        // A single beta block has only nGamma independent trace tasks. For
        // non-convex particles dynamic scheduling still leaves a long serial
        // tail when a few hard orientations split many beams. Group a few beta
        // blocks by default so OpenMP has enough independent orientations while
        // keeping prepared-beam memory bounded.
        int autoGroup = std::max(1, nThreads / 4);
        autoGroup = std::min(autoGroup, 4);
        autoGroup = std::min(autoGroup, nBeta);

        const int maxGroupOrient = std::max(nGamma, nThreads * 96);
        while (autoGroup > 1 && autoGroup * nGamma > maxGroupOrient)
            --autoGroup;

        sharedBetaGroup = autoGroup;
    }
    if (m_mpiRank == 0)
    {
        std::cout << "Shared multikeq beta grouping: " << sharedBetaGroup
                  << " beta block"
                  << (sharedBetaGroup == 1 ? "" : "s")
                  << " per diffraction pass";
        if (!std::getenv("MBS_SHARED_BETA_GROUP"))
            std::cout << " (auto; set MBS_SHARED_BETA_GROUP to override)";
        std::cout << std::endl;
    }

    int sharedOrientChunk = sharedBetaGroup * nGamma;
    bool orientChunkFromEnv = false;
    if (const char *env = std::getenv("MBS_SHARED_ORIENT_CHUNK"))
    {
        char *end = nullptr;
        long value = std::strtol(env, &end, 10);
        if (end && *end == '\0' && value > 0)
        {
            sharedOrientChunk = (int)std::min<long>(value, nOrientations);
            orientChunkFromEnv = true;
        }
    }
    else if (handlerPO->IsGpuEnabled())
    {
        // Keep GPU diffraction passes large enough to amortize launch,
        // transfer, and FFT interpolation overhead. The GPU backend still
        // splits this chunk internally by available VRAM.
        int autoChunk = handlerPO->ComputeNoShadow() ? 1024 : 4096;
        sharedOrientChunk = std::min(autoChunk, nOrientations);
    }
    sharedOrientChunk = std::max(1, std::min(sharedOrientChunk, nOrientations));
    if (m_mpiRank == 0)
    {
        std::cout << "Shared multikeq global scheduler: chunks of "
                  << sharedOrientChunk << " orientations";
        if (!orientChunkFromEnv)
            std::cout << " (auto; set MBS_SHARED_ORIENT_CHUNK to override)";
        std::cout << std::endl;
    }
    int debugOrientBegin = 0;
    int debugOrientEnd = nOrientations;
    if (const char *env = std::getenv("MBS_DEBUG_ORIENT_BEGIN"))
    {
        char *end = nullptr;
        long value = std::strtol(env, &end, 10);
        if (end && *end == '\0' && value >= 0 && value < nOrientations)
            debugOrientBegin = (int)value;
    }
    if (const char *env = std::getenv("MBS_DEBUG_ORIENT_END"))
    {
        char *end = nullptr;
        long value = std::strtol(env, &end, 10);
        if (end && *end == '\0' && value > debugOrientBegin
            && value <= nOrientations)
            debugOrientEnd = (int)value;
    }
    if (m_mpiRank == 0
        && (debugOrientBegin != 0 || debugOrientEnd != nOrientations))
    {
        std::cout << "DEBUG: limiting shared multikeq orientations to ["
                  << debugOrientBegin << ", " << debugOrientEnd
                  << ") via MBS_DEBUG_ORIENT_BEGIN/END" << std::endl;
    }

    bool sharedPipeline = false;
    if (const char *env = std::getenv("MBS_SHARED_PIPELINE"))
        sharedPipeline = (std::atoi(env) != 0);
    if (m_mpiRank == 0 && sharedPipeline)
        std::cout << "Shared multikeq pipeline: CPU tracing of the next beta group "
                  << "overlaps current GPU diffraction" << std::endl;
    const bool sharedGpuExplicitScale =
        handlerPO->IsGpuEnabled()
        && std::getenv("MBS_SHARED_GPU_EXPLICIT_SCALE")
        && std::atoi(std::getenv("MBS_SHARED_GPU_EXPLICIT_SCALE")) != 0;
    if (m_mpiRank == 0 && sharedGpuExplicitScale)
        std::cout << "Shared multikeq GPU: explicit CPU scaling enabled "
                  << "(MBS_SHARED_GPU_EXPLICIT_SCALE=1)" << std::endl;
    const char *multiKEnv = std::getenv("MBS_GPU_MULTI_K_FULL");
#if defined(USE_CUDA) && defined(MBS_GPU_FP64)
    const bool autoMultiK = handlerPO->isCoh && !handlerPO->IsFftEnabled()
        && x_sizes.size() >= 2 && x_sizes.size() <= 32;
#else
    const bool autoMultiK = false;
#endif
    const bool sharedGpuMultiKFull =
        handlerPO->IsGpuEnabled() && !computeNoShadow && !sharedGpuExplicitScale
        && (multiKEnv ? std::atoi(multiKEnv) != 0 : autoMultiK);
    if (m_mpiRank == 0 && sharedGpuMultiKFull)
        std::cout << "Shared multikeq GPU: fused multi-k kernel "
                  << "enabled" << std::endl;
    HandlerPO prepareTemplate(m_particle, &m_incidentLight,
                              handlerPO->nTheta, m_scattering->m_wave);
    prepareTemplate.ConfigureForThreadLocalPrepare(*handlerPO, m_scattering);
    m_scattering->PrepareForParallelTrace();

    struct SharedGroupData
    {
        int orientStart = 0;
        int orientEnd = 0;
        int groupOrient = 0;
        std::vector<PreparedOrientation> prepared;
        std::vector<double> energies;
        std::vector<double> outputEnergies;
        std::vector<int> beamCounts;
        double traceSeconds = 0.0;
    };

    auto traceGroup = [&](int orientStart) -> SharedGroupData
    {
        SharedGroupData group;
        group.orientStart = orientStart;
        group.orientEnd = std::min(debugOrientEnd, orientStart + sharedOrientChunk);
        group.groupOrient = group.orientEnd - group.orientStart;
        group.prepared.resize(group.groupOrient);
        group.energies.assign(group.groupOrient, 0.0);
        group.outputEnergies.assign(group.groupOrient, 0.0);
        group.beamCounts.assign(group.groupOrient, 0);

        auto groupTraceStart = std::chrono::high_resolution_clock::now();
        ParallelExceptionState parallelError;

        #pragma omp parallel
        {
            Particle localParticle = *m_particle;
            Scattering *localScatter = m_scattering->CloneFor(&localParticle, &m_incidentLight);
            HandlerPO localHandler(&localParticle, &m_incidentLight,
                                   handlerPO->nTheta, m_scattering->m_wave);
            localHandler.ConfigureForThreadLocalPrepare(prepareTemplate, localScatter);
            std::vector<Beam> localBeams;

            #pragma omp for schedule(dynamic, 1)
            for (int localIndex = 0; localIndex < group.groupOrient; ++localIndex)
            {
                if (parallelError.Failed())
                    continue;
                try
                {
                const int globalIndex = group.orientStart + localIndex;
                const int ib = globalIndex / nGamma;
                const int jg = globalIndex - ib * nGamma;
                const int gi = localIndex;

                double beta = OldautoBetaAngle(betaRange, ib, betaMidpoint);
                double dcos = 0.0;
                CalcCsBeta(betaNorm, beta, betaRange, gammaRange, normGamma, dcos);
                const bool pole = (fabs(beta) <= 64.0*DBL_EPSILON
                                   || fabs(beta - M_PI) <= 64.0*DBL_EPSILON);
                double traceBeta = beta;
                if (pole && !m_fastPoleGamma && betaRange.step > 0.0)
                {
                    if (fabs(beta) <= 64.0*DBL_EPSILON)
                        traceBeta = beta + 0.5 * betaRange.step;
                    else
                        traceBeta = beta - 0.5 * betaRange.step;
                }

                double gamma = OldautoGammaAngle(gammaRange, nGamma, jg, ib,
                                                 gammaStagger);
                localParticle.Rotate(traceBeta, gamma, 0);
                if (!shadowOff)
                    localScatter->FormShadowBeam(localBeams);
                bool ok = localScatter->ScatterLight(0, 0, localBeams);
                group.beamCounts[gi] = (int)localBeams.size();
                group.energies[gi] = localScatter->GetIncedentEnergy() * dcos;
                if (ok)
                {
                    double beforeOutput = localHandler.m_outputEnergy;
                    localHandler.PrepareBeams(localBeams, dcos, group.prepared[gi]);
                    group.outputEnergies[gi] = localHandler.m_outputEnergy - beforeOutput;
                }
                else
                {
                    group.prepared[gi].sinZenith = dcos;
                }
                localBeams.clear();
                }
                catch (...)
                {
                    parallelError.Capture();
                }
            }

            delete localScatter;
        }
        parallelError.Rethrow();
        group.traceSeconds = std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - groupTraceStart).count();
        return group;
    };

    auto processGroup = [&](const SharedGroupData &group)
    {
        phase1 += group.traceSeconds;
        for (int i = 0; i < group.groupOrient; ++i)
        {
            int idx = group.orientStart + i;
            ++count;
            OutputProgress(nOrientations, count, idx, 0, timer,
                           group.beamCounts[i]);
        }

        auto betaDiffStart = std::chrono::high_resolution_clock::now();
        if (sharedGpuMultiKFull)
        {
            std::vector<double> scales(x_sizes.size(), 1.0);
            std::vector<double> localExtOt(x_sizes.size(), 0.0);
            for (size_t s = 0; s < x_sizes.size(); ++s)
            {
                const double scale = x_sizes[s] / x_ref;
                scales[s] = scale;
                const double waveIndex = 2.0 * M_PI / m_scattering->m_wave;
                for (const PreparedOrientation &po : group.prepared)
                {
                    localExtOt[s] +=
                        handlerPO->ComputeForwardExtinctionOtScaled(
                            po, scale, waveIndex,
                            handlerPO->AbsorptionCoefficient());
                }
            }

            std::vector<Arr2D> localMs;
            localMs.reserve(x_sizes.size());
            for (size_t s = 0; s < x_sizes.size(); ++s)
            {
                localMs.push_back(Arr2D(nAz + 1, nZen + 1, 4, 4));
                localMs.back().ClearArr();
            }

            bool fusedOk = true;
            for (int gpuStart = 0; gpuStart < group.groupOrient; )
            {
                int gpuBatchSize = handlerPO->SelectGpuOrientationBatchSize(
                    group.prepared, gpuStart, group.groupOrient - gpuStart);
                int gpuEnd = std::min(gpuStart + gpuBatchSize, group.groupOrient);
                fusedOk = handlerPO->IsFftEnabled()
                    ? handlerPO->HandleOrientationsToLocalGpuFftPhiMultiK(
                        group.prepared, gpuStart, gpuEnd - gpuStart, scales,
                        2.0 * M_PI / m_scattering->m_wave, localMs)
                    : handlerPO->HandleOrientationsToLocalGpuMultiK(
                        group.prepared, gpuStart, gpuEnd - gpuStart, scales,
                        2.0 * M_PI / m_scattering->m_wave, localMs);
                if (!fusedOk)
                    break;
                gpuStart = gpuEnd;
            }

            if (fusedOk)
            {
                for (size_t s = 0; s < x_sizes.size(); ++s)
                {
                    const double scale = scales[s];
                    const double scale2 = scale * scale;
                    results_ext_ot[s] += localExtOt[s];
                    if (m_mirrorGamma)
                        ApplyMirrorGammaMueller(localMs[s], nAz, nZen);
                    for (int p=0; p<nAz; ++p)
                        for (int t=0; t<=nZen; ++t)
                            results_M[s].insert(p, t, localMs[s](p, t));
                    for (int i = 0; i < group.groupOrient; ++i)
                    {
                        results_energy[s] += group.energies[i] * scale2;
                        results_output_energy[s] += PreparedOutputEnergy(
                            group.prepared[i], scale,
                            handlerPO->AbsorptionCoefficient());
                    }
                }
                phase2 += std::chrono::duration<double>(
                    std::chrono::high_resolution_clock::now() - betaDiffStart).count();
                return;
            }
            if (m_mpiRank == 0)
                std::cerr << "Shared multikeq GPU: fused multi-k unavailable "
                          << "for this chunk; falling back to per-size GPU path."
                          << std::endl;
        }
        for (size_t s = 0; s < x_sizes.size(); ++s)
        {
            double scale = x_sizes[s] / x_ref;
            double scale2 = scale * scale;
            const double waveIndex = 2.0 * M_PI / m_scattering->m_wave;

            for (const PreparedOrientation &po : group.prepared)
            {
                results_ext_ot[s] +=
                    handlerPO->ComputeForwardExtinctionOtScaled(
                        po, scale, waveIndex, handlerPO->AbsorptionCoefficient());
            }

            Arr2D localM(nAz + 1, nZen + 1, 4, 4); localM.ClearArr();
            Arr2D localM_ns(nAz + 1, nZen + 1, 4, 4); localM_ns.ClearArr();

            if (handlerPO->IsGpuEnabled())
            {
                const std::vector<PreparedOrientation> *gpuPrepared = &group.prepared;
                std::vector<PreparedOrientation> scaled;
                double gpuScale = scale;
                double gpuWaveIndex = waveIndex;
                if (sharedGpuExplicitScale)
                {
                    scaled.reserve(group.prepared.size());
                    for (const PreparedOrientation &po : group.prepared)
                        scaled.push_back(ScalePreparedOrientation(
                            po, scale, waveIndex, handlerPO->AbsorptionCoefficient()));
                    gpuPrepared = &scaled;
                    gpuScale = 1.0;
                    gpuWaveIndex = 0.0;
                }

                for (int gpuStart = 0; gpuStart < group.groupOrient; )
                {
                    int gpuBatchSize = handlerPO->SelectGpuOrientationBatchSize(
                        *gpuPrepared, gpuStart, group.groupOrient - gpuStart);
                    int gpuEnd = std::min(gpuStart + gpuBatchSize, group.groupOrient);
                    bool ok = handlerPO->IsFftEnabled()
                        ? handlerPO->HandleOrientationsToLocalGpuFftPhi(
                            *gpuPrepared, gpuStart, gpuEnd - gpuStart, localM, localM_ns,
                            gpuScale, gpuWaveIndex)
                        : handlerPO->HandleOrientationsToLocalGpu(
                            *gpuPrepared, gpuStart, gpuEnd - gpuStart, localM, localM_ns,
                            gpuScale, gpuWaveIndex);
                    if (!ok)
                    {
                        std::cerr << "ERROR: shared multikeq GPU backend failed." << std::endl;
                        throw std::runtime_error("shared multikeq GPU backend failed");
                    }
                    gpuStart = gpuEnd;
                }
            }
            else
            {
                std::vector<PreparedOrientation> scaled;
                scaled.reserve(group.prepared.size());
                for (const PreparedOrientation &po : group.prepared)
                    scaled.push_back(ScalePreparedOrientation(
                        po, scale, 2.0 * M_PI / m_scattering->m_wave,
                        handlerPO->AbsorptionCoefficient()));

                #pragma omp parallel
                {
                    Arr2D threadM(nAz + 1, nZen + 1, 4, 4); threadM.ClearArr();
                    Arr2D threadMns(nAz + 1, nZen + 1, 4, 4); threadMns.ClearArr();
                    std::vector<Arr2DC> localJ, localJns;
                    if (handlerPO->isCoh) {
                        Arr2DC t1(nAz+1,nZen+1,2,2); t1.ClearArr(); localJ.push_back(t1);
                        Arr2DC t2(nAz+1,nZen+1,2,2); t2.ClearArr(); localJns.push_back(t2);
                    }
                    #pragma omp for schedule(dynamic, 1)
                    for (int i = 0; i < group.groupOrient; ++i) {
                        if (!scaled[i].beams.empty())
                            handlerPO->HandleBeamsToLocal(scaled[i], threadM, localJ,
                                                           (handlerPO->isCoh && computeNoShadow) ? &localJns : nullptr);
                        if (handlerPO->isCoh && !localJ.empty()) {
                            double w = scaled[i].sinZenith;
                            HandlerPO::AddToMuellerLocal(localJ, w, threadM, nAz, nZen);
                            if (computeNoShadow)
                                HandlerPO::AddToMuellerLocal(localJns, w, threadMns, nAz, nZen);
                            localJ[0].ClearArr();
                            if (computeNoShadow)
                                localJns[0].ClearArr();
                        }
                    }
                    #pragma omp critical
                    {
                        for (int p=0; p<nAz; ++p) for (int t=0; t<=nZen; ++t) {
                            localM.insert(p, t, threadM(p, t));
                            if (computeNoShadow)
                                localM_ns.insert(p, t, threadMns(p, t));
                        }
                    }
                }
            }

            if (m_mirrorGamma)
            {
                ApplyMirrorGammaMueller(localM, nAz, nZen);
                if (computeNoShadow)
                    ApplyMirrorGammaMueller(localM_ns, nAz, nZen);
            }

            for (int p=0; p<nAz; ++p) for (int t=0; t<=nZen; ++t) {
                results_M[s].insert(p, t, localM(p, t));
                if (computeNoShadow)
                    results_M_ns[s].insert(p, t, localM_ns(p, t));
            }
            for (int i = 0; i < group.groupOrient; ++i) {
                results_energy[s] += group.energies[i] * scale2;
                results_output_energy[s] += PreparedOutputEnergy(
                    group.prepared[i], scale, handlerPO->AbsorptionCoefficient());
            }
        }
        phase2 += std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - betaDiffStart).count();
    };

    if (sharedPipeline && nOrientations > sharedOrientChunk)
    {
        int orientStart = debugOrientBegin;
        std::future<SharedGroupData> current =
            std::async(std::launch::async, traceGroup, orientStart);
        orientStart += sharedOrientChunk;
        while (orientStart < debugOrientEnd)
        {
            SharedGroupData group = current.get();
            current = std::async(std::launch::async, traceGroup, orientStart);
            orientStart += sharedOrientChunk;
            processGroup(group);
        }
        processGroup(current.get());
    }
    else
    {
        for (int orientStart = debugOrientBegin; orientStart < debugOrientEnd;
             orientStart += sharedOrientChunk)
            processGroup(traceGroup(orientStart));
    }

    double refineSeconds = 0.0;
    if (handlerPO->IsGpuEnabled() && handlerPO->IsFftEnabled()
        && SharedFftGlobalRefineEnabled())
    {
        const double refineThreshold = SharedFftGlobalRefineThreshold();
        const int refineMaxRows = SharedFftGlobalRefineMaxRows();
        const bool spikeDebug = SharedFftSpikeDebugEnabled();
        std::ofstream spikeDebugFile;
        if (spikeDebug && m_mpiRank == 0)
        {
            spikeDebugFile.open(SharedFftSpikeDebugPath().c_str(), std::ios::out);
            if (spikeDebugFile.is_open())
            {
                spikeDebugFile << std::setprecision(17);
                WriteSpikeDebugHeader(spikeDebugFile);
            }
            else
                std::cerr << "WARNING: cannot open MBS_FFT_SPIKE_DEBUG_FILE="
                          << SharedFftSpikeDebugPath() << std::endl;
        }
        ScatteringRange savedSphere = handlerPO->m_sphere;
        std::vector<std::vector<int>> refineRows(x_sizes.size());
        for (size_t s = 0; s < x_sizes.size(); ++s)
        {
            refineRows[s] = DetectGlobalFftSpikeRows(results_M[s], nAz, nZen,
                                                     refineThreshold,
                                                     refineMaxRows);
            if (!refineRows[s].empty() && m_mpiRank == 0)
            {
                std::cout << "GPU FFT global phi refine for "
                          << ((s < labels.size() && !labels[s].empty())
                                  ? labels[s] : std::to_string(s))
                          << ": " << refineRows[s].size()
                          << " theta rows at full N_phi=" << nAz
                          << " (threshold=" << refineThreshold << "):";
                for (int t : refineRows[s])
                    std::cout << ' ' << RadToDeg(savedSphere.GetZenith(t));
                std::cout << std::endl;
            }
        }

        auto refineStart = std::chrono::high_resolution_clock::now();
        std::vector<ScatteringRange> rowSpheres;
        rowSpheres.reserve(x_sizes.size());
        std::vector<int> nRefineRows(x_sizes.size(), 0);
        std::vector<Arr2D> refinedM(x_sizes.size());
        std::vector<Arr2D> refinedMns(x_sizes.size());
        bool anyRefineRows = false;
        for (size_t s = 0; s < x_sizes.size(); ++s)
        {
            rowSpheres.push_back(ScatteringRange(0.0, 0.0, nAz, 1));
            const std::vector<int> &rows = refineRows[s];
            if (rows.empty())
                continue;

            anyRefineRows = true;
            nRefineRows[s] = (int)rows.size();
            ScatteringRange &rowSphere = rowSpheres[s];
            rowSphere.isNonUniform = true;
            rowSphere.thetaValues.clear();
            rowSphere.thetaValues.reserve(rows.size());
            for (int row : rows)
                rowSphere.thetaValues.push_back(savedSphere.GetZenith(row));
            rowSphere.nAzimuth = nAz;
            rowSphere.azinuthStep = M_2PI / nAz;
            rowSphere.nZenith = (int)rowSphere.thetaValues.size() - 1;
            rowSphere.zenithStart = rowSphere.thetaValues.front();
            rowSphere.zenithEnd = rowSphere.thetaValues.back();
            rowSphere.zenithStep = rowSphere.nZenith > 0
                ? (rowSphere.zenithEnd - rowSphere.zenithStart) / rowSphere.nZenith
                : 0.0;
            rowSphere.ComputeSphereDirections(m_incidentLight);

            refinedM[s] = Arr2D(nAz + 1, nRefineRows[s], 4, 4);
            refinedM[s].ClearArr();
            if (computeNoShadow)
            {
                refinedMns[s] = Arr2D(nAz + 1, nRefineRows[s], 4, 4);
                refinedMns[s].ClearArr();
            }
        }

        const double waveIndex = 2.0 * M_PI / m_scattering->m_wave;
        if (anyRefineRows)
        {
            for (int orientStart = debugOrientBegin; orientStart < debugOrientEnd;
                 orientStart += sharedOrientChunk)
            {
                SharedGroupData group = traceGroup(orientStart);

                for (size_t s = 0; s < x_sizes.size(); ++s)
                {
                    const int rowsForSize = nRefineRows[s];
                    if (rowsForSize <= 0)
                        continue;

                    const double scale = x_sizes[s] / x_ref;
                    const std::vector<PreparedOrientation> *gpuPrepared = &group.prepared;
                    std::vector<PreparedOrientation> scaled;
                    double gpuScale = scale;
                    double gpuWaveIndex = waveIndex;
                    if (sharedGpuExplicitScale)
                    {
                        scaled.reserve(group.prepared.size());
                        for (const PreparedOrientation &po : group.prepared)
                            scaled.push_back(ScalePreparedOrientation(
                                po, scale, waveIndex, handlerPO->AbsorptionCoefficient()));
                        gpuPrepared = &scaled;
                        gpuScale = 1.0;
                        gpuWaveIndex = 0.0;
                    }

                    Arr2D localM(nAz + 1, rowsForSize, 4, 4); localM.ClearArr();
                    Arr2D localMns(nAz + 1, rowsForSize, 4, 4); localMns.ClearArr();
                    handlerPO->m_sphere = rowSpheres[s];
                    for (int gpuStart = 0; gpuStart < group.groupOrient; )
                    {
                        int gpuBatchSize = handlerPO->SelectGpuOrientationBatchSize(
                            *gpuPrepared, gpuStart, group.groupOrient - gpuStart);
                        int gpuEnd = std::min(gpuStart + gpuBatchSize, group.groupOrient);
                        bool ok = handlerPO->HandleOrientationsToLocalGpu(
                            *gpuPrepared, gpuStart, gpuEnd - gpuStart,
                            localM, localMns, gpuScale, gpuWaveIndex);
                        if (!ok)
                        {
                            handlerPO->m_sphere = savedSphere;
                            std::cerr << "ERROR: shared multikeq GPU global refine failed." << std::endl;
                            throw std::runtime_error("shared multikeq GPU global refine failed");
                        }
                        gpuStart = gpuEnd;
                    }
                    handlerPO->m_sphere = savedSphere;

                    if (m_mirrorGamma)
                    {
                        ApplyMirrorGammaMueller(localM, nAz, rowsForSize - 1);
                        if (computeNoShadow)
                            ApplyMirrorGammaMueller(localMns, nAz, rowsForSize - 1);
                    }
                    if (spikeDebug && m_mpiRank == 0 && spikeDebugFile.is_open())
                    {
                        const std::string label = (s < labels.size() && !labels[s].empty())
                            ? labels[s] : std::to_string(s);
                        const std::vector<int> &rows = refineRows[s];
                        for (int localRow = 0; localRow < rowsForSize; ++localRow)
                        {
                            double avg[16];
                            AzimuthAverageOutputCell(localM, nAz, rowsForSize - 1,
                                                     localRow, avg);
                            WriteSpikeDebugRow(spikeDebugFile, s, label,
                                               rows[localRow],
                                               RadToDeg(savedSphere.GetZenith(rows[localRow])),
                                               group.orientStart, group.orientEnd,
                                               nGamma, betaRange, gammaRange, avg);
                        }
                    }

                    for (int p = 0; p < nAz; ++p)
                        for (int localRow = 0; localRow < rowsForSize; ++localRow)
                        {
                            refinedM[s].insert(p, localRow, localM(p, localRow));
                            if (computeNoShadow)
                                refinedMns[s].insert(p, localRow, localMns(p, localRow));
                        }
                }
            }

            for (size_t s = 0; s < x_sizes.size(); ++s)
            {
                const int rowsForSize = nRefineRows[s];
                if (rowsForSize <= 0)
                    continue;
                const std::vector<int> &rows = refineRows[s];
                for (int p = 0; p < nAz; ++p)
                    for (int localRow = 0; localRow < rowsForSize; ++localRow)
                    {
                        const int row = rows[localRow];
                        results_M[s].replace(p, row, refinedM[s](p, localRow));
                        if (computeNoShadow)
                            results_M_ns[s].replace(p, row, refinedMns[s](p, localRow));
                    }
            }
        }
        handlerPO->m_sphere = savedSphere;
        refineSeconds = std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - refineStart).count();
    }

    EraseConsoleLine(60);
    (void)t1;
    std::cout << "Shared multikeq Phase 1 (tracing/prepare once): " << std::fixed
              << std::setprecision(2) << phase1 << " s" << std::endl;
    std::cout << "Shared multikeq Phase 2 (diffraction for " << x_sizes.size()
              << " sizes, " << (handlerPO->IsGpuEnabled() ? "CUDA" : "OpenMP")
              << "): " << std::fixed << std::setprecision(2)
              << phase2 << " s" << std::endl;
    std::cout << "Shared multikeq total: " << phase1 + phase2 << " s" << std::endl;
    if (refineSeconds > 0.0)
        std::cout << "Shared multikeq FFT global refine: " << std::fixed
                  << std::setprecision(2) << refineSeconds << " s" << std::endl;

    std::string baseName = m_resultDirName;
    Arr2D savedM = handlerPO->M;
    Arr2D savedMns = handlerPO->M_noshadow;
    double savedOutEnergy = handlerPO->m_outputEnergy;
    double savedExtOt = handlerPO->m_extinctionCrossSectionOt;
    bool savedHasExtOt = handlerPO->m_hasExtinctionOt;
    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        handlerPO->M = results_M[s];
        m_incomingEnergy = results_energy[s];
        handlerPO->m_outputEnergy = results_output_energy[s];
        handlerPO->m_extinctionCrossSectionOt = results_ext_ot[s];
        handlerPO->m_hasExtinctionOt = true;
        std::string suffix = (s < labels.size() && !labels[s].empty())
            ? labels[s]
            : ("x" + std::to_string((int)x_sizes[s]));
        std::string outName = baseName + "_" + suffix;
        handlerPO->WriteMatricesToFile(outName, m_incomingEnergy);
        if (computeNoShadow)
        {
            handlerPO->M_noshadow = results_M_ns[s];
            std::swap(handlerPO->M, handlerPO->M_noshadow);
            std::string nsName = outName + "_noshadow";
            handlerPO->WriteMatricesToFile(nsName, m_incomingEnergy);
            std::swap(handlerPO->M, handlerPO->M_noshadow);
        }
    }
    handlerPO->M = savedM;
    handlerPO->M_noshadow = savedMns;
    handlerPO->m_outputEnergy = savedOutEnergy;
    handlerPO->m_extinctionCrossSectionOt = savedExtOt;
    handlerPO->m_hasExtinctionOt = savedHasExtOt;
}

void TracerPOTotal::TraceRandomMultiSizeIndependent(
    const AngleRange &betaRange,
    const AngleRange &gammaRange,
    const std::vector<double> &x_sizes,
    const std::vector<std::string> &labels,
    double x_ref)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in "
                  << "TraceRandomMultiSizeIndependent" << std::endl;
        throw std::exception();
    }
    if (x_sizes.empty())
        return;
    if (x_ref <= 0.0)
    {
        std::cerr << "ERROR: independent multikeq requires positive "
                  << "reference size." << std::endl;
        throw std::runtime_error("invalid independent multikeq reference");
    }

    const double D_ref = m_particle->MaximalDimention();
    const int nAz = handlerPO->m_sphere.nAzimuth;
    const int nZen = handlerPO->m_sphere.nZenith;
    const std::string baseName = m_resultDirName;

    if (m_mpiRank == 0)
    {
        std::cout << "Conservative multikeq: retrace each size independently "
                  << "on " << x_sizes.size() << " sizes"
                  << " (set MBS_OLDAUTOFULL_SHARED_MULTI=1 to use the "
                  << "experimental shared reference cache)" << std::endl;
    }

    auto tTotalStart = std::chrono::high_resolution_clock::now();
    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        const double D_target = D_ref * (x_sizes[s] / x_ref);
        m_particle->Resize(D_target);

        handlerPO->M = Arr2D(nAz + 1, nZen + 1, 4, 4);
        handlerPO->M_noshadow = Arr2D(nAz + 1, nZen + 1, 4, 4);
        handlerPO->M.ClearArr();
        handlerPO->M_noshadow.ClearArr();
        handlerPO->CleanJ();
        m_incomingEnergy = 0.0;
        handlerPO->m_outputEnergy = 0.0;
        handlerPO->m_extinctionCrossSectionOt = 0.0;
        handlerPO->m_hasExtinctionOt = false;

        const std::string suffix =
            (s < labels.size() && !labels[s].empty())
                ? labels[s]
                : ("x" + std::to_string((int)x_sizes[s]));
        const std::string savedName = m_resultDirName;
        m_resultDirName = baseName + "_" + suffix;

        if (m_mpiRank == 0)
        {
            std::cout << "  Independent size " << (s + 1) << "/"
                      << x_sizes.size() << ": "
                      << suffix << ", Dmax="
                      << m_particle->MaximalDimention() << std::endl;
        }
        TraceRandom(betaRange, gammaRange);
        m_resultDirName = savedName;
    }

    m_particle->Resize(D_ref);

    auto tTotalEnd = std::chrono::high_resolution_clock::now();
    const double totalSeconds =
        std::chrono::duration<double>(tTotalEnd - tTotalStart).count();
    if (m_mpiRank == 0)
        std::cout << "Conservative multikeq total: " << std::fixed
                  << std::setprecision(2) << totalSeconds << " s for "
                  << x_sizes.size() << " sizes" << std::endl;
}

void TracerPOTotal::TraceSobolMultiSize(int nOrient, double betaSym, double gammaSym,
                                         const std::vector<double> &x_sizes, double x_ref)
{
    // Simple approach: for each size, resize particle and run TraceFromSobol.
    // Uses the fully optimized HandleBeamsToLocal path (batched sincos, OpenMP).
    // Tracing is fast (<1s), dominated by diffraction which is already optimal.

    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO) {
        std::cerr << "Error! Handler is not HandlerPO in TraceSobolMultiSize" << std::endl;
        throw std::exception();
    }

    double D_ref = m_particle->MaximalDimention();
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;

    std::string baseName = m_resultDirName;

    if (m_mpiRank == 0)
        std::cout << "MultiSize: " << x_sizes.size() << " sizes, "
                  << nOrient << " Sobol orientations each" << std::endl;

    auto t_total_start = std::chrono::high_resolution_clock::now();

    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        // Scale particle to this size
        double D_target = x_sizes[s] / x_ref * D_ref;
        m_particle->Resize(D_target);

        if (m_mpiRank == 0)
            std::cout << "  Size " << (s+1) << "/" << x_sizes.size()
                      << ": x=" << std::setprecision(12) << x_sizes[s]
                      << " (D=" << m_particle->MaximalDimention() << ")" << std::endl;

        // Reset Mueller arrays
        handlerPO->M = Arr2D(nAz+1, nZen+1, 4, 4);
        handlerPO->M_noshadow = Arr2D(nAz+1, nZen+1, 4, 4);
        m_incomingEnergy = 0;

        // Use fully optimized TraceFromSobol (batched sincos, parallel Phase 1+2)
        // Save/restore m_resultDirName since TraceFromSobol writes output
        std::string savedName = m_resultDirName;
        std::string sizeName = baseName + "_x" + SizeFileLabel(x_sizes[s]);
        m_resultDirName = sizeName;
        TraceFromSobol(nOrient, betaSym, gammaSym);
        m_resultDirName = savedName;
    }

    // Restore particle to original size
    m_particle->Resize(D_ref);

    auto t_total_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(t_total_end - t_total_start).count();

    if (m_mpiRank == 0)
        std::cout << "MultiSize total: " << total_sec << " s for "
                  << x_sizes.size() << " sizes" << std::endl;
}

void TracerPOTotal::TraceEulerQuadratureMultiSize(
    int nBeta, int nGamma, double betaSym, double gammaSym,
    const std::vector<double> &x_sizes, double x_ref)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO) {
        std::cerr << "Error! Handler is not HandlerPO in TraceEulerQuadratureMultiSize" << std::endl;
        throw std::exception();
    }

    double D_ref = m_particle->MaximalDimention();
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;

    std::string baseName = m_resultDirName;
    int nOrient = nBeta * nGamma;

    if (m_mpiRank == 0)
        std::cout << "MultiSize Euler quadrature: " << x_sizes.size()
                  << " sizes, " << nBeta << " x " << nGamma
                  << " = " << nOrient << " orientations each" << std::endl;

    auto t_total_start = std::chrono::high_resolution_clock::now();

    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        double D_target = x_sizes[s] / x_ref * D_ref;
        m_particle->Resize(D_target);

        if (m_mpiRank == 0)
            std::cout << "  Size " << (s + 1) << "/" << x_sizes.size()
                      << ": x=" << std::setprecision(12) << x_sizes[s]
                      << " (D=" << m_particle->MaximalDimention() << ")" << std::endl;

        handlerPO->M = Arr2D(nAz + 1, nZen + 1, 4, 4);
        handlerPO->M_noshadow = Arr2D(nAz + 1, nZen + 1, 4, 4);
        m_incomingEnergy = 0;

        std::string savedName = m_resultDirName;
        std::string sizeName = baseName + "_x" + SizeFileLabel(x_sizes[s]);
        m_resultDirName = sizeName;
        TraceFromEulerQuadrature(nBeta, nGamma, betaSym, gammaSym);
        m_resultDirName = savedName;
    }

    m_particle->Resize(D_ref);

    auto t_total_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(t_total_end - t_total_start).count();

    if (m_mpiRank == 0)
        std::cout << "MultiSize Euler quadrature total: " << total_sec
                  << " s for " << x_sizes.size() << " sizes" << std::endl;
}

void TracerPOTotal::TraceLatticeMultiSize(
    int nOrient, double betaSym, double gammaSym,
    const std::vector<double> &x_sizes, double x_ref, int generator)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO) {
        std::cerr << "Error! Handler is not HandlerPO in TraceLatticeMultiSize" << std::endl;
        throw std::exception();
    }

    double D_ref = m_particle->MaximalDimention();
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;
    std::string baseName = m_resultDirName;

    if (m_mpiRank == 0)
        std::cout << "MultiSize lattice: " << x_sizes.size()
                  << " sizes, " << nOrient << " orientations each" << std::endl;

    auto t_total_start = std::chrono::high_resolution_clock::now();

    for (size_t s = 0; s < x_sizes.size(); ++s)
    {
        double D_target = x_sizes[s] / x_ref * D_ref;
        m_particle->Resize(D_target);

        if (m_mpiRank == 0)
            std::cout << "  Size " << (s + 1) << "/" << x_sizes.size()
                      << ": x=" << std::setprecision(12) << x_sizes[s]
                      << " (D=" << m_particle->MaximalDimention() << ")" << std::endl;

        handlerPO->M = Arr2D(nAz + 1, nZen + 1, 4, 4);
        handlerPO->M_noshadow = Arr2D(nAz + 1, nZen + 1, 4, 4);
        m_incomingEnergy = 0;

        std::string savedName = m_resultDirName;
        std::string sizeName = baseName + "_x" + SizeFileLabel(x_sizes[s]);
        m_resultDirName = sizeName;
        if (generator > 0)
            TraceFromLatticeGenerator(nOrient, generator, betaSym, gammaSym);
        else
            TraceFromLattice(nOrient, betaSym, gammaSym);
        m_resultDirName = savedName;
    }

    m_particle->Resize(D_ref);

    auto t_total_end = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(t_total_end - t_total_start).count();

    if (m_mpiRank == 0)
        std::cout << "MultiSize lattice total: " << total_sec
                  << " s for " << x_sizes.size() << " sizes" << std::endl;
}

static void BuildGaussLegendreInterval(int n, double a, double b,
                                       std::vector<double> &x,
                                       std::vector<double> &w)
{
    if (n <= 0)
        throw std::invalid_argument("Gauss-Legendre order must be positive");

    x.assign(n, 0.0);
    w.assign(n, 0.0);

    const double center = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    const int m = (n + 1) / 2;
    const double eps = 1e-14;

    for (int i = 0; i < m; ++i)
    {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
        double zPrev = 0.0;
        double p1 = 0.0;
        double p2 = 0.0;
        double pp = 0.0;

        do
        {
            p1 = 1.0;
            p2 = 0.0;
            for (int j = 1; j <= n; ++j)
            {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            zPrev = z;
            z = zPrev - p1 / pp;
        } while (std::fabs(z - zPrev) > eps);

        const double nodeLo = center - half * z;
        const double nodeHi = center + half * z;
        const double weight = 2.0 * half / ((1.0 - z * z) * pp * pp);

        x[i] = nodeLo;
        x[n - 1 - i] = nodeHi;
        w[i] = weight;
        w[n - 1 - i] = weight;
    }
}

static double RadicalInverseBase2(uint32_t value)
{
    value = (value << 16) | (value >> 16);
    value = ((value & 0x00ff00ffu) << 8) | ((value & 0xff00ff00u) >> 8);
    value = ((value & 0x0f0f0f0fu) << 4) | ((value & 0xf0f0f0f0u) >> 4);
    value = ((value & 0x33333333u) << 2) | ((value & 0xccccccccu) >> 2);
    value = ((value & 0x55555555u) << 1) | ((value & 0xaaaaaaaau) >> 1);
    return (double)value / 4294967296.0;
}

static double RadicalInverseBase(uint32_t value, uint32_t base)
{
    double invBase = 1.0 / (double)base;
    double inv = invBase;
    double result = 0.0;
    while (value > 0)
    {
        result += (double)(value % base) * inv;
        value /= base;
        inv *= invBase;
    }
    return result;
}

static int GcdInt(int a, int b)
{
    a = std::abs(a);
    b = std::abs(b);
    while (b != 0)
    {
        int t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static int PickLatticeGenerator(int n)
{
    if (n <= 1)
        return 1;
    const double invPhi = 0.6180339887498948482;
    int z = (int)std::floor(n * invPhi + 0.5);
    z = std::max(1, std::min(n - 1, z));
    if ((z & 1) == 0)
        ++z;
    if (z >= n)
        z = n - 1;
    while (z > 1 && GcdInt(z, n) != 1)
        z -= 2;
    if (GcdInt(z, n) != 1)
        z = 1;
    return z;
}

static int NormalizeLatticeGenerator(int n, int generator)
{
    if (n <= 1)
        return 1;
    generator %= n;
    if (generator < 0)
        generator += n;
    if (generator == 0)
        generator = 1;
    if (GcdInt(generator, n) != 1)
        throw std::invalid_argument("lattice generator must be coprime with N");
    return generator;
}

std::vector<TracerPOTotal::WeightedOrientation>
TracerPOTotal::BuildSobolOrientations(int nOrient, double betaSym,
                                      double gammaSym,
                                      unsigned int seed) const
{
    if (nOrient <= 0)
        throw std::invalid_argument("adaptive probe orientation count must be positive");
    Sobol2D sobol(seed);
    std::vector<double> u;
    std::vector<double> v;
    sobol.generate(nOrient, u, v);
    const double cosBetaSym = std::cos(betaSym);
    const double weight = 1.0 / nOrient;
    std::vector<WeightedOrientation> result;
    result.reserve(nOrient);
    for (int i = 0; i < nOrient; ++i)
    {
        const double beta = std::acos(1.0
            - (1.0 - cosBetaSym) * u[i]);
        const double gamma = gammaSym * v[i];
        result.push_back(WeightedOrientation(beta, gamma, weight));
    }
    return result;
}

std::vector<TracerPOTotal::WeightedOrientation>
TracerPOTotal::BuildEulerOrientations(int nBeta, int nGamma,
                                      double betaSym,
                                      double gammaSym) const
{
    if (nBeta <= 0 || nGamma <= 0)
        throw std::invalid_argument("adaptive Euler counts must be positive");

    double muMin = std::cos(betaSym);
    double muMax = 1.0;
    if (muMin > muMax)
        std::swap(muMin, muMax);
    std::vector<double> mu;
    std::vector<double> muWeights;
    BuildGaussLegendreInterval(nBeta, muMin, muMax, mu, muWeights);

    const double muSpan = muMax - muMin;
    std::vector<WeightedOrientation> result;
    result.reserve((size_t)nBeta * (size_t)nGamma);
    for (int ib = 0; ib < nBeta; ++ib)
    {
        const double beta = std::acos(
            std::max(-1.0, std::min(1.0, mu[ib])));
        const double betaWeight = muSpan > 0.0
            ? muWeights[ib] / muSpan : 1.0 / nBeta;
        for (int ig = 0; ig < nGamma; ++ig)
        {
            const double gamma = gammaSym * (ig + 0.5) / nGamma;
            result.push_back(WeightedOrientation(
                beta, gamma, betaWeight / nGamma));
        }
    }

    double weightSum = 0.0;
    for (const WeightedOrientation &orientation : result)
        weightSum += orientation.weight;
    if (weightSum > 0.0)
        for (WeightedOrientation &orientation : result)
            orientation.weight /= weightSum;
    return result;
}

// Use a reserved scramble, separate from all eight production replicas.
// Fit two second moments: the paired depth increment at exact backscatter
// and the shallow intensity in the rear band. Both use the same D4 traces.
// No production observations or external reference enter the fit.
std::string TracerPOTotal::HollowPilot(Particle *particle,double wave,int shift)
{
    constexpr int count=1024,block=64,azimuths=8,angles=16;
    TracerPOTotal probe(particle,6,"");
    HandlerPOTotal handler(particle,&probe.m_incidentLight,1,wave);
    HandlerPOTotal rear(particle,&probe.m_incidentLight,angles-1,wave);
    for(auto *h:{&handler,&rear}) {
        h->isCoh=true;
        h->SetFullOnly(true);
        h->m_cutoffProfileName="off";
        h->m_beamCutoffJRel=h->m_beamCutoffAreaRel=h->m_beamCutoffImportanceRel=0.;
    }
    handler.SetScatteringSphere(ScatteringRange(0,M_PI,1,1));
    rear.SetScatteringSphere(ScatteringRange(DegToRad(110.),DegToRad(170.),azimuths,angles-1));
    probe.SetHandler(&handler);
    auto& scatter=*probe.m_scattering;
    rear.SetScattering(&scatter);
    scatter.m_wave=wave;
    scatter.m_cutoffProfileName="off";
    scatter.restriction=std::numeric_limits<double>::infinity();
    scatter.m_traceCutoffJRel=scatter.m_traceCutoffAreaRel=scatter.m_traceCutoffImportanceRel=0.;

    Sobol3D sobol(9001);
    std::vector<double> u(count),v(count),delta(count),band(count);
    std::vector<std::array<double,angles>> intensity(count);
    const auto m11=[](Arr2DC& f,int p,int t) {
        return .5*(norm(f(p,t,0,0))+norm(f(p,t,0,1))+norm(f(p,t,1,0))+norm(f(p,t,1,1)));
    };
    std::vector<WeightedOrientation> poses(block);
    for(int start=0;start<count;start+=block) {
        for(int i=0;i<block;++i) {
            double w;
            const int j=start+i;
            sobol.next(u[j],v[j],w);
            poses[i]=WeightedOrientation(std::acos(1-u[j]),M_PI*v[j]/6,1.);
            poses[i].alpha=2*M_PI*w;
        }
        for(int depth:{4,6}) {
            scatter.SetMaxReflections(depth);
            double incoming=0,outgoing=0;
            std::vector<PreparedOrientation> prepared;
            probe.PrepareOrientationProbe(poses,prepared,incoming,outgoing);
            ParallelExceptionState error;
            #pragma omp parallel
            {
                Arr2D m(2,2,4,4),rearM(azimuths+1,angles,4,4);
                m.ClearArr();
                rearM.ClearArr();
                std::vector<Arr2DC> field(1,Arr2DC(2,2,2,2));
                std::vector<Arr2DC> rearField(1,Arr2DC(azimuths+1,angles,2,2));
                #pragma omp for schedule(dynamic,4)
                for(int i=0;i<block;++i) {
                    if(error.Failed()) continue;
                    try {
                        auto& f=field[0];
                        f.ClearArr();
                        handler.HandleBeamsToLocal(prepared[i],m,field,nullptr);
                        const double power=m11(f,0,1);
                        delta[start+i]+=depth==6 ? power : -power;
                        if(depth==4) {
                            auto& g=rearField[0];
                            g.ClearArr();
                            rear.HandleBeamsToLocal(prepared[i],rearM,rearField,nullptr);
                            for(int t=0;t<angles;++t) {
                                double sum=0.;
                                for(int p=0;p<azimuths;++p)sum+=m11(g,p,t);
                                intensity[start+i][t]=sum/azimuths;
                            }
                        }
                    } catch(...) {error.Capture();}
                }
            }
            error.Rethrow();
        }
    }
    // Fixed reduction order makes the recipe reproducible across thread counts.
    // Scale each band direction by its own pilot mean to avoid selecting
    // only the brightest scattering angle.
    for(int t=0;t<angles;++t) {
        double mean=0.;
        for(const auto& row:intensity)mean+=row[t];
        mean/=count;
        if(!(mean>0.)||!std::isfinite(mean))continue;
        for(int i=0;i<count;++i) {
            const double x=intensity[i][t]/mean;
            band[i]+=x*x;
        }
    }
    for(double& x:delta)x*=x;
    const auto fit=[&](const std::vector<double>& x,const std::vector<double>& weights) {
        double mass=0.,mean=0.,variance=0.;
        for(int i=0;i<count;++i) {
            const double w=weights[i];
            mass+=w;mean+=w*x[i];
        }
        if(!(mass>0.)||!std::isfinite(mass))return HollowHaar::Focus{.5,.5};
        mean/=mass;
        for(int i=0;i<count;++i) {
            const double a=x[i]-mean;
            variance+=a*a*weights[i];
        }
        return HollowHaar::Focus{std::max(0.,std::min(1.,mean)),std::max(.001,std::sqrt(variance/mass))};
    };
    return HollowHaar::Proposal{fit(u,delta),fit(v,delta),fit(u,band),fit(v,band),shift}.encode();
}

void TracerPOTotal::PrepareOrientationProbe(
    const std::vector<WeightedOrientation> &orientations,
    std::vector<PreparedOrientation> &prepared,
    double &incomingEnergy, double &outputEnergy)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("adaptive PO probe requires HandlerPO");

    prepared.assign(orientations.size(), PreparedOrientation());
    std::vector<double> incoming(orientations.size(), 0.0);
    std::vector<double> outgoing(orientations.size(), 0.0);
    m_scattering->PrepareForParallelTrace();
    ParallelExceptionState parallelError;

#ifdef _OPENMP
    #pragma omp parallel
#endif
    {
        Particle localParticle = *m_particle;
        Scattering *localScatter = m_scattering->CloneFor(
            &localParticle, &m_incidentLight);
        HandlerPO localHandler(&localParticle, &m_incidentLight,
                               handler->nTheta, m_scattering->m_wave);
        localHandler.ConfigureForThreadLocalPrepare(*handler, localScatter);
        std::vector<Beam> beams;

#ifdef _OPENMP
        #pragma omp for schedule(dynamic, 4)
#endif
        for (int i = 0; i < (int)orientations.size(); ++i)
        {
            if (parallelError.Failed())
                continue;
            try
            {
            const WeightedOrientation &orientation = orientations[i];
            if (orientation.useQuaternion)
                localParticle.RotateQuaternion(
                    orientation.qx, orientation.qy,
                    orientation.qz, orientation.qw);
            else
                localParticle.Rotate(orientation.beta, orientation.gamma,
                                     orientation.alpha);
            if (!shadowOff)
                localScatter->FormShadowBeam(beams);
            const bool ok = localScatter->ScatterLight(0, 0, beams);
            if (ok)
                localHandler.PrepareBeams(beams, orientation.weight,
                                          prepared[i]);
            else
                prepared[i].sinZenith = orientation.weight;
            incoming[i] = localScatter->GetIncedentEnergy()
                * orientation.weight;
            outgoing[i] = PreparedOutputEnergy(
                prepared[i], 1.0, localHandler.AbsorptionCoefficient());
            beams.clear();
            }
            catch (...)
            {
                parallelError.Capture();
            }
        }
        delete localScatter;
    }
    parallelError.Rethrow();

    incomingEnergy = 0.0;
    outputEnergy = 0.0;
    for (size_t i = 0; i < orientations.size(); ++i)
    {
        incomingEnergy += incoming[i];
        outputEnergy += outgoing[i];
    }
}

void TracerPOTotal::TraceFromSobol(int nOrient, double betaSym, double gammaSym)
{
    TraceFromSobolSeed(nOrient, 42u, betaSym, gammaSym);
}

void TracerPOTotal::TraceFromSO3Quaternion(
    int nOrient, double betaSym, double gammaSym,
    const std::vector<int> &rowNphi, int outputNphi)
{
    if (nOrient <= 0)
        throw std::invalid_argument("SO(3) orientation count must be positive");
    if (!(betaSym > 0.0 && betaSym <= M_PI)
        || !(gammaSym > 0.0 && gammaSym <= 2.0 * M_PI))
    {
        throw std::invalid_argument(
            "SO(3) symmetry domain must satisfy 0 < beta <= pi and 0 < gamma <= 2*pi");
    }
    if (outputNphi < 2)
    {
        throw std::invalid_argument(
            "symmetry-reduced SO(3) needs at least two scattering-azimuth points for the alpha integral");
    }

    const bool pairedFullGamma = m_so3MirrorAudit;
    const int baseCount = pairedFullGamma ? nOrient / 2 : nOrient;
    const double sampledGammaSym = (m_mirrorGamma || pairedFullGamma)
        ? 0.5 * gammaSym : gammaSym;
    const double cosBetaSym = std::cos(betaSym);
    const double weight = 1.0 / (double)nOrient;
    std::vector<std::pair<double, double>> orientations;
    std::vector<double> weights(nOrient, weight);
    orientations.reserve(nOrient);
    for (int i = 0; i < baseCount; ++i)
    {
        // Use the same half-domain Hammersley points for a 2*N full-gamma
        // audit and an N-point --mirror-gamma run.  The former traces every
        // reflected partner explicitly; the latter reconstructs it in the
        // Mueller matrix.  This makes mirror validation a paired comparison
        // instead of comparing two unrelated low-discrepancy point sets.
        const double u = (i + 0.5) / (double)baseCount;
        const double v = RadicalInverseBase2((uint32_t)i);
        const double beta = std::acos(
            1.0 - (1.0 - cosBetaSym) * u);
        const double gamma = sampledGammaSym * v;
        orientations.push_back(std::make_pair(beta, gamma));
        if (pairedFullGamma)
            orientations.push_back(std::make_pair(beta, gammaSym - gamma));
    }

    if (m_mpiRank == 0)
    {
        std::cout << "SO(3) symmetry quotient Hammersley: " << nOrient
                  << " unique particle orientations, beta=0.."
                  << RadToDeg(betaSym) << " deg, gamma=0.."
                  << RadToDeg(m_mirrorGamma ? sampledGammaSym : gammaSym)
                  << " deg" << std::endl;
        if (pairedFullGamma)
        {
            std::cout << "  paired gamma audit: " << baseCount
                      << " half-domain Hammersley points plus " << baseCount
                      << " explicit reflected partners; matches a "
                      << baseCount << "-point --mirror-gamma run" << std::endl;
        }
        if (m_mirrorGamma)
        {
            std::cout << "  mirror gamma: sampled half of the particle gamma "
                      << "domain; omitted orientations restored as "
                      << "M(phi) -> P M(-phi) P, P=diag(1,1,-1,-1)"
                      << std::endl;
            std::cerr << "WARNING: --mirror-gamma asserts numerical reflection "
                      << "symmetry of the complete PO model. Validate each particle "
                      << "class against a full-gamma --so3-quaternion run before "
                      << "production use." << std::endl;
        }
        std::cout << "  Haar weights: uniform in cos(beta), sum=1; "
                  << "laboratory alpha is integrated by scattering azimuth with "
                  << outputNphi << " equatorial points" << std::endl;
    }

    const std::vector<int> rowNorient;
    TraceFromSobolVariablePhi(
        nOrient, betaSym, sampledGammaSym, rowNphi, rowNorient, outputNphi,
        -1.0, std::vector<unsigned int>(), std::vector<double>(),
        &orientations, &weights, "SO(3) symmetry quotient");
}

void TracerPOTotal::TraceFromSO3FullQuaternion(int nOrient)
{
    if (nOrient <= 0)
        throw std::invalid_argument("full SO(3) quaternion orientation count must be positive");

    const double weight = 1.0 / nOrient;
    std::vector<WeightedOrientation> orientations;
    orientations.reserve(nOrient);

    for (int i = 0; i < nOrient; ++i)
    {
        const double u1 = (i + 0.5) / nOrient;
        const double u2 = RadicalInverseBase2((uint32_t)i);
        const double u3 = RadicalInverseBase((uint32_t)i, 3);
        const double r1 = std::sqrt(std::max(0.0, 1.0 - u1));
        const double r2 = std::sqrt(u1);
        const double a = 2.0 * M_PI * u2;
        const double b = 2.0 * M_PI * u3;

        // Shoemake uniform unit quaternion on SO(3).  Stored directly and
        // converted to the particle rotation matrix immediately before tracing.
        const double qx = r1 * std::sin(a);
        const double qy = r1 * std::cos(a);
        const double qz = r2 * std::sin(b);
        const double qw = r2 * std::cos(b);
        orientations.push_back(WeightedOrientation(qx, qy, qz, qw, weight));
    }

    if (m_mpiRank == 0)
        std::cout << "Full SO(3) quaternion Hammersley audit: " << nOrient
                  << " orientations, full rotation group, no beta/gamma symmetry"
                  << std::endl;

    TraceWeightedOrientations(orientations, "full SO(3) quaternion audit",
                              M_PI, 2.0*M_PI);
}

void TracerPOTotal::TraceFromSO3RuleFile(const std::string& path)
{
    const auto rule=ReadSO3RuleDegrees(path);
    std::vector<WeightedOrientation> orientations;
    orientations.reserve(rule.size());
    // Integrating a complete cone removes the laboratory azimuth offset.
    // In a product rule trace each incident direction only once. Never bin
    // neighbouring beta/gamma values or merge ordinary discrete rules.
    std::map<std::pair<double,double>,size_t> directions;
    for (const auto& row:rule) {
        if (m_phiFourier || m_phiBandlimit) {
            if (row.weight==0.) continue;
            const auto key=std::make_pair(row.beta,row.gamma);
            const auto pos=directions.emplace(key,orientations.size());
            if (!pos.second) {
                orientations[pos.first->second].weight+=row.weight;
                continue;
            }
        }
        orientations.emplace_back(row.beta,row.gamma,row.weight);
        orientations.back().alpha=row.alpha;
    }
    if (m_mpiRank==0 && orientations.size()!=rule.size())
        std::cout << "Integrated azimuth: " << rule.size() << " rule rows, "
                  << orientations.size() << " distinct incident directions" << std::endl;
    TraceWeightedOrientations(orientations,"weighted full SO(3) Haar rule",M_PI,2*M_PI);
}

void TracerPOTotal::TraceFromSobolSeed(int nOrient, unsigned int seed,
                                       double betaSym, double gammaSym)
{
    // Generate Sobol orientations mapped to [0, betaSym] x [0, gammaSym]
    // using the correct solid-angle measure:
    //   beta = arccos(1 - (1-cos(betaSym)) * u)  for uniform dOmega
    //   gamma = gammaSym * v
    if (nOrient <= 0)
        throw std::invalid_argument("Sobol orientation count must be positive");

    const double cosBetaSym = cos(betaSym),weight = 1.0 / nOrient;
    std::vector<WeightedOrientation> orientations(nOrient);
    bool weightedHaar=false, useLattice=false;
    std::function<void()> fillPrismTail;
    double prismDiameter=0.;
    if(!m_haarAlpha)
    {
        Sobol2D sobol(seed);std::vector<double> su,sv;
        sobol.generate(nOrient,su,sv);
        for(int i=0;i<nOrient;++i)
            orientations[i]=WeightedOrientation(acos(1.0-(1.0-cosBetaSym)*su[i]),gammaSym*sv[i],weight);
    }

    if (m_haarAlpha)
    {
        if((m_mirrorGamma||m_haarMirrorAudit)&&!m_particle->HasBodyXZMirror())
            throw std::runtime_error("Haar mirror: geometry has no verified body xz reflection; use full gamma.");
        const int baseCount=nOrient;
        const bool rotationAudit=!m_haarRotationAudit.empty();
        const bool partnerOnly=m_haarRotationAudit=="gamma-partner"||m_haarRotationAudit=="beta-partner";
        const bool pairs=m_haarMirrorAudit||(rotationAudit&&!partnerOnly);
        if(pairs){
            if(nOrient>std::numeric_limits<int>::max()/2)throw std::invalid_argument("Haar mirror audit count overflows");
            nOrient*=2;orientations.resize(nOrient);}
        const double sampledGamma=(m_haarMirrorAudit||m_mirrorGamma)?.5*gammaSym:gammaSym;
        // A paired mirror audit must draw exactly the same base as the
        // reconstructed half, then reflect its partner with the same weight.
        const bool sector=(m_mirrorGamma || m_haarMirrorAudit) && !rotationAudit
            && std::abs(cosBetaSym)<1.e-12 && std::abs(6*sampledGamma-M_PI)<1.e-12
            && dynamic_cast<const ConcaveHexagonal*>(m_particle);
        weightedHaar=sector && !m_hollowFocus.empty();
        useLattice=weightedHaar && HollowHaar::isLattice(m_hollowFocus);
        HollowHaar::ShiftedLattice lattice;
        HollowHaar::Joint density{};
        int bits=0;
        if(weightedHaar) {
            const auto proposal=HollowHaar::Proposal::decode(m_hollowFocus);
            density=proposal.density(m_scattering->m_wave/(2*M_PI*m_particle->LongRadius()));
            bits=proposal.bits;
            if(useLattice)lattice.reset(seed);
        }
        bool focusAll=false,split=false;
        PrismHaar::Proposal prismLaw{};
        if(m_prismAspect>0.) {
            // Use the physical coordinates after --resize / --k-eq.
            const double height=m_particle->MaximalDimention()/std::hypot(1.,m_prismAspect);
            prismDiameter=height*m_prismAspect;
            const auto band=PrismHaar::Band::make(prismDiameter,m_scattering->m_wave);
            const auto& grid=m_handler->m_sphere;
            focusAll=band.weight(grid.GetZenith(0))==1.;
            split=!focusAll && band.weight(grid.GetZenith(grid.nZenith))>0.;
            prismLaw=PrismHaar::Proposal::make(height,prismDiameter,m_scattering->m_wave,
                                               cosBetaSym,sampledGamma);
            if(m_mpiRank==0)
                std::cout<<"Prism Haar incidence v1: "<<(split?"split":focusAll?"focused":"ordinary")
                         <<" widths="<<prismLaw.s<<","<<prismLaw.t
                         <<" sectors="<<prismLaw.uCells<<"x"<<prismLaw.vCells<<std::endl;
        }
        const auto fill=[=,&orientations](bool focused) {
            Sobol3D haar(seed);
            haar.seek(m_sobolOffset);
            for (int i=0;i<baseCount;++i)
            {
                double u,v,w;
                if(useLattice)lattice.get(std::uint32_t(m_sobolOffset)+std::uint32_t(i),u,v,w);
                else haar.next(u,v,w);
                const int index=pairs?2*i:i;
                const double jacobian=focused ? prismLaw(u,v) : weightedHaar ? density(u,v) : 1.;
                if(bits>0&&bits<32)w=HollowHaar::shift(w,bits);
                orientations[index]=WeightedOrientation(std::acos(1-(1-cosBetaSym)*u),sampledGamma*v,jacobian/nOrient);
                orientations[index].alpha=2*M_PI*w;
                if(m_haarMirrorAudit){orientations[index+1]=orientations[index];
                    orientations[index+1].gamma=gammaSym-orientations[index].gamma;
                    orientations[index+1].alpha=-orientations[index].alpha;}
                if(rotationAudit){
                    auto& partner=orientations[partnerOnly?index:index+1];
                    if(!partnerOnly)partner=orientations[index];
                    if(m_haarRotationAudit=="gamma"||m_haarRotationAudit=="gamma-partner")
                        partner.gamma+=gammaSym;
                    else{
                        partner.beta=M_PI-partner.beta;
                        partner.gamma=-partner.gamma;
                        partner.alpha+=M_PI;
                    }
                }
            }
        };
        fill(focusAll);
        if(split)fillPrismTail=[fill](){fill(true);};
        if(m_mpiRank==0)
            std::cout << "Full Haar alpha: third " << (useLattice?"shifted rank-one lattice":"Owen-Sobol")
                      << " dimension, uniform alpha in [0,360) deg" << std::endl;
        if(m_mpiRank==0&&(m_mirrorGamma||m_haarMirrorAudit))
            std::cout<<"Haar mirror: "<<baseCount<<" base points, sampled gamma=0.."<<RadToDeg(sampledGamma)
                     <<" deg; partners (beta,Gamma-gamma,-alpha), "
                     <<(m_haarMirrorAudit?"explicit 2*N traces":"reconstructed P M(-phi) P, P=diag(1,1,-1,-1)")<<std::endl;
    }

    std::ostringstream label;
    label << (useLattice?"Shifted rank-one lattice(seed=":"Sobol Owen(seed=") << seed << ")";
    if(m_sobolOffset)label<<" offset="<<m_sobolOffset;
    TraceWeightedOrientations(orientations, label.str(), betaSym,gammaSym,weightedHaar || m_prismAspect>0.,
                              fillPrismTail,prismDiameter);
}

void TracerPOTotal::TraceFromSobolRing(int nBeta, int nGamma,
                                       double betaSym, double gammaSym)
{
    if (nBeta <= 0 || nGamma <= 0)
        throw std::invalid_argument("--sobol_ring requires positive Nbeta and Ngamma");

    Sobol2D sobol(42);
    std::vector<double> su, sv;
    sobol.generate(nBeta, su, sv);

    double cosBetaSym = cos(betaSym);
    int nOrient = nBeta * nGamma;
    double weight = 1.0 / nOrient;
    std::vector<WeightedOrientation> orientations;
    orientations.reserve(nOrient);

    for (int ib = 0; ib < nBeta; ++ib)
    {
        double beta = acos(1.0 - (1.0 - cosBetaSym) * su[ib]);
        double gammaShift = sv[ib];
        for (int ig = 0; ig < nGamma; ++ig)
        {
            double gammaUnit = (ig + gammaShift) / nGamma;
            gammaUnit -= std::floor(gammaUnit);
            double gamma = gammaSym * gammaUnit;
            orientations.push_back({beta, gamma, weight});
        }
    }

    if (m_mpiRank == 0)
    {
        std::cout << "Sobol ring: Sobol beta x shifted periodic gamma, Nbeta="
                  << nBeta << ", Ngamma=" << nGamma
                  << ", total=" << orientations.size() << " orientations"
                  << std::endl;
    }

    TraceWeightedOrientations(orientations, "Sobol ring", betaSym, gammaSym);
}

void TracerPOTotal::TraceExtinctionOnly(int nOrient, const std::vector<double> &diameters)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler || nOrient <= 0 || diameters.empty() || m_particle->isConcave)
        throw std::invalid_argument("Extinction-only requires a convex particle, a PO handler, and positive sample counts.");
    const double reference = m_particle->MaximalDimention();
    const double wave = m_scattering->m_wave;
    const double k = 2.0*M_PI/wave;
    const size_t sizes = diameters.size();
    if (sizes > 4096 || size_t(nOrient) > 50000000 / (4*sizes))
        throw std::invalid_argument("Extinction-only batch exceeds its bounded orientation storage; split the size list.");
    for (double d : diameters)
        if (!std::isfinite(d) || d < reference*(1.0-1e-8))
            throw std::invalid_argument("Shared extinction tracing must use the smallest requested diameter as reference.");
    const auto start = std::chrono::steady_clock::now();
    std::vector<double> samples(size_t(nOrient)*sizes*4, 0.0);
    std::vector<int> beamCounts(nOrient, 0);
    std::atomic<int> finished(0);
    m_scattering->PrepareForParallelTrace();
    ParallelExceptionState errors;
    std::cout << "Extinction-only: " << nOrient << " full-domain Hammersley orientations; "
              << sizes << " sizes; reference Dmax=" << reference
              << "; no angular Mueller grid, no GPU allocation." << std::endl;
    #pragma omp parallel
    {
        Particle particle = *m_particle;
        std::unique_ptr<Scattering> scatter(m_scattering->CloneFor(&particle, &m_incidentLight));
        HandlerPO local(&particle, &m_incidentLight, 0, wave);
        local.ConfigureForThreadLocalPrepare(*handler, scatter.get());
        std::vector<Beam> beams;
        PreparedOrientation prepared;
        #pragma omp for schedule(dynamic, 1)
        for (int i=0; i<nOrient; ++i)
        {
            if (errors.Failed()) continue;
            try
            {
                const double u=(i+0.5)/nOrient;
                const double v=RadicalInverseBase2(uint32_t(i));
                particle.Rotate(std::acos(1.0-2.0*u), 2.0*M_PI*v, 0.0);
                beams.clear();
                if (!scatter->ScatterLightWithLimitRetry(0, 0, beams, true))
                    throw std::runtime_error("Extinction-only: incomplete trace; refusing partial-orientation output.");
                beamCounts[i]=int(beams.size());
                const double incoming=scatter->GetIncedentEnergy();
                local.PrepareBeams(beams, 1.0, prepared);
                for (size_t j=0; j<sizes; ++j)
                {
                    const double scale=diameters[j]/reference;
                    const double scale2=scale*scale;
                    const double ext=local.ComputeForwardExtinctionOtScaled(prepared,scale,k,local.AbsorptionCoefficient());
                    double outgoing=0.0, unabsorbed=0.0;
                    for (const auto &ray : prepared.integralRays)
                    {
                        double attenuation=1.0;
                        if (!ray.absorptionPaths.empty())
                        {
                            attenuation=0.0;
                            for (double path : ray.absorptionPaths)
                                attenuation += path>DBL_EPSILON ? std::exp(local.AbsorptionCoefficient()*path*scale) : 1.0;
                            attenuation/=ray.absorptionPaths.size();
                        }
                        unabsorbed+=ray.unabsorbedEnergy*scale2;
                        outgoing+=ray.unabsorbedEnergy*scale2*attenuation*attenuation;
                    }
                    const size_t offset=(size_t(i)*sizes+j)*4;
                    samples[offset]=incoming*scale2;
                    samples[offset+1]=ext;
                    samples[offset+2]=outgoing;
                    samples[offset+3]=unabsorbed;
                    for (size_t c=0; c<4; ++c)
                        if (!std::isfinite(samples[offset+c]))
                            throw std::runtime_error("Nonfinite extinction-only contribution.");
                }
                const int done=++finished;
                if (done % std::max(1,nOrient/8)==0)
                {
                    #pragma omp critical(extinction_progress)
                    std::cout << "Extinction-only progress " << done << "/" << nOrient << std::endl;
                }
            }
            catch (...) { errors.Capture(); }
        }
    }
    errors.Rethrow();
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const std::string filename=m_resultDirName+"_extinction.tsv";
    std::ofstream out(filename.c_str());
    if (!out) throw std::runtime_error("Cannot open extinction-only output: "+filename);
    out << "Dmax_um\twavelength_um\tn_orient\tG\tCext_OT\tCout_ray\tCout_unabsorbed_ray"
        << "\tCabs_ray_loss\tCabs_including_unclosed_rays\tCsca_OT_minus_ray_loss\talbedo_OT_ray"
        << "\tCsca_GO_plus_shadow\tray_closure_relative\tQext_OT\tseconds\tstatus\n";
    out << std::setprecision(17);
    for (size_t j=0; j<sizes; ++j)
    {
        double sums[4]={0,0,0,0};
        // Fixed orientation-order reduction, independent of OpenMP scheduling.
        for (int i=0; i<nOrient; ++i)
            for (int c=0; c<4; ++c) sums[c]+=samples[(size_t(i)*sizes+j)*4+c]/nOrient;
        const double G=sums[0], ext=sums[1], escaped=sums[2], unabsorbed=sums[3];
        const double absorption=unabsorbed-escaped;
        const double sca=ext-absorption;
        const bool physical=G>0 && ext>0 && sca>=0 && sca<=ext;
        out << diameters[j] << '\t' << wave << '\t' << nOrient << '\t' << G << '\t' << ext
            << '\t' << escaped << '\t' << unabsorbed << '\t' << absorption << '\t' << G-escaped
            << '\t' << sca << '\t' << sca/ext << '\t' << G+escaped << '\t' << (G-unabsorbed)/G
            << '\t' << ext/G << '\t' << seconds << '\t'
            << (physical ? "OT_with_approximate_ray_absorption" : "check_energy_balance") << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Failed writing extinction-only table.");
    std::ostringstream log;
    log << "\nEXTINCTION_ONLY: forward optical theorem; ray absorption is a separate approximation.\n"
        << "No angular Csca quadrature was computed. Join Cext_OT with saved absolute M11 when available.\n"
        << "Reference Dmax=" << reference << "; full beta=0..pi, gamma=0..2pi, no symmetry reduction.\n"
        << "Max output beam count=" << *std::max_element(beamCounts.begin(),beamCounts.end())
        << "; elapsed seconds=" << seconds << "\n"
        << m_scattering->TraceCutoffReport() << handler->BeamCutoffReport();
    if (TextReportsEnabled()) AppendIntegralCharacteristicsLog(m_resultDirName,log.str());
    std::cout << log.str() << "Saved " << filename << std::endl;
}

void TracerPOTotal::TraceFromHammersley(int nOrient, double betaSym,
                                        double gammaSym)
{
    if (nOrient <= 0)
        throw std::invalid_argument("Hammersley orientation count must be positive");

    double cosBetaSym = cos(betaSym);
    double weight = 1.0 / nOrient;
    std::vector<WeightedOrientation> orientations;
    orientations.reserve(nOrient);

    for (int i = 0; i < nOrient; ++i)
    {
        double u = (i + 0.5) / nOrient;
        double v = RadicalInverseBase2((uint32_t)i);
        double beta = acos(1.0 - (1.0 - cosBetaSym) * u);
        double gamma = gammaSym * v;
        orientations.push_back({beta, gamma, weight});
    }

    if (m_mpiRank == 0)
        std::cout << "Hammersley: " << nOrient << " orientations" << std::endl;

    TraceWeightedOrientations(orientations, "Hammersley", betaSym, gammaSym);
}

void TracerPOTotal::TraceFromLattice(int nOrient, double betaSym,
                                     double gammaSym)
{
    TraceFromLatticeGenerator(nOrient, PickLatticeGenerator(nOrient),
                              betaSym, gammaSym);
}

void TracerPOTotal::TraceFromLatticeGenerator(int nOrient, int generator,
                                              double betaSym,
                                              double gammaSym)
{
    if (nOrient <= 0)
        throw std::invalid_argument("Lattice orientation count must be positive");

    double cosBetaSym = cos(betaSym);
    double weight = 1.0 / nOrient;
    generator = NormalizeLatticeGenerator(nOrient, generator);
    std::vector<WeightedOrientation> orientations;
    orientations.reserve(nOrient);

    for (int i = 0; i < nOrient; ++i)
    {
        double u = (i + 0.5) / nOrient;
        double v = (((long long)i * generator) % nOrient + 0.5) / nOrient;
        double beta = acos(1.0 - (1.0 - cosBetaSym) * u);
        double gamma = gammaSym * v;
        orientations.push_back({beta, gamma, weight});
    }

    if (m_mpiRank == 0)
        std::cout << "Rank-1 lattice: " << nOrient
                  << " orientations, generator=" << generator << std::endl;

    TraceWeightedOrientations(orientations, "Rank-1 lattice", betaSym, gammaSym);
}

void TracerPOTotal::TraceFromEulerQuadrature(int nBeta, int nGamma,
                                             double betaSym, double gammaSym)
{
    if (nBeta <= 0 || nGamma <= 0)
        throw std::invalid_argument("--euler_quad requires positive Nbeta and Ngamma");

    std::vector<WeightedOrientation> orientations = BuildEulerOrientations(
        nBeta, nGamma, betaSym, gammaSym);

    if (m_mpiRank == 0)
    {
        std::cout << "Euler quadrature: Gauss-Legendre in cos(beta) x "
                  << "periodic midpoint gamma, Nbeta=" << nBeta
                  << ", Ngamma=" << nGamma
                  << ", algebraic beta order=" << (2 * nBeta - 1)
                  << ", total=" << orientations.size() << " orientations"
                  << std::endl;
    }

    TraceWeightedOrientations(orientations, "Euler quadrature", betaSym, gammaSym);
}

void TracerPOTotal::TraceFromEulerAdaptiveGamma(int nBeta, int nGammaMax,
                                                double betaSym, double gammaSym)
{
    if (nBeta <= 0 || nGammaMax <= 0)
        throw std::invalid_argument("--euler_adapt requires positive Nbeta and NgammaMax");

    double muMin = std::cos(betaSym);
    double muMax = 1.0;
    if (muMin > muMax)
        std::swap(muMin, muMax);

    std::vector<double> mu;
    std::vector<double> muWeights;
    BuildGaussLegendreInterval(nBeta, muMin, muMax, mu, muWeights);

    const double muSpan = muMax - muMin;
    std::vector<double> betas(nBeta, 0.0);
    double maxRing = 0.0;
    for (int ib = 0; ib < nBeta; ++ib)
    {
        double clampedMu = std::max(-1.0, std::min(1.0, mu[ib]));
        betas[ib] = std::acos(clampedMu);
        maxRing = std::max(maxRing, std::sin(betas[ib]));
    }
    if (maxRing <= DBL_EPSILON)
        maxRing = 1.0;

    int minGamma = std::max(6, nGammaMax / 4);
    minGamma = ((minGamma + 5) / 6) * 6;
    nGammaMax = ((nGammaMax + 5) / 6) * 6;
    if (nGammaMax < minGamma)
        nGammaMax = minGamma;

    std::vector<WeightedOrientation> orientations;
    orientations.reserve((size_t)nBeta * (size_t)nGammaMax);
    std::vector<int> gammaCounts(nBeta, 0);

    for (int ib = 0; ib < nBeta; ++ib)
    {
        double betaWeight = (muSpan > 0.0)
            ? muWeights[ib] / muSpan
            : 1.0 / nBeta;

        int nGamma = (int)std::ceil(nGammaMax * std::sin(betas[ib]) / maxRing);
        nGamma = std::max(minGamma, nGamma);
        nGamma = ((nGamma + 5) / 6) * 6;
        nGamma = std::min(nGammaMax, nGamma);
        gammaCounts[ib] = nGamma;

        for (int ig = 0; ig < nGamma; ++ig)
        {
            double gamma = gammaSym * (ig + 0.5) / nGamma;
            orientations.push_back(WeightedOrientation(
                betas[ib], gamma, betaWeight / nGamma));
        }
    }

    double weightSum = 0.0;
    for (const WeightedOrientation &orientation : orientations)
        weightSum += orientation.weight;
    if (weightSum > 0.0)
        for (WeightedOrientation &orientation : orientations)
            orientation.weight /= weightSum;

    if (m_mpiRank == 0)
    {
        int minUsed = gammaCounts.empty() ? 0 : gammaCounts[0];
        int maxUsed = gammaCounts.empty() ? 0 : gammaCounts[0];
        long long sumUsed = 0;
        for (int n : gammaCounts)
        {
            minUsed = std::min(minUsed, n);
            maxUsed = std::max(maxUsed, n);
            sumUsed += n;
        }
        std::cout << "Euler adaptive gamma: Gauss-Legendre in cos(beta), "
                  << "Nbeta=" << nBeta << ", NgammaMax=" << nGammaMax
                  << ", Ngamma range=" << minUsed << ".." << maxUsed
                  << ", total=" << orientations.size()
                  << " orientations, saved="
                  << (100.0 * (1.0 - (double)orientations.size()
                              / std::max(1.0, (double)nBeta * nGammaMax)))
                  << "% vs fixed" << std::endl;
    }

    TraceWeightedOrientations(orientations, "Euler adaptive gamma",
                              betaSym, gammaSym);
}

// Only enabled relative cutoffs can make a paired lower pass differ from
// the ordered subset of the upper pass. Both storage formats support replay.
template<class Range>
static bool PrepareIndependentLowerIfNeeded(HandlerPO &handler, Range &beams,
                                          int depth, double weight, PreparedOrientation &lower)
{
    const bool useJ = (handler.m_beamCutoffJRel >= 0 ? handler.m_beamCutoffJRel : handler.m_targetEps) > 0;
    const bool useArea = (handler.m_beamCutoffAreaRel >= 0 ? handler.m_beamCutoffAreaRel : handler.m_targetEps) > 0;
    const bool useImportance = handler.m_beamCutoffImportanceRel > 0;
    if (!useJ && !useArea && !useImportance) return false;

    double upperMax[3] = {}, lowerMax[3] = {};
    for (const Beam &beam : beams)
    {
        if (beam.lastFacetId == __INT_MAX__) continue;
        const double j = useJ || useImportance ? beam.J.Norm() : 0.;
        const double a = useArea || useImportance ? beam.Area() : 0.;
        const double values[3] = {useJ ? j : 0., useArea ? a : 0., useImportance ? j*a : 0.};
        for (int k = 0; k < 3; ++k)
        {
            upperMax[k] = std::max(upperMax[k], values[k]);
            if (beam.nActs <= depth) lowerMax[k] = std::max(lowerMax[k], values[k]);
        }
    }
    if (std::equal(upperMax, upperMax+3, lowerMax)) return false;

    std::vector<Beam> lowerRaw;
    for (const Beam &beam : beams)
        if (beam.nActs <= depth || beam.lastFacetId == __INT_MAX__)
            lowerRaw.push_back(beam);
    handler.PrepareBeams(lowerRaw, weight, lower);
    return true;
}

void TracerPOTotal::TraceWeightedOrientations(
    const std::vector<WeightedOrientation> &orientations,
    const std::string &label, double betaSym, double gammaSym, bool weightedHaar,
    const std::function<void()>& fillPrismTail,double prismDiameter)
{
    DevTimeline::Mark("t_begin");
    int nOrient = (int)orientations.size();
    if (nOrient <= 0)
        throw std::invalid_argument("orientation list must be non-empty");

    // MPI: each rank processes a subset of orientations
    int myStart = m_mpiRank * nOrient / m_mpiSize;
    int myEnd = (m_mpiRank + 1) * nOrient / m_mpiSize;
    int myCount = myEnd - myStart;

    if (m_mpiRank == 0)
        std::cout << label << ": " << nOrient << " orientations"
                  << (m_mpiSize > 1 ? " (" + std::to_string(myCount) + " per rank, " + std::to_string(m_mpiSize) + " ranks)" : "")
                  << ", beta_sym=" << RadToDeg(betaSym) << " deg, gamma_sym="
                  << RadToDeg(gammaSym) << " deg" << std::endl;

    CalcTimer timer;
    timer.Start();
    if (m_mpiRank == 0) OutputStartTime(timer);

    m_handler->SetNormIndex(1);

    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in TraceWeightedOrientations" << std::endl;
        throw std::exception();
    }
    const bool computeNoShadow = handlerPO->ComputeNoShadow();
    const int lastPrefix=m_orientationPrefixCounts.empty()?0:m_orientationPrefixCounts.back();
    if(lastPrefix){
        if(m_mpiSize!=1||lastPrefix>=nOrient||computeNoShadow||m_analyticBackscatter
            ||m_analyticFacetSamples||m_analyticAzimuthGaussian)
            throw std::runtime_error("orientation prefix output requires one-rank native PO without diagnostic or no-shadow outputs");
        // A Sobol change of variables contributes J(point)/N. The Jacobian
        // is independent of count and offset. A prefix of m points is
        // exactly rescaled by N/m as in the equal-weight path.
        for(const auto& orientation:orientations)
            if(!weightedHaar && std::fabs(orientation.weight-1./nOrient)>1e-14/nOrient)
                throw std::runtime_error("orientation prefix output requires equally weighted orientations");
    }
    const bool pairedHollow = m_pairedDepth && dynamic_cast<const ConcaveHexagonal *>(m_particle)
        && dynamic_cast<ScatteringNonConvex *>(m_scattering);
    if(m_pairedDepth&&((m_particle->IsConcave()&&!pairedHollow)||m_particle->isAggregated||m_mpiSize!=1||computeNoShadow||m_analyticFacetSamples||m_analyticBackscatter||m_analyticAzimuthGaussian))
        throw std::runtime_error("paired-depth cache unsupported for this geometry/pruning/diagnostic mode; use independent traces");
    m_phiSubrulesWritten=false;
    if(!m_phiSubrules.empty()){
        // RunConfig refuses the other options; these depend on run state.
        if(m_mpiSize!=1||lastPrefix||m_pairedDepth||computeNoShadow||m_analyticBackscatter||m_analyticFacetSamples
           ||m_analyticAzimuthGaussian||handlerPO->IsFftEnabled()||handlerPO->FftPhiFactor()>1)
            throw std::runtime_error("--phi-subrules supports only one-rank unpaired native PO requests without FFT, prefixes, no-shadow or diagnostic outputs");
        const int requestPhi=handlerPO->m_sphere.nAzimuth;
        for(int rule:m_phiSubrules){const int stride=rule>0?requestPhi/rule:0;
            if(rule<=0||rule>=requestPhi||requestPhi%rule!=0||(stride&(stride-1))!=0)
                throw std::runtime_error("--phi-subrules does not divide this request's azimuth grid by a power of two");}
    }


    std::unique_ptr<AnalyticBackscatter::ReturnControl> analyticControl;
    int backwardIndex = -1;
    double analyticSetupSeconds = 0.0;
    std::vector<double> controlValues, rawBackscatter, rawNoShadow;
    if (m_analyticBackscatter)
    {
        if (m_mpiSize != 1)
            throw std::runtime_error("--analytic-backscatter currently requires one MPI rank.\n  Fix: run one rank with --threads N, or remove the flag.");
        for (int t=0; t<=handlerPO->m_sphere.nZenith; ++t)
            if (PoleMueller::IsBackward(handlerPO->m_sphere.GetZenith(t))) backwardIndex=t;
        if (backwardIndex<0)
            throw std::runtime_error("--analytic-backscatter requires an exact 180-degree row.\n  Fix: use --scattering-grid 179 180 4 1, or a theta grid containing 180.");
        const auto setupStart=std::chrono::steady_clock::now();
        Particle geometry=*m_particle;
        geometry.Rotate(0,0,0);
        if (geometry.IsConcave() || geometry.isAggregated)
            throw std::runtime_error("--analytic-backscatter requires one convex particle.\n  Fix: use a convex prism or remove the flag.");
        std::vector<AnalyticBackscatter::Face> faces;
        for (int f=0; f<geometry.nFacets; ++f)
        {
            AnalyticBackscatter::Face face;
            const Facet &facet=geometry.facets[f];
            face.normal=AnalyticBackscatter::Vec(facet.ex_normal.cx,facet.ex_normal.cy,facet.ex_normal.cz);
            for (int v=0; v<facet.nVertices; ++v)
                face.vertices.push_back(AnalyticBackscatter::Vec(facet.arr[v].cx,facet.arr[v].cy,facet.arr[v].cz));
            faces.push_back(face);
        }
        analyticControl.reset(new AnalyticBackscatter::ReturnControl(faces,
            real(geometry.GetRefractiveIndex()),m_scattering->m_wave,m_analyticReturnOrder));
        if (!analyticControl->SupportsDomain(betaSym,gammaSym))
            throw std::runtime_error("--analytic-backscatter cannot verify the declared beta/gamma symmetry for its physical strips.\n  Fix: use --symmetry 1 1 for full-sphere sampling, or remove the flag.");
        controlValues.resize(nOrient);
        rawBackscatter.resize(nOrient);
        if (computeNoShadow) rawNoShadow.resize(nOrient);
        for (int i=0; i<nOrient; ++i)
        {
            const WeightedOrientation &o=orientations[i];
            if (o.useQuaternion)
                throw std::runtime_error("analytic backscatter requires beta/gamma orientations");
            // R^T*(0,0,1), the body-frame source direction used by Particle::Rotate.
            const AnalyticBackscatter::Vec source(-std::sin(o.beta)*std::cos(o.gamma),
                std::sin(o.beta)*std::sin(o.gamma),std::cos(o.beta));
            controlValues[i]=analyticControl->Evaluate(source);
        }
        analyticSetupSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-setupStart).count();
        std::cout << "Analytic backscatter: " << analyticControl->StripCount()
                  << " physical return strips, known mean=" << std::setprecision(12)
                  << analyticControl->Mean() << ", moment refinement="
                  << analyticControl->RefinementError() << ", setup+profiles="
                  << analyticSetupSeconds << " s" << std::endl;
    }

    std::unique_ptr<AnalyticFacetAverage::Control> facetControl;
    AnalyticGpuModel facetModel;
    std::vector<std::array<AnalyticBackscatter::Vec,3>> bodyFrames;
    std::vector<double> facetReflectionCells,facetShadowCells,facetRawSamples,facetRawNS;
    std::vector<AnalyticFacetAverage::Components> facetSampleControls;
    std::vector<double> facetTheta;
    std::vector<double> gaussianPointCells,gaussianMeanCells;
    std::vector<AnalyticAzimuthGaussian::Values> gaussianSamples;
    double gaussianSeconds=0;
    double facetSetupSeconds=0;
    int facetRows=handlerPO->m_sphere.nZenith+1;
    const char* boundColumn=AnalyticFacetAverage::IndependentRefinementRows()
        ? "\trow_refinement\n" : "\tgrid_dependent_row_refinement\n";
    const int facetAz=handlerPO->m_sphere.nAzimuth;
    const auto makeBodyFrame=[](const WeightedOrientation &o)
    {
        std::array<AnalyticBackscatter::Vec,3> frame;double R[3][3];
            if(o.useQuaternion)
            {
                const double norm=std::sqrt(o.qx*o.qx+o.qy*o.qy+o.qz*o.qz+o.qw*o.qw);
                const double x=o.qx/norm,y=o.qy/norm,z=o.qz/norm,w=o.qw/norm;
                R[0][0]=1-2*(y*y+z*z);R[0][1]=2*(x*y-w*z);R[0][2]=2*(x*z+w*y);
                R[1][0]=2*(x*y+w*z);R[1][1]=1-2*(x*x+z*z);R[1][2]=2*(y*z-w*x);
                R[2][0]=2*(x*z-w*y);R[2][1]=2*(y*z+w*x);R[2][2]=1-2*(x*x+y*y);
            }
            else
            {
                const double ca=std::cos(o.alpha),sa=std::sin(o.alpha),cb=std::cos(o.beta),sb=std::sin(o.beta),cg=std::cos(o.gamma),sg=std::sin(o.gamma);
                R[0][0]=ca*cb*cg-sa*sg;R[0][1]=-ca*cb*sg-sa*cg;R[0][2]=ca*sb;
                R[1][0]=sa*cb*cg+ca*sg;R[1][1]=-sa*cb*sg+ca*cg;R[1][2]=sa*sb;
                R[2][0]=-sb*cg;R[2][1]=sb*sg;R[2][2]=cb;
            }
        for(int axis=0;axis<3;++axis)
            frame[axis]=AnalyticBackscatter::Vec(R[axis][0],R[axis][1],R[axis][2]);
        return frame;
    };
    if(m_analyticFacetAverage)
    {
        if(m_mpiSize!=1)
            throw std::runtime_error("--analytic-facet-average requires one MPI rank.\n  Fix: use one rank with --threads N.");
        const auto started=std::chrono::steady_clock::now();
        Particle geometry=*m_particle;geometry.Rotate(0,0,0);
        std::vector<AnalyticBackscatter::Face> faces;
        for(int f=0;f<geometry.nFacets;++f)
        {
            AnalyticBackscatter::Face face;const Facet &part=geometry.facets[f];
            face.normal=AnalyticBackscatter::Vec(part.ex_normal.cx,part.ex_normal.cy,part.ex_normal.cz);
            for(int v=0;v<part.nVertices;++v)
                face.vertices.push_back(AnalyticBackscatter::Vec(part.arr[v].cx,part.arr[v].cy,part.arr[v].cz));
            faces.push_back(face);
        }
        for(int t=0;t<facetRows;++t)facetTheta.push_back(handlerPO->m_sphere.GetZenith(t));
        const ::complex ri=geometry.GetRefractiveIndex();
        facetControl.reset(new AnalyticFacetAverage::Control(faces,std::complex<double>(real(ri),imag(ri)),
            m_scattering->m_wave,facetTheta,shadowOff ? "off":m_analyticShadowControl,m_analyticMeanCache,m_analyticMeanReferenceGrid,m_analyticMeanThreads,handlerPO->IsGpuEnabled()));
        if(handlerPO->IsGpuEnabled()){
            facetModel=facetControl->GpuModel();
            facetModel.reducedApertures=!m_hollowFocus.empty();
        }
        if(!facetControl->SupportsDomain(betaSym,gammaSym))
            throw std::runtime_error("analytic facet control cannot verify this orientation symmetry.\n  Fix: use --symmetry 1 1.");
        facetReflectionCells.assign(static_cast<size_t>(facetAz)*facetRows,0);
        facetShadowCells=facetReflectionCells;
        if(m_analyticAzimuthGaussian){gaussianPointCells=facetReflectionCells;gaussianMeanCells=facetReflectionCells;}
        if(m_analyticFacetSamples)
        {
            const size_t samples=static_cast<size_t>(nOrient)*facetRows;
            if(samples>8000000)
                throw std::runtime_error("analytic facet sample output exceeds eight million rows.\n  Fix: remove --analytic-facet-samples or reduce the grid/count.");
            facetRawSamples.assign(samples,0);facetSampleControls.assign(samples,AnalyticFacetAverage::Components{0,0});
            if(m_analyticAzimuthGaussian)gaussianSamples.assign(samples,AnalyticAzimuthGaussian::Values{0,0});
            if(computeNoShadow)facetRawNS.assign(samples,0);
        }
        facetSetupSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        std::cout << "Analytic facet average: all " << facetRows << " theta rows, shadow=" << m_analyticShadowControl
                  << ", component refinement=" << facetControl->RefinementError() << ", setup=" << facetSetupSeconds << " s" << std::endl;
    }

    const auto facetWeights=AnalyticFacetAverage::ReadControlWeights(m_analyticControlWeights,facetTheta);
    // EnvInt accepts only positive integers. Read the producer switch as a
    // boolean so an explicit zero really keeps both CUDA paths on the consumer.
    const bool producerUsesCuda=!std::getenv("MBS_GPU_HYBRID_PRODUCER_CUDA")
        || EnvEnabled("MBS_GPU_HYBRID_PRODUCER_CUDA");
    const bool residentFacetControl = ResidentFacetControl::Eligible(
        ResidentFacetControl::Enabled(std::getenv("MBS_GPU_RESIDENT_FACET_CONTROL")),
        bool(facetControl), bool(analyticControl), m_analyticFacetSamples,
        m_analyticAzimuthGaussian, EnvEnabled("MBS_GPU_TRACE_HYBRID") && producerUsesCuda);


    m_incomingEnergy = 0;
    handlerPO->m_outputEnergy = 0;
    handlerPO->m_extinctionCrossSectionOt = 0;
    handlerPO->m_hasExtinctionOt = false;
    handlerPO->M.ClearArr();
    handlerPO->M_noshadow.ClearArr();
    handlerPO->CleanJ();

    // Phase 1 traces and preprocesses orientations in parallel using
    // thread-local Particle/Scattering/HandlerPO state. Phase 2 then performs
    // the diffraction loops in parallel with local Mueller accumulators.
    int nAz = handlerPO->m_sphere.nAzimuth;
    int nZen = handlerPO->m_sphere.nZenith;
    int fourierMaxOrder=0;
    AzimuthFourier::GridStats bandStats;
    if ((m_phiFourier || m_phiBandlimit) && (nAz!=1 || !handlerPO->isCoh ||
        handlerPO->IsGpuEnabled()!=m_phiBandlimit ||
        computeNoShadow || m_pairedDepth || facetControl || analyticControl))
        throw std::invalid_argument("Unsupported Fourier azimuth worker configuration");
    std::unique_ptr<Arr2D> pairedMatrices;
    double pairedExtinctionOt=0;
    if(m_pairedDepth){pairedMatrices.reset(new Arr2D(nAz+1,nZen+1,4,4));pairedMatrices->ClearArr();}
    std::unique_ptr<Arr2D> prefixMatrices,prefixLowerMatrices;
    std::vector<double> prefixReflection,prefixShadow;
    double prefixIncoming=0,prefixOutgoing=0,prefixExtinction=0,prefixLowerExtinction=0;
    int prefixCollected=0;
    struct PartialPrefix {
        int end=0, collected=0;
        double incoming=0,outgoing=0,extinction=0;
        std::unique_ptr<Arr2D> matrix;
        std::vector<double> reflection,shadow;
    };
    std::vector<PartialPrefix> extraPrefixes;
    // Disjoint intervals allow orientation producers to finish out of order.
    // Fold them before applying normalization or mirror symmetry when writing.
    for(int count:m_orientationPrefixCounts){
        if(count==lastPrefix)break;
        PartialPrefix part;
        part.end=count;
        part.matrix.reset(new Arr2D(nAz+1,nZen+1,4,4));
        part.matrix->ClearArr();
        part.reflection.assign(facetReflectionCells.size(),0.);
        part.shadow.assign(facetShadowCells.size(),0.);
        extraPrefixes.push_back(std::move(part));
    }
    if(lastPrefix){
        prefixReflection.assign(facetReflectionCells.size(),0);prefixShadow.assign(facetShadowCells.size(),0);
        prefixMatrices.reset(new Arr2D(nAz+1,nZen+1,4,4));prefixMatrices->ClearArr();
        if(m_pairedDepth){prefixLowerMatrices.reset(new Arr2D(nAz+1,nZen+1,4,4));prefixLowerMatrices->ClearArr();}
    }
    // Split a scheduled range at the fixed prefix boundary. This also works
    // when the CPU/GPU producers finish disjoint ranges out of order.
    const auto prefixBoundedChunk=[&](int start,int count){
        for(const auto& part:extraPrefixes)if(part.end>start)return std::min(count,part.end-start);
        return lastPrefix&&start<lastPrefix
            ?std::min(count,lastPrefix-start):count;
    };



    const long long availMB = EffectiveMemAvailableMb();
    int maximumChunk = std::max(1, std::min(4096, myCount));
    if (m_sobolChunkSize > 0)
        maximumChunk = std::max(1, std::min(maximumChunk, m_sobolChunkSize));
    // A 20-face depth-14 trace needs a much wider device work queue than a
    // prism. Bound resident batches before allocating GPU scratch; otherwise
    // successful early batches would grow until every later batch retraced on
    // the CPU. The device allocator still rechecks current free memory.
    if(handlerPO->IsGpuEnabled()&&m_particle->nFacets>16
       &&EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT"))maximumChunk=std::min(maximumChunk,64);
    bool orderedResidentFacet = false;
    bool wideResident = false;
#ifdef USE_CUDA
    const auto* residentScattering=dynamic_cast<const ScatteringConvex*>(m_scattering);
    const bool directRequested=EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT");
    const bool directEligible=!m_azimuthAspect&&!m_phiBandlimit&&(!facetControl||residentFacetControl)&&!analyticControl&&!m_analyticFacetSamples
        &&!m_analyticAzimuthGaussian&&handlerPO->CanHandleResidentConvexGpu();
    const bool queueEligible=!m_azimuthAspect&&handlerPO->IsGpuEnabled()&&EnvEnabled("MBS_GPU_TRACE_CONVEX_QUEUE")
        &&residentScattering&&residentScattering->CanPrepareGpuInput()&&(!directRequested||directEligible);
    const bool residentEligible=queueEligible&&directRequested&&directEligible;
    orderedResidentFacet = residentEligible && residentFacetControl;
    // Hybrid also feeds a CPU producer from maximumChunk. Its existing CPU
    // packet limit must not grow when this GPU-only experiment is selected.
    wideResident = residentEligible && GpuConvexQueue::Capacity::WideChunksEnabled()
        && !EnvEnabled("MBS_GPU_TRACE_HYBRID");
    // One boundary cleanup before producers start. Raw-queue tracing with
    // direct=0 still owns its trace scratch; unsupported modes release both
    // otherwise idle pools without taking locks in each diffraction call.
    if((!queueEligible||GpuConvexQueue::Capacity::WorkspaceExplicitlyDisabled())
       &&!GpuConvexQueue::ReleaseWorkspace())
        throw std::runtime_error("GPU trace workspace cleanup failed at native boundary");
    if(!residentEligible&&!HandlerPO::ReleaseIdleBoundedResidentGpuCache())
        throw std::runtime_error("GPU resident workspace cleanup failed at native boundary");
    if(GpuConvexQueue::Capacity::DeepEnabled()&&residentEligible){
        const int requested=maximumChunk;
        const auto limit=GpuConvexQueue::ResidentChunkLimit(requested,m_particle->nFacets,
            m_scattering->GetMaxReflections(),wideResident);
        maximumChunk=std::min(maximumChunk,limit.count);
        std::cerr<<"GPU convex resident chunk cap: requested_upper="<<requested<<" selected="<<maximumChunk
            <<" faces="<<m_particle->nFacets<<" depth="<<m_scattering->GetMaxReflections()
            <<" budget_MiB="<<limit.budgetBytes/1048576.<<" worst_retry_MiB="<<limit.reservedBytes/1048576.
            <<" wide_chunks="<<(wideResident?1:0)<<" CPU_fallback_max="<<GpuChunkRetry::SafeUpper
            <<" retries_reserved=2 reason="<<(limit.fits?"memory_budget":limit.queried?"insufficient_budget_CPU_fallback_possible":"memory_query_failed_conservative_1")<<std::endl;
    }
#endif
    const bool pipeline=m_orientationPipeline && handlerPO->IsGpuEnabled();
    // An unmeasured deep, joined rosette can produce hundreds of MiB per orientation.
    const bool heavyRosette=m_particle->IsJoinedBulletRosette() && m_scattering->GetMaxReflections()>=12;
    PreparedChunkController memoryChunks(maximumChunk,(pipeline ? 2:1)*(m_pairedDepth?2:1),
                                         m_preparedMemoryKey,heavyRosette?1:16);
    int nThreads = 1;
#ifdef _OPENMP
    #pragma omp parallel
    {
        #pragma omp single
        nThreads = omp_get_num_threads();
    }
#endif
    const int preparationThreads=m_prepareThreads>0?m_prepareThreads:nThreads;
    std::cerr << "PO preparation threads: " << preparationThreads << std::endl;

    if (m_mpiRank == 0)
    {
        std::ostringstream log;
        log << "Memory: " << availMB << " MB available";
        if (HostMemoryBudgetOverrideKb() > 0)
            log << " (shared budget)";
        log << ", adaptive prepared-orientation chunks (pilot "
            << memoryChunks.Next(myCount) << "), "
            << nThreads << " threads";
        std::cerr << log.str() << std::endl;
        AppendTextLog(log.str() + "\n");
    }

    double phase1_total = 0, phase2_total = 0;
    const bool profileOrientation = m_profilePhases || EnvEnabled("MBS_ORIENTATION_TIMING");
    double controlSeconds=0.0,diffractionSeconds=0.0,residentTraceKernelSeconds=0.0;
    double pairedLowerDiffractionSeconds=0.0,memoryAccountingSeconds=0.0,progressReportSeconds=0.0;
    // CUDA paired depth: orientations whose lower depth came from the shared
    // pass and orientations that needed the separate lower pass.
    long long pairedSharedOrientations=0,pairedSeparateOrientations=0;
    double consumerReleaseSeconds=0.0,producerReleaseSeconds=0.0,retireWaitSeconds=0.0;
    double analyticPackOverlapSeconds=0.0;size_t analyticPackOverlapChunks=0;
    double preparedWaitSeconds=0.0,producerWaitSeconds=0.0;
    const auto processingStarted=std::chrono::steady_clock::now();
    DevTimeline::Mark("t_proc_begin");
    // Paired depth: copy the lower-depth beams during the parallel preparation
    // (the old behaviour) when a shared pass cannot use the upper beams in this
    // request anyway, so the copy stays off the diffraction thread; otherwise
    // fill them only for the rare batch that needs a separate lower pass.
    // The conditions mirror sharePairedCpu and sharedLowerGpu in processBlock.
    // MBS_PO_PAIRED_EAGER_COPY=1 always copies.
    const bool pairedSeparateForced=EnvEnabled("MBS_PO_PAIRED_SEPARATE");
    const bool sharedLowerPassPossible=handlerPO->IsGpuEnabled()
        ?(handlerPO->isCoh&&!computeNoShadow&&!handlerPO->IsFftEnabled()&&!m_analyticFacetSamples&&!analyticControl
          &&!pairedSeparateForced&&!EnvEnabled("MBS_GPU_OVERLAP_ANALYTIC_PACK"))
        :!pairedSeparateForced;
    const bool eagerLowerCopy=m_pairedDepth&&(EnvEnabled("MBS_PO_PAIRED_EAGER_COPY")||!sharedLowerPassPossible);
    double rotationCpuSeconds = 0.0;
    double traceCpuSeconds = 0.0;
    double prepareCpuSeconds = 0.0;
    std::vector<Beam> outBeams;
    long long count = 0;
    const bool reuseHost=!m_preparedReuseKey.empty() && PreparedReuse::Cache().limit>0;
    const auto parallelSetupStarted=std::chrono::steady_clock::now();
    m_scattering->PrepareForParallelTrace();
    const double parallelSetupSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-parallelSetupStarted).count();

#ifdef USE_CUDA
    // Only the first refinement intervals of the coarse hollow-column
    // level recur with new theta rows. Keep independent pilots and large
    // one-shot intervals out of the resident working set.
    GpuBeamReuse::Session gpuReplay;
    if(handlerPO->IsGpuEnabled() && handlerPO->isCoh && !handlerPO->IsFftEnabled()
       && !m_hollowFocus.empty() && !m_preparedReuseKey.empty() && m_haarAlpha && m_mpiSize==1 && !m_pairedDepth
       && !m_phiBandlimit && !m_phiFourier && !computeNoShadow && !analyticControl
       && !m_analyticFacetSamples && !m_analyticAzimuthGaussian
       && !m_scattering->m_gpuTracePrefilter && !EnvEnabled("MBS_GPU_OVERLAP_ANALYTIC_PACK")
       && !EnvEnabled("MBS_GPU_TRACE_HYBRID") && !EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT")
       && dynamic_cast<const ConcaveHexagonal*>(m_particle)
       && m_scattering->GetMaxReflections()==4 && nOrient<=1024
       && m_sobolOffset>0 && m_sobolOffset<2048) {
        std::string recipe=m_preparedReuseKey;
        recipe.append(reinterpret_cast<const char*>(&nOrient),sizeof(nOrient));
        for(const auto& q:orientations) {
            const double pose[]={q.beta,q.gamma,q.alpha,q.qx,q.qy,q.qz,q.qw,q.weight};
            recipe.append(reinterpret_cast<const char*>(pose),sizeof(pose));
            recipe.push_back(q.useQuaternion?'q':'e');
        }
        gpuReplay.Open(recipe);
    }
#endif
    struct PreparedBlock
    {
        int start=0,count=0;
        bool memoryAccounted=false;
        bool replay=false;
        std::vector<PreparedOrientation> prepared;
        std::vector<PreparedOrientation> lower;
        std::vector<PrismAzimuth::Frame> azimuthFrames;
        std::vector<double> energies,outputEnergies;
        std::vector<std::array<AnalyticBackscatter::Vec,3>> frames;
        std::unique_ptr<Arr2D> residentFull,residentNS,residentLower;
        double seconds=0,rotation=0,trace=0,prepare=0,residentConsumer=0,residentTraceKernel=0;
    };
    // Measure actual member destruction, not just the destructor's body.
    // The two callers use separate counters; producer updates are read only
    // after its future has joined. No CUDA work is launched by this operation.
    const double prismKH=m_azimuthAspect>0. ? 2.*M_PI*m_particle->MaximalDimention()/
        (m_scattering->m_wave*std::hypot(1.,m_azimuthAspect)) : 0.;
    const double prismIndex=m_azimuthAspect>0. ? real(m_particle->GetRefractiveIndex()) : 0.;
    const auto releasePreparedBlock=[](PreparedBlock& block,double& seconds){
        const auto started=std::chrono::steady_clock::now();
        {PreparedBlock released=std::move(block);}
        seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    };
    // Deep convex traces can contain thousands of very small apertures.
    // Store their live vertices only, in the same order as the vector path.
    const char *compactSetting = std::getenv("MBS_PO_COMPACT_RETURNED_BEAMS");
    const bool deep = m_scattering->GetMaxReflections() >= 12;
    const bool deepFaceted = deep
        && (dynamic_cast<const Bullet *>(m_particle) || dynamic_cast<const Droxtal *>(m_particle));
    // Eight-face prisms have fewer candidate facets. Keep their direct
    // clipping path and amortize compact storage only in parallel runs.
    const bool deepPrism = deep && preparationThreads >= 2 && m_particle->nFacets == 8
        && dynamic_cast<const Hexagonal *>(m_particle);
    const bool compactConvex = dynamic_cast<ScatteringConvex *>(m_scattering)
        && (compactSetting ? std::strcmp(compactSetting, "1") == 0 : deepFaceted || deepPrism);
    const bool hollowPrism = dynamic_cast<const ConcaveHexagonal *>(m_particle) != nullptr;
    const bool deepHollow = deep && hollowPrism && handlerPO->IsGpuEnabled()
        && !m_pairedDepth && handlerPO->isCoh && !m_scattering->m_gpuTracePrefilter
        && !EnvEnabled("MBS_GPU_TRACE_HYBRID");
    const bool compactNonConvex = !m_pairedDepth && handlerPO->isCoh
        && (dynamic_cast<const BulletRosette *>(m_particle)
            || (!m_hollowFocus.empty() && hollowPrism) || deepHollow)
        && (!compactSetting || std::strcmp(compactSetting, "0") != 0);
    const bool automaticRootSplit = !std::getenv("MBS_ROSETTE_ROOT_SPLIT") &&
        handlerPO->IsGpuEnabled() && !m_scattering->m_gpuTracePrefilter &&
        !EnvEnabled("MBS_GPU_TRACE_HYBRID");
    const bool useRootSplit = compactNonConvex && (heavyRosette || deepHollow) &&
        (automaticRootSplit || EnvEnabled("MBS_ROSETTE_ROOT_SPLIT"));
    auto prepareBlock = [&](int iStart,int thisChunk,bool allowResident,int prepareThreads)
    {
        PreparedBlock block;block.start=iStart;block.count=thisChunk;
        if(m_pairedDepth)block.lower.resize(thisChunk);
        if(facetControl)
        {
            block.frames.resize(thisChunk);
            for(int i=0;i<thisChunk;++i)block.frames[i]=makeBodyFrame(orientations[iStart+i]);
        }
        // Phase 1: trace and preprocess this chunk in parallel. Each thread
        // has its own Particle, Scattering and HandlerPO scratch state.
        auto tp1 = std::chrono::high_resolution_clock::now();
        auto &chunkPrepared=block.prepared;
        try
        {
            chunkPrepared.resize(thisChunk);
        }
        catch (const std::bad_alloc &)
        {
            throw std::runtime_error(
                "cannot allocate an orientation-average preparation chunk"
                "\n  Fix: reduce --orientation-chunk, reduce the scattering "
                "grid, or raise MBS_HOST_MEM_BUDGET_MB.");
        }
        block.energies.assign(thisChunk,0);
        block.outputEnergies.assign(thisChunk,0);
        ParallelExceptionState parallelError;

#ifdef USE_CUDA
        if(gpuReplay.Restore(iStart,chunkPrepared,block.energies,block.outputEnergies)) {
            // Do not feed empty host lists into the RAM predictor.
            block.replay=block.memoryAccounted=true;
            block.seconds=std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-tp1).count();
            return block;
        }
        const bool directRequested=allowResident && EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT");
        const bool directModeEligible=!m_azimuthAspect&&!m_phiBandlimit && (!facetControl||residentFacetControl) && !analyticControl
            && !m_analyticFacetSamples && !m_analyticAzimuthGaussian
            && handlerPO->CanHandleResidentConvexGpu();
        const bool residentQueue=!m_azimuthAspect && allowResident && handlerPO->IsGpuEnabled()
            && EnvEnabled("MBS_GPU_TRACE_CONVEX_QUEUE")
            && dynamic_cast<ScatteringConvex*>(m_scattering)!=nullptr
            && (!directRequested||directModeEligible);
        if(directRequested&&!residentQueue)
            std::cerr << "GPU convex resident direct: unsupported mode; CPU tracing + existing diffraction" << std::endl;
        std::vector<std::vector<Beam>> residentBeams;
        std::vector<char> residentReady(thisChunk,0);
        std::vector<double> residentEnergy(thisChunk,0);
        std::vector<GpuConvexQueue::Output> residentOutput;
        std::vector<size_t> residentOrder,residentOffsets(thisChunk+1,0);
        double residentVerificationError=0;long long residentComparedBeams=0;int residentChangedVertices=0;
        if(residentQueue)
        {
            const auto traceStarted=std::chrono::steady_clock::now();
            std::vector<GpuConvexQueue::Input> inputs(thisChunk);
            residentBeams.resize(thisChunk);
            #pragma omp parallel num_threads(prepareThreads)
            {
                Particle particle=*m_particle;
                std::unique_ptr<Scattering> scatter(m_scattering->CloneFor(&particle,&m_incidentLight));
                auto* convex=static_cast<ScatteringConvex*>(scatter.get());
                #pragma omp for schedule(dynamic,4)
                for(int i=0;i<thisChunk;++i)
                {
                    if(parallelError.Failed())continue;
                    try {
                        const auto& pose=orientations[iStart+i];
                        if(pose.useQuaternion)particle.RotateQuaternion(pose.qx,pose.qy,pose.qz,pose.qw);
                        else particle.Rotate(pose.beta,pose.gamma,pose.alpha);
                        if(!shadowOff)convex->FormShadowBeam(residentBeams[i]);
                        residentReady[i]=convex->PrepareGpuInput(inputs[i],residentBeams[i]);
                        residentEnergy[i]=convex->GetIncedentEnergy();
                        if(!residentReady[i]){inputs[i].seedCount=0;inputs[i].faceCount=0;residentBeams[i].clear();}
                    } catch(...) {parallelError.Capture();}
                }
            }
            parallelError.Rethrow();
            std::vector<GpuConvexQueue::Status> status;
            GpuConvexQueue::Metrics metrics;
            const bool directEligible=directRequested && directModeEligible
                && std::find(residentReady.begin(),residentReady.end(),char(0))==residentReady.end();
            if(directEligible){
                std::vector<GpuConvexQueue::Output> external;
                std::vector<double> weights(thisChunk),extinction;
                bool packed=true;
                for(int i=0;i<thisChunk;++i){weights[i]=orientations[iStart+i].weight;
                    for(const auto& beam:residentBeams[i]){GpuConvexQueue::Output item={};item.orientation=i;
                        if(!ScatteringConvex::EncodeGpuBeam(beam,item.beam)){packed=false;break;}
                        external.push_back(item);}}
                block.residentFull.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentFull->ClearArr();
                block.residentNS.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentNS->ClearArr();
                const bool success=packed&&GpuConvexQueue::Trace(inputs,residentOutput,residentOrder,status,metrics,prepareThreads,&external,
                    [&](const GpuConvexQueue::Input* deviceInputs,const GpuConvexQueue::Output* raw,size_t beamCount){
                        const auto consumerStart=std::chrono::steady_clock::now();
                        bool lowerOk=true;
                        if(m_pairedDepth){
                            block.residentLower.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentLower->ClearArr();
                            Arr2D unused(nAz+1,nZen+1,4,4);unused.ClearArr();std::vector<double> lowerEnergy,lowerExtinction;
                            lowerOk=handlerPO->HandleResidentConvexGpu(deviceInputs,raw,beamCount,weights,
                                *block.residentLower,unused,lowerEnergy,lowerExtinction,m_pairedDepth,false);
                            if(lowerOk)for(int i=0;i<thisChunk;++i)block.lower[i].extinctionOt=lowerExtinction[i];
                        }
                        const bool ok=lowerOk&&handlerPO->HandleResidentConvexGpu(deviceInputs,raw,beamCount,weights,
                            *block.residentFull,*block.residentNS,block.outputEnergies,extinction);
                        block.residentConsumer=std::chrono::duration<double>(std::chrono::steady_clock::now()-consumerStart).count();
                        return ok;},m_preparedMemoryKey);
                if(success){
                    block.residentTraceKernel=metrics.kernelSeconds;
                    for(int i=0;i<thisChunk;++i){block.energies[i]=residentEnergy[i]*weights[i];
                        chunkPrepared[i].sinZenith=weights[i];chunkPrepared[i].extinctionOt=extinction[i];
                        static_cast<ScatteringConvex*>(m_scattering)->AddGpuStatistics(status[i]);}
                    block.seconds=std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-tp1).count();
                    std::cerr << "GPU convex resident direct: accepted=" << thisChunk << " CPU_fallback=0 trace_kernel_s="
                        << metrics.kernelSeconds << " block_s=" << block.seconds << std::endl;
                    return block;
                }
                block.residentFull.reset();block.residentNS.reset();block.residentLower.reset();block.residentConsumer=0;
                std::cerr << "GPU convex resident direct: complete chunk fallback; no partial matrices accepted" << std::endl;
            }else if(directRequested)std::cerr << "GPU convex resident direct: unsupported mode; using existing preparation" << std::endl;
            bool any=std::find(residentReady.begin(),residentReady.end(),char(1))!=residentReady.end();
            bool traced=!directRequested&&any&&GpuConvexQueue::Trace(inputs,residentOutput,residentOrder,status,metrics,prepareThreads);
            int accepted=0;int failures[5]={};
            for(int i=0;i<thisChunk;++i){
                if(size_t(i)<status.size()&&status[i].failure>=1&&status[i].failure<=4)++failures[status[i].failure];
                residentReady[i]=residentReady[i]&&traced&&!status[i].failure;
                if(residentReady[i]){++accepted;static_cast<ScatteringConvex*>(m_scattering)->AddGpuStatistics(status[i]);}
                else residentBeams[i].clear();
            }
            size_t cursor=0;
            for(int i=0;i<thisChunk;++i){residentOffsets[i]=cursor;
                while(cursor<residentOrder.size()&&residentOutput[residentOrder[cursor]].orientation==i)++cursor;}
            residentOffsets[thisChunk]=cursor;
            std::ostringstream log;
            log << "GPU convex resident queue: orientations=" << thisChunk << " accepted=" << accepted
                << " CPU_fallback=" << thisChunk-accepted << " output_beams=" << residentOutput.size()
                << " vertex_limit=" << failures[1] << " output_limit=" << failures[2]
                << " queue_limit=" << failures[3] << " nonfinite=" << failures[4]
                << " kernel_s=" << metrics.kernelSeconds << " transfer_sort_s=" << std::max(0.,metrics.wallSeconds-metrics.kernelSeconds)
                << " download_s=" << metrics.downloadSeconds << " sort_s=" << metrics.sortSeconds
                << " total_s=" << std::chrono::duration<double>(std::chrono::steady_clock::now()-traceStarted).count()
                << " device_MiB=" << metrics.bytes/1048576.0;
            std::cerr << log.str() << std::endl;
        }
#endif

        // A failed wide GPU packet must not become a large CPU beam tree.
        // Every unsuccessful direct path (input, packing, trace or consumer)
        // reaches this guard; only complete GPU success returns above it.
        if(wideResident && allowResident && thisChunk>GpuChunkRetry::SafeUpper)
            throw GpuChunkRetry::Required(size_t(thisChunk),
                "resident GPU packet unavailable; wide CPU preparation refused");

        // An unpruned correction commonly contains only two orientations.
        // Keep the worker budget, let other threads take separate ray trees.
        const char* fineOverride=std::getenv("MBS_CPU_TRACE_FINE_SCHEDULE");
        const bool fineSchedule=fineOverride ? CpuTraceSchedule::Fine(fineOverride)
            : deepHollow && thisChunk<=2*prepareThreads;
        const int scheduleGrain=CpuTraceSchedule::Grain(fineSchedule);
        size_t scratchEstimate=0,scratchBudget=0;
        int cpuPrepareThreads=prepareThreads;
        if(fineSchedule){
            // More active pilot threads also mean more transient beam trees.
            // Admit their initial reserve and a matching raw-beam vector, plus
            // copied geometry/grid and fixed scratch. This is NOT a hard bound
            // on beam-tree growth; the existing live host guards remain active.
            size_t base=16u*1024u*1024u+sizeof(Particle)+sizeof(HandlerPO);
            const auto addBase=[&](size_t count,size_t item){
                if(item && count>(std::numeric_limits<size_t>::max()-base)/item)
                    throw HostMemoryReserve::BudgetExhausted("CPU trace scratch estimate overflow");
                base+=count*item;
            };
            addBase(handlerPO->m_sphere.thetaValues.capacity(),sizeof(double));
            for(const auto* grid:{&handlerPO->m_sphere.directions,&handlerPO->m_sphere.vf}){
                addBase(grid->capacity(),sizeof(std::vector<Point3d>));
                for(const auto& row:*grid)addBase(row.capacity(),sizeof(Point3d));
            }
            if(!CpuTraceSchedule::ScratchBytes(sizeof(Beam),
                m_particle->InitialBeamTreeReserve(),base,scratchEstimate))
                throw HostMemoryReserve::BudgetExhausted("CPU trace scratch estimate overflow");
            // Hybrid has a second CPU-capable producer. Keep half the available
            // admission budget for it instead of giving both the whole budget.
            scratchBudget=size_t(PreparedStorageBudgetBytes())/(EnvEnabled("MBS_GPU_TRACE_HYBRID")?2:1);
            cpuPrepareThreads=CpuTraceSchedule::Threads(true,prepareThreads,thisChunk,scratchBudget,scratchEstimate);
            if(!cpuPrepareThreads)
                throw HostMemoryReserve::BudgetExhausted("CPU fine trace schedule cannot admit one scratch estimate within the live host budget");
        }
        const auto cpuPreparationStarted=profileOrientation?CpuTraceSchedule::Clock::now():CpuTraceSchedule::Clock::time_point();
        const long long rssBefore=profileOrientation?ReadProcessRssKb():0;
        size_t traceLanes = 1;
        bool shareRootTeam=false;
        if (useRootSplit && fineSchedule && (!deepHollow || thisChunk<prepareThreads)) {
            int threadBudget = prepareThreads;
#ifdef _OPENMP
            threadBudget = std::min(threadBudget, omp_get_thread_limit());
#endif
            traceLanes=CpuTraceSchedule::RootLanes(threadBudget,cpuPrepareThreads,scratchBudget,scratchEstimate);
#if defined(_OPENMP) && _OPENMP >= 201307
            const char *mode=std::getenv("MBS_ROSETTE_TEAM_LANES");
            if((!mode||std::strcmp(mode,"0")!=0)&&!m_scattering->m_gpuTracePrefilter&&
               !EnvEnabled("MBS_GPU_TRACE_HYBRID")){
                const bool deepUnpruned=m_scattering->GetMaxReflections()>=14&&
                    m_scattering->m_traceCutoffJRel<=0&&m_scattering->m_traceCutoffAreaRel<=0&&
                    m_scattering->m_traceCutoffImportanceRel<=0;
                const auto team=CpuTraceSchedule::PlanRootTeam(threadBudget,cpuPrepareThreads,
                                                               thisChunk,scratchBudget,scratchEstimate,deepUnpruned);
                if(team.threads){
                    cpuPrepareThreads=team.threads;
                    traceLanes=team.lanes;
                    shareRootTeam=true;
                }
            }
#endif
        }
        size_t traceGroups=0;
        double helperCpuSeconds=0,rayPrepareCpu=0;
        std::vector<CpuTraceSchedule::ThreadProfile> cpuProfiles(profileOrientation?size_t(cpuPrepareThreads):0);
        // std::async workers do not inherit the calling thread's OpenMP ICV.
        // Keep four concurrent GPU jobs within the requested CPU budget.
        #pragma omp parallel num_threads(cpuPrepareThreads)
        {
            int threadId=0;
#ifdef _OPENMP
            threadId=omp_get_thread_num();
#endif
            auto* cpuProfile=profileOrientation?&cpuProfiles[size_t(threadId)]:nullptr;
            const auto threadStarted=profileOrientation?CpuTraceSchedule::Clock::now():CpuTraceSchedule::Clock::time_point();
            const double threadCpuStarted=profileOrientation?CpuTraceSchedule::ThreadCpuSeconds():-1;
            CpuTraceSchedule::Clock::time_point loopStarted,barrierFinished;
            if(cpuProfile)cpuProfile->present=true;
            {
            // Thread-local copies of all mutable tracing/preprocessing state.
            Particle localParticle = *m_particle;
            Scattering *localScatter = m_scattering->CloneFor(&localParticle, &m_incidentLight);
            // This clone is owned by one preparation thread. Merge diagnostic
            // pruning counters on destruction instead of contending per ray.
            localScatter->BufferTraceStatistics();
            if(!allowResident)localScatter->m_gpuTracePrefilter=false;

            HandlerPO localHandler(&localParticle, &m_incidentLight,
                                   handlerPO->nTheta, m_scattering->m_wave);
            localHandler.ConfigureForThreadLocalPrepare(*handlerPO, localScatter);
            // The shared lower subset below takes its forward extinction from
            // the same pass that prepares the upper beams.
            localHandler.m_pairedLowerDepth=pairedHollow ? 0 : m_pairedDepth;
            auto* hollow = pairedHollow ? dynamic_cast<ScatteringNonConvex *>(localScatter) : nullptr;
            std::vector<Beam> localBeams;
            ReturnedBeams terminalBeams;
            ReturnedBeams packed;
            packed.profileRoots=profileOrientation;
            packed.traceLanes = traceLanes;
            packed.shareTeam = shareRootTeam;
            ScatteringConvex *convex = compactConvex
                ? dynamic_cast<ScatteringConvex *>(localScatter) : nullptr;
            ScatteringNonConvex *nonconvex = compactNonConvex
                ? dynamic_cast<ScatteringNonConvex *>(localScatter) : nullptr;
            double localRotationSeconds = 0.0;
            double localTraceSeconds = 0.0;
            double localPrepareSeconds = 0.0;

            if(cpuProfile){loopStarted=CpuTraceSchedule::Clock::now();cpuProfile->setup=CpuTraceSchedule::Seconds(threadStarted,loopStarted);}
            #pragma omp for schedule(dynamic, scheduleGrain) nowait
            for (int i = 0; i < thisChunk; ++i)
            {
                CpuTraceSchedule::TaskProfile taskProfile(cpuProfile);
                if (parallelError.Failed())
                    continue;
                try
                {
                int idx = iStart + i;
                const WeightedOrientation &orientation = orientations[idx];
                double weight = orientation.weight;
                std::string reuseKey;
                if(reuseHost){
                    reuseKey=m_preparedReuseKey;
                    const double pose[]={orientation.beta,orientation.gamma,orientation.alpha,orientation.qx,orientation.qy,orientation.qz,orientation.qw,weight};
                    reuseKey.append(reinterpret_cast<const char*>(pose),sizeof(pose));reuseKey.push_back(orientation.useQuaternion?'q':'e');
                    const auto cached=PreparedReuse::Get(reuseKey);
                    if(cached){chunkPrepared[i]=cached->upper;if(m_pairedDepth)block.lower[i]=cached->lower;
                        block.energies[i]=cached->incoming;block.outputEnergies[i]=cached->outgoing;continue;}
                }
                std::chrono::high_resolution_clock::time_point profileStart;
                if (profileOrientation)
                    profileStart = std::chrono::high_resolution_clock::now();
                if (orientation.useQuaternion)
                    localParticle.RotateQuaternion(orientation.qx, orientation.qy,
                                                   orientation.qz, orientation.qw);
                else
                    localParticle.Rotate(orientation.beta, orientation.gamma,
                                         orientation.alpha);
                if (profileOrientation)
                {
                    const auto now = std::chrono::high_resolution_clock::now();
                    localRotationSeconds += std::chrono::duration<double>(
                        now - profileStart).count();
                    profileStart = now;
                }
                bool ok;
                bool packedOutput = false;
#ifdef USE_CUDA
                if(residentReady[i])
                {
                    localBeams.swap(residentBeams[i]);ok=true;
                    const bool verifyResident=EnvEnabled("MBS_GPU_TRACE_CONVEX_VERIFY");
                    localBeams.reserve(localBeams.size()+residentOffsets[i+1]-residentOffsets[i]);
                    for(size_t item=residentOffsets[i];item<residentOffsets[i+1];++item)
                        localBeams.push_back(ScatteringConvex::DecodeGpuBeam(residentOutput[residentOrder[item]].beam,
                            verifyResident?localParticle.nFacets:0));
                    if(verifyResident)
                    {
                        std::vector<Beam> reference;
                        if(!shadowOff)localScatter->FormShadowBeam(reference);
                        localScatter->SetTrackIdsRequired(true);
                        if(!localScatter->ScatterLight(0,0,reference)||reference.size()!=localBeams.size())
                            throw std::runtime_error("GPU convex verification: beam count differs at orientation "+std::to_string(idx)
                                +" CPU="+std::to_string(reference.size())+" GPU="+std::to_string(localBeams.size()));
                        double error=0,scale=std::max(1.0,localParticle.MaximalDimention());int changedVertices=0;
                        // Clipping can leave a collinear outward/backward spur.
                        // Its position is ill-conditioned, but its closed contour
                        // contributes zero area and zero diffraction integral.
                        // Canonicalize only diagnostic copies; do not alter rays.
                        const auto canonical=[scale](Beam b){bool changed=true;
                            while(changed&&b.nVertices>3){changed=false;
                                for(int v=0;v<b.nVertices;++v){const auto& a=b.arr[(v+b.nVertices-1)%b.nVertices];
                                    const auto edge=b.arr[(v+1)%b.nVertices]-a,offset=b.arr[v]-a;
                                    const double length=Norm(edge),tolerance=geometry_length_tolerance(scale);
                                    if((length<=tolerance*tolerance)||Norm(CrossProduct(edge,offset))<=tolerance*tolerance*length){
                                        for(int k=v;k+1<b.nVertices;++k)b.arr[k]=b.arr[k+1];--b.nVertices;changed=true;break;}}
                            }return b;};
                        const auto polygonDistance=[](const Beam& a,const Beam& c){double result=0;
                            for(int v=0;v<a.nVertices;++v){double best=std::numeric_limits<double>::infinity();
                                for(int e=0;e<c.nVertices;++e){const auto& start=c.arr[e];const auto edge=c.arr[(e+1)%c.nVertices]-start;
                                    double length=Norm(edge);double t=length>DBL_MIN?std::max(0.0,std::min(1.0,DotProduct(a.arr[v]-start,edge)/length)):0;
                                    best=std::min(best,Norm(a.arr[v]-(start+edge*t)));}
                                result=std::max(result,std::sqrt(best));}return result;};
                        for(size_t b=0;b<reference.size();++b){
                            const Beam& a=reference[b];const Beam& c=localBeams[b];
                            if(a.lastFacetId!=__INT_MAX__&&a.nActs>0&&a.id!=c.id){std::ostringstream detail;
                                detail << "GPU convex verification: track order differs orientation=" << idx << " beam=" << b << " CPU=" << bigIntegerToString(a.id) << " GPU=" << bigIntegerToString(c.id);
                                throw std::runtime_error(detail.str());}
                            if(a.lastFacetId!=c.lastFacetId
                               ||(a.lastFacetId!=__INT_MAX__&&a.nActs!=c.nActs))
                                throw std::runtime_error("GPU convex verification: topology/order differs at orientation "+std::to_string(idx)+" beam="+std::to_string(b));
                            changedVertices+=a.nVertices!=c.nVertices;
                            const Beam ca=canonical(a),cc=canonical(c);
                            error=std::max(error,std::fabs(a.opticalPath-c.opticalPath)/scale);
                            error=std::max(error,std::max(polygonDistance(ca,cc),polygonDistance(cc,ca))/scale);
                            error=std::max(error,std::fabs(a.Area()-c.Area())/(scale*scale));
                            error=std::max(error,std::sqrt(Norm(a.direction-c.direction)));
                            error=std::max(error,std::sqrt(Norm(a.polarizationBasis-c.polarizationBasis)));
                            const ::complex aj[]={a.J.m11,a.J.m12,a.J.m21,a.J.m22},cj[]={c.J.m11,c.J.m12,c.J.m21,c.J.m22};
                            for(int j=0;j<4;++j)error=std::max(error,abs(aj[j]-cj[j]));
                            if(!std::isfinite(error)||error>1e-8){std::ostringstream detail;detail<<std::setprecision(17)
                                << "GPU convex verification mismatch: orientation=" << idx << " beam=" << b
                                << " facet=" << a.lastFacetId << " depth=" << a.nActs << " vertices=" << a.nVertices << "/" << c.nVertices
                                << " geometry=" << std::max(polygonDistance(a,c),polygonDistance(c,a))/scale
                                << " area=" << a.Area() << "/" << c.Area() << " path=" << a.opticalPath << "/" << c.opticalPath
                                << " direction=" << std::sqrt(Norm(a.direction-c.direction))
                                << " basis=" << std::sqrt(Norm(a.polarizationBasis-c.polarizationBasis))
                                << " Jones=" << abs(aj[0]-cj[0]) << "," << abs(aj[1]-cj[1]) << "," << abs(aj[2]-cj[2]) << "," << abs(aj[3]-cj[3]);
                                detail << " CPU_polygon=" << Polygon(a) << " GPU_polygon=" << Polygon(c);
                                throw std::runtime_error(detail.str());}
                        }
                        if(!std::isfinite(error)||error>1e-8)
                            throw std::runtime_error("GPU convex verification: numerical mismatch at orientation "+std::to_string(idx)+" error="+std::to_string(error));
                        #pragma omp critical(gpu_convex_verification)
                        {residentVerificationError=std::max(residentVerificationError,error);residentComparedBeams+=reference.size();residentChangedVertices+=changedVertices;}
                    }
                }
                else
#endif
                {
                    if (!shadowOff) localScatter->FormShadowBeam(localBeams);
                    packedOutput = convex || nonconvex;
                    if (convex) ok = convex->ScatterLightPacked(localBeams, packed, deepFaceted);
                    else if (nonconvex) ok = nonconvex->ScatterLightPacked(localBeams, packed);
                    else if (hollow) ok = hollow->ScatterLightPair(localBeams, terminalBeams, m_pairedDepth);
                    else ok = localScatter->ScatterLight(0, 0, localBeams);
                    if(profileOrientation && packed.TraceGroupCount()){
                        #pragma omp atomic update
                        traceGroups+=packed.TraceGroupCount();
                        #pragma omp atomic update
                        helperCpuSeconds+=packed.helperCpuSeconds;
                    }
                }
                if (profileOrientation)
                {
                    const auto now = std::chrono::high_resolution_clock::now();
                    localTraceSeconds += std::chrono::duration<double>(
                        now - profileStart).count();
                    profileStart = now;
                }
                if (ok)
                {
                    // Relative output thresholds depend on the beam set. If
                    // their maxima differ, prepare the lower raw subset on
                    // its own before upper preparation mutates polarization.
                    // A terminal cut can change the number and shape of
                    // polygons. Apply attenuation and relative thresholds
                    // to that set before preparing the deeper solution.
                    if (hollow)
                        localHandler.PrepareBeams(terminalBeams, weight, block.lower[i]);
                    const bool reusePrepared = !m_pairedDepth || (!hollow && !(packedOutput
                        ? PrepareIndependentLowerIfNeeded(localHandler, packed, m_pairedDepth, weight, block.lower[i])
                        : PrepareIndependentLowerIfNeeded(localHandler, localBeams, m_pairedDepth, weight, block.lower[i])));
                    double beforeOutput = localHandler.m_outputEnergy;
                    if (packedOutput)
                    {
                        localHandler.PrepareBeams(packed, weight, chunkPrepared[i]);
                        if(profileOrientation && packed.prepareHelperCpuSeconds>0){
                            #pragma omp atomic update
                            rayPrepareCpu+=packed.prepareHelperCpuSeconds;
                        }
                    }
                    else
                        localHandler.PrepareBeams(localBeams, weight, chunkPrepared[i]);
                    if(m_pairedDepth&&reusePrepared){auto& lower=block.lower[i];lower.sinZenith=weight;
                        // Exactly PairedDepthSelect::Lower of the upper beams: the CPU
                        // diffraction of these beams is shared by both depths below.
                        // The beams are not copied here: the shared passes read the
                        // upper beams, and a separate lower pass fills them first
                        // (MaterializeLowerBeams). MBS_PO_PAIRED_EAGER_COPY=1 copies now.
                        lower.lowerSharesUpper=true;lower.lowerDeferred=true;lower.beams.clear();
                        if(eagerLowerCopy)MaterializeLowerBeams(chunkPrepared[i],lower,m_pairedDepth);
                        // Summed over exactly these beams, in this order, while
                        // the upper beams were prepared (PrepareBeamRange).
                        lower.extinctionOt=localHandler.m_pairedLowerExtinctionOt;}
                    block.outputEnergies[i] = localHandler.m_outputEnergy - beforeOutput;
                }
                else
                {
                    chunkPrepared[i].sinZenith = weight;
                }
#ifdef USE_CUDA
                block.energies[i] = (residentReady[i]?residentEnergy[i]:localScatter->GetIncedentEnergy()) * weight;
#else
                block.energies[i] = localScatter->GetIncedentEnergy() * weight;
#endif
                if(ok && reuseHost){
                    // Avoid streaming large production sets through a cache
                    // that cannot hold even one complete per-seed job.
                    const size_t bytes=sizeof(PreparedReuse::Value)+PreparedReuse::Value::PreparedBytes(chunkPrepared[i])
                        +(m_pairedDepth?PreparedReuse::Value::PreparedBytes(block.lower[i]):0);
                    if(bytes<=PreparedReuse::Cache().limit/size_t(nOrient)){
                        PreparedReuse::Value value;value.upper=chunkPrepared[i];if(m_pairedDepth)value.lower=block.lower[i];
                        value.incoming=block.energies[i];value.outgoing=block.outputEnergies[i];
                        PreparedReuse::Put(reuseKey,std::move(value));
                    }
                }
                localBeams.clear();
                if (profileOrientation)
                    localPrepareSeconds += std::chrono::duration<double>(
                        std::chrono::high_resolution_clock::now() - profileStart).count();
                }
                catch (...)
                {
                    parallelError.Capture();
                }
            }

            if(cpuProfile)cpuProfile->loop=CpuTraceSchedule::Seconds(loopStarted,CpuTraceSchedule::Clock::now());
            const auto barrierStarted=profileOrientation?CpuTraceSchedule::Clock::now():CpuTraceSchedule::Clock::time_point();
            // While waiting, threads can still execute tasks from other
            // orientations. Barrier wall time then includes useful work.
            #pragma omp barrier
            if(cpuProfile){barrierFinished=CpuTraceSchedule::Clock::now();cpuProfile->barrier=CpuTraceSchedule::Seconds(barrierStarted,barrierFinished);}
            if (profileOrientation)
            {
                #pragma omp atomic update
                block.rotation += localRotationSeconds;
                #pragma omp atomic update
                block.trace += localTraceSeconds;
                #pragma omp atomic update
                block.prepare += localPrepareSeconds;
            }

            delete localScatter;
            }
            if(cpuProfile){
                cpuProfile->teardown=CpuTraceSchedule::Seconds(barrierFinished,CpuTraceSchedule::Clock::now());
                const double cpuEnd=CpuTraceSchedule::ThreadCpuSeconds();
                cpuProfile->cpu=threadCpuStarted>=0&&cpuEnd>=threadCpuStarted?cpuEnd-threadCpuStarted:-1;
            }
        }
        if(profileOrientation){
            const auto s=CpuTraceSchedule::Summarize(cpuProfiles);
            std::ostringstream row;row<<std::setprecision(9)<<"CPU orientation preparation: start="<<iStart
                <<" count="<<thisChunk<<" grain="<<scheduleGrain<<" requested_threads="<<prepareThreads
                <<" admitted_threads="<<cpuPrepareThreads<<" threads="<<s.threads<<" active_threads="<<s.active
                <<" tasks="<<s.tasks<<" min_tasks="<<s.minTasks<<" max_tasks="<<s.maxTasks
                <<" prepare_wall_s="<<CpuTraceSchedule::Seconds(cpuPreparationStarted,CpuTraceSchedule::Clock::now())
                <<" setup_sum_wall_s="<<s.setup<<" work_sum_wall_s="<<s.work<<" work_max_wall_s="<<s.maxWork
                <<" loop_sum_wall_s="<<s.loop<<" loop_max_wall_s="<<s.maxLoop
                <<" barrier_sum_wall_s="<<s.barrier<<" barrier_max_wall_s="<<s.maxBarrier
                <<" teardown_sum_wall_s="<<s.teardown<<" thread_cpu_available="<<(s.cpuAvailable?1:0)
                <<" shared_root_team="<<shareRootTeam<<" root_lanes="<<traceLanes
                <<" barrier_includes_team_work="<<shareRootTeam
                <<" root_trace_groups="<<traceGroups<<" root_helper_cpu_s="<<helperCpuSeconds
                // OpenMP team clocks include helpers, even inside a barrier.
                <<" ray_helper_cpu_s="<<rayPrepareCpu
                <<" thread_cpu_sum_s="<<(s.cpuAvailable?s.cpu+(shareRootTeam?0:helperCpuSeconds+rayPrepareCpu):-1)
                <<" rss_before_MiB="<<rssBefore/1024.<<" rss_after_MiB="<<ReadProcessRssKb()/1024.
                <<" hwm_MiB="<<ReadProcessStatusKb("VmHWM:")/1024.
                <<" compact_returned_beams="<<((compactNonConvex||compactConvex)?1:0)
                <<" scratch_estimate_MiB="<<scratchEstimate/1048576.<<" scratch_budget_MiB="<<scratchBudget/1048576.
                <<" task_semantics=assigned_including_cache_or_failed_skip cpu_clock_scope=thread_region_including_barrier"
                <<" scratch_policy="<<(fineSchedule?"admission_estimate_not_growth_limit":"legacy");
            std::cerr<<row.str()<<std::endl;
        }
        parallelError.Rethrow();

#ifdef USE_CUDA
        if(residentComparedBeams)std::cerr << "GPU convex verification: beams=" << residentComparedBeams
            << " equivalent_vertex_changes=" << residentChangedVertices << " max_error=" << residentVerificationError << std::endl;
#endif

        block.seconds=std::chrono::duration<double>(std::chrono::high_resolution_clock::now()-tp1).count();
        return block;
    };
    int chunkNumber=0;
    const bool creditLivePacket = useRootSplit && EnvEnabled("MBS_ROSETTE_LIVE_PACKET");
    const auto accountPreparedBlock = [&](PreparedBlock& block, bool credit) -> long long {
        if(block.memoryAccounted)return 0;
        const auto started=std::chrono::steady_clock::now();
        if(m_pairedDepth)memoryChunks.Update(block.lower,"Paired depth",m_mpiRank);
        const auto occupied = memoryChunks.Update(block.prepared,"Orientation average",m_mpiRank,credit);
        if(m_pairedDepth){size_t deferred=0;for(const auto& lower:block.lower)deferred+=lower.lowerDeferred;
            memoryChunks.ObserveDeferredLower(deferred);}
        block.memoryAccounted=true;
        memoryAccountingSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        return occupied;
    };
    auto processBlock = [&](PreparedBlock &block)
    {
        const int iStart=block.start,thisChunk=block.count,iEnd=iStart+thisChunk;
        const bool collectPrefix=lastPrefix&&iStart<lastPrefix;
        if(collectPrefix&&iEnd>lastPrefix)
            throw std::runtime_error("orientation prefix scheduler crossed its boundary");
        if(collectPrefix)prefixCollected+=thisChunk;
        PartialPrefix* part=nullptr;
        for(auto& row:extraPrefixes)if(row.end>iStart){
            if(iEnd>row.end)throw std::runtime_error("orientation prefix boundary crossed");
            part=&row;part->collected+=thisChunk;break;
        }

        auto &chunkPrepared=block.prepared;
        if(m_azimuthAspect>0.) {
            block.azimuthFrames.resize(thisChunk);
            for(int i=0;i<thisChunk;++i) {
                const auto& pose=orientations[iStart+i];
                auto& frame=block.azimuthFrames[i];
                frame=PrismAzimuth::Frame::make(pose.alpha,pose.beta,prismKH,prismKH*m_azimuthAspect,prismIndex);
                chunkPrepared[i].prismFrame=&frame;
                if(m_pairedDepth)block.lower[i].prismFrame=&frame;
            }
        }
        const auto &bodyFrames=block.frames;
        const auto &chunkEnergies=block.energies,&chunkOutputEnergies=block.outputEnergies;
        rotationCpuSeconds+=block.rotation;traceCpuSeconds+=block.trace;prepareCpuSeconds+=block.prepare;
        // Accumulate scalar counters sequentially after the parallel region.
        for (int i = 0; i < thisChunk; ++i) {
            if(part){
                part->incoming+=chunkEnergies[i];part->outgoing+=chunkOutputEnergies[i];
                part->extinction+=chunkPrepared[i].extinctionOt;
            }
            if(collectPrefix){prefixIncoming+=chunkEnergies[i];prefixOutgoing+=chunkOutputEnergies[i];
                prefixExtinction+=chunkPrepared[i].extinctionOt;
                if(m_pairedDepth)prefixLowerExtinction+=block.lower[i].extinctionOt;}
            m_incomingEnergy += chunkEnergies[i];
            handlerPO->m_outputEnergy += chunkOutputEnergies[i];
            handlerPO->m_extinctionCrossSectionOt +=
                chunkPrepared[i].extinctionOt;
            if(m_pairedDepth)pairedExtinctionOt+=block.lower[i].extinctionOt;
            handlerPO->m_hasExtinctionOt = true;
            count++;
        }
        phase1_total += block.seconds-block.residentConsumer;
        phase2_total += block.residentConsumer;
        diffractionSeconds += block.residentConsumer;
        residentTraceKernelSeconds += block.residentTraceKernel;

        // Phase 2: parallel diffraction for this chunk
        auto tp2 = std::chrono::high_resolution_clock::now();

        if(m_analyticAzimuthGaussian)
        {
            const auto started=std::chrono::steady_clock::now();
            std::vector<std::vector<AnalyticAzimuthGaussian::Beam>> poses(thisChunk);
            std::vector<double> weights(thisChunk);
            const ::complex ri=m_particle->GetRefractiveIndex();
            for(int i=0;i<thisChunk;++i)
            {
                weights[i]=chunkPrepared[i].sinZenith;
                if(real(ri)==1 && imag(ri)==0)continue;
                for(const auto &b:chunkPrepared[i].beams)
                {
                    // Facet controls already cover the primary reflection;
                    // shadow is handled separately. Use retained internal beams.
                    if(b.isExternal || b.nActs<=0)continue;
                    const double nx=b.horAy*b.verAz-b.horAz*b.verAy,ny=b.horAz*b.verAx-b.horAx*b.verAz,nz=b.horAx*b.verAy-b.horAy*b.verAx;
                    const double area=b.beam_area*std::fabs(nx*b.bdx+ny*b.bdy+nz*b.bdz);
                    const double norm=b.jp00r*b.jp00r+b.jp00i*b.jp00i+b.jp01r*b.jp01r+b.jp01i*b.jp01i
                        +b.jp10r*b.jp10r+b.jp10i*b.jp10i+b.jp11r*b.jp11r+b.jp11i*b.jp11i;
                    if(area>0 && norm>0)poses[i].push_back(AnalyticAzimuthGaussian::Aperture(
                        AnalyticBackscatter::Vec(b.bdx,b.bdy,b.bdz),area,norm,m_scattering->m_wave));
                }
            }
            std::vector<double> point,mean;std::vector<AnalyticAzimuthGaussian::Values> samples;
            const bool ok=handlerPO->IsGpuEnabled()
                ? EvaluateAnalyticAzimuthGaussianGpu(poses,weights,facetTheta,nAz,point,mean,m_analyticFacetSamples ? &samples:nullptr)
                : AnalyticAzimuthGaussian::EvaluateCells(poses,weights,facetTheta,nAz,point,mean,m_analyticFacetSamples ? &samples:nullptr);
            if(!ok)throw std::runtime_error("analytic Gaussian azimuth evaluation failed");
            for(size_t cell=0;cell<point.size();++cell){gaussianPointCells[cell]+=point[cell];gaussianMeanCells[cell]+=mean[cell];}
            if(m_analyticFacetSamples)for(int i=0;i<thisChunk;++i)for(int t=0;t<facetRows;++t)
                gaussianSamples[static_cast<size_t>(iStart+i)*facetRows+t]=samples[static_cast<size_t>(i)*facetRows+t];
            gaussianSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        }

        const auto evaluateFacetControls = [&](const std::vector<double>& weights,
                std::vector<double>& reflection, std::vector<double>& shadow,
                std::vector<AnalyticFacetAverage::Components>* samples) {
            std::string error;
            if (!EvaluateAnalyticFacetGpu(facetModel, bodyFrames, weights,
                    facetTheta, nAz, reflection, shadow, samples, &error,
                    block.azimuthFrames.empty()?nullptr:block.azimuthFrames.data()))
                throw std::runtime_error("CUDA analytic aperture kernel failed: " + error);
        };
        const auto accumulateFacetControls = [&](const std::vector<double>& reflection,
                                                  const std::vector<double>& shadow) {
            ResidentFacetControl::Accumulate(reflection, shadow,
                facetReflectionCells, facetShadowCells, prefixReflection, prefixShadow, collectPrefix);
            if(part)for(size_t cell=0;cell<reflection.size();++cell){
                part->reflection[cell]+=reflection[cell];part->shadow[cell]+=shadow[cell];
            }
        };
        // Paired depth on the CPU: one diffraction pass per orientation gives
        // both depths (docs/PAIRED_DEPTH_SHARED_PASS.md). The upper loop below
        // collects the lower-depth sum of the orientations whose lower beam
        // set is a filtered copy of the upper one; the others keep the
        // separate lower pass. MBS_PO_PAIRED_SEPARATE=1 restores two passes.
        const bool sharePairedCpu = m_pairedDepth && !block.residentFull
            && !handlerPO->IsGpuEnabled() && !EnvEnabled("MBS_PO_PAIRED_SEPARATE");
        std::unique_ptr<Arr2D> sharedLower;
        if(sharePairedCpu){sharedLower.reset(new Arr2D(nAz+1,nZen+1,4,4));sharedLower->ClearArr();}
        // The same on CUDA: a batch of the upper GPU loop whose orientations
        // all have lowerSharesUpper is offered to the paired kernel, which
        // adds the lower-depth sum to sharedLowerGpu; sharedGpu marks those
        // orientations and the lower GPU loop skips them. Batches the kernel
        // declines, diagnostics, FFT, no-shadow output and incoherent PO keep
        // the two plain passes.
        std::unique_ptr<Arr2D> sharedLowerGpu;
        std::vector<char> sharedGpu;
#ifdef USE_CUDA
        if(m_pairedDepth && !block.residentFull && !block.residentLower && handlerPO->IsGpuEnabled() && handlerPO->isCoh
            && !computeNoShadow && !handlerPO->IsFftEnabled() && !m_analyticFacetSamples && !analyticControl
            && !EnvEnabled("MBS_PO_PAIRED_SEPARATE")){
            sharedLowerGpu.reset(new Arr2D(nAz+1,nZen+1,4,4));sharedLowerGpu->ClearArr();
            sharedGpu.assign(thisChunk,0);
        }
#endif
        if (m_phiFourier || m_phiBandlimit) {
            Arr2D integrated(1,nZen+1,4,4);
            integrated.ClearArr();
            if (m_phiBandlimit) {
#ifdef USE_CUDA
                const auto started=std::chrono::steady_clock::now();
                AzimuthFourier::AddGrid(chunkPrepared,*handlerPO,m_particle,&m_incidentLight,
                    m_scattering,NextGpuPackCacheToken(),integrated,bandStats);
                diffractionSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
#else
                throw std::logic_error("The band-limited worker requires CUDA");
#endif
            } else {
                fourierMaxOrder=std::max(fourierMaxOrder,
                    AzimuthFourier::Add(chunkPrepared,handlerPO->m_sphere,m_scattering->m_wave,integrated));
            }
            for(int t=0;t<=nZen;t++) {
                handlerPO->M.insert(0,t,integrated(0,t));
                if(collectPrefix)prefixMatrices->insert(0,t,integrated(0,t));
                if(part)part->matrix->insert(0,t,integrated(0,t));
            }
        }
        else if(block.residentFull){
            if (facetControl) {
                if (!residentFacetControl)
                    throw std::runtime_error("resident facet control reached an unsupported mode");
                const auto started = std::chrono::steady_clock::now();
                std::vector<double> weights(thisChunk), reflection, shadow;
                for (int i = 0; i < thisChunk; ++i) weights[i] = chunkPrepared[i].sinZenith;
                // Keep the analytic TLS workspace on the persistent consumer
                // thread. The producer is idle until this packet is committed.
                evaluateFacetControls(weights, reflection, shadow, nullptr);
                accumulateFacetControls(reflection, shadow);
                const double seconds = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - started).count();
                controlSeconds += seconds;
                std::cout << "GPU resident facet control: orientations=" << thisChunk
                          << " theta=" << facetRows << " phi=" << nAz
                          << " paired_depth=" << m_pairedDepth << " prefix=" << (collectPrefix ? 1 : 0)
                          << " analytic_thread=consumer gpu_stages=ordered control_s=" << seconds << std::endl;
            }
            for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t){
                handlerPO->M.insert(p,t,(*block.residentFull)(p,t));
                if(collectPrefix)prefixMatrices->insert(p,t,(*block.residentFull)(p,t));
                if(part)part->matrix->insert(p,t,(*block.residentFull)(p,t));
                if(computeNoShadow)handlerPO->M_noshadow.insert(p,t,(*block.residentNS)(p,t));}
        }
        else if (handlerPO->IsGpuEnabled())
        {
            Arr2D localM(nAz + 1, nZen + 1, 4, 4);
            localM.ClearArr();
            Arr2D localM_ns(nAz + 1, nZen + 1, 4, 4);
            localM_ns.ClearArr();
            bool usedAnalyticPackOverlap=false;
            // Small physical controls are evaluated by a separate FP64 CUDA
            // aperture kernel. The expensive full coherent field still uses
            // the existing optimized diffraction/batching/multi-device path.
            if(facetControl)
            {
                const auto controlStarted=std::chrono::steady_clock::now();
                std::vector<double> weights(thisChunk);
                for(int i=0;i<thisChunk;++i)weights[i]=chunkPrepared[i].sinZenith;
                std::vector<double> ref,shadow;
                std::vector<AnalyticFacetAverage::Components> samples;
                double overlappedControlSeconds=0;
#ifdef USE_CUDA
                const auto &poses=bodyFrames;
                std::string analyticError;
                if(!m_azimuthAspect&&EnvEnabled("MBS_GPU_OVERLAP_ANALYTIC_PACK")&&!m_analyticFacetSamples&&!analyticControl
                    &&!m_analyticAzimuthGaussian&&!computeNoShadow&&!handlerPO->IsFftEnabled()){
                    AnalyticFacetGpuPending pending;bool supported=false;
                    if(!pending.Prepare(facetModel,poses,weights,facetTheta,nAz,supported,&analyticError))
                        throw std::runtime_error("CUDA analytic overlap preparation failed: "+analyticError);
                    const double preflightSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-controlStarted).count();
                    if(supported){
                        struct OverlapWork:GpuPackingWork{
                            AnalyticFacetGpuPending&pending;std::vector<double>&reflection,&shadow;
                            std::chrono::steady_clock::time_point started;double seconds=0;
                            OverlapWork(AnalyticFacetGpuPending&p,std::vector<double>&r,std::vector<double>&s):pending(p),reflection(r),shadow(s){}
                            void BeforePacking()override{
                                started=std::chrono::steady_clock::now();std::string error;
                                if(!pending.Submit(&error))throw std::runtime_error("CUDA analytic overlap submit failed: "+error);
                            }
                            void AfterPacking()override{
                                std::string error;
                                if(!pending.Collect(reflection,shadow,&error))throw std::runtime_error("CUDA analytic overlap collection failed: "+error);
                                seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
                            }
                        }work(pending,ref,shadow);
                        const auto diffractionBegin=std::chrono::steady_clock::now();
                        if(!handlerPO->TryHandleOrientationsWithPackingWork(chunkPrepared,localM,localM_ns,work,usedAnalyticPackOverlap))
                            throw std::runtime_error("GPU diffraction failed after analytic packing overlap");
                        if(usedAnalyticPackOverlap){
                            diffractionSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-diffractionBegin).count();
                            overlappedControlSeconds=preflightSeconds+work.seconds;
                            analyticPackOverlapSeconds+=work.seconds;++analyticPackOverlapChunks;
                            std::cout<<"Analytic packing overlap: orientations="<<thisChunk<<" theta="<<facetRows
                                <<" phi="<<nAz<<" single_tile=1 same_cuda_thread=1 shared_wall_s="<<work.seconds<<std::endl;
                        }
                    }
                }
#endif
                if(!usedAnalyticPackOverlap)
                    evaluateFacetControls(weights, ref, shadow, m_analyticFacetSamples ? &samples : nullptr);
                accumulateFacetControls(ref, shadow);
                if(m_analyticFacetSamples)
                    for(int i=0;i<thisChunk;++i)for(int t=0;t<facetRows;++t)
                        facetSampleControls[static_cast<size_t>(iStart+i)*facetRows+t]=samples[static_cast<size_t>(i)*facetRows+t];
                controlSeconds+=usedAnalyticPackOverlap?overlappedControlSeconds:
                    std::chrono::duration<double>(std::chrono::steady_clock::now()-controlStarted).count();
            }

            const auto diffractionStarted=std::chrono::steady_clock::now();
            for (int gpuStart = usedAnalyticPackOverlap?thisChunk:0; gpuStart < thisChunk; )
            {
                int gpuBatchSize = block.replay ? thisChunk : handlerPO->SelectGpuOrientationBatchSize(
                    chunkPrepared, gpuStart, thisChunk - gpuStart);
                // Per-orientation raw diagnostics require a single-orientation
                // batch. Normal production aggregation keeps the optimized batch
                // size and multi-device backend. No precision/data is fabricated.
                const bool diagnosticOrientation=m_analyticFacetSamples || bool(analyticControl);
                if(diagnosticOrientation)gpuBatchSize=1;
                std::vector<double> before, beforeNS;
                if(diagnosticOrientation)
                {
                    before.resize(static_cast<size_t>(nAz)*facetRows);
                    if(computeNoShadow)beforeNS.resize(before.size());
                    for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)
                    {
                        const size_t cell=static_cast<size_t>(p)*facetRows+t;
                        before[cell]=localM(p,t,0,0);
                        if(computeNoShadow)beforeNS[cell]=localM_ns(p,t,0,0);
                    }
                }
                int gpuEnd = std::min(gpuStart + gpuBatchSize, thisChunk);
                bool ok = true, pairedUsed = false;
#ifdef USE_CUDA
                if(sharedLowerGpu){
                    bool shareable=true;
                    for(int i=gpuStart;i<gpuEnd&&shareable;++i)shareable=block.lower[i].lowerSharesUpper;
                    if(shareable){
                        ok=handlerPO->TryHandleOrientationsToLocalGpuPaired(chunkPrepared,gpuStart,gpuEnd-gpuStart,
                            m_pairedDepth,localM,*sharedLowerGpu,pairedUsed);
                        if(pairedUsed)for(int i=gpuStart;i<gpuEnd;++i)sharedGpu[i]=1;
                    }
                }
#endif
#ifdef USE_CUDA
                if(gpuReplay.Active() && gpuStart==0 && gpuEnd==thisChunk)
                    ok=gpuReplay.Evaluate(*handlerPO,iStart,chunkPrepared,chunkEnergies,chunkOutputEnergies,
                                          localM,localM_ns);
                else
#endif
                if (ok && !pairedUsed)
                    ok = handlerPO->IsFftEnabled()
                    ? handlerPO->HandleOrientationsToLocalGpuFftPhi(
                        chunkPrepared, gpuStart, gpuEnd - gpuStart,
                        localM, localM_ns)
                    : handlerPO->HandleOrientationsToLocalGpu(
                        chunkPrepared, gpuStart, gpuEnd - gpuStart,
                        localM, localM_ns);
                if (!ok)
                {
                    std::cerr << "ERROR: --gpu requested but GPU diffraction backend "
                              << "could not process this chunk." << std::endl;
                    throw std::runtime_error("GPU diffraction backend failed");
                }
                if(diagnosticOrientation)
                {
                    const int index=iStart+gpuStart;const double w=chunkPrepared[gpuStart].sinZenith;
                    if(m_analyticFacetSamples)
                        for(int t=0;t<=nZen;++t)
                        {
                            const size_t sample=static_cast<size_t>(index)*facetRows+t;
                            for(int p=0;p<nAz;++p)
                            {
                                const size_t cell=static_cast<size_t>(p)*facetRows+t;
                                if(w>0)facetRawSamples[sample]+=(localM(p,t,0,0)-before[cell])/(w*nAz);
                                if(w>0 && computeNoShadow)facetRawNS[sample]+=(localM_ns(p,t,0,0)-beforeNS[cell])/(w*nAz);
                            }
                        }
                    if(analyticControl && w>0)
                    {
                        rawBackscatter[index]=(localM(0,backwardIndex,0,0)-before[backwardIndex])/w;
                        if(computeNoShadow)rawNoShadow[index]=(localM_ns(0,backwardIndex,0,0)-beforeNS[backwardIndex])/w;
                    }
                }
                gpuStart = gpuEnd;
            }

            diffractionSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-diffractionStarted).count();
            for (int p = 0; p < nAz; ++p)
                for (int t = 0; t <= nZen; ++t)
                {
                    handlerPO->M.insert(p, t, localM(p, t));
                    if(collectPrefix)prefixMatrices->insert(p,t,localM(p,t));
                    if(part)part->matrix->insert(p,t,localM(p,t));
                    if (computeNoShadow)
                        handlerPO->M_noshadow.insert(
                            p, t, localM_ns(p, t));
                }
        }
        else
        {
            #pragma omp parallel
            {
                Arr2D localM(nAz + 1, nZen + 1, 4, 4);
                localM.ClearArr();
                Arr2D localM_ns(nAz + 1, nZen + 1, 4, 4);
                localM_ns.ClearArr();
                std::vector<Arr2DC> localJ, localJ_ns;
                std::vector<double> localFacetRef(facetControl ? facetReflectionCells.size() : 0,0);
                std::vector<double> localFacetShadow(localFacetRef.size(),0);
                std::unique_ptr<Arr2D> sampledIncoherent;
                if(m_analyticFacetSamples&&!handlerPO->isCoh)
                    sampledIncoherent.reset(new Arr2D(nAz+1,nZen+1,4,4));
                if (handlerPO->isCoh) {
                    Arr2DC tmp(nAz + 1, nZen + 1, 2, 2);
                    tmp.ClearArr();
                    localJ.push_back(tmp);
                    Arr2DC tmp2(nAz + 1, nZen + 1, 2, 2);
                    tmp2.ClearArr();
                    localJ_ns.push_back(tmp2);
                }
                // Lower-depth Mueller sum of this thread's shared orientations.
                std::unique_ptr<Arr2D> localLower;
                if(sharePairedCpu){localLower.reset(new Arr2D(nAz+1,nZen+1,4,4));localLower->ClearArr();}

                #pragma omp for schedule(dynamic, 1)
                for (int i = 0; i < thisChunk; ++i)
                {
                    if(sampledIncoherent)sampledIncoherent->ClearArr();
                    const bool shareLower = sharePairedCpu && block.lower[i].lowerSharesUpper;
                    if (chunkPrepared[i].beams.empty())
                    {
                    }
                    else if (shareLower && handlerPO->isCoh)
                    {
                        // Field of the lower-depth beams, its Mueller matrix for
                        // the lower depth, then the remaining beams are added to
                        // the same field: the upper depth is formed further down
                        // from the complete field, as in the single-depth case.
                        handlerPO->HandleBeamsToLocal(chunkPrepared[i], localM, localJ, nullptr,
                                                       PairedDepthSelect::Lower, m_pairedDepth);
                        HandlerPO::AddToMuellerLocal(localJ, chunkPrepared[i].sinZenith, *localLower, nAz, nZen);
                        handlerPO->HandleBeamsToLocal(chunkPrepared[i], localM, localJ, nullptr,
                                                       PairedDepthSelect::Extra, m_pairedDepth);
                    }
                    else if (shareLower)
                    {
                        // Incoherent sum of per-beam Mueller matrices: the lower
                        // beams go to the lower sum, the remaining beams to the
                        // upper sum; the lower sum is added to the upper one
                        // after the loop.
                        handlerPO->HandleBeamsToLocal(chunkPrepared[i], *localLower, localJ, nullptr,
                                                       PairedDepthSelect::Lower, m_pairedDepth);
                        handlerPO->HandleBeamsToLocal(chunkPrepared[i], localM, localJ, nullptr,
                                                       PairedDepthSelect::Extra, m_pairedDepth);
                    }
                    else
                        handlerPO->HandleBeamsToLocal(chunkPrepared[i], sampledIncoherent?*sampledIncoherent:localM, localJ,
                                                       handlerPO->isCoh ? &localJ_ns : nullptr);
                    // C is an intensity-valued orientation function. Sample it
                    // for both targets, before adding its known Haar mean.
                    if(facetControl)
                    {
                        const int index=iStart+i;const auto &frame=bodyFrames[i];
                        const double weight=chunkPrepared[i].sinZenith;
                        for(int p=0;p<nAz;++p)
                        {
                            const double az=p*handlerPO->m_sphere.azinuthStep,c0=std::cos(az),s0=std::sin(az);
                            for(int t=0;t<=nZen;++t)
                            {
                                const double st=std::sin(facetTheta[t]),ct=std::cos(facetTheta[t]);
                                const auto* prism=chunkPrepared[i].prismFrame;
                                const auto draw=prism ? prism->draw(ct,st,double(p)/nAz,c0,s0)
                                                      : PrismAzimuth::Sample{c0,s0,1.,1.,0.};
                                const double cp=draw.c,sp=draw.s;
                                const AnalyticBackscatter::Vec observer(
                                    st*(cp*frame[0].x+sp*frame[1].x)-ct*frame[2].x,
                                    st*(cp*frame[0].y+sp*frame[1].y)-ct*frame[2].y,
                                    st*(cp*frame[0].z+sp*frame[1].z)-ct*frame[2].z);
                                const auto control=facetControl->Evaluate(frame[2],observer);
                                const size_t cell=static_cast<size_t>(p)*facetRows+t;
                                localFacetRef[cell]+=weight*draw.densityInv*control.reflection;
                                const double shadowWeight=prism&&m_analyticShadowControl!="circular"?draw.densityInv:1.;
                                localFacetShadow[cell]+=weight*shadowWeight*control.shadow;
                                if(m_analyticFacetSamples)
                                {
                                    const size_t sample=static_cast<size_t>(index)*facetRows+t;
                                    facetSampleControls[sample].reflection+=control.reflection/nAz;
                                    facetSampleControls[sample].shadow+=control.shadow/nAz;
                                    const auto intensity=[p,t](const Arr2DC&j)
                                    {return .5*(norm(j(p,t,0,0))+norm(j(p,t,0,1))+norm(j(p,t,1,0))+norm(j(p,t,1,1)));};
                                    if(handlerPO->isCoh){
                                        facetRawSamples[sample]+=intensity(localJ[0])/nAz;
                                        if(computeNoShadow)facetRawNS[sample]+=intensity(localJ_ns[0])/nAz;
                                    }else if(weight>0)
                                        facetRawSamples[sample]+=(*sampledIncoherent)(p,t,0,0)/(weight*nAz);
                                }
                            }
                        }
                    }
                    if(sampledIncoherent)for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)
                        localM.insert(p,t,(*sampledIncoherent)(p,t));
                    if (handlerPO->isCoh && !localJ.empty()) {
                        if (analyticControl)
                        {
                            const auto intensity = [backwardIndex](const Arr2DC &j)
                            {
                                return .5*(norm(j(0,backwardIndex,0,0))+norm(j(0,backwardIndex,0,1))
                                    +norm(j(0,backwardIndex,1,0))+norm(j(0,backwardIndex,1,1)));
                            };
                            // Read the complete coherent field before clearing it.
                            // Differencing cumulative Mueller sums would lose small
                            // per-orientation signals next to a large earlier peak.
                            rawBackscatter[iStart+i]=intensity(localJ[0]);
                            if (computeNoShadow) rawNoShadow[iStart+i]=intensity(localJ_ns[0]);
                        }
                        double w = chunkPrepared[i].sinZenith;
                        HandlerPO::AddToMuellerLocal(localJ, w, localM, nAz, nZen);
                        HandlerPO::AddToMuellerLocal(localJ_ns, w, localM_ns, nAz, nZen);
                        localJ[0].ClearArr();
                        localJ_ns[0].ClearArr();
                    }
                }

                // Incoherent shared orientations: the upper sum is the lower
                // sum plus the remaining beams collected in localM.
                if(localLower && !handlerPO->isCoh)
                    for (int p = 0; p < nAz; ++p)
                        for (int t = 0; t <= nZen; ++t)
                            localM.insert(p, t, (*localLower)(p, t));

                #pragma omp critical
                {
                    if(localLower)
                        for (int p = 0; p < nAz; ++p)
                            for (int t = 0; t <= nZen; ++t)
                                sharedLower->insert(p, t, (*localLower)(p, t));
                    if(facetControl)
                        for(size_t cell=0;cell<facetReflectionCells.size();++cell)
                        {facetReflectionCells[cell]+=localFacetRef[cell];facetShadowCells[cell]+=localFacetShadow[cell];
                            if(collectPrefix){prefixReflection[cell]+=localFacetRef[cell];prefixShadow[cell]+=localFacetShadow[cell];}
                            if(part){part->reflection[cell]+=localFacetRef[cell];part->shadow[cell]+=localFacetShadow[cell];}}
                    for (int p = 0; p < nAz; ++p)
                        for (int t = 0; t <= nZen; ++t) {
                            handlerPO->M.insert(p, t, localM(p, t));
                            if(collectPrefix)prefixMatrices->insert(p,t,localM(p,t));
                            if(part)part->matrix->insert(p,t,localM(p,t));
                            if (computeNoShadow)
                                handlerPO->M_noshadow.insert(
                                    p, t, localM_ns(p, t));
                        }
                }
            }
        }
        if(m_pairedDepth&&block.residentLower){
            for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t){pairedMatrices->insert(p,t,(*block.residentLower)(p,t));
                if(collectPrefix)prefixLowerMatrices->insert(p,t,(*block.residentLower)(p,t));}
        }else if(m_pairedDepth){
            Arr2D lower(nAz+1,nZen+1,4,4),dummy(nAz+1,nZen+1,4,4);lower.ClearArr();dummy.ClearArr();
            if(handlerPO->IsGpuEnabled()){
                const auto lowerStarted=std::chrono::steady_clock::now();
                // Orientations already in sharedLowerGpu are skipped: the
                // remaining ones are processed in runs of consecutive
                // orientations, batched as before (one run of the whole
                // chunk when nothing was shared).
                int separate=0;
                for(int run=0;run<thisChunk;){
                    if(!sharedGpu.empty()&&sharedGpu[run]){++run;continue;}
                    int runEnd=run;while(runEnd<thisChunk&&(sharedGpu.empty()||!sharedGpu[runEnd]))++runEnd;
                    separate+=runEnd-run;
                    for(int i=run;i<runEnd;++i)MaterializeLowerBeams(chunkPrepared[i],block.lower[i],m_pairedDepth);
                    for(int start=run;start<runEnd;){const int count=handlerPO->SelectGpuOrientationBatchSize(block.lower,start,runEnd-start);
                        if(!handlerPO->HandleOrientationsToLocalGpu(block.lower,start,count,lower,dummy))throw std::runtime_error("paired-depth GPU diffraction failed");
                        start+=count;
                        }
                    run=runEnd;
                }
                if(sharedLowerGpu)for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)lower.insert(p,t,(*sharedLowerGpu)(p,t));
                pairedSeparateOrientations+=separate;pairedSharedOrientations+=thisChunk-separate;
                const double lowerSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-lowerStarted).count();
                pairedLowerDiffractionSeconds+=lowerSeconds;diffractionSeconds+=lowerSeconds;
            }else{
                #pragma omp parallel
                {
                    Arr2D local(nAz+1,nZen+1,4,4);local.ClearArr();std::vector<Arr2DC> fields;
                    Arr2DC field(nAz+1,nZen+1,2,2);field.ClearArr();fields.push_back(field);
                    #pragma omp for schedule(dynamic,1)
                    for(int i=0;i<thisChunk;++i){
                        // Already in sharedLower from the upper loop.
                        if(sharedLower&&block.lower[i].lowerSharesUpper)continue;
                        MaterializeLowerBeams(chunkPrepared[i],block.lower[i],m_pairedDepth);
                        handlerPO->HandleBeamsToLocal(block.lower[i],local,fields,nullptr);
                        HandlerPO::AddToMuellerLocal(fields,block.lower[i].sinZenith,local,nAz,nZen);fields[0].ClearArr();}
                    #pragma omp critical
                    {for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)lower.insert(p,t,local(p,t));}
                }
                if(sharedLower)for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)lower.insert(p,t,(*sharedLower)(p,t));
            }
            for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t){pairedMatrices->insert(p,t,lower(p,t));
                if(collectPrefix)prefixLowerMatrices->insert(p,t,lower(p,t));}

        }
        phase2_total += std::chrono::duration<double>(std::chrono::high_resolution_clock::now() - tp2).count();

        accountPreparedBlock(block,false);

        const auto reportingStarted=std::chrono::steady_clock::now();
        if (m_mpiRank == 0)
            OutputProgress(nOrient, count, iEnd - 1, chunkNumber + 1, timer, -1);
        progressReportSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-reportingStarted).count();

        ++chunkNumber;
    };
    bool hybrid=false;
#ifdef USE_CUDA
    hybrid=!m_azimuthAspect && pipeline && preparationThreads>=2 && nThreads>=2 && EnvEnabled("MBS_GPU_TRACE_HYBRID")
        && EnvEnabled("MBS_GPU_TRACE_CONVEX_QUEUE") && EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT")
        && handlerPO->CanHandleResidentConvexGpu() && dynamic_cast<ScatteringConvex*>(m_scattering)
        && (!facetControl || residentFacetControl) && !analyticControl && !m_analyticFacetSamples && !m_analyticAzimuthGaussian
        && imag(m_particle->GetRefractiveIndex())==0;
#endif
    const auto traceWindow=[&](){
    if(hybrid && myStart<myEnd)
    {
        // A bounded CPU producer runs beside the resident GPU path. With its
        // own CUDA consumer, it queues completed matrix blocks; otherwise it
        // queues prepared beams for the caller. The shared cursor assigns each
        // orientation exactly once without changing its weight.
        const bool producerCuda=!facetControl && producerUsesCuda;
        const int reserve=std::max(1,std::min(8,EnvInt("MBS_GPU_HYBRID_RESERVE",2)));
        const int gpuThreads=std::max(1,std::min(preparationThreads-1,EnvInt("MBS_GPU_HYBRID_GPU_THREADS",std::min(2,preparationThreads-1))));
        const int cpuThreads=std::max(1,std::min(preparationThreads,EnvInt("MBS_GPU_HYBRID_CPU_THREADS",std::min(8,preparationThreads-gpuThreads))));
        if(cpuThreads+gpuThreads>preparationThreads)
            throw std::runtime_error("hybrid CPU and GPU-seed thread counts exceed --threads; lower the overrides or raise --threads");
        const int cpuChunk=std::max(1,std::min(maximumChunk,EnvInt("MBS_GPU_HYBRID_CPU_CHUNK",256)));
        PreparedChunkController cpuMemory(cpuChunk,reserve+2,m_preparedMemoryKey);
        std::mutex mutex;std::condition_variable condition;
        std::deque<std::unique_ptr<PreparedBlock>> ready;
        bool stop=false,producerDone=false;int nextStart=myStart,peakReady=0;
        long long cpuOrientations=0,gpuOrientations=0;
        double emptyWait=0,producerBlocked=0;
        std::exception_ptr failure;
        std::ofstream assignments((m_resultDirName+"_hybrid_ranges_rank"+std::to_string(m_mpiRank)+".tsv").c_str());
        if(!assignments)throw std::runtime_error("cannot open hybrid orientation assignment log");
        assignments << std::setprecision(17) << "producer\tstart\tcount\tcpu_threads\tprepare_wall_s\tgpu_consumer_s\tweight\n";
        const auto recordAssignment=[&](const char* owner,const PreparedBlock& block,int threads){
            double weight=0;for(const auto& o:block.prepared)weight+=o.sinZenith;
            assignments << owner << '\t' << block.start << '\t' << block.count << '\t' << threads
                << '\t' << block.seconds-block.residentConsumer << '\t' << block.residentConsumer << '\t' << weight << '\n';
        };
        std::cout << "GPU hybrid pipeline: CPU_threads=" << cpuThreads << " GPU_seed_threads=" << gpuThreads
            << " CPU_chunk_max=" << cpuChunk << " reserve_blocks=" << reserve << " producer_CUDA=" << producerCuda
            << "; disjoint orientation ranges, shared cursor" << std::endl;
        auto producer=std::async(std::launch::async,[&]()
        {
#ifdef _OPENMP
            // std::async does not inherit the caller's OpenMP ICV; this also
            // bounds the producer's CUDA host-packing parallel loops.
            omp_set_num_threads(cpuThreads);
#endif
            try {
                for(;;){
                    int start,size;
                    {
                        std::unique_lock<std::mutex> lock(mutex);
                        const auto waitStarted=std::chrono::steady_clock::now();
                        condition.wait(lock,[&](){return stop || nextStart>=myEnd || int(ready.size())<reserve;});
                        producerBlocked+=std::chrono::duration<double>(std::chrono::steady_clock::now()-waitStarted).count();
                        if(stop || nextStart>=myEnd)break;
                        start=nextStart;size=prefixBoundedChunk(start,cpuMemory.Next(myEnd-start));nextStart+=size;
                    }
                    PreparedBlock block=prepareBlock(start,size,false,cpuThreads);
                    cpuMemory.Update(block.prepared,"Hybrid CPU reserve",m_mpiRank);
                    if(producerCuda){
                        // Producer-owned CUDA workspace: packing and H2D no
                        // longer stop the caller's resident tracing pipeline.
                        const auto cudaStarted=std::chrono::steady_clock::now();
                        block.residentFull.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentFull->ClearArr();
                        block.residentNS.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentNS->ClearArr();
                        for(int first=0;first<size;){
                            const int batch=handlerPO->SelectGpuOrientationBatchSize(block.prepared,first,size-first);
                            if(!handlerPO->HandleOrientationsToLocalGpu(block.prepared,first,batch,
                                *block.residentFull,*block.residentNS))
                                throw std::runtime_error("hybrid producer GPU diffraction failed");
                            first+=batch;
                        }
                        if(m_pairedDepth){
                            block.residentLower.reset(new Arr2D(nAz+1,nZen+1,4,4));block.residentLower->ClearArr();
                            Arr2D lowerNS(nAz+1,nZen+1,4,4);lowerNS.ClearArr();
                            for(int i=0;i<size;++i)MaterializeLowerBeams(block.prepared[i],block.lower[i],m_pairedDepth);
                            for(int first=0;first<size;){
                                const int batch=handlerPO->SelectGpuOrientationBatchSize(block.lower,first,size-first);
                                if(!handlerPO->HandleOrientationsToLocalGpu(block.lower,first,batch,*block.residentLower,lowerNS)){
                                    throw std::runtime_error("hybrid producer lower-depth diffraction failed");
                                }
                                first+=batch;
                            }
                            for(auto& orientation:block.lower)std::vector<PreparedBeam>().swap(orientation.beams);
                        }
                        block.residentConsumer=std::chrono::duration<double>(std::chrono::steady_clock::now()-cudaStarted).count();
                        block.seconds+=block.residentConsumer;
                        for(auto& orientation:block.prepared)std::vector<PreparedBeam>().swap(orientation.beams);
                    }
                    {
                        std::lock_guard<std::mutex> lock(mutex);
                        ready.emplace_back(new PreparedBlock(std::move(block)));
                        peakReady=std::max(peakReady,int(ready.size()));condition.notify_all();
                    }
                }
            }catch(...){std::lock_guard<std::mutex> lock(mutex);failure=std::current_exception();}
            {std::lock_guard<std::mutex> lock(mutex);producerDone=true;condition.notify_all();}
        });
        const auto shutdown=[&](){
            {std::lock_guard<std::mutex> lock(mutex);stop=true;condition.notify_all();}
            producer.get();
        };
        try {
            for(;;){
                std::unique_ptr<PreparedBlock> block;int start=-1,size=0;
                {
                    std::unique_lock<std::mutex> lock(mutex);
                    if(failure)std::rethrow_exception(failure);
                    if(!ready.empty()){
                        block=std::move(ready.front());ready.pop_front();condition.notify_all();
                    }else if(nextStart<myEnd){
                        start=nextStart;size=prefixBoundedChunk(start,memoryChunks.Next(myEnd-start));nextStart+=size;
                    }else if(producerDone)break;
                    else {
                        const auto waitStarted=std::chrono::steady_clock::now();
                        condition.wait(lock,[&](){return failure || producerDone || !ready.empty();});
                        emptyWait+=std::chrono::duration<double>(std::chrono::steady_clock::now()-waitStarted).count();
                        continue;
                    }
                }
                if(block){cpuOrientations+=block->count;processBlock(*block);recordAssignment("CPU",*block,cpuThreads);
                    releasePreparedBlock(*block,consumerReleaseSeconds);}
                else {PreparedBlock gpuBlock=prepareBlock(start,size,true,gpuThreads);
                    gpuOrientations+=size;processBlock(gpuBlock);recordAssignment("GPU",gpuBlock,gpuThreads);
                    releasePreparedBlock(gpuBlock,consumerReleaseSeconds);}
            }
            shutdown();
        }catch(...){shutdown();throw;}
        assignments.flush();if(!assignments)throw std::runtime_error("cannot write hybrid orientation assignment log");
        preparedWaitSeconds+=emptyWait;producerWaitSeconds+=producerBlocked;
        if(cpuOrientations+gpuOrientations!=myCount || count!=myCount)
            throw std::runtime_error("hybrid pipeline orientation accounting mismatch");
        std::ostringstream log;
        log << "GPU hybrid summary: CPU_orientations=" << cpuOrientations << " GPU_assigned_orientations=" << gpuOrientations
            << " total=" << count << " peak_reserve_blocks=" << peakReady << " empty_wait_s=" << emptyWait
            << " producer_blocked_s=" << producerBlocked;
        std::cout << log.str() << std::endl;AppendTextLog(log.str()+"\n");
    }
    else if(pipeline && myStart<myEnd)
    {
        std::cout << (EnvEnabled("MBS_GPU_TRACE_CONVEX_DIRECT")
            ? "Weighted orientation pipeline: resident producer performs CUDA tracing, preparation and diffraction"
            : "Weighted orientation pipeline: persistent CPU producer overlaps CUDA diffraction; two host chunks") << std::endl;
        std::mutex mutex;std::condition_variable condition;
        bool requested=false,stop=false;int requestStart=0,requestCount=0;
        const bool recyclePrepared=EnvEnabled("MBS_GPU_RECYCLE_PREPARED");
        std::unique_ptr<PreparedBlock> ready,retired;std::exception_ptr failure;
        if(recyclePrepared)std::cout<<"Prepared block recycling: one retired slot; producer frees before preparing next block; unchanged two-block memory bound"<<std::endl;
        // Keep one producer alive: recreating std::async/OpenMP teams for
        // every chunk spends significant time starting CPU worker threads.
        auto producer=std::async(std::launch::async,[&]()
        {
            for(;;)
            {
                int start,size;
                std::unique_ptr<PreparedBlock> garbage;
                {
                    std::unique_lock<std::mutex> lock(mutex);
                    const auto waitStarted=std::chrono::steady_clock::now();
                    condition.wait(lock,[&](){return requested || stop || bool(retired);});
                    producerWaitSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-waitStarted).count();
                    // Retired replaces a consumed block; it is never a third
                    // slot. Destruction finishes before any new allocation.
                    if(retired){garbage=std::move(retired);condition.notify_all();}
                    else{if(stop)return;
                        start=requestStart;size=requestCount;requested=false;}
                }
                if(garbage){releasePreparedBlock(*garbage,producerReleaseSeconds);continue;}
                try
                {
                    PreparedBlock block=prepareBlock(start,size,true,preparationThreads);
                    std::lock_guard<std::mutex> lock(mutex);
                    ready.reset(new PreparedBlock(std::move(block)));condition.notify_all();
                }
                catch(...)
                {
                    std::lock_guard<std::mutex> lock(mutex);
                    failure=std::current_exception();condition.notify_all();return;
                }
            }
        });
        const auto request=[&](int start,int size)
        {
            std::lock_guard<std::mutex> lock(mutex);
            requestStart=start;requestCount=size;requested=true;condition.notify_all();
        };
        const auto shutdown=[&]()
        {
            {std::lock_guard<std::mutex> lock(mutex);stop=true;condition.notify_all();}
            producer.get();
        };
        // A persistent worker can start with a large saved memory allowance.
        // Feed the first GPU batch early, then limit growth while CPU tracing
        // is on the critical path. Keep deterministic prefix and RAM bounds.
        const int overlapPackets=ReadEnvInt("MBSDEV_PIPELINE_PACKETS",8,1,4096);
        const int overlapMinimum=ReadEnvInt("MBSDEV_PIPELINE_MIN_CHUNK",32,1,65536);
        const int overlapCap=std::max(overlapMinimum,1+(myEnd-myStart-1)/overlapPackets);
        const bool feed=EnvEnabled("MBS_GPU_STREAM_BEAMS") && !heavyRosette && !orderedResidentFacet;
        const int firstTarget=std::max(overlapMinimum,4*preparationThreads);
        int target=feed?std::min(firstTarget,overlapCap):overlapCap;
        const auto pipelineChunk=[&](int remaining,long long occupied)
        {
            const int limit=std::min(memoryChunks.Next(remaining,occupied),target);
            // Do not leave a handful of orientations for the last GPU launch.
            if(feed && remaining>limit && remaining-limit<limit/2)
                return remaining/2+remaining%2;
            return limit;
        };
        try
        {
            int nextStart=myStart;const int initial=prefixBoundedChunk(nextStart,pipelineChunk(myEnd-nextStart,0));
            request(nextStart,initial);nextStart+=initial;
            double initialWait = 0.0, consumerSeconds = 0.0;
            size_t consumerPackets = 0;
            for(;;)
            {
                std::unique_ptr<PreparedBlock> block;
                {
                    std::unique_lock<std::mutex> lock(mutex);
                    const auto waitStarted=std::chrono::steady_clock::now();
                    condition.wait(lock,[&](){return bool(ready) || bool(failure);});
                    preparedWaitSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-waitStarted).count();
                    if(failure)std::rethrow_exception(failure);
                    block=std::move(ready);
                }
                // Learn the actual footprint before ordering a second live chunk.
                // Otherwise both startup chunks use the unmeasured pilot size.
                // Exclude the startup pilot: every consumer waits for packet one.
                if (consumerPackets == 0) initialWait = preparedWaitSeconds;
                const bool waitingForTrace = (creditLivePacket || feed) && consumerPackets > 0 &&
                    3.0 * (preparedWaitSeconds - initialWait) > consumerSeconds;
                const long long occupied = accountPreparedBlock(*block, creditLivePacket && waitingForTrace);
                if(feed) {
                    // Grow gradually. If the producer misses deadlines, avoid
                    // ever larger bubbles and shorten the final draining phase.
                    const int cap=std::min(512,overlapCap);
                    const int floor=std::min(firstTarget,cap);
                    if(waitingForTrace && consumerPackets>1)
                        target=std::max(floor,std::min(target,128));
                    else
                        target=std::min(cap,std::max(floor,block->count+block->count/2));
                }
                const bool more=nextStart<myEnd;
                const bool orderedFacet = more && orderedResidentFacet;
                const int nextSize = more ? prefixBoundedChunk(nextStart,pipelineChunk(myEnd-nextStart,occupied)) : 0;
                if(more && !orderedFacet)
                {
                    request(nextStart,nextSize);nextStart+=nextSize;
                }
                const auto consumerStart = (creditLivePacket || feed) ? std::chrono::steady_clock::now()
                                                           : std::chrono::steady_clock::time_point();
                processBlock(*block);
                if (creditLivePacket || feed) {
                    consumerSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - consumerStart).count();
                    ++consumerPackets;
                }
                // The eligible route stays ordered even if this packet fell
                // back to CPU preparation: the next packet may use the GPU.
                // Finish its controls/diffraction before new trace allocations.
                if(orderedFacet){request(nextStart,nextSize);nextStart+=nextSize;}
                if(recyclePrepared){
                    const auto started=std::chrono::steady_clock::now();
                    std::unique_lock<std::mutex> lock(mutex);
                    condition.wait(lock,[&](){return !retired || bool(failure);});
                    retireWaitSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
                    if(failure)std::rethrow_exception(failure);
                    retired=std::move(block);condition.notify_all();
                }else releasePreparedBlock(*block,consumerReleaseSeconds);
                if(!more)break;
            }
        }
        catch(...){shutdown();throw;}
        shutdown();
    }
    else for(int start=myStart;start<myEnd;)
    {
        const int size=prefixBoundedChunk(start,memoryChunks.Next(myEnd-start));
        PreparedBlock block=prepareBlock(start,size,true,preparationThreads);processBlock(block);start+=size;
        releasePreparedBlock(block,consumerReleaseSeconds);
    }
    };
    // Apply each zero-mean control BEFORE combining the incidence bands.
    // The correction is identical on upper and lower legs, including
    // unpruned and staged jobs and all nested orientation prefixes.
    const auto traceWithPairs=[&](){
        traceWindow();
        if(!m_prismPairBins || !myCount)return;
        if(!m_haarAlpha || !m_azimuthAspect || computeNoShadow)
            throw std::invalid_argument("invalid angular context for --pair-control");
        std::vector<double> theta(nZen+1);
        for(int t=0;t<=nZen;++t)theta[t]=handlerPO->m_sphere.GetZenith(t);
        std::vector<int> ends=m_orientationPrefixCounts;
        ends.push_back(myCount);
        const auto add=[&](int part,int p,int t,const double* matrix){
            auto include=[&](Arr2D& dst){
                for(int r=0;r<4;++r)for(int c=0;c<4;++c)dst(p,t,r,c)+=matrix[4*r+c];
            };
            include(handlerPO->M);
            if(pairedMatrices)include(*pairedMatrices);
            if(ends[part]<=lastPrefix){
                include(*prefixMatrices);
                if(prefixLowerMatrices)include(*prefixLowerMatrices);
                if(size_t(part)<extraPrefixes.size())include(*extraPrefixes[part].matrix);
            }
        };
        // A FullAuto block normally fits in one slice. Large manual
        // runs must not allocate another complete orientation array.
        constexpr int sliceLimit=65536;
        PrismPairControl::Stats stats;
        for(int start=0;start<myCount;){
            const int stop=start+std::min(sliceLimit,myCount-start);
            const auto part=std::upper_bound(ends.begin(),ends.end(),start);
            const int shift=int(part-ends.begin());
            std::vector<int> localEnds;
            for(auto i=part;i!=ends.end()&&*i<stop;++i)localEnds.push_back(*i-start);
            localEnds.push_back(stop-start);
            std::vector<PrismPairControl::Pose> poses;
            poses.reserve(stop-start);
            for(int i=myStart+start;i<myStart+stop;++i){
                const auto& o=orientations[i];
                if(o.useQuaternion)throw std::invalid_argument("pair control requires Haar Euler angles");
                poses.push_back({o.alpha,o.beta,o.gamma,o.weight});
            }
            const auto partStats=PrismPairControl::Apply(
                {prismKH,m_azimuthAspect,m_scattering->m_wave,prismIndex,m_prismPairBins,nAz,nOrient,nThreads,handlerPO->IsGpuEnabled()},
                poses,localEnds,theta,[&](int i,int p,int t,const double* matrix){add(shift+i,p,t,matrix);});
            stats.active+=partStats.active;stats.cached+=partStats.cached;
            stats.gpuRows+=partStats.gpuRows;stats.residentBytes=partStats.residentBytes;
            stats.setup+=partStats.setup;stats.evaluate+=partStats.evaluate;
            start=stop;
        }
        if(m_mpiRank==0)
            std::cout<<"Prism pair control: FEM 6356149 bins="<<m_prismPairBins
                <<" pilot_depth=6 active="<<stats.active<<" cached="<<stats.cached
                <<" gpu_rows="<<stats.gpuRows<<" cache_MiB="<<stats.residentBytes/1048576.
                <<" setup_seconds="<<stats.setup<<" correction_seconds="<<stats.evaluate<<std::endl;
    };
    if(!fillPrismTail)traceWithPairs();
    else {
        // Keep the worker, the Sobol storage and the analytic reference
        // grid. All producers join before the next incidence law is drawn.
        PrismBands windows(handlerPO->m_sphere,PrismHaar::Band::make(prismDiameter,m_scattering->m_wave));
        windows.bind(&handlerPO->M);
        if(computeNoShadow)windows.bind(&handlerPO->M_noshadow);
        windows.bind(pairedMatrices.get());
        windows.bind(prefixMatrices.get());
        windows.bind(prefixLowerMatrices.get());
        windows.bind(facetReflectionCells);windows.bind(facetShadowCells);
        windows.bind(prefixReflection);windows.bind(prefixShadow);
        for(double* x:{&m_incomingEnergy,&handlerPO->m_outputEnergy,
                      &handlerPO->m_extinctionCrossSectionOt,&pairedExtinctionOt,
                      &prefixIncoming,&prefixOutgoing,&prefixExtinction,&prefixLowerExtinction})
            windows.energy(*x);
        for(auto& part:extraPrefixes) {
            windows.bind(part.matrix.get());windows.bind(part.reflection);windows.bind(part.shadow);
            windows.energy(part.incoming);windows.energy(part.outgoing);windows.energy(part.extinction);
        }
        for(bool focused:{false,true}) {
            if(focused)fillPrismTail();
            windows.start(*handlerPO,focused,facetTheta);
            nZen=handlerPO->m_sphere.nZenith;
            facetRows=nZen+1;
            count=prefixCollected=0;
            for(auto& part:extraPrefixes)part.collected=0;
            traceWithPairs();
            if(count!=myCount || prefixCollected!=lastPrefix)
                throw std::runtime_error("incomplete prism angular pass");
            int total=0;
            for(const auto& part:extraPrefixes) {
                total+=part.collected;
                if(total!=part.end)throw std::runtime_error("incomplete prism prefix");
            }
            windows.collect(focused);
        }
        windows.finish(*handlerPO,facetTheta);
        nZen=handlerPO->m_sphere.nZenith;
        facetRows=nZen+1;
    }
#ifdef USE_CUDA
    gpuReplay.Commit();
#endif
    if(reuseHost){
        const auto& reuse=PreparedReuse::Cache();
        std::ostringstream log;log<<"Prepared trace reuse: hits="<<reuse.hits<<" misses="<<reuse.misses
            <<" cached_MiB="<<reuse.bytes/1048576.<<" limit_MiB="<<reuse.limit/1048576.;
        std::cout<<log.str()<<std::endl;AppendTextLog(log.str()+"\n");
    }
    if (m_phiFourier)
        std::cout << "Fourier azimuth: coherent analytic mean, max Jones order " << fourierMaxOrder << std::endl;
    if (m_phiBandlimit)
        std::cout << "CUDA azimuth quadrature: max nodes " << bandStats.maxNodes
                  << ", mean nodes " << (bandStats.rows?double(bandStats.cells)/bandStats.rows:0.) << std::endl;
    const double processingWall=std::chrono::duration<double>(std::chrono::steady_clock::now()-processingStarted).count();
    DevTimeline::Mark("t_proc_end");

    if(lastPrefix){
        if(prefixCollected!=lastPrefix)
            throw std::runtime_error("orientation prefix accumulator count mismatch");
        const auto normalizeControls=[&](std::vector<double>& ref,std::vector<double>& shadow,int length){
            const double scale=double(nOrient)/length;
            for(size_t cell=0;cell<ref.size();++cell){ref[cell]*=scale;shadow[cell]*=scale;}
            if(m_mirrorGamma&&m_haarAlpha&&facetControl){
                for(int p=1;p<nAz-p;++p)for(int t=0;t<facetRows;++t){
                    const size_t cell=size_t(p)*facetRows+t,other=size_t(nAz-p)*facetRows+t;
                    ref[cell]=ref[other]=.5*(ref[cell]+ref[other]);
                    shadow[cell]=shadow[other]=.5*(shadow[cell]+shadow[other]);
                }
            }
        };
        const auto writePrefix=[&](Arr2D& matrix,double extinction,const std::string& suffix,int length,
                                   double incoming,double outgoing,const std::vector<double>& refCells,
                                   const std::vector<double>& shadowCells){
            const double scale=double(nOrient)/length;
            for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)for(int i=0;i<4;++i)for(int j=0;j<4;++j)matrix(p,t,i,j)*=scale;
            if(m_mirrorGamma)ApplyMirrorGammaMueller(matrix,nAz,nZen);
            std::string name=m_resultDirName+"_prefix"+std::to_string(length)+suffix;
            if(facetControl){
                std::ofstream summary((name+"_analytic_facets.tsv").c_str());summary<<std::setprecision(17)
                    <<"theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight"<<boundColumn;
                for(int t=0;t<facetRows;++t){const auto known=facetControl->Mean(t);const double wr=facetWeights[t][0],ws=facetWeights[t][1];double raw=0,ref=0,shadow=0;
                    for(int p=0;p<nAz;++p){const size_t cell=size_t(p)*facetRows+t;raw+=matrix(p,t,0,0)/nAz;ref+=refCells[cell]/nAz;shadow+=shadowCells[cell]/nAz;
                        matrix(p,t,0,0)+=wr*(known.reflection-refCells[cell])+(shadowOff?0:ws*(known.shadow-shadowCells[cell]));}
                    summary<<RadToDeg(facetTheta[t])<<'\t'<<raw<<'\t'<<known.reflection<<'\t'<<(shadowOff?0:known.shadow)<<'\t'<<ref<<'\t'<<(shadowOff?0:shadow)
                        <<'\t'<<raw-wr*ref-(shadowOff?0:ws*shadow)<<'\t'<<raw+wr*(known.reflection-ref)+(shadowOff?0:ws*(known.shadow-shadow))
                        <<'\t'<<facetControl->RefinementError()<<'\t'<<facetSetupSeconds<<'\t'<<wr<<'\t'<<ws<<'\t'<<facetControl->RowRefinementError(t)<<'\n';}
                summary.flush();if(!summary)throw std::runtime_error("cannot write orientation prefix controls");
            }
            const double savedExtinction=handlerPO->m_extinctionCrossSectionOt,savedOutgoing=handlerPO->m_outputEnergy;
            handlerPO->m_extinctionCrossSectionOt=extinction*scale;handlerPO->m_outputEnergy=outgoing*scale;
            std::swap(handlerPO->M,matrix);handlerPO->WriteMatricesToFile(name,incoming*scale);std::swap(handlerPO->M,matrix);
            handlerPO->m_extinctionCrossSectionOt=savedExtinction;handlerPO->m_outputEnergy=savedOutgoing;
            if(!suffix.empty()){std::ofstream revision((name+"_integrals_revision.txt").c_str());revision<<"paired_extinction_v1\n";
                revision.close();if(!revision)throw std::runtime_error("cannot write orientation prefix integral revision");}
        };
        for(size_t j=0;j<extraPrefixes.size();++j){
            auto& current=extraPrefixes[j];
            if(current.collected!=current.end)throw std::runtime_error("incomplete orientation prefix");
            if(j+1<extraPrefixes.size()){
                auto& next=extraPrefixes[j+1];
                for(int p=0;p<nAz;++p)for(int t=0;t<=nZen;++t)next.matrix->insert(p,t,(*current.matrix)(p,t));
                for(size_t cell=0;cell<current.reflection.size();++cell){
                    next.reflection[cell]+=current.reflection[cell];next.shadow[cell]+=current.shadow[cell];
                }
                next.incoming+=current.incoming;next.outgoing+=current.outgoing;
                next.extinction+=current.extinction;next.collected+=current.collected;
            }
            normalizeControls(current.reflection,current.shadow,current.end);
            writePrefix(*current.matrix,current.extinction,"",current.end,current.incoming,current.outgoing,
                        current.reflection,current.shadow);
        }
        normalizeControls(prefixReflection,prefixShadow,lastPrefix);
        writePrefix(*prefixMatrices,prefixExtinction,"",lastPrefix,prefixIncoming,prefixOutgoing,prefixReflection,prefixShadow);
        if(m_pairedDepth)writePrefix(*prefixLowerMatrices,prefixLowerExtinction,"_depth"+std::to_string(m_pairedDepth),
                                     lastPrefix,prefixIncoming,prefixOutgoing,prefixReflection,prefixShadow);
        std::cout<<"Orientation prefix: "<<prefixCollected<<" of "<<nOrient<<" orientations saved from the same native pass; no repeated trace or diffraction"<<std::endl;
    }

    // MPI: reduce Mueller matrices from all ranks to rank 0
    MPI_ReduceMueller(handlerPO, nAz, nZen, m_incomingEnergy, m_mpiRank);
    if (m_mpiRank == 0 && m_mirrorGamma)
    {
        ApplyMirrorGammaMueller(handlerPO->M, nAz, nZen);
        if (handlerPO->ComputeNoShadow())
            ApplyMirrorGammaMueller(handlerPO->M_noshadow, nAz, nZen);
        if(m_haarAlpha&&facetControl){
            auto project=[&](std::vector<double>& cells){const auto original=cells;
                for(int p=0;p<nAz;++p)for(int t=0;t<facetRows;++t)
                    cells[static_cast<size_t>(p)*facetRows+t]=.5*(original[static_cast<size_t>(p)*facetRows+t]+original[static_cast<size_t>((nAz-p)%nAz)*facetRows+t]);};
            project(facetReflectionCells);project(facetShadowCells);
        }
    }

    if(m_pairedDepth){
        if(m_mirrorGamma)ApplyMirrorGammaMueller(*pairedMatrices,nAz,nZen);
        std::string lowerName=m_resultDirName+"_depth"+std::to_string(m_pairedDepth);
        if(facetControl){std::ofstream summary((lowerName+"_analytic_facets.tsv").c_str());summary<<std::setprecision(17)
            <<"theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight"<<boundColumn;
            for(int t=0;t<facetRows;++t){const auto known=facetControl->Mean(t);double raw=0,ref=0,shadow=0;const double wr=facetWeights[t][0],ws=facetWeights[t][1];
                for(int p=0;p<nAz;++p){const size_t cell=static_cast<size_t>(p)*facetRows+t;raw+=(*pairedMatrices)(p,t,0,0)/nAz;ref+=facetReflectionCells[cell]/nAz;shadow+=facetShadowCells[cell]/nAz;
                    (*pairedMatrices)(p,t,0,0)+=wr*(known.reflection-facetReflectionCells[cell])+(shadowOff?0:ws*(known.shadow-facetShadowCells[cell]));}
                summary<<RadToDeg(facetTheta[t])<<'\t'<<raw<<'\t'<<known.reflection<<'\t'<<(shadowOff?0:known.shadow)<<'\t'<<ref<<'\t'<<(shadowOff?0:shadow)<<'\t'<<raw-wr*ref-(shadowOff?0:ws*shadow)<<'\t'<<raw+wr*(known.reflection-ref)+(shadowOff?0:ws*(known.shadow-shadow))<<'\t'<<facetControl->RefinementError()<<'\t'<<facetSetupSeconds<<'\t'<<wr<<'\t'<<ws<<'\t'<<facetControl->RowRefinementError(t)<<'\n';}
            summary.flush();if(!summary)throw std::runtime_error("cannot write paired-depth control summary");}
        const double upperExtinction=handlerPO->m_extinctionCrossSectionOt;
        handlerPO->m_extinctionCrossSectionOt=pairedExtinctionOt;
        std::swap(handlerPO->M,*pairedMatrices);handlerPO->WriteMatricesToFile(lowerName,m_incomingEnergy);std::swap(handlerPO->M,*pairedMatrices);
        handlerPO->m_extinctionCrossSectionOt=upperExtinction;
        std::ofstream revision((lowerName+"_integrals_revision.txt").c_str());revision<<"paired_extinction_v1\n";revision.close();
        if(!revision)throw std::runtime_error("cannot write paired-depth integral revision");
        std::cout<<"Paired depth "<<m_pairedDepth<<": "<<(handlerPO->isCoh?"coherent field":"incoherent per-beam Mueller sum")<<" recomputed from shared convex trace; "<<lowerName<<".dat"<<std::endl;
    }
    // --phi-subrules: keep the mirrored cells before the facet correction
    // below changes M in place. Each rule repeats that correction on its own
    // subgrid with the same formulas and summation order as a request at N.
    std::unique_ptr<Arr2D> phiSubruleCells;
    if(!m_phiSubrules.empty())phiSubruleCells.reset(new Arr2D(handlerPO->M));
    std::vector<double> facetRawMeans,facetHybridMeans;
    if(facetControl)
    {
        const std::string path=m_resultDirName+"_analytic_facets.tsv";
        std::ofstream file(path.c_str());file << std::setprecision(17)
            << "theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight"<<boundColumn;
        facetRawMeans.resize(facetRows);facetHybridMeans.resize(facetRows);
        for(int t=0;t<facetRows;++t)
        {
            const auto known=facetControl->Mean(t);const double wr=facetWeights[t][0],ws=facetWeights[t][1];double raw=0,ref=0,shadow=0;
            for(int p=0;p<nAz;++p)
            {
                const size_t cell=static_cast<size_t>(p)*facetRows+t;
                raw+=handlerPO->M(p,t,0,0)/nAz;ref+=facetReflectionCells[cell]/nAz;shadow+=facetShadowCells[cell]/nAz;
                handlerPO->M(p,t,0,0)+=wr*(known.reflection-facetReflectionCells[cell])
                    +(shadowOff ? 0:ws*(known.shadow-facetShadowCells[cell]));
                if(computeNoShadow)handlerPO->M_noshadow(p,t,0,0)+=wr*(known.reflection-facetReflectionCells[cell]);
            }
            const double sampled=wr*ref+(shadowOff ? 0:ws*shadow),mean=wr*known.reflection+(shadowOff ? 0:ws*known.shadow);
            facetRawMeans[t]=raw;facetHybridMeans[t]=raw+mean-sampled;
            file << RadToDeg(facetTheta[t]) << '\t' << raw << '\t' << known.reflection << '\t'
                 << (shadowOff ? 0:known.shadow) << '\t' << ref << '\t' << (shadowOff ? 0:shadow)
                 << '\t' << raw-sampled << '\t' << facetHybridMeans[t] << '\t'
                 << facetControl->RefinementError() << '\t' << facetSetupSeconds << '\t' << wr << '\t' << ws << '\t' << facetControl->RowRefinementError(t) << '\n';
        }
        file.flush();if(!file)throw std::runtime_error("cannot write analytic facet summary.\n  Fix: check output permissions and disk space.");
        if(m_analyticFacetSamples)
        {
            std::ofstream samples((m_resultDirName+"_analytic_facet_samples.tsv").c_str());
            samples << std::setprecision(17) << "index\ttheta_deg\tbeta_deg\tgamma_deg\talpha_deg\tquaternion\tqx\tqy\tqz\tqw\tweight\traw_M11\treflection_control\tshadow_control\tresidual_M11";
            if(computeNoShadow)samples << "\traw_noshadow_M11";
            samples << '\n';
            for(int i=0;i<nOrient;++i)for(int t=0;t<facetRows;++t)
            {
                const auto &o=orientations[i];const size_t j=static_cast<size_t>(i)*facetRows+t;
                const auto c=facetSampleControls[j];const double shadow=shadowOff ? 0:c.shadow;
                samples << i << '\t' << RadToDeg(facetTheta[t]) << '\t' << RadToDeg(o.beta) << '\t'
                    << RadToDeg(o.gamma) << '\t' << RadToDeg(o.alpha) << '\t' << o.useQuaternion << '\t'
                    << o.qx << '\t' << o.qy << '\t' << o.qz << '\t' << o.qw << '\t' << o.weight << '\t'
                    << facetRawSamples[j] << '\t' << c.reflection << '\t' << shadow << '\t'
                    << facetRawSamples[j]-facetWeights[t][0]*c.reflection-facetWeights[t][1]*shadow;
                if(computeNoShadow)samples << '\t' << facetRawNS[j];
                samples << '\n';
            }
            samples.flush();if(!samples)throw std::runtime_error("cannot write analytic facet samples.\n  Fix: check disk space.");
        }
        std::cout << "Analytic facet corrections written for all theta rows: " << path << std::endl;
    }

    if(m_analyticAzimuthGaussian)
    {
        std::ofstream file((m_resultDirName+"_analytic_azimuth.tsv").c_str());
        file << std::setprecision(17) << "theta_deg\tfacet_hybrid_M11\tsampled_point\tconditional_mean\thybrid_M11\tcontrol_seconds\n";
        for(int t=0;t<facetRows;++t)
        {
            double raw=0,point=0,mean=0;
            for(int p=0;p<nAz;++p)
            {
                const size_t cell=static_cast<size_t>(p)*facetRows+t;
                raw+=handlerPO->M(p,t,0,0)/nAz;point+=gaussianPointCells[cell]/nAz;mean+=gaussianMeanCells[cell]/nAz;
                handlerPO->M(p,t,0,0)+=gaussianMeanCells[cell]-gaussianPointCells[cell];
                if(computeNoShadow)handlerPO->M_noshadow(p,t,0,0)+=gaussianMeanCells[cell]-gaussianPointCells[cell];
            }
            file << RadToDeg(facetTheta[t]) << '\t' << raw << '\t' << point << '\t' << mean << '\t' << raw+mean-point << '\t' << gaussianSeconds << '\n';
        }
        file.flush();if(!file)throw std::runtime_error("cannot write analytic Gaussian azimuth summary");
        if(m_analyticFacetSamples)
        {
            std::ofstream samples((m_resultDirName+"_analytic_azimuth_samples.tsv").c_str());
            samples << std::setprecision(17) << "orientation\tweight\ttheta_deg\tpoint\tconditional_mean\n";
            for(int i=0;i<nOrient;++i)for(int t=0;t<facetRows;++t)
            {
                const auto &v=gaussianSamples[static_cast<size_t>(i)*facetRows+t];
                samples << i << '\t' << orientations[i].weight << '\t' << RadToDeg(facetTheta[t]) << '\t' << v.point << '\t' << v.mean << '\n';
            }
            samples.flush();if(!samples)throw std::runtime_error("cannot write analytic Gaussian azimuth samples");
        }
    }

    if (analyticControl)
    {
        double sampledControl=0, raw=0, sampleResidual=0;
        for (int i=0; i<nOrient; ++i)
        {
            sampledControl+=orientations[i].weight*controlValues[i];
            raw+=orientations[i].weight*rawBackscatter[i];
            sampleResidual+=orientations[i].weight*(rawBackscatter[i]-controlValues[i]);
        }
        const double correction=analyticControl->Mean()-sampledControl;
        // A zero-radius backscatter cone can contain repeated 180-degree rows.
        // Correct every pole row, using the same orientation-independent mean.
        for (int t=0; t<=nZen; ++t)
            if (PoleMueller::IsBackward(handlerPO->m_sphere.GetZenith(t)))
                for (int p=0; p<nAz; ++p)
                {
                    handlerPO->M(p,t,0,0)+=correction;
                    if (computeNoShadow) handlerPO->M_noshadow(p,t,0,0)+=correction;
                }
        const std::string summaryPath=m_resultDirName+"_analytic_backscatter.tsv";
        std::ofstream summary(summaryPath.c_str());
        summary << std::setprecision(17)
            << "theta_deg\traw_M11\tanalytic_control_mean\tsampled_control_mean\tresidual_mean\thybrid_M11\tmoment_refinement\tsetup_profile_seconds\tstrips\torientations\treturn_order\n"
            << "180\t" << raw << '\t' << analyticControl->Mean() << '\t'
            << sampledControl << '\t' << sampleResidual << '\t' << raw+correction << '\t'
            << analyticControl->RefinementError() << '\t' << analyticSetupSeconds << '\t'
            << analyticControl->StripCount() << '\t' << nOrient << '\t' << m_analyticReturnOrder << '\n';
        summary.flush();
        const std::string samplesPath=m_resultDirName+"_analytic_backscatter_samples.tsv";
        std::ofstream samples(samplesPath.c_str());
        samples << std::setprecision(17) << "index\tbeta_deg\tgamma_deg\tweight\traw_M11\tcontrol_M11\tresidual_M11";
        if (computeNoShadow) samples << "\traw_noshadow_M11";
        samples << '\n';
        for (int i=0; i<nOrient; ++i)
        {
            samples << i << '\t' << RadToDeg(orientations[i].beta) << '\t'
                << RadToDeg(orientations[i].gamma) << '\t' << orientations[i].weight << '\t'
                << rawBackscatter[i] << '\t' << controlValues[i] << '\t'
                << rawBackscatter[i]-controlValues[i];
            if (computeNoShadow) samples << '\t' << rawNoShadow[i];
            samples << '\n';
        }
        samples.flush();
        if (!summary || !samples)
            throw std::runtime_error("cannot write analytic backscatter diagnostics.\n  Fix: check output permissions and free disk space.");
        std::cout << "Hybrid M11(180)=" << std::setprecision(12) << raw+correction
                  << " = known physical mean + full coherent residual; raw=" << raw
                  << "; diagnostics: " << summaryPath << std::endl;
    }

    if(facetControl && analyticControl)
    {
        std::ofstream combined((m_resultDirName+"_analytic_combined.tsv").c_str());
        combined << std::setprecision(17) << "theta_deg\traw_M11\tfacet_hybrid_M11\tcombined_hybrid_M11\n";
        for(int t=0;t<facetRows;++t)
        {
            double mean=0;for(int p=0;p<nAz;++p)mean+=handlerPO->M(p,t,0,0)/nAz;
            combined << RadToDeg(facetTheta[t]) << '\t' << facetRawMeans[t] << '\t' << facetHybridMeans[t] << '\t' << mean << '\n';
        }
        combined.flush();if(!combined)throw std::runtime_error("cannot write combined analytic diagnostics.\n  Fix: check disk space.");
    }
    EraseConsoleLine(60);
    if (m_mpiRank == 0) {
        std::cout << "Phase 1 (tracing): " << std::fixed
                  << std::setprecision(2) << phase1_total << " s" << std::endl;
        std::cout << "Phase 2 (diffraction, "
                  << (handlerPO->IsGpuEnabled() ? "CUDA" : "OpenMP")
                  << "): " << phase2_total << " s" << std::endl;
        std::cout << "Total: " << phase1_total + phase2_total << " s" << std::endl;
        if (m_pairedDepth && handlerPO->IsGpuEnabled())
            std::cout << "Paired depth CUDA diffraction: shared pass orientations="
                      << pairedSharedOrientations << " separate lower pass orientations="
                      << pairedSeparateOrientations << std::endl;
        if (profileOrientation)
        {
            const double accounted = rotationCpuSeconds + traceCpuSeconds
                + prepareCpuSeconds;
            const double rotationPercent = accounted > 0.0
                ? 100.0 * rotationCpuSeconds / accounted : 0.0;
            std::ostringstream profile;
            profile << std::fixed << std::setprecision(6)
                    << "Orientation hot path (summed CPU time): rotation="
                    << rotationCpuSeconds << " s (" << rotationPercent
                    << "%), tracing=" << traceCpuSeconds
                    << " s, beam preparation=" << prepareCpuSeconds << " s";
            std::cout << profile.str() << std::endl;
        }

        if(m_profilePhases)
        {
            std::ofstream profile((m_resultDirName+"_phase_timings.tsv").c_str());
            profile << std::setprecision(17) << "phase\tseconds\tclock\n"
                << "trace_prepare\t" << phase1_total << "\tstage_wall_sum\n"
                << "diffraction_and_controls\t" << phase2_total << "\tstage_wall_sum\n"
                << "gpu_diffraction_including_packing\t" << diffractionSeconds << "\tstage_wall_sum\n"
                << "gpu_diffraction_profile_version\t2\tversion\n"
                << "gpu_paired_lower_diffraction_including_packing\t" << pairedLowerDiffractionSeconds << "\twall_subset_of_gpu_diffraction\n"
                << "gpu_paired_shared_orientations\t" << pairedSharedOrientations << "\tcount\n"
                << "gpu_paired_separate_orientations\t" << pairedSeparateOrientations << "\tcount\n"
                << "gpu_resident_trace_kernel\t" << residentTraceKernelSeconds << "\tdevice_elapsed_subset_of_trace_prepare\n"
                << "analytic_controls\t" << controlSeconds << "\tstage_wall_sum\n"
                << "analytic_pack_overlap\t" << analyticPackOverlapSeconds << "\tshared_wall_subset_of_analytic_and_gpu_diffraction\n"
                << "analytic_pack_overlap_chunks\t" << analyticPackOverlapChunks << "\tcount\n"
                << "processing\t" << processingWall << "\twall\n"
                << "pipeline_wait_for_prepared\t" << preparedWaitSeconds << "\tconsumer_wall_subset_of_processing\n"
                << "pipeline_producer_wait\t" << producerWaitSeconds << "\tproducer_wall_subset_of_processing\n"
                << "parallel_trace_setup\t" << parallelSetupSeconds << "\twall_subset_of_processing\n"
                << "prepared_memory_accounting\t" << memoryAccountingSeconds << "\tconsumer_wall_subset_of_processing\n"
                << "prepared_release_consumer\t" << consumerReleaseSeconds << "\tconsumer_wall_subset_of_processing\n"
                << "prepared_release_producer\t" << producerReleaseSeconds << "\tproducer_wall_subset_of_processing\n"
                << "prepared_retire_wait\t" << retireWaitSeconds << "\tconsumer_wall_subset_of_processing\n"
                << "orientation_progress_report\t" << progressReportSeconds << "\tconsumer_wall_subset_of_processing\n"
                << "pipeline_chunks\t" << chunkNumber << "\tcount\n"
                << "overlap_saved\t" << std::max(0.,phase1_total+phase2_total-processingWall) << "\twall_estimate\n"
                << "rotation\t" << rotationCpuSeconds << "\tsummed_cpu_wall\n"
                << "trace\t" << traceCpuSeconds << "\tsummed_cpu_wall\n"
                << "beam_preparation\t" << prepareCpuSeconds << "\tsummed_cpu_wall\n";
            profile.flush();if(!profile)throw std::runtime_error("cannot write phase timings");
        }
        // Development profiling only (see MBSDEV_COMMAND_LOG in FullAutoWorkers.inc).
        if(const char* devLog=getenv("MBSDEV_COMMAND_LOG")){
            const auto& reuse=PreparedReuse::Cache();
            std::ofstream dev(devLog,std::ios::app);dev<<std::setprecision(6)
                <<"#WORKER "<<m_resultDirName<<" orientations="<<nOrient<<" trace_prepare_s="<<phase1_total
                <<" diffraction_s="<<phase2_total<<" rotation_cpu_s="<<rotationCpuSeconds<<" trace_cpu_s="<<traceCpuSeconds
                <<" prepare_cpu_s="<<prepareCpuSeconds<<" reuse_key="<<(m_preparedReuseKey.empty()?0:1)
                <<" reuse_hits="<<reuse.hits<<" reuse_misses="<<reuse.misses<<" reuse_entries="<<reuse.entries.size()<<" reuse_MiB="<<reuse.bytes/1048576.
                <<" reuse_limit_MiB="<<reuse.limit/1048576.<<"\n";
        }

        DevTimeline::Mark("t_write_begin");
        m_handler->WriteTotalMatricesToFile(m_resultDirName);
        m_handler->WriteMatricesToFile(m_resultDirName, m_incomingEnergy);

        if (handlerPO->ComputeNoShadow())
        {
            std::swap(handlerPO->M, handlerPO->M_noshadow);
            std::string nsName = m_resultDirName + "_noshadow";
            handlerPO->WriteMatricesToFile(nsName, m_incomingEnergy);
            std::swap(handlerPO->M, handlerPO->M_noshadow);
        }

        if (phiSubruleCells)
        {
            // OUTPUT/BASE -> OUTPUT/phi_N/BASE.dat, _analytic_facets.tsv and
            // _integrals.tsv: the files a separate request at N would write.
            const size_t slash = m_resultDirName.rfind('/');
            const std::string folder = slash == std::string::npos ? std::string(".") : m_resultDirName.substr(0, slash);
            const std::string base = slash == std::string::npos ? m_resultDirName : m_resultDirName.substr(slash + 1);
            const int requestAz = handlerPO->m_sphere.nAzimuth;
            const double requestStep = handlerPO->m_sphere.azinuthStep;
            const bool textReports = handlerPO->m_writeTextReports;
            const auto restore = [&](){
                handlerPO->m_sphere.nAzimuth = requestAz;
                handlerPO->m_sphere.azinuthStep = requestStep;
                handlerPO->m_writeTextReports = textReports;
                handlerPO->m_quietIntegralLog = false;
            };
            for (int rule : m_phiSubrules)
            {
                const int stride = nAz / rule;
                const std::string directory = folder + "/phi_" + std::to_string(rule);
                if (mkdir(directory.c_str(), 0755) != 0 && errno != EEXIST)
                    throw std::runtime_error("cannot create phi subrule folder '" + directory + "': " + std::strerror(errno));
                std::string name = directory + "/" + base;
                Arr2D rows(rule + 1, nZen + 1, 4, 4);
                rows.ClearArr();
                for (int p = 0; p < rule; ++p)
                    for (int t = 0; t <= nZen; ++t)
                        rows.replace(p, t, (*phiSubruleCells)(static_cast<unsigned>(p * stride), t));
                if (facetControl)
                {
                    // Same expression as the request's own summary above:
                    // the division by the rule count stays inside each term.
                    std::ofstream file((name + "_analytic_facets.tsv").c_str());
                    file << std::setprecision(17)
                         << "theta_deg\traw_M11\treflection_mean\tshadow_mean\tsampled_reflection\tsampled_shadow\tresidual_mean\thybrid_M11\trefinement\tsetup_seconds\treflection_weight\tshadow_weight" << boundColumn;
                    for (int t = 0; t < facetRows; ++t)
                    {
                        const auto known = facetControl->Mean(t);
                        const double wr = facetWeights[t][0], ws = facetWeights[t][1];
                        double raw = 0, ref = 0, shadow = 0;
                        for (int p = 0; p < rule; ++p)
                        {
                            const size_t cell = static_cast<size_t>(p) * stride * facetRows + t;
                            raw += rows(p, t, 0, 0) / rule; ref += facetReflectionCells[cell] / rule; shadow += facetShadowCells[cell] / rule;
                            rows(p, t, 0, 0) += wr * (known.reflection - facetReflectionCells[cell])
                                + (shadowOff ? 0 : ws * (known.shadow - facetShadowCells[cell]));
                        }
                        const double sampled = wr * ref + (shadowOff ? 0 : ws * shadow), mean = wr * known.reflection + (shadowOff ? 0 : ws * known.shadow);
                        file << RadToDeg(facetTheta[t]) << '\t' << raw << '\t' << known.reflection << '\t'
                             << (shadowOff ? 0 : known.shadow) << '\t' << ref << '\t' << (shadowOff ? 0 : shadow)
                             << '\t' << raw - sampled << '\t' << raw + mean - sampled << '\t'
                             << facetControl->RefinementError() << '\t' << facetSetupSeconds << '\t' << wr << '\t' << ws << '\t' << facetControl->RowRefinementError(t) << '\n';
                    }
                    file.flush();
                    if (!file) throw std::runtime_error("cannot write phi subrule facet summary '" + name + "_analytic_facets.tsv'");
                }
                handlerPO->m_sphere.nAzimuth = rule;
                handlerPO->m_sphere.azinuthStep = 2.0 * M_PI / rule;
                handlerPO->m_writeTextReports = false;
                handlerPO->m_quietIntegralLog = true;
                handlerPO->M.Swap(rows);  // pointer exchange: no copy, cannot throw
                try { handlerPO->WriteMatricesToFile(name, m_incomingEnergy); }
                catch (...) { handlerPO->M.Swap(rows); restore(); throw; }
                handlerPO->M.Swap(rows);
                restore();
            }
            m_phiSubrulesWritten = true;
            std::cout << "Phi subrules: " << m_phiSubrules.size() << " azimuth rules written from the same "
                      << nAz << "-point cells under " << folder << "/phi_N" << std::endl;
        }

        DevTimeline::Mark("t_stats_begin");
        OutputStatisticsPO(timer, nOrient, m_resultDirName);
    }
    DevTimeline::Mark("t_end");
}

double TracerPOTotal::TraceFromSobolVariablePhi(int nOrient, double betaSym,
                                                double gammaSym,
                                                const std::vector<int> &rowNphi,
                                                const std::vector<int> &rowNorient,
                                                int outputNphi,
                                                double fftEps,
                                                const std::vector<unsigned int> &owenSeeds,
                                                const std::vector<double> &rowBeamCutoff,
                                                const std::vector<std::pair<double, double>> *fixedOrientations,
                                                const std::vector<double> *fixedWeights,
                                                const char *fixedOrientationLabel)
{
    HandlerPO *handlerPO = dynamic_cast<HandlerPO*>(m_handler);
    if (!handlerPO)
    {
        std::cerr << "Error! Handler is not HandlerPO in TraceFromSobolVariablePhi" << std::endl;
        throw std::exception();
    }

    ScatteringRange outputSphere = handlerPO->m_sphere;
    outputSphere.nAzimuth = outputNphi;
    outputSphere.azinuthStep = M_2PI / outputNphi;
    outputSphere.ComputeSphereDirections(m_incidentLight);
    handlerPO->SetScatteringSphere(outputSphere);

    if ((fixedOrientations == nullptr) != (fixedWeights == nullptr))
        throw std::invalid_argument("fixed orientations and weights must be supplied together");
    if (fixedOrientations && (int)fixedOrientations->size() != nOrient)
        throw std::invalid_argument("fixed orientation count does not match nOrient");
    if (fixedWeights && fixedWeights->size() != fixedOrientations->size())
        throw std::invalid_argument("fixed orientation weights have the wrong size");
    const bool fixedGrid = fixedOrientations != nullptr;

    const int nZen = outputSphere.nZenith;
    std::map<AutoFullThetaWorkKey, std::vector<int>> rowsByWork;
    const bool canUseFftAverage =
        AutoFullLowPhiAverageEnabled(handlerPO, fftEps);
    const bool directFullPhiEnabled =
        AutoFullDirectFullPhiEnabled(handlerPO);
    const int minDirectPhi = canUseFftAverage
        ? AutoFullLowPhiDirectFloor(outputNphi, fftEps)
        : 2;
    const int minRowPhi = canUseFftAverage
        ? std::min(outputNphi, RoundUpToMultiple(minDirectPhi, 6))
        : 2;
    const bool thetaZonesEnabled = AutoFullThetaZonesEnabled();
    const bool rowOrientEnabled = AutoFullRowOrientEnabled();
    const double baseImportanceCutoff =
        handlerPO->m_beamCutoffImportanceRel > 0.0
            ? handlerPO->m_beamCutoffImportanceRel
            : 0.0;
    std::vector<int> rowPhiUsed(nZen + 1, outputNphi);
    std::vector<int> rowZone(nZen + 1, 1);
    std::vector<int> rowOrientLimit(nZen + 1, nOrient);
    std::vector<int> rowOrientSource(nZen + 1, 0);
    std::vector<double> rowExtraImportanceCutoff(nZen + 1, 0.0);
    std::vector<int> rowDirectFullPhi(nZen + 1, 0);
    auto lookupRowOrient = [&](int row, int fallbackZone, int *source) {
        if (fixedGrid)
        {
            if (source) *source = 3;
            return nOrient;
        }
        if (!rowOrientEnabled)
        {
            if (source) *source = 0;
            return AutoFullThetaZoneOrientLimit(nOrient, fallbackZone);
        }

        if (row < (int)rowNorient.size() && rowNorient[row] > 0)
        {
            if (source) *source = 1;
            return rowNorient[row];
        }

        int left = 0;
        for (int i = std::min(row - 1, (int)rowNorient.size() - 1);
             i >= 0; --i)
        {
            if (rowNorient[i] > 0)
            {
                left = rowNorient[i];
                break;
            }
        }
        int right = 0;
        for (int i = row + 1; i < (int)rowNorient.size(); ++i)
        {
            if (rowNorient[i] > 0)
            {
                right = rowNorient[i];
                break;
            }
        }
        int value = std::max(left, right);
        if (value > 0)
        {
            if (thetaZonesEnabled)
                value = std::max(value,
                    AutoFullThetaZoneOrientLimit(nOrient, fallbackZone));
            if (source) *source = 2;
            return value;
        }

        if (source) *source = 0;
        return AutoFullThetaZoneOrientLimit(nOrient, fallbackZone);
    };
    for (int t = 0; t <= nZen; ++t)
    {
        int nPhi = (t < (int)rowNphi.size() && rowNphi[t] > 0)
            ? rowNphi[t] : outputNphi;
        nPhi = std::max(2, std::min(nPhi, outputNphi));
        nPhi = RoundUpToMultiple(nPhi, 6);
        nPhi = std::max(2, std::min(nPhi, outputNphi));
        nPhi = std::max(nPhi, minRowPhi);

        const double thetaDeg = RadToDeg(outputSphere.GetZenith(t));
        const int physicalZone = AutoFullThetaZone(thetaDeg);
        const int fallbackZone = thetaZonesEnabled ? physicalZone : 2;
        int orientSource = 0;
        int orientLimit = lookupRowOrient(t, fallbackZone, &orientSource);
        orientLimit = std::max(1, std::min(orientLimit, nOrient));
        if (!fixedGrid && orientLimit >= 64)
        {
            orientLimit = RoundDownToMultiple(orientLimit, 16);
            orientLimit = std::max(64, std::min(orientLimit, nOrient));
        }

        double extraImportanceCutoff = 0.0;
        if (!fixedGrid && t < (int)rowBeamCutoff.size()
            && rowBeamCutoff[t] > baseImportanceCutoff * (1.0 + 1e-12))
        {
            extraImportanceCutoff = rowBeamCutoff[t];
        }
        else if (!fixedGrid && thetaZonesEnabled && baseImportanceCutoff > 0.0)
        {
            const double zoneCutoff =
                baseImportanceCutoff
                * AutoFullThetaZoneCutoffMultiplier(physicalZone);
            if (zoneCutoff > baseImportanceCutoff * (1.0 + 1e-12))
                extraImportanceCutoff = zoneCutoff;
        }

        rowPhiUsed[t] = nPhi;
        rowZone[t] = physicalZone;
        rowOrientLimit[t] = orientLimit;
        rowOrientSource[t] = orientSource;
        rowExtraImportanceCutoff[t] = extraImportanceCutoff;
        rowDirectFullPhi[t] =
            (directFullPhiEnabled && nPhi >= outputNphi) ? 1 : 0;
        const int workZone = extraImportanceCutoff > 0.0 ? physicalZone : -1;
        AutoFullThetaWorkKey key = {
            nPhi, orientLimit, workZone, extraImportanceCutoff,
            rowDirectFullPhi[t] != 0
        };
        rowsByWork[key].push_back(t);
    }
    rowsByWork.clear();
    if (nZen >= 1)
    {
        auto safeSharedCutoff = [](double a, double b)
        {
            if (a <= 0.0 || b <= 0.0)
                return 0.0;
            return std::min(a, b);
        };
        auto tiePoleToNeighbor = [&](int pole, int neighbor)
        {
            const int sharedPhi =
                std::max(rowPhiUsed[pole], rowPhiUsed[neighbor]);
            const int sharedOrient =
                std::max(rowOrientLimit[pole], rowOrientLimit[neighbor]);
            const double sharedCutoff = safeSharedCutoff(
                rowExtraImportanceCutoff[pole],
                rowExtraImportanceCutoff[neighbor]);
            rowPhiUsed[pole] = rowPhiUsed[neighbor] = sharedPhi;
            rowOrientLimit[pole] = rowOrientLimit[neighbor] = sharedOrient;
            rowExtraImportanceCutoff[pole] =
                rowExtraImportanceCutoff[neighbor] = sharedCutoff;
            const int sharedDirectFull =
                (directFullPhiEnabled && sharedPhi >= outputNphi) ? 1 : 0;
            rowDirectFullPhi[pole] = rowDirectFullPhi[neighbor] =
                sharedDirectFull;
        };
        tiePoleToNeighbor(0, 1);
        tiePoleToNeighbor(nZen, nZen - 1);
    }
    for (int t = 0; t <= nZen; ++t)
    {
        const int workZone =
            rowExtraImportanceCutoff[t] > 0.0 ? rowZone[t] : -1;
        AutoFullThetaWorkKey key = {
            rowPhiUsed[t], rowOrientLimit[t], workZone,
            rowExtraImportanceCutoff[t],
            rowDirectFullPhi[t] != 0
        };
        rowsByWork[key].push_back(t);
    }

    double work = 0.0;
    double directWork = 0.0;
    double orientWork = 0.0;
    int directFullPhiRows = 0;
    for (const auto &entry : rowsByWork)
    {
        const int nPhi = entry.first.nPhi;
        const int orientLimit = entry.first.nOrient;
        if (entry.first.directFullPhi)
            directFullPhiRows += (int)entry.second.size();
        work += (double)nPhi * (double)entry.second.size();
        int directPhi = AutoFullVariableCalcPhi(
            nPhi, fftEps, minDirectPhi, canUseFftAverage,
            entry.first.directFullPhi);
        directWork += (double)directPhi * (double)entry.second.size();
        orientWork += (double)directPhi * (double)entry.second.size()
                    * ((double)orientLimit / std::max(1, nOrient));
    }
    double fullWork = (double)outputNphi * (double)(nZen + 1);
    std::cout << "Autofull variable-phi final: " << rowsByWork.size()
              << " theta work groups, estimated phi-row work "
              << std::fixed << std::setprecision(1)
              << (100.0 * work / std::max(fullWork, 1.0)) << "% of rectangular"
              << std::endl;
    if (canUseFftAverage)
    {
        std::cout << "  FFT-average direct phi work "
                  << std::fixed << std::setprecision(1)
                  << (100.0 * directWork / std::max(fullWork, 1.0))
                  << "% of rectangular"
                  << ", direct N_phi floor=" << minDirectPhi
                  << " (MBS_AUTOFULL_FINAL_LOWPHI_AVG=0 disables)"
                  << std::endl;
        if (directFullPhiRows > 0)
        {
            std::cout << "  Direct full-phi fallback rows: "
                      << directFullPhiRows << "/" << (nZen + 1)
                      << " (MBS_AUTOFULL_DIRECT_FULL_NPHI=0 disables)"
                      << std::endl;
        }
    }
    if (thetaZonesEnabled || rowOrientEnabled)
    {
        std::cout << "  Theta-zone orientation/direct work "
                  << std::fixed << std::setprecision(1)
                  << (100.0 * orientWork / std::max(fullWork, 1.0))
                  << "% of full rectangular-orientation work"
                  << " (MBS_AUTOFULL_THETA_ZONES=0 disables zones,"
                  << " MBS_AUTOFULL_ROW_ORIENT=0 disables adaptive row N)"
                  << std::endl;
    }
    for (const auto &entry : rowsByWork)
    {
        const int nPhi = entry.first.nPhi;
        int directPhi = AutoFullVariableCalcPhi(
            nPhi, fftEps, minDirectPhi, canUseFftAverage,
            entry.first.directFullPhi);
        double extraCutoff = 0.0;
        if (!entry.second.empty())
            extraCutoff = rowExtraImportanceCutoff[entry.second.front()];
        std::cout << "  zone=" << AutoFullThetaZoneName(entry.first.zone)
                  << " N_orient=" << entry.first.nOrient
                  << " N_phi=" << nPhi << ": "
                  << entry.second.size() << " theta rows";
        if (entry.first.directFullPhi)
            std::cout << ", direct full N_phi";
        if (directPhi != nPhi)
            std::cout << ", averaged from direct N_phi=" << directPhi;
        if (extraCutoff > 0.0)
            std::cout << ", beam_importance_cutoff=" << std::scientific
                      << std::setprecision(1) << extraCutoff << std::fixed
                      << std::setprecision(1);
        std::cout << std::endl;
    }
    if (m_mpiRank == 0)
    {
        const std::string thetaWorkName =
            m_resultDirName + "_autofull_theta_work.dat";
        std::ofstream thetaWork(thetaWorkName.c_str(), std::ios::out);
        thetaWork << std::setprecision(17);
        thetaWork << "# theta_deg zone needed_Nphi needed_Norient"
                  << " orient_source extra_beam_importance_cutoff_rel"
                  << " direct_full_phi\n";
        for (int t = 0; t <= nZen; ++t)
        {
            const char *source = rowOrientSource[t] == 1 ? "adaptive"
                : (rowOrientSource[t] == 2 ? "neighbor"
                    : (rowOrientSource[t] == 3 ? "fixed" : "fallback"));
            thetaWork << RadToDeg(outputSphere.GetZenith(t)) << ' '
                      << AutoFullThetaZoneName(rowZone[t]) << ' '
                      << rowPhiUsed[t] << ' '
                      << rowOrientLimit[t] << ' '
                      << source << ' '
                      << rowExtraImportanceCutoff[t] << ' '
                      << rowDirectFullPhi[t] << '\n';
        }
        thetaWork.close();
        std::cout << "  Theta work map written: " << thetaWorkName
                  << std::endl;
    }

    std::vector<unsigned int> seeds = owenSeeds;
    if (seeds.empty())
        seeds.push_back(42u);
    if (fixedOrientations && seeds.size() != 1)
        throw std::invalid_argument("fixed orientation grid supports one deterministic pass");
    const int seedCount = (int)seeds.size();
    const long long totalOrientationWork = (long long)nOrient * seedCount;
    if (m_mpiRank == 0)
    {
        std::cout << (fixedOrientations
            ? (fixedOrientationLabel
                ? std::string(fixedOrientationLabel) + " variable-phi averaging: "
                : "Regular beta/gamma variable-phi averaging: ")
            : "Autofull final Owen averaging: ") << seedCount
                  << " seed" << (seedCount == 1 ? "" : "s")
                  << " x " << nOrient << " orientations";
        if (seedCount > 1)
        {
            std::cout << " (";
            for (size_t i = 0; i < seeds.size(); ++i)
            {
                if (i) std::cout << ',';
                std::cout << seeds[i];
            }
            std::cout << ")";
        }
        std::cout << std::endl;
    }

    int myStart = m_mpiRank * nOrient / m_mpiSize;
    int myEnd = (m_mpiRank + 1) * nOrient / m_mpiSize;
    int myCount = myEnd - myStart;

    CalcTimer timer;
    timer.Start();
    if (m_mpiRank == 0)
        OutputStartTime(timer);

    std::vector<matrix> rows;
    std::vector<matrix> rowsNoShadow;
    rows.reserve(nZen + 1);
    rowsNoShadow.reserve(nZen + 1);
    for (int t = 0; t <= nZen; ++t)
    {
        matrix m(4, 4);
        m.Fill(0.0);
        rows.push_back(m);
        rowsNoShadow.push_back(m);
    }
    std::vector<std::vector<matrix>> seedRows;
    if (seedCount > 1)
    {
        seedRows.resize(seedCount);
        for (int s = 0; s < seedCount; ++s)
        {
            seedRows[s].reserve(nZen + 1);
            for (int t = 0; t <= nZen; ++t)
            {
                matrix m(4, 4);
                m.Fill(0.0);
                seedRows[s].push_back(m);
            }
        }
    }

    m_incomingEnergy = 0.0;
    handlerPO->m_outputEnergy = 0.0;
    handlerPO->m_extinctionCrossSectionOt = 0.0;
    handlerPO->m_hasExtinctionOt = false;
    const bool computeNoShadow = handlerPO->ComputeNoShadow();
    const long long availMB = EffectiveMemAvailableMb();
    int maximumChunk = std::max(1, std::min(4096, myCount));
    if (m_sobolChunkSize > 0)
        maximumChunk = std::max(1, std::min(maximumChunk, m_sobolChunkSize));
    PreparedChunkController memoryChunks(maximumChunk);
    int nThreads = 1;
#ifdef _OPENMP
    #pragma omp parallel
    {
        #pragma omp single
        nThreads = omp_get_num_threads();
    }
#endif
    if (m_mpiRank == 0)
    {
        std::cerr << "Variable-phi memory: " << availMB << " MB available";
        if (HostMemoryBudgetOverrideKb() > 0)
            std::cerr << " (shared budget)";
        std::cerr << ", adaptive prepared-orientation chunks (pilot "
                  << memoryChunks.Next(myCount) << "), "
                  << nThreads << " threads" << std::endl;
    }

    double phase1 = 0.0;
    double phase2 = 0.0;
    long long count = 0;
    int chunkNumber = 0;
    std::vector<Beam> outBeams;
    m_scattering->PrepareForParallelTrace();

    double cosBetaSym = cos(betaSym);
    for (size_t seedIndex = 0; seedIndex < seeds.size(); ++seedIndex)
    {
        std::vector<std::pair<double,double>> orientations(nOrient);
        std::vector<double> orientationWeights(nOrient, 1.0 / nOrient);
        if (fixedOrientations)
        {
            orientations = *fixedOrientations;
            orientationWeights = *fixedWeights;
        }
        else
        {
            Sobol2D sobol(seeds[seedIndex]);
            std::vector<double> su, sv;
            sobol.generate(nOrient, su, sv);
            for (int i = 0; i < nOrient; ++i)
            {
                double beta = acos(1.0 - (1.0 - cosBetaSym) * su[i]);
                double gamma = gammaSym * sv[i];
                orientations[i] = {beta, gamma};
            }
        }

        if (m_mpiRank == 0 && seedCount > 1)
            std::cout << "  Owen seed " << seeds[seedIndex]
                      << " (" << (seedIndex + 1) << "/" << seedCount << ")"
                      << std::endl;

        for (int iStart = myStart; iStart < myEnd; )
        {
            const int thisChunk = memoryChunks.Next(myEnd - iStart);
            const int iEnd = iStart + thisChunk;

            auto tp1 = std::chrono::high_resolution_clock::now();
            std::vector<PreparedOrientation> chunkPrepared;
            try
            {
                chunkPrepared.resize(thisChunk);
            }
            catch (const std::bad_alloc &)
            {
                throw std::runtime_error(
                    "cannot allocate a variable-phi preparation chunk"
                    "\n  Fix: reduce --orientation-chunk, reduce the scattering "
                    "grid, or raise MBS_HOST_MEM_BUDGET_MB.");
            }
            std::vector<double> chunkEnergies(thisChunk, 0.0);
            std::vector<double> chunkOutputEnergies(thisChunk, 0.0);
            ParallelExceptionState parallelError;

            #pragma omp parallel
            {
                Particle localParticle = *m_particle;
                Scattering *localScatter = m_scattering->CloneFor(&localParticle, &m_incidentLight);
                HandlerPO localHandler(&localParticle, &m_incidentLight,
                                       handlerPO->nTheta, m_scattering->m_wave);
                localHandler.ConfigureForThreadLocalPrepare(*handlerPO, localScatter);
                std::vector<Beam> localBeams;

                #pragma omp for schedule(dynamic, 4)
                for (int i = 0; i < thisChunk; ++i)
                {
                    if (parallelError.Failed())
                        continue;
                    try
                    {
                    int idx = iStart + i;
                    const double weight = orientationWeights[idx]
                        / (double)seedCount;
                    localParticle.Rotate(orientations[idx].first, orientations[idx].second, 0);
                    if (!shadowOff)
                        localScatter->FormShadowBeam(localBeams);
                    bool ok = localScatter->ScatterLight(0, 0, localBeams);
                    if (ok)
                    {
                        double beforeOutput = localHandler.m_outputEnergy;
                        localHandler.PrepareBeams(localBeams, weight, chunkPrepared[i]);
                        chunkOutputEnergies[i] = localHandler.m_outputEnergy - beforeOutput;
                    }
                    else
                    {
                        chunkPrepared[i].sinZenith = weight;
                    }
                    chunkEnergies[i] = localScatter->GetIncedentEnergy() * weight;
                    localBeams.clear();
                    }
                    catch (...)
                    {
                        parallelError.Capture();
                    }
                }

                delete localScatter;
            }
            parallelError.Rethrow();

            for (int i = 0; i < thisChunk; ++i)
            {
                m_incomingEnergy += chunkEnergies[i];
                handlerPO->m_outputEnergy += chunkOutputEnergies[i];
                handlerPO->m_extinctionCrossSectionOt +=
                    chunkPrepared[i].extinctionOt;
                handlerPO->m_hasExtinctionOt = true;
                ++count;
            }
            phase1 += std::chrono::duration<double>(
                std::chrono::high_resolution_clock::now() - tp1).count();

            auto tp2 = std::chrono::high_resolution_clock::now();
            const unsigned long long gpuPackCacheToken=NextGpuPackCacheToken();
            int groupGpuCount = 1;
            if (handlerPO->IsGpuEnabled() && !handlerPO->IsFftEnabled())
            {
                const char *groupEnv = std::getenv("MBS_GPU_GROUPS");
                const bool groupMode = groupEnv && std::atoi(groupEnv) != 0;
                if (groupMode)
                {
                    groupGpuCount = VisibleGpuDeviceCount();
                    if (const char *multiEnv = std::getenv("MBS_GPU_MULTI"))
                    {
                        const int requested = std::atoi(multiEnv);
                        if (requested > 0)
                            groupGpuCount = std::min(groupGpuCount, requested);
                        else
                            groupGpuCount = 1;
                    }
                    if (const char *maxEnv = std::getenv("MBS_GPU_MULTI_MAX"))
                    {
                        const int maximum = std::atoi(maxEnv);
                        if (maximum > 0)
                            groupGpuCount = std::min(groupGpuCount, maximum);
                    }
                }
            }
            if (groupGpuCount > 1)
            {
                for (const auto &entry : rowsByWork)
                {
                    const std::vector<int> &ids = entry.second;
                    if (!ids.empty()
                        && rowExtraImportanceCutoff[ids.front()] > 0.0)
                    {
                        groupGpuCount = 1;
                        break;
                    }
                }
            }
            if (groupGpuCount > 1)
            {
                typedef decltype(rowsByWork.cbegin()) WorkIterator;
                std::vector<WorkIterator> activeGroups;
                for (WorkIterator it = rowsByWork.cbegin(); it != rowsByWork.cend(); ++it)
                {
                    const int limit = it->first.nOrient;
                    if (iStart < limit && std::min(thisChunk, limit - iStart) > 0)
                    {
                        const std::vector<int> &ids = it->second;
                        const double cutoff = ids.empty()
                            ? 0.0 : rowExtraImportanceCutoff[ids.front()];
                        if (cutoff <= 0.0)
                            activeGroups.push_back(it);
                    }
                }
                static bool printedGroupGpu = false;
                if (!printedGroupGpu && m_mpiRank == 0)
                {
                    std::cerr << "Variable-phi GPU group scheduler: "
                              << groupGpuCount
                              << " devices, shared prepared orientations, "
                              << activeGroups.size() << " active theta groups"
                              << std::endl;
                    printedGroupGpu = true;
                }
                ParallelExceptionState groupError;
                #pragma omp parallel for num_threads(groupGpuCount) schedule(dynamic, 1)
                for (int groupIndex = 0; groupIndex < (int)activeGroups.size(); ++groupIndex)
                {
                    if (groupError.Failed())
                        continue;
                    try
                    {
                        const auto &entry = *activeGroups[groupIndex];
                        const int groupOrientLimit = entry.first.nOrient;
                        const int activeCount =
                            std::min(thisChunk, groupOrientLimit - iStart);
                        const int calcNphi = AutoFullVariableCalcPhi(
                            entry.first.nPhi, fftEps, minDirectPhi,
                            canUseFftAverage, entry.first.directFullPhi);
                        const std::vector<int> &rowIds = entry.second;
                        const int rowCount = (int)rowIds.size();
                        ScatteringRange rowSphere = outputSphere;
                        rowSphere.nAzimuth = calcNphi;
                        rowSphere.azinuthStep = M_2PI / calcNphi;
                        rowSphere.isNonUniform = true;
                        rowSphere.thetaValues.clear();
                        rowSphere.thetaValues.reserve(rowCount);
                        for (int row : rowIds)
                            rowSphere.thetaValues.push_back(outputSphere.GetZenith(row));
                        rowSphere.nZenith = rowCount - 1;
                        rowSphere.zenithStart = rowSphere.thetaValues.front();
                        rowSphere.zenithEnd = rowSphere.thetaValues.back();
                        rowSphere.zenithStep = rowSphere.nZenith > 0
                            ? (rowSphere.zenithEnd - rowSphere.zenithStart)
                                / rowSphere.nZenith
                            : 0.0;
                        rowSphere.ComputeSphereDirections(m_incidentLight);

                        Arr2D localM(calcNphi + 1, rowCount, 4, 4);
                        localM.ClearArr();
                        Arr2D localMns(calcNphi + 1, rowCount, 4, 4);
                        localMns.ClearArr();
                        HandlerPO groupHandler(m_particle, &m_incidentLight,
                                               handlerPO->nTheta,
                                               m_scattering->m_wave);
                        groupHandler.ConfigureForThreadLocalPrepare(
                            *handlerPO, m_scattering);
                        groupHandler.isCoh = handlerPO->isCoh;
                        groupHandler.SetFullOnly(handlerPO->IsFullOnly());
                        groupHandler.SetScatteringSphere(rowSphere);
                        const int device = omp_get_thread_num() % groupGpuCount;
                        for (int gpuStart = 0; gpuStart < activeCount; )
                        {
                            const int gpuBatchSize =
                                groupHandler.SelectGpuOrientationBatchSize(
                                    chunkPrepared, gpuStart,
                                    activeCount - gpuStart);
                            const int gpuEnd = std::min(
                                gpuStart + gpuBatchSize, activeCount);
                            if (!groupHandler.HandleOrientationsToLocalGpuOnDevice(
                                    chunkPrepared, gpuStart,
                                    gpuEnd - gpuStart, device,
                                    localM, localMns, 1.0, 0.0,
                                    gpuPackCacheToken))
                                throw std::runtime_error(
                                    "variable-phi theta-group GPU diffraction failed");
                            gpuStart = gpuEnd;
                        }

                        if (m_mirrorGamma)
                        {
                            ApplyMirrorGammaMueller(
                                localM, calcNphi, rowCount - 1);
                            if (computeNoShadow)
                                ApplyMirrorGammaMueller(
                                    localMns, calcNphi, rowCount - 1);
                        }
                        const double weightScale = (double)nOrient
                            / (double)std::max(1, groupOrientLimit);
                        for (int localRow = 0; localRow < rowCount; ++localRow)
                        {
                            const int globalRow = rowIds[localRow];
                            matrix averaged = AzimuthAverageOutputMatrix(
                                localM, rowSphere, calcNphi, localRow);
                            if (std::fabs(weightScale - 1.0) > 1e-15)
                                averaged *= weightScale;
                            rows[globalRow] += averaged;
                            if (!seedRows.empty())
                                seedRows[seedIndex][globalRow] += averaged;
                            if (computeNoShadow)
                            {
                                matrix averagedNoShadow =
                                    AzimuthAverageOutputMatrix(
                                        localMns, rowSphere,
                                        calcNphi, localRow);
                                if (std::fabs(weightScale - 1.0) > 1e-15)
                                    averagedNoShadow *= weightScale;
                                rowsNoShadow[globalRow] += averagedNoShadow;
                            }
                        }
                    }
                    catch (...)
                    {
                        groupError.Capture();
                    }
                }
                groupError.Rethrow();
            }
            else
            for (const auto &entry : rowsByWork)
            {
            const int groupOrientLimit = entry.first.nOrient;
            if (iStart >= groupOrientLimit)
                continue;
            const int activeCount =
                std::min(thisChunk, groupOrientLimit - iStart);
            if (activeCount <= 0)
                continue;

            const int nPhi = entry.first.nPhi;
            const int calcNphi = AutoFullVariableCalcPhi(
                nPhi, fftEps, minDirectPhi, canUseFftAverage,
                entry.first.directFullPhi);
            const std::vector<int> &rowIds = entry.second;
            const int rowCount = (int)rowIds.size();
            ScatteringRange rowSphere = outputSphere;
            rowSphere.nAzimuth = calcNphi;
            rowSphere.azinuthStep = M_2PI / calcNphi;
            rowSphere.isNonUniform = true;
            rowSphere.thetaValues.clear();
            rowSphere.thetaValues.reserve(rowCount);
            for (int row : rowIds)
                rowSphere.thetaValues.push_back(outputSphere.GetZenith(row));
            rowSphere.nZenith = rowCount - 1;
            rowSphere.zenithStart = rowSphere.thetaValues.front();
            rowSphere.zenithEnd = rowSphere.thetaValues.back();
            rowSphere.zenithStep = rowSphere.nZenith > 0
                ? (rowSphere.zenithEnd - rowSphere.zenithStart) / rowSphere.nZenith
                : 0.0;
            rowSphere.ComputeSphereDirections(m_incidentLight);

            Arr2D localM(calcNphi + 1, rowCount, 4, 4);
            localM.ClearArr();
            Arr2D localMns(calcNphi + 1, rowCount, 4, 4);
            localMns.ClearArr();

            ScatteringRange savedSphere = handlerPO->m_sphere;
            handlerPO->SetScatteringSphere(rowSphere);
            const double weightScale =
                (double)nOrient / (double)std::max(1, groupOrientLimit);
            double extraCutoff = 0.0;
            if (!rowIds.empty())
                extraCutoff = rowExtraImportanceCutoff[rowIds.front()];
            std::vector<PreparedOrientation> filteredPrepared;
            const std::vector<PreparedOrientation> *preparedForGroup =
                &chunkPrepared;
            int preparedStart = 0;
            int preparedCount = activeCount;
            if (extraCutoff > 0.0)
            {
                filteredPrepared = BuildPreparedSliceForThetaZone(
                    chunkPrepared, 0, activeCount, 1.0, extraCutoff);
                preparedForGroup = &filteredPrepared;
                preparedStart = 0;
                preparedCount = (int)filteredPrepared.size();
            }
            if (handlerPO->IsGpuEnabled())
            {
                for (int gpuStart = preparedStart;
                     gpuStart < preparedStart + preparedCount; )
                {
                    int gpuBatchSize = handlerPO->SelectGpuOrientationBatchSize(
                        *preparedForGroup, gpuStart,
                        preparedStart + preparedCount - gpuStart);
                    int gpuEnd = std::min(gpuStart + gpuBatchSize,
                                          preparedStart + preparedCount);
                    const bool useFftForGroup =
                        handlerPO->IsFftEnabled()
                        && !canUseFftAverage
                        && !entry.first.directFullPhi;
                    bool ok = false;
                    if (useFftForGroup)
                    {
                        ok = handlerPO->HandleOrientationsToLocalGpuFftPhi(
                            *preparedForGroup, gpuStart, gpuEnd - gpuStart,
                            localM, localMns);
                    }
                    else if (extraCutoff <= 0.0)
                    {
                        ok = handlerPO->HandleOrientationsToLocalGpuCached(
                            *preparedForGroup, gpuStart, gpuEnd - gpuStart,
                            localM, localMns, 1.0, 0.0,
                            gpuPackCacheToken);
                    }
                    else
                    {
                        ok = handlerPO->HandleOrientationsToLocalGpu(
                            *preparedForGroup, gpuStart, gpuEnd - gpuStart,
                            localM, localMns);
                    }
                    if (!ok)
                    {
                        handlerPO->SetScatteringSphere(savedSphere);
                        throw std::runtime_error("variable-phi GPU diffraction failed");
                    }
                    gpuStart = gpuEnd;
                }
            }
            else
            {
                #pragma omp parallel
                {
                    Arr2D threadM(calcNphi + 1, rowCount, 4, 4);
                    threadM.ClearArr();
                    Arr2D threadMns(calcNphi + 1, rowCount, 4, 4);
                    threadMns.ClearArr();
                    std::vector<Arr2DC> localJ, localJns;
                    if (handlerPO->isCoh)
                    {
                        Arr2DC tmp(calcNphi + 1, rowCount, 2, 2);
                        tmp.ClearArr();
                        localJ.push_back(tmp);
                        Arr2DC tmpNs(calcNphi + 1, rowCount, 2, 2);
                        tmpNs.ClearArr();
                        localJns.push_back(tmpNs);
                    }

                    #pragma omp for schedule(dynamic, 1)
                    for (int i = 0; i < preparedCount; ++i)
                    {
                        const PreparedOrientation &prepared =
                            (*preparedForGroup)[preparedStart + i];
                        if (!prepared.beams.empty())
                            handlerPO->HandleBeamsToLocal(
                                prepared, threadM, localJ,
                                handlerPO->isCoh ? &localJns : nullptr);
                        if (handlerPO->isCoh && !localJ.empty())
                        {
                            double w = prepared.sinZenith;
                            HandlerPO::AddToMuellerLocal(localJ, w, threadM,
                                                         calcNphi, rowCount - 1);
                            HandlerPO::AddToMuellerLocal(localJns, w, threadMns,
                                                         calcNphi, rowCount - 1);
                            localJ[0].ClearArr();
                            localJns[0].ClearArr();
                        }
                    }

                    #pragma omp critical
                    {
                        for (int p = 0; p < calcNphi; ++p)
                            for (int t = 0; t < rowCount; ++t)
                            {
                                localM.insert(p, t, threadM(p, t));
                                if (computeNoShadow)
                                    localMns.insert(p, t, threadMns(p, t));
                            }
                    }
                }
            }
            handlerPO->SetScatteringSphere(savedSphere);

            if (m_mirrorGamma)
            {
                ApplyMirrorGammaMueller(localM, calcNphi, rowCount - 1);
                if (computeNoShadow)
                    ApplyMirrorGammaMueller(localMns, calcNphi, rowCount - 1);
            }

            for (int localRow = 0; localRow < rowCount; ++localRow)
            {
                int globalRow = rowIds[localRow];
                matrix averaged = AzimuthAverageOutputMatrix(localM, rowSphere,
                                                             calcNphi, localRow);
                if (std::fabs(weightScale - 1.0) > 1e-15)
                    averaged *= weightScale;
                rows[globalRow] += averaged;
                if (!seedRows.empty())
                    seedRows[seedIndex][globalRow] += averaged;
                if (computeNoShadow)
                {
                    matrix averagedNoShadow = AzimuthAverageOutputMatrix(
                        localMns, rowSphere, calcNphi, localRow);
                    if (std::fabs(weightScale - 1.0) > 1e-15)
                        averagedNoShadow *= weightScale;
                    rowsNoShadow[globalRow] += averagedNoShadow;
                }
            }
        }
        phase2 += std::chrono::duration<double>(
            std::chrono::high_resolution_clock::now() - tp2).count();

            memoryChunks.Update(chunkPrepared, "Variable-phi", m_mpiRank);

            if (m_mpiRank == 0)
            {
                int progressIndex =
                    (int)((long long)seedIndex * nOrient + iEnd - 1);
                OutputProgress((int)totalOrientationWork, count, progressIndex,
                               chunkNumber + 1, timer, -1);
            }
            iStart = iEnd;
            ++chunkNumber;
        }
    }

#ifdef USE_MPI
    {
        std::vector<double> send((nZen + 1) * 16, 0.0);
        std::vector<double> recv((nZen + 1) * 16, 0.0);
        for (int t = 0; t <= nZen; ++t)
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    send[(t * 16) + r * 4 + c] = rows[t][r][c];
        MPI_Reduce(send.data(), recv.data(), (int)send.size(),
                   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        if (m_mpiRank == 0)
            for (int t = 0; t <= nZen; ++t)
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        rows[t][r][c] = recv[(t * 16) + r * 4 + c];

        if (computeNoShadow)
        {
            std::fill(send.begin(), send.end(), 0.0);
            std::fill(recv.begin(), recv.end(), 0.0);
            for (int t = 0; t <= nZen; ++t)
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        send[(t * 16) + r * 4 + c] = rowsNoShadow[t][r][c];
            MPI_Reduce(send.data(), recv.data(), (int)send.size(),
                       MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
            if (m_mpiRank == 0)
                for (int t = 0; t <= nZen; ++t)
                    for (int r = 0; r < 4; ++r)
                        for (int c = 0; c < 4; ++c)
                            rowsNoShadow[t][r][c] = recv[(t * 16) + r * 4 + c];
        }

        if (!seedRows.empty())
        {
            const size_t rowBlock = (size_t)(nZen + 1) * 16;
            std::vector<double> sendSeeds(seedRows.size() * rowBlock, 0.0);
            std::vector<double> recvSeeds(seedRows.size() * rowBlock, 0.0);
            for (size_t s = 0; s < seedRows.size(); ++s)
                for (int t = 0; t <= nZen; ++t)
                    for (int r = 0; r < 4; ++r)
                        for (int c = 0; c < 4; ++c)
                        {
                            size_t idx = s * rowBlock + (size_t)t * 16
                                       + (size_t)r * 4 + c;
                            sendSeeds[idx] = seedRows[s][t][r][c];
                        }
            MPI_Reduce(sendSeeds.data(), recvSeeds.data(),
                       (int)sendSeeds.size(), MPI_DOUBLE, MPI_SUM, 0,
                       MPI_COMM_WORLD);
            if (m_mpiRank == 0)
                for (size_t s = 0; s < seedRows.size(); ++s)
                    for (int t = 0; t <= nZen; ++t)
                        for (int r = 0; r < 4; ++r)
                            for (int c = 0; c < 4; ++c)
                            {
                                size_t idx = s * rowBlock + (size_t)t * 16
                                           + (size_t)r * 4 + c;
                                seedRows[s][t][r][c] = recvSeeds[idx];
                            }
        }

        double totalEnergy = 0.0;
        MPI_Reduce(&m_incomingEnergy, &totalEnergy, 1, MPI_DOUBLE,
                   MPI_SUM, 0, MPI_COMM_WORLD);
        if (m_mpiRank == 0)
            m_incomingEnergy = totalEnergy;
        double totalOutput = 0.0;
        MPI_Reduce(&handlerPO->m_outputEnergy, &totalOutput, 1, MPI_DOUBLE,
                   MPI_SUM, 0, MPI_COMM_WORLD);
        if (m_mpiRank == 0)
            handlerPO->m_outputEnergy = totalOutput;
        double totalExtOt = 0.0;
        MPI_Reduce(&handlerPO->m_extinctionCrossSectionOt, &totalExtOt, 1,
                   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
        if (m_mpiRank == 0)
        {
            handlerPO->m_extinctionCrossSectionOt = totalExtOt;
            handlerPO->m_hasExtinctionOt = true;
        }
    }
#endif

    EraseConsoleLine(60);
    handlerPO->m_sphere = outputSphere;
    if (m_mpiRank == 0)
    {
        std::cout << "Variable-phi Phase 1 (tracing): " << std::fixed
                  << std::setprecision(2) << phase1 << " s" << std::endl;
        const char *diffractionMode = "OpenMP";
        if (handlerPO->IsGpuEnabled())
        {
            if (canUseFftAverage)
            {
                diffractionMode =
                    (directFullPhiRows == nZen + 1)
                        ? "CUDA direct full-phi"
                        : (directFullPhiRows > 0
                            ? "CUDA low-phi average + direct full-phi"
                            : "CUDA low-phi average");
            }
            else
            {
                diffractionMode = handlerPO->IsFftEnabled()
                    ? "CUDA FFT"
                    : "CUDA";
            }
        }
        std::cout << "Variable-phi Phase 2 (diffraction, "
                  << diffractionMode << "): " << phase2 << " s"
                  << std::endl;
        std::cout << "Variable-phi total: " << phase1 + phase2 << " s" << std::endl;

        const bool projectSymmetryInError =
            AutoFullSymmetryErrorProjectionEnabled(betaSym, gammaSym);
        if (AutoFullRobustOwenOutputEnabled() && seedRows.size() >= 3)
        {
            ReplaceRowsByRobustOwenMedian(rows, seedRows);
            std::cout << "Autofull robust Owen output: per-element median"
                      << " over " << seedRows.size()
                      << " final seeds"
                      << " (MBS_AUTOFULL_ROBUST_OWEN_OUTPUT=0 disables)"
                      << std::endl;
        }
        if (projectSymmetryInError && !seedRows.empty())
            ProjectSeedRowsRandomOrientationMuellerSymmetry(seedRows);

        if (AutoFullSymmetryOutputProjectionEnabled(betaSym, gammaSym))
        {
            ProjectRowsRandomOrientationMuellerSymmetry(rows);
            if (computeNoShadow)
                ProjectRowsRandomOrientationMuellerSymmetry(rowsNoShadow);
            std::cout << "Autofull output symmetry projection: zeroed"
                      << " M13/M14/M23/M24/M31/M32/M41/M42"
                      << " (MBS_AUTOFULL_SYMMETRY_OUTPUT_PROJECT=0 disables)"
                      << std::endl;
        }
        else if (projectSymmetryInError)
        {
            std::cout << "Legacy symmetry projection explicitly applied to convergence"
                      << " and Owen diagnostics only; output Mueller is not"
                      << " cosmetically zeroed"
                      << std::endl;
        }

        WriteAveragedRowsFile(m_resultDirName, outputSphere, rows,
                              m_incomingEnergy,
                              handlerPO->m_extinctionCrossSectionOt,
                              handlerPO->m_hasExtinctionOt,
                              handlerPO->HasAbsorptionAccounting(),
                              handlerPO->m_integralSummary, handlerPO->m_writeTextReports);
        double finalMeanError = 0.0;
        if (!seedRows.empty())
        {
            std::string spreadName =
                m_resultDirName + "_autofull_owen_spread_by_theta.dat";
            finalMeanError =
                WriteOwenSpreadByThetaFile(spreadName, outputSphere, seedRows);
        }
        if (computeNoShadow)
        {
            std::string nsName = m_resultDirName + "_noshadow";
            std::string dummySummary;
            WriteAveragedRowsFile(nsName, outputSphere, rowsNoShadow,
                                  m_incomingEnergy,
                                  handlerPO->m_extinctionCrossSectionOt,
                                  handlerPO->m_hasExtinctionOt,
                                  false, dummySummary, handlerPO->m_writeTextReports);
        }
        OutputStatisticsPO(timer, totalOrientationWork, m_resultDirName);
        return finalMeanError;
    }
    return 0.0;
}

double TracerPOTotal::TraceGridVariablePhi(const AngleRange &betaRange,
                                           const AngleRange &gammaRange,
                                           const std::vector<int> &rowNphi,
                                           int outputNphi)
{
    const int nGamma = gammaRange.number;
    const bool betaMidpoint = OldautoBetaMidpointEnabled() && !m_fastPoleGamma;
    const int nBeta = OldautoBetaCount(betaRange, betaMidpoint);
    const int betaNorm = (m_symmetry.beta < M_PI_2 + 64.0*DBL_EPSILON
                       && m_symmetry.beta > M_PI_2 - 64.0*DBL_EPSILON) ? 1 : 2;
    const double normGamma = gammaRange.number * betaNorm;
    const bool gammaStagger = OldautoGammaStaggerEnabled();

    std::vector<std::pair<double, double>> orientations;
    std::vector<double> weights;
    orientations.reserve((size_t)nBeta * nGamma);
    weights.reserve((size_t)nBeta * nGamma);
    for (int i = 0; i < nBeta; ++i)
    {
        const double beta = OldautoBetaAngle(betaRange, i, betaMidpoint);
        double dcos = 0.0;
        CalcCsBeta(betaNorm, beta, betaRange, gammaRange, normGamma, dcos);
        const bool pole = std::fabs(beta) <= 64.0*DBL_EPSILON
                       || std::fabs(beta - M_PI) <= 64.0*DBL_EPSILON;
        const bool fastPole = pole && m_fastPoleGamma;
        const int gammaCount = fastPole ? 1 : nGamma;
        const double weight = fastPole ? dcos * nGamma : dcos;
        double traceBeta = beta;
        if (pole && !fastPole && betaRange.step > 0.0)
            traceBeta += beta <= 64.0*DBL_EPSILON
                ? 0.5 * betaRange.step : -0.5 * betaRange.step;
        for (int j = 0; j < gammaCount; ++j)
        {
            const double gamma = OldautoGammaAngle(
                gammaRange, nGamma, j, i, gammaStagger && !fastPole);
            orientations.push_back(std::make_pair(traceBeta, gamma));
            weights.push_back(weight);
        }
    }

    m_handler->SetNormIndex(normGamma);
    const int nOrient = (int)orientations.size();
    std::vector<int> rowNorient(rowNphi.size(), nOrient);
    return TraceFromSobolVariablePhi(
        nOrient, betaRange.max, gammaRange.max, rowNphi, rowNorient,
        outputNphi, -1.0, std::vector<unsigned int>(1, 42u),
        std::vector<double>(), &orientations, &weights);
}

int TracerPOTotal::TraceAdaptivePhi(double eps, int nOrient,
                                    double betaSym, double gammaSym)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("adaptive phi requires the PO handler");
    if (!(eps > 0.0 && eps < 1.0))
        throw std::invalid_argument("adaptive phi tolerance must be in (0, 1)");
    m_convergenceTarget = eps;

    const int minPhi = std::max(6,
        ((m_adaptiveLimits.minPhiPoints + 5) / 6) * 6);
    const int maxPhi = std::max(minPhi,
        (m_adaptiveLimits.maxPhiPoints / 6) * 6);
    std::vector<int> candidates;
    for (int value = minPhi; value < maxPhi; )
    {
        candidates.push_back(value);
        long long grown = (long long)std::ceil(value * 1.5);
        long long rounded = ((grown + 5) / 6) * 6;
        int next = rounded > maxPhi ? maxPhi : (int)rounded;
        if (next <= value)
            next = value + 6;
        value = next;
    }
    if (candidates.empty() || candidates.back() != maxPhi)
        candidates.push_back(maxPhi);

    std::vector<WeightedOrientation> orientations = BuildSobolOrientations(
        std::max(16, nOrient), betaSym, gammaSym, 42u);
    std::vector<PreparedOrientation> prepared;
    double incomingEnergy = 0.0;
    double outputEnergy = 0.0;
    PrepareOrientationProbe(orientations, prepared,
                            incomingEnergy, outputEnergy);

    const ScatteringRange baseSphere = handler->m_sphere;
    PreparedProbeResult previous;
    int previousPhi = 0;
    int selectedPhi = 0;
    int passStreak = 0;
    const int stablePasses = std::max(1, m_adaptiveLimits.stablePasses);

    std::cout << "Adaptive phi: target=" << eps * 100.0
              << "%, pilot orientations=" << orientations.size()
              << ", range=" << minPhi << ".." << maxPhi << std::endl;
    std::cout << "  N_phi represents the full laboratory-alpha average; "
              << "particle axial symmetry is already applied to gamma="
              << RadToDeg(gammaSym) << " deg and does not generally shorten alpha"
              << std::endl;
    for (int phi : candidates)
    {
        ScatteringRange sphere = baseSphere;
        sphere.nAzimuth = phi;
        sphere.azinuthStep = M_2PI / phi;
        PreparedProbeResult current = EvaluatePreparedProbe(
            handler, prepared, sphere, m_incidentLight, m_mirrorGamma);

        double error = 1.0;
        double worstTheta = 0.0;
        int worstElement = 0;
        if (!previous.rows.empty())
            error = ProbeRowsRelativeError(
                current.rows, previous.rows, sphere,
                current.scatteringIntegral, previous.scatteringIntegral,
                &worstTheta, &worstElement);

        const bool pass = !previous.rows.empty() && error <= eps;
        passStreak = pass ? passStreak + 1 : 0;
        const std::string status = previous.rows.empty()
            ? "baseline" : (pass ? "pass" : "refine");
        RecordConvergenceStep("phi", 0, phi, (int)orientations.size(),
                              error, worstTheta, worstElement, status);
        std::cout << "  N_phi=" << phi << " delta=" << std::fixed
                  << std::setprecision(4) << error * 100.0 << "%"
                  << " worst_theta=" << std::setprecision(3)
                  << worstTheta << " deg, element=" << worstElement
                  << (current.usedGpu ? " GPU" : " CPU")
                  << (pass ? " pass" : "") << std::endl;

        if (passStreak >= stablePasses)
        {
            selectedPhi = previousPhi;
            break;
        }
        previous = current;
        previousPhi = phi;
    }

    if (selectedPhi <= 0)
    {
        RecordConvergenceStep("phi", 0, maxPhi,
                              (int)orientations.size(), 1.0, 0.0, -1,
                              "limit");
        std::ostringstream message;
        message << "N_phi did not converge to " << eps
                << " before --max-phi-points " << maxPhi
                << "; increase the limit or loosen the tolerance";
        throw std::runtime_error(message.str());
    }

    ScatteringRange selectedSphere = baseSphere;
    selectedSphere.nAzimuth = selectedPhi;
    selectedSphere.azinuthStep = M_2PI / selectedPhi;
    selectedSphere.ComputeSphereDirections(m_incidentLight);
    handler->SetScatteringSphere(selectedSphere);
    if (handler->IsFftEnabled()
        && handler->FftPhiFactor() == 0
        && !HandlerPO::HasNumericFftPhiFactorOverride())
        handler->AutoSelectFftPhiFactor(eps);
    std::cout << "Adaptive phi selected N_phi=" << selectedPhi << std::endl;
    RecordConvergenceStep("phi", 0, selectedPhi,
                          (int)orientations.size(), 0.0, 0.0, -1,
                          "selected");
    return selectedPhi;
}

int TracerPOTotal::TraceAdaptiveReflections(double eps, int nOrient,
                                            double betaSym,
                                            double gammaSym,
                                            int startReflection)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("adaptive reflections require the PO handler");
    if (!(eps > 0.0 && eps < 1.0))
        throw std::invalid_argument(
            "adaptive reflection tolerance must be in (0, 1)");
    m_convergenceTarget = eps;

    const int maxReflection = std::max(1,
        m_adaptiveLimits.maxReflections);
    const int requestedStart = startReflection > 0
        ? startReflection : m_adaptiveLimits.minReflections;
    const int first = std::max(
        m_adaptiveLimits.minReflections,
        std::max(1, std::min(requestedStart, maxReflection)));
    const int stablePasses = std::max(1, m_adaptiveLimits.stablePasses);
    const std::vector<WeightedOrientation> orientations =
        BuildSobolOrientations(std::max(16, nOrient), betaSym, gammaSym, 42u);

    PreparedProbeResult previous;
    double previousOutput = 0.0;
    int previousN = 0;
    int selectedN = 0;
    int passStreak = 0;
    std::cout << "Adaptive reflections: target=" << eps * 100.0
              << "%, pilot orientations=" << orientations.size()
              << ", range=" << first << ".." << maxReflection << std::endl;

    for (int n = first; n <= maxReflection; ++n)
    {
        m_scattering->SetMaxReflections(n);
        std::vector<PreparedOrientation> prepared;
        double incomingEnergy = 0.0;
        double outputEnergy = 0.0;
        PrepareOrientationProbe(orientations, prepared,
                                incomingEnergy, outputEnergy);
        PreparedProbeResult current = EvaluatePreparedProbe(
            handler, prepared, handler->m_sphere,
            m_incidentLight, m_mirrorGamma);

        double error = 1.0;
        double worstTheta = 0.0;
        int worstElement = 0;
        if (!previous.rows.empty())
        {
            error = ProbeRowsRelativeError(
                current.rows, previous.rows, handler->m_sphere,
                current.scatteringIntegral, previous.scatteringIntegral,
                &worstTheta, &worstElement);
            const double energyDen = std::max(
                std::max(std::fabs(outputEnergy),
                         std::fabs(previousOutput)), 1e-30);
            const double energyError = std::fabs(
                outputEnergy - previousOutput) / energyDen;
            if (std::isfinite(energyError) && energyError > error)
            {
                error = energyError;
                worstElement = 17; // Outgoing-energy criterion.
            }
        }

        const bool pass = !previous.rows.empty() && error <= eps;
        passStreak = pass ? passStreak + 1 : 0;
        const std::string status = previous.rows.empty()
            ? "baseline" : (pass ? "pass" : "refine");
        RecordConvergenceStep("reflections", 0, n,
                              (int)orientations.size(), error,
                              worstTheta, worstElement, status);
        std::cout << "  n=" << n << " delta=" << std::fixed
                  << std::setprecision(4) << error * 100.0 << "%"
                  << " worst_theta=" << std::setprecision(3)
                  << worstTheta << " deg, element=" << worstElement
                  << (current.usedGpu ? " GPU" : " CPU")
                  << (pass ? " pass" : "") << std::endl;

        if (passStreak >= stablePasses)
        {
            selectedN = previousN;
            break;
        }
        previous = current;
        previousOutput = outputEnergy;
        previousN = n;
    }

    if (selectedN <= 0)
    {
        m_scattering->SetMaxReflections(maxReflection);
        RecordConvergenceStep("reflections", 0, maxReflection,
                              (int)orientations.size(), 1.0, 0.0, -1,
                              "limit");
        std::ostringstream message;
        message << "reflection depth did not converge to " << eps
                << " before --max-reflections " << maxReflection
                << "; increase the limit or loosen the tolerance";
        throw std::runtime_error(message.str());
    }

    m_scattering->SetMaxReflections(selectedN);
    RecordConvergenceStep("reflections", 0, selectedN,
                          (int)orientations.size(), 0.0, 0.0, -1,
                          "selected");
    std::cout << "Adaptive reflections selected n=" << selectedN
              << std::endl;
    return selectedN;
}

void TracerPOTotal::TraceAdaptiveTheta(int nOrient, double betaSym,
                                       double gammaSym, double eps,
                                       int maxDepth, bool gridOnly)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("adaptive theta requires the PO handler");
    if (!(eps > 0.0 && eps < 1.0))
        throw std::invalid_argument(
            "adaptive theta tolerance must be in (0, 1)");
    m_convergenceTarget = eps;

    const int minPoints = std::max(17, m_adaptiveLimits.minThetaPoints);
    const int maxPoints = std::max(minPoints, m_adaptiveLimits.maxThetaPoints);
    const double diameter = std::max(
        m_particle->MaximalDimention(), 1e-12);
    const double physicsStep = std::max(
        m_scattering->m_wave / (12.0 * diameter),
        M_PI / (2.0 * maxPoints));
    const int baseIntervals = std::min(minPoints - 1, maxPoints - 1);

    std::vector<WeightedOrientation> orientations = BuildSobolOrientations(
        std::max(16, nOrient), betaSym, gammaSym, 42u);
    std::vector<PreparedOrientation> prepared;
    double incomingEnergy = 0.0;
    double outputEnergy = 0.0;
    PrepareOrientationProbe(orientations, prepared,
                            incomingEnergy, outputEnergy);

    const ScatteringRange savedSphere = handler->m_sphere;
    std::map<double, MuellerRowAverage> values;
    std::vector<double> seed;
    seed.reserve(baseIntervals + 32);
    for (int i = 0; i <= baseIntervals; ++i)
        seed.push_back(M_PI * i / baseIntervals);

    // Generic pole refinement follows the diffraction scale only. No
    // particle-specific halo or rainbow angles are embedded in this seed.
    for (double angle = physicsStep;
         angle < M_PI / baseIntervals; angle *= 2.0)
    {
        seed.push_back(angle);
        seed.push_back(M_PI - angle);
    }
    std::sort(seed.begin(), seed.end());
    seed.erase(std::unique(seed.begin(), seed.end(),
        [](double a, double b) { return std::fabs(a - b) < 1e-13; }),
        seed.end());
    if ((int)seed.size() > maxPoints)
        throw std::runtime_error(
            "--max-theta-points is too small for the initial adaptive grid");

    auto evaluate = [&](const std::vector<double> &theta)
    {
        ScatteringRange sphere = savedSphere;
        sphere.isNonUniform = true;
        sphere.thetaValues = theta;
        sphere.nZenith = (int)theta.size() - 1;
        sphere.zenithStart = theta.front();
        sphere.zenithEnd = theta.back();
        sphere.zenithStep = sphere.nZenith > 0
            ? (sphere.zenithEnd - sphere.zenithStart) / sphere.nZenith
            : 0.0;
        return EvaluatePreparedProbe(handler, prepared, sphere,
                                     m_incidentLight, m_mirrorGamma);
    };

    PreparedProbeResult initial = evaluate(seed);
    for (size_t i = 0; i < seed.size(); ++i)
        values[seed[i]] = initial.rows[i];

    const double baseStep = M_PI / baseIntervals;
    int requiredDepth = 1;
    if (physicsStep < baseStep)
        requiredDepth += (int)std::ceil(
            std::log(baseStep / physicsStep) / std::log(2.0));
    const int depthLimit = std::max(maxDepth,
        std::min(20, requiredDepth + 2));
    bool converged = false;
    double finalMaxError = 1.0;

    std::cout << "Adaptive theta: target=" << eps * 100.0
              << "%, pilot orientations=" << orientations.size()
              << ", initial points=" << values.size()
              << ", configured range=" << minPoints << ".." << maxPoints
              << ", minimum step=" << RadToDeg(physicsStep)
              << " deg" << std::endl;

    for (int depth = 0; depth < depthLimit; ++depth)
    {
        struct IntervalProbe
        {
            double left;
            double right;
            double first;
            double second;
            MuellerRowAverage leftValue;
            MuellerRowAverage rightValue;
        };
        std::vector<IntervalProbe> intervals;
        std::vector<double> theta;
        for (auto right = std::next(values.begin());
             right != values.end(); ++right)
        {
            auto left = std::prev(right);
            const double width = right->first - left->first;
            if (width <= physicsStep)
                continue;
            IntervalProbe probe;
            probe.left = left->first;
            probe.right = right->first;
            probe.first = probe.left + width / 3.0;
            probe.second = probe.left + 2.0 * width / 3.0;
            probe.leftValue = left->second;
            probe.rightValue = right->second;
            intervals.push_back(probe);
            theta.push_back(probe.first);
            theta.push_back(probe.second);
        }

        if (intervals.empty())
        {
            converged = true;
            finalMaxError = 0.0;
            break;
        }

        PreparedProbeResult actual = evaluate(theta);
        std::vector<std::pair<double, MuellerRowAverage>> additions;
        finalMaxError = 0.0;
        double worstTheta = 0.0;
        int worstElement = 0;
        for (size_t i = 0; i < intervals.size(); ++i)
        {
            double intervalError = 0.0;
            const double fractions[2] = { 1.0 / 3.0, 2.0 / 3.0 };
            const double angles[2] = {
                intervals[i].first, intervals[i].second
            };
            for (int sample = 0; sample < 2; ++sample)
            {
                MuellerRowAverage interpolated;
                for (int k = 0; k < 16; ++k)
                    interpolated.v[k] =
                        intervals[i].leftValue.v[k] * (1.0 - fractions[sample])
                        + intervals[i].rightValue.v[k] * fractions[sample];
                int element = 0;
                const double error = MuellerRowRelativeErrorValues(
                    actual.rows[2 * i + sample].v,
                    interpolated.v, &element);
                if (std::isfinite(error) && error > intervalError)
                    intervalError = error;
                if (std::isfinite(error) && error > finalMaxError)
                {
                    finalMaxError = error;
                    worstTheta = RadToDeg(angles[sample]);
                    worstElement = element;
                }
            }
            if (intervalError > eps)
            {
                additions.push_back(std::make_pair(
                    intervals[i].first, actual.rows[2 * i]));
                additions.push_back(std::make_pair(
                    intervals[i].second, actual.rows[2 * i + 1]));
            }
        }

        std::map<double, MuellerRowAverage> fullyRefined = values;
        for (size_t i = 0; i < intervals.size(); ++i)
        {
            fullyRefined[intervals[i].first] = actual.rows[2 * i];
            fullyRefined[intervals[i].second] = actual.rows[2 * i + 1];
        }
        const double coarseIntegral = AdaptiveThetaIntegral(values);
        const double refinedIntegral = AdaptiveThetaIntegral(fullyRefined);
        const double integralDen = std::max(
            std::max(std::fabs(coarseIntegral),
                     std::fabs(refinedIntegral)), 1e-30);
        const double integralError = std::fabs(
            refinedIntegral - coarseIntegral) / integralDen;
        if (std::isfinite(integralError) && integralError > finalMaxError)
        {
            finalMaxError = integralError;
            worstTheta = 0.0;
            worstElement = 16;
        }
        if (std::isfinite(integralError) && integralError > eps)
        {
            additions.clear();
            for (size_t i = 0; i < intervals.size(); ++i)
            {
                additions.push_back(std::make_pair(
                    intervals[i].first, actual.rows[2 * i]));
                additions.push_back(std::make_pair(
                    intervals[i].second, actual.rows[2 * i + 1]));
            }
        }

        const int available = maxPoints - (int)values.size();
        if ((int)additions.size() > available)
        {
            RecordConvergenceStep("theta", depth, (int)values.size(),
                                  (int)additions.size(), finalMaxError,
                                  worstTheta, worstElement, "limit");
            std::ostringstream message;
            message << "theta grid did not converge to " << eps
                    << " before --max-theta-points " << maxPoints
                    << "; increase the limit or loosen the tolerance";
            throw std::runtime_error(message.str());
        }
        for (const auto &addition : additions)
            values[addition.first] = addition.second;

        const std::string status = additions.empty() ? "pass" : "refine";
        RecordConvergenceStep("theta", depth, (int)values.size(),
                              (int)intervals.size(), finalMaxError,
                              worstTheta, worstElement, status);
        std::cout << "  theta pass " << depth + 1
                  << ": points=" << values.size()
                  << ", added=" << additions.size()
                  << ", max interpolation error=" << std::fixed
                  << std::setprecision(4) << finalMaxError * 100.0
                  << "% at " << std::setprecision(3) << worstTheta
                  << " deg, element=" << worstElement << std::endl;

        if (additions.empty())
        {
            converged = true;
            break;
        }
    }

    if (!converged)
    {
        RecordConvergenceStep("theta", depthLimit, (int)values.size(), 0,
                              finalMaxError, 0.0, -1, "depth_limit");
        std::ostringstream message;
        message << "theta grid still changed after " << depthLimit
                << " refinements; increase --max-theta-points or loosen"
                << " --auto-theta-grid";
        throw std::runtime_error(message.str());
    }

    ScatteringRange finalSphere = savedSphere;
    finalSphere.isNonUniform = true;
    finalSphere.thetaValues.clear();
    finalSphere.thetaValues.reserve(values.size());
    for (const auto &entry : values)
        finalSphere.thetaValues.push_back(entry.first);
    finalSphere.nZenith = (int)finalSphere.thetaValues.size() - 1;
    finalSphere.zenithStart = finalSphere.thetaValues.front();
    finalSphere.zenithEnd = finalSphere.thetaValues.back();
    finalSphere.zenithStep = finalSphere.nZenith > 0
        ? (finalSphere.zenithEnd - finalSphere.zenithStart)
            / finalSphere.nZenith
        : 0.0;
    finalSphere.ComputeSphereDirections(m_incidentLight);
    handler->SetScatteringSphere(finalSphere);
    RecordConvergenceStep("theta", depthLimit,
                          (int)finalSphere.thetaValues.size(),
                          (int)orientations.size(), finalMaxError,
                          0.0, -1, "selected");

    std::cout << "Adaptive theta selected "
              << finalSphere.thetaValues.size() << " points" << std::endl;
    if (!gridOnly)
        TraceFromSobol(nOrient, betaSym, gammaSym);
}

void TracerPOTotal::TraceAdaptiveEuler(double eps, double betaSym,
                                       double gammaSym,
                                       int maxOrientOverride,
                                       int &nBeta, int &nGamma,
                                       bool runFinalDiffraction)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("adaptive Euler requires the PO handler");
    if (!(eps > 0.0 && eps < 1.0))
        throw std::invalid_argument(
            "adaptive Euler tolerance must be in (0, 1)");
    m_convergenceTarget = eps;

    AutoFullOldautoOrientEstimate startEstimate = AutoFullOldautoEstimate(
        betaSym, gammaSym, m_scattering->m_wave,
        m_particle->MaximumEdgeLength(), m_ringPoints, 16);
    AutoFullOldautoOrientEstimate capEstimate = AutoFullOldautoEstimate(
        betaSym, gammaSym, m_scattering->m_wave,
        m_particle->MaximumEdgeLength(), m_ringPoints, 1);

    const int betaMin = std::max(2, m_adaptiveLimits.minBetaPoints);
    const int gammaMin = std::max(6,
        ((m_adaptiveLimits.minGammaPoints + 5) / 6) * 6);
    const int betaCap = std::max(betaMin, m_adaptiveLimits.maxBetaPoints);
    const int gammaCap = std::max(gammaMin,
        (m_adaptiveLimits.maxGammaPoints / 6) * 6);
    const long long configuredProduct = (long long)betaCap * gammaCap;
    const long long physicsTotal = std::max<long long>(
        64, capEstimate.total);
    const long long defaultTotalCap = std::min(
        configuredProduct, std::max(4096LL, physicsTotal));
    const long long totalCap = maxOrientOverride > 0
        ? maxOrientOverride : defaultTotalCap;

    nBeta = std::max(betaMin, std::min(betaCap,
        std::max(betaMin, startEstimate.nBeta)));
    nGamma = std::max(gammaMin, std::min(gammaCap,
        ((std::max(gammaMin, startEstimate.nGamma) + 5) / 6) * 6));
    while ((long long)nBeta * nGamma > totalCap && nGamma > gammaMin)
        nGamma = std::max(gammaMin, (nGamma / 2 / 6) * 6);
    while ((long long)nBeta * nGamma > totalCap && nBeta > betaMin)
        nBeta = std::max(betaMin, nBeta / 2);
    if ((long long)nBeta * nGamma > totalCap)
        throw std::runtime_error(
            "adaptive Euler minimum beta/gamma grid exceeds the orientation cap");

    typedef std::pair<int, int> EulerKey;
    std::map<EulerKey, PreparedProbeResult> cache;
    auto evaluate = [&](int betaCount, int gammaCount)
        -> const PreparedProbeResult &
    {
        const EulerKey key(betaCount, gammaCount);
        std::map<EulerKey, PreparedProbeResult>::iterator found =
            cache.find(key);
        if (found != cache.end())
            return found->second;
        if ((long long)betaCount * gammaCount > totalCap)
        {
            std::ostringstream message;
            message << "adaptive Euler needs more than " << totalCap
                    << " orientations; increase --max-orientations";
            throw std::runtime_error(message.str());
        }
        std::vector<WeightedOrientation> orientations =
            BuildEulerOrientations(betaCount, gammaCount,
                                   betaSym, gammaSym);
        std::vector<PreparedOrientation> prepared;
        double incomingEnergy = 0.0;
        double outputEnergy = 0.0;
        PrepareOrientationProbe(orientations, prepared,
                                incomingEnergy, outputEnergy);
        PreparedProbeResult result = EvaluatePreparedProbe(
            handler, prepared, handler->m_sphere,
            m_incidentLight, m_mirrorGamma);
        return cache.insert(std::make_pair(key, result)).first->second;
    };

    auto nextBeta = [&](int value)
    {
        return std::min(betaCap, value > betaCap / 2
            ? betaCap : value * 2);
    };
    auto nextGamma = [&](int value)
    {
        int next = value > gammaCap / 2 ? gammaCap : value * 2;
        next = std::min(gammaCap, ((next + 5) / 6) * 6);
        return next;
    };

    const int stablePasses = std::max(1, m_adaptiveLimits.stablePasses);
    const double betaEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.betaTolerance, eps);
    const double gammaEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.gammaTolerance, eps);
    const double jointEps = std::min(betaEps, gammaEps);
    std::cout << "Adaptive Euler: beta target=" << betaEps * 100.0
              << "%, gamma target=" << gammaEps * 100.0
              << "%, joint target=" << jointEps * 100.0
              << "%, start=" << nBeta << " x " << nGamma
              << ", ranges=" << betaMin << ".." << betaCap
              << " x " << gammaMin << ".." << gammaCap
              << ", total cap=" << totalCap << std::endl;

    auto convergeAxis = [&](bool betaAxis, int sweep)
    {
        int passStreak = 0;
        const PreparedProbeResult *previous = &evaluate(nBeta, nGamma);
        int previousPrimary = betaAxis ? nBeta : nGamma;
        while (passStreak < stablePasses)
        {
            const int candidateBeta = betaAxis ? nextBeta(nBeta) : nBeta;
            const int candidateGamma = betaAxis ? nGamma : nextGamma(nGamma);
            if (candidateBeta == nBeta && candidateGamma == nGamma)
            {
                std::ostringstream message;
                message << (betaAxis ? "N_beta" : "N_gamma")
                        << " did not converge before "
                        << (betaAxis ? "--max-beta-points "
                                     : "--max-gamma-points ")
                        << (betaAxis ? betaCap : gammaCap);
                throw std::runtime_error(message.str());
            }
            const PreparedProbeResult &current = evaluate(
                candidateBeta, candidateGamma);
            double worstTheta = 0.0;
            int worstElement = 0;
            const double error = ProbeRowsRelativeError(
                current.rows, previous->rows, handler->m_sphere,
                current.scatteringIntegral, previous->scatteringIntegral,
                &worstTheta, &worstElement);
            const double axisEps = betaAxis ? betaEps : gammaEps;
            const bool pass = error <= axisEps;
            passStreak = pass ? passStreak + 1 : 0;
            m_convergenceTarget = axisEps;
            RecordConvergenceStep(betaAxis ? "beta" : "gamma", sweep,
                                  betaAxis ? candidateBeta : candidateGamma,
                                  betaAxis ? candidateGamma : candidateBeta,
                                  error, worstTheta, worstElement,
                                  pass ? "pass" : "refine");
            std::cout << "  " << (betaAxis ? "N_beta" : "N_gamma")
                      << " probe " << candidateBeta << " x "
                      << candidateGamma << ": delta=" << std::fixed
                      << std::setprecision(4) << error * 100.0 << "%"
                      << (pass ? " pass" : "") << std::endl;

            if (passStreak >= stablePasses)
            {
                if (betaAxis)
                    nBeta = previousPrimary;
                else
                    nGamma = previousPrimary;
                break;
            }
            nBeta = candidateBeta;
            nGamma = candidateGamma;
            previousPrimary = betaAxis ? nBeta : nGamma;
            previous = &current;
        }
    };

    bool jointConverged = false;
    const int maxEulerSweeps = std::max(1, m_adaptiveLimits.maxEulerSweeps);
    for (int sweep = 1; sweep <= maxEulerSweeps; ++sweep)
    {
        convergeAxis(true, sweep);
        convergeAxis(false, sweep);

        const PreparedProbeResult *previous = &evaluate(nBeta, nGamma);
        int jointBeta = nBeta;
        int jointGamma = nGamma;
        int jointPasses = 0;
        while (jointPasses < stablePasses)
        {
            const int candidateBeta = nextBeta(jointBeta);
            const int candidateGamma = nextGamma(jointGamma);
            if (candidateBeta == jointBeta && candidateGamma == jointGamma)
                break;
            const PreparedProbeResult &current = evaluate(
                candidateBeta, candidateGamma);
            double worstTheta = 0.0;
            int worstElement = 0;
            const double error = ProbeRowsRelativeError(
                current.rows, previous->rows, handler->m_sphere,
                current.scatteringIntegral, previous->scatteringIntegral,
                &worstTheta, &worstElement);
            const bool pass = error <= jointEps;
            jointPasses = pass ? jointPasses + 1 : 0;
            m_convergenceTarget = jointEps;
            RecordConvergenceStep("beta_gamma_joint", sweep,
                                  candidateBeta, candidateGamma, error,
                                  worstTheta, worstElement,
                                  pass ? "pass" : "refine");
            std::cout << "  joint beta/gamma probe " << candidateBeta
                      << " x " << candidateGamma << ": delta="
                      << std::fixed << std::setprecision(4)
                      << error * 100.0 << "%"
                      << (pass ? " pass" : "") << std::endl;
            if (pass && jointPasses >= stablePasses)
            {
                nBeta = jointBeta;
                nGamma = jointGamma;
                jointConverged = true;
                break;
            }
            if (!pass)
            {
                nBeta = candidateBeta;
                nGamma = candidateGamma;
                break;
            }
            jointBeta = candidateBeta;
            jointGamma = candidateGamma;
            previous = &current;
        }
        if (jointConverged)
            break;
    }

    if (!jointConverged)
    {
        std::ostringstream message;
        message << "N_beta/N_gamma did not pass joint convergence after "
                << maxEulerSweeps
                << " sweeps; increase controller.max_euler_sweeps or the limits";
        throw std::runtime_error(message.str());
    }

    m_lastOldAutoFullGridValid = true;
    m_lastOldAutoFullN = m_scattering->GetMaxReflections();
    m_lastOldAutoFullNphi = handler->m_sphere.nAzimuth;
    m_lastOldAutoFullNBeta = nBeta;
    m_lastOldAutoFullNGamma = nGamma;
    m_lastOldAutoFullDiv = 0;
    m_lastOldAutoFullBetaSym = betaSym;
    m_lastOldAutoFullGammaSym = gammaSym;
    RecordConvergenceStep("beta_gamma_joint", maxEulerSweeps + 1,
                          nBeta, nGamma,
                          0.0, 0.0, -1, "selected");
    std::cout << "Adaptive Euler selected " << nBeta << " x "
              << nGamma << " = " << (long long)nBeta * nGamma
              << " orientations" << std::endl;

    if (runFinalDiffraction)
        TraceFromEulerQuadrature(nBeta, nGamma, betaSym, gammaSym);
}

void TracerPOTotal::EvaluateOwenControlBatch(
    int orientStart, int orientCount, int sobolCount, unsigned int seed,
    double sampleWeight, double betaSym, double gammaSym,
    const ScatteringRange &ctrlSphere, const std::vector<int> &ctrlIdx,
    int nAz, std::vector<double> &ctrlAvg, double &energyAvg)
{
    HandlerPO *hp = dynamic_cast<HandlerPO*>(m_handler);
    if (!hp)
        throw std::runtime_error("EvaluateOwenControlBatch requires HandlerPO");

    const int ctrlRows = (int)ctrlIdx.size();
    const int ctrlValues = ctrlRows * 16;
    ctrlAvg.assign(ctrlValues, 0.0);
    energyAvg = 0.0;
    if (orientCount <= 0 || ctrlRows <= 0)
        return;
    sobolCount = std::max(sobolCount, orientStart + orientCount);

    Sobol2D sobol(seed);
    std::vector<double> su, sv;
    sobol.generate(sobolCount, su, sv);

    int myStart = m_mpiRank * orientCount / m_mpiSize;
    int myEnd = (m_mpiRank + 1) * orientCount / m_mpiSize;
    int myCount = myEnd - myStart;
    int subChunkMax = std::min(4096, std::max(1, myCount));
    double cosBetaSym = cos(betaSym);
    double weight = sampleWeight;
    m_scattering->PrepareForParallelTrace();

    for (int sc = 0; sc < myCount; sc += subChunkMax)
    {
        int scSize = std::min(subChunkMax, myCount - sc);
        std::vector<PreparedOrientation> chunkPrep(scSize);
        std::vector<double> chunkEnergy(scSize, 0.0);
        ParallelExceptionState parallelError;

#pragma omp parallel
        {
            Particle localParticle = *m_particle;
            Scattering *localScatter =
                m_scattering->CloneFor(&localParticle, &m_incidentLight);
            HandlerPO localHandler(&localParticle, &m_incidentLight,
                                   hp->nTheta, m_scattering->m_wave);
            localHandler.ConfigureForThreadLocalPrepare(*hp, localScatter);
            std::vector<Beam> localBeams;

#pragma omp for schedule(dynamic, 4)
            for (int i = 0; i < scSize; ++i)
            {
                if (parallelError.Failed())
                    continue;
                try
                {
                int idx = orientStart + myStart + sc + i;
                double beta = acos(1.0 - (1.0 - cosBetaSym) * su[idx]);
                double gamma = gammaSym * sv[idx];
                localParticle.Rotate(beta, gamma, 0);
                if (!shadowOff)
                    localScatter->FormShadowBeam(localBeams);
                bool ok = localScatter->ScatterLight(0, 0, localBeams);
                if (ok)
                    localHandler.PrepareBeams(localBeams, weight, chunkPrep[i]);
                else
                    chunkPrep[i].sinZenith = weight;
                chunkEnergy[i] =
                    localScatter->GetIncedentEnergy() * weight;
                localBeams.clear();
                }
                catch (...)
                {
                    parallelError.Capture();
                }
            }

            delete localScatter;
        }
        parallelError.Rethrow();
        for (double e : chunkEnergy)
            energyAvg += e;

        Arr2D ctrlM(nAz + 1, ctrlRows, 4, 4);
        ctrlM.ClearArr();
        Arr2D ctrlMns(nAz + 1, ctrlRows, 4, 4);
        ctrlMns.ClearArr();

        ScatteringRange savedSphere = hp->m_sphere;
        hp->m_sphere = ctrlSphere;
        bool usedGpuCtrl = false;
        if (hp->IsGpuEnabled())
        {
            usedGpuCtrl = true;
            for (int gpuStart = 0; gpuStart < scSize; )
            {
                int gpuBatchSize = hp->SelectGpuOrientationBatchSize(
                    chunkPrep, gpuStart, scSize - gpuStart);
                int gpuEnd = std::min(gpuStart + gpuBatchSize, scSize);
                if (!hp->HandleOrientationsToLocalGpu(
                        chunkPrep, gpuStart, gpuEnd - gpuStart,
                        ctrlM, ctrlMns))
                {
                    usedGpuCtrl = false;
                    ctrlM.ClearArr();
                    ctrlMns.ClearArr();
                    break;
                }
                gpuStart = gpuEnd;
            }
        }

        if (!usedGpuCtrl)
        {
            std::vector<Arr2DC> localJ, localJns;
            if (hp->isCoh)
            {
                Arr2DC tmp(nAz + 1, ctrlRows, 2, 2);
                tmp.ClearArr();
                localJ.push_back(tmp);
                Arr2DC tmpNs(nAz + 1, ctrlRows, 2, 2);
                tmpNs.ClearArr();
                localJns.push_back(tmpNs);
            }

            for (int i = 0; i < scSize; ++i)
            {
                if (!chunkPrep[i].beams.empty())
                    hp->HandleBeamsToLocal(chunkPrep[i], ctrlM, localJ,
                                           hp->isCoh ? &localJns : nullptr);
                if (hp->isCoh && !localJ.empty())
                {
                    double w = chunkPrep[i].sinZenith;
                    HandlerPO::AddToMuellerLocal(localJ, w, ctrlM,
                                                 nAz, ctrlRows - 1);
                    localJ[0].ClearArr();
                    localJns[0].ClearArr();
                }
            }
        }
        hp->m_sphere = savedSphere;

        if (m_mirrorGamma)
            ApplyMirrorGammaMueller(ctrlM, nAz, ctrlRows - 1);

        for (int row = 0; row < ctrlRows; ++row)
        {
            matrix averaged = AzimuthAverageOutputMatrix(
                ctrlM, ctrlSphere, nAz, row);
            double *dst = &ctrlAvg[row * 16];
            for (int r = 0; r < 4; ++r)
                for (int c = 0; c < 4; ++c)
                    dst[r * 4 + c] += averaged[r][c];
        }
    }

#ifdef USE_MPI
    if (m_mpiSize > 1)
    {
        std::vector<double> send(ctrlAvg.size() + 1, 0.0);
        std::vector<double> recv(ctrlAvg.size() + 1, 0.0);
        for (size_t k = 0; k < ctrlAvg.size(); ++k)
            send[k] = ctrlAvg[k];
        send.back() = energyAvg;
        MPI_Allreduce(send.data(), recv.data(), (int)send.size(),
                      MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        for (size_t k = 0; k < ctrlAvg.size(); ++k)
            ctrlAvg[k] = recv[k];
        energyAvg = recv.back();
    }
#endif
}

void TracerPOTotal::EvaluateOwenControlSample(
    int nOrient, unsigned int seed, double betaSym, double gammaSym,
    const ScatteringRange &ctrlSphere, const std::vector<int> &ctrlIdx,
    int nAz, std::vector<double> &ctrlAvg, double &energyAvg)
{
    const double weight = nOrient > 0 ? 1.0 / nOrient : 0.0;
    EvaluateOwenControlBatch(0, nOrient, nOrient, seed, weight,
                             betaSym, gammaSym, ctrlSphere, ctrlIdx, nAz,
                             ctrlAvg, energyAvg);
}

int TracerPOTotal::TraceAdaptive(double eps, double betaSym, double gammaSym,
                                  int maxOrientOverride,
                                  bool runFinalDiffraction,
                                  bool strictConvergence)
{
    m_convergenceTarget = eps;
    const int requiredStablePasses = std::max(
        1, m_adaptiveLimits.stablePasses);
    std::cout << "Adaptive mode: target relative change = " << eps << std::endl;
    std::cout << "  Convergence criteria: incoming energy and all Mueller elements"
              << " on control theta rows" << std::endl;
    std::cout << "  beta_sym=" << RadToDeg(betaSym) << " deg, gamma_sym="
              << RadToDeg(gammaSym) << " deg" << std::endl;
    std::vector<std::string> adaptiveLogLines;
    if (m_mpiRank == 0)
    {
        std::ostringstream log;
        log << "===== ADAPTIVE SOBOL =====\n";
        log << "target relative change = " << eps << "\n";
        log << "controls: incoming energy and all Mueller elements on control theta rows\n";
        log << "beta_sym=" << RadToDeg(betaSym) << " deg, gamma_sym="
            << RadToDeg(gammaSym) << " deg\n";
        adaptiveLogLines.push_back(log.str());
    }

    HandlerPO *hp = dynamic_cast<HandlerPO*>(m_handler);
    if (!hp)
    {
        std::cerr << "Error: handler is not HandlerPO" << std::endl;
        TraceFromSobol(1024, betaSym, gammaSym);
        return 1024;
    }

    double cosBetaSym = cos(betaSym);
    int nZen = hp->m_sphere.nZenith;
    int nAz = hp->m_sphere.nAzimuth;
    const int fullControlAz = nAz;
    const int controlAz = AutoFullLowPhiAverageEnabled(hp, eps)
        ? std::max(2, AutoFullFinalAveragePhi(fullControlAz, eps))
        : fullControlAz;
    std::vector<int> ctrlIdx = BuildThetaControlIndices(hp->m_sphere, eps);
    if (ctrlIdx.empty())
        ctrlIdx.push_back(nZen);
    std::vector<int> backConeCtrlRows =
        BuildBackscatterConeControlRows(hp->m_sphere, ctrlIdx);
    std::vector<int> nonBackConeCtrlRows;
    std::vector<char> isBackConeCtrlRow(ctrlIdx.size(), 0);
    if (!backConeCtrlRows.empty())
    {
        for (int row : backConeCtrlRows)
            if (row >= 0 && row < (int)isBackConeCtrlRow.size())
                isBackConeCtrlRow[row] = 1;
    }
    for (int row = 0; row < (int)ctrlIdx.size(); ++row)
        if (row >= (int)isBackConeCtrlRow.size() || !isBackConeCtrlRow[row])
            nonBackConeCtrlRows.push_back(row);
    ScatteringRange fullSphereForControls = hp->m_sphere;
    ScatteringRange ctrlSphere = fullSphereForControls;
    ctrlSphere.nAzimuth = controlAz;
    ctrlSphere.azinuthStep = 2.0 * M_PI / controlAz;
    ctrlSphere.isNonUniform = true;
    ctrlSphere.thetaValues.clear();
    ctrlSphere.thetaValues.reserve(ctrlIdx.size());
    for (int idx : ctrlIdx)
        ctrlSphere.thetaValues.push_back(fullSphereForControls.GetZenith(idx));
    ctrlSphere.nZenith = (int)ctrlSphere.thetaValues.size() - 1;
    ctrlSphere.zenithStart = ctrlSphere.thetaValues.front();
    ctrlSphere.zenithEnd = ctrlSphere.thetaValues.back();
    ctrlSphere.zenithStep = ctrlSphere.nZenith > 0
        ? (ctrlSphere.zenithEnd - ctrlSphere.zenithStart) / ctrlSphere.nZenith
        : 0.0;
    ctrlSphere.ComputeSphereDirections(m_incidentLight);
    nAz = controlAz;
    const int ctrlRows = (int)ctrlIdx.size();
    const int ctrlValues = ctrlRows * 16;
    const bool projectSymmetryInError =
        AutoFullSymmetryErrorProjectionEnabled(betaSym, gammaSym);
    m_lastAdaptiveRowOrient.assign(nZen + 1, 0);
    m_lastAdaptiveRowOrientError.assign(nZen + 1, 0.0);
    m_lastAdaptiveRowOrientElement.assign(nZen + 1, 0);
    m_lastAdaptiveAcceptedOldautoCap = false;
    if (m_mpiRank == 0)
    {
        std::cout << "  Control theta rows (" << ctrlIdx.size() << "):";
        for (int idx : ctrlIdx)
            std::cout << ' ' << std::fixed << std::setprecision(2)
                      << RadToDeg(hp->m_sphere.GetZenith(idx));
        std::cout << " deg" << std::endl;
        if (controlAz != fullControlAz)
            std::cout << "  Control diffraction uses direct N_phi="
                      << controlAz << " matching final low-phi averaging"
                      << std::endl;
        if (projectSymmetryInError)
            std::cout << "  Legacy symmetry-projected error explicitly enabled: ignoring"
                      << " M13/M14/M23/M24/M31/M32/M41/M42"
                      << " (unset MBS_AUTOFULL_SYMMETRY_ERROR_PROJECT for strict checks)"
                      << std::endl;
        if (!backConeCtrlRows.empty())
        {
            std::cout << "  Backscatter convergence uses cone estimator theta>="
                      << AutoFullBackscatterConeMinDeg() << " deg ("
                      << backConeCtrlRows.size()
                      << " control rows; legacy opt-in through"
                      << " MBS_AUTOFULL_BACK_CONE_CONTROL)" << std::endl;
        }
    }

    // =========================================================================
    // Incremental adaptive: each iteration adds NEW orientations only.
    // Sobol property: first 2^m points ⊂ first 2^(m+1) points.
    // So doubling N means adding N new points (indices N..2N-1).
    //
    // Mueller is accumulated with weight=1 per batch, then after each
    // doubling: M_total = (M_old + M_new) / 2 = average of equal-size batches.
    // Since Mueller is additive, we store M_accumulated (sum of all batches)
    // and divide by number of batches when extracting results.
    //
    // Cost: N + N + N + ... = 2N (geometric series) instead of N+2N+4N = 7N.
    // Speedup vs restart: ~3.5× for convergence at the same N.
    // =========================================================================
    // Physics-based orientation estimates use the same ceil/full-grid formula
    // as --oldauto.  This matters for large particles: the oldauto div2 grid is
    // the practical upper reference used by the production column baselines.
    double maxEdge = m_particle->MaximumEdgeLength();
    AutoFullOldautoOrientEstimate oldauto16 = AutoFullOldautoEstimate(
        betaSym, gammaSym, m_scattering->m_wave, maxEdge, m_ringPoints, 16);
    const int minOrientations = std::max(
        16, m_adaptiveLimits.minOrientations);
    int nStartRaw = oldauto16.total;
    int nOrient = 1;
    while (nOrient * 2 <= nStartRaw) nOrient *= 2;
    if (nOrient < minOrientations) nOrient = minOrientations;
    std::cout << "  Start estimate (oldauto div16): "
              << oldauto16.nBeta << " x " << oldauto16.nGamma
              << " = " << nStartRaw << " -> " << nOrient << " (power of 2)" << std::endl;
    if (m_mpiRank == 0)
    {
        std::ostringstream line;
        line << "Start estimate (oldauto div16): "
             << oldauto16.nBeta << " x " << oldauto16.nGamma
             << " = " << nStartRaw << " -> " << nOrient << " (power of 2)\n";
        adaptiveLogLines.push_back(line.str());
    }

    long long availMB_ad = 2048;
#ifdef __linux__
    {
        std::ifstream meminfo("/proc/meminfo");
        std::string line;
        while (std::getline(meminfo, line)) {
            if (line.find("MemAvailable:") == 0) {
                long long kb = 0;
                sscanf(line.c_str(), "MemAvailable: %lld", &kb);
                if (kb > 0) availMB_ad = kb / 1024;
                break;
            }
        }
    }
#endif
    AutoFullOldautoOrientEstimate oldauto1 = AutoFullOldautoEstimate(
        betaSym, gammaSym, m_scattering->m_wave, maxEdge, m_ringPoints, 1);
    int maxFromPhysics = oldauto1.total;
    int maxP2 = 1;
    while (maxP2 <= std::numeric_limits<int>::max() / 2
           && maxP2 * 2 <= maxFromPhysics)
    {
        maxP2 *= 2;
    }

    const int oldautoMaxDiv = strictConvergence
        ? ReadEnvInt("MBS_AUTOFULL_MAX_OLDAUTO_DIV", 2, 1, 64)
        : 0;
    AutoFullOldautoOrientEstimate oldautoCapEstimate =
        oldautoMaxDiv > 0
            ? AutoFullOldautoEstimate(betaSym, gammaSym,
                                      m_scattering->m_wave, maxEdge,
                                      m_ringPoints, oldautoMaxDiv)
            : AutoFullOldautoOrientEstimate();
    int oldautoCap = oldautoMaxDiv > 0
        ? std::max(1024, oldautoCapEstimate.total)
        : 0;

    if (maxOrientOverride <= 0 && m_adaptiveLimits.maxOrientations > 0)
        maxOrientOverride = m_adaptiveLimits.maxOrientations;
    int maxOrient;
    bool userMaxOrient = maxOrientOverride > 0;
    bool maxOrientFromOldautoCap = false;
    if (maxOrientOverride > 0) {
        maxOrient = 1;
        while (maxOrient <= std::numeric_limits<int>::max() / 2
               && maxOrient < maxOrientOverride)
        {
            maxOrient *= 2;
        }
        if (maxOrient > maxOrientOverride) maxOrient /= 2;
        if (maxOrient < minOrientations) maxOrient = minOrientations;
        // An explicit user ceiling is authoritative. The oldauto estimate is
        // a default safety cap, not permission to silently lower --maxorient.
    } else {
        if (oldautoCap > 0)
        {
            maxOrient = oldautoCap;
            maxOrientFromOldautoCap = true;
        }
        else
        {
            int maxDiv2 = std::max(1024, maxP2 / 2);
            int p2 = 1;
            while (p2 <= std::numeric_limits<int>::max() / 2
                   && p2 * 2 <= maxDiv2)
            {
                p2 *= 2;
            }
            maxOrient = p2;
        }
    }
    std::cout << "  Oldauto div1 estimate: "
              << oldauto1.nBeta << " x " << oldauto1.nGamma
              << " = " << maxFromPhysics << std::endl;
    if (oldautoCap > 0)
    {
        std::cout << "  Max estimate (oldauto div" << oldautoMaxDiv
                  << "): " << oldautoCapEstimate.nBeta << " x "
                  << oldautoCapEstimate.nGamma << " = "
                  << oldautoCapEstimate.total
                  << (userMaxOrient ? ", with user cap -> " : " -> ")
                  << maxOrient << std::endl;
    }
    else
    {
        std::cout << "  Max estimate (power cap): "
                  << (userMaxOrient ? "user cap -> " : "div2 cap -> ")
                  << maxOrient << std::endl;
    }
    if (nOrient > maxOrient)
    {
        std::cout << "  Start estimate clipped to max orientations: "
                  << nOrient << " -> " << maxOrient << std::endl;
        nOrient = maxOrient;
    }
    std::cerr << "Adaptive: max orientations = " << maxOrient
              << " (" << availMB_ad << " MB available)" << std::endl;
    if (m_mpiRank == 0)
    {
        std::ostringstream line;
        line << "Oldauto div1 estimate: "
             << oldauto1.nBeta << " x " << oldauto1.nGamma
             << " = " << maxFromPhysics << "\n";
        if (oldautoCap > 0)
        {
            line << "Max estimate (oldauto div" << oldautoMaxDiv
                 << "): " << oldautoCapEstimate.nBeta << " x "
                 << oldautoCapEstimate.nGamma << " = "
                 << oldautoCapEstimate.total
                 << (userMaxOrient ? ", with user cap -> " : " -> ")
                 << maxOrient << "\n";
        }
        else
        {
            line << "Max estimate (power cap): "
                 << (userMaxOrient ? "user cap -> " : "div2 cap -> ")
                 << maxOrient << "\n";
        }
        if (nOrient == maxOrient && nStartRaw > maxOrient)
            line << "Start estimate clipped to max orientations\n";
        line << "Adaptive: max orientations = " << maxOrient
             << " (" << availMB_ad << " MB available)\n";
        adaptiveLogLines.push_back(line.str());
    }

    auto t_start = std::chrono::high_resolution_clock::now();

    if (m_owenAverageSeeds.size() >= 2)
    {
        if (m_mpiRank == 0)
        {
            std::ostringstream line;
            line << "Adaptive Owen "
                 << (m_owenAverageSeeds.size() >= 3
                     ? "mean-error"
                     : "inter-seed")
                 << " mode: " << m_owenAverageSeeds.size() << " seeds";
            std::cout << line.str() << std::endl;
            adaptiveLogLines.push_back(line.str() + "\n");
        }

        int totalOrient = 0;
        int convergedCount = 0;
        bool converged = false;
        double lastDMax = std::numeric_limits<double>::infinity();
        double lastDCtrl = std::numeric_limits<double>::infinity();
        int lastCtrlIdx = ctrlIdx.empty() ? 0 : ctrlIdx[0];
        int lastCtrlElement = 0;
        std::vector<int> rowOrientRequirement(nZen + 1, 0);
        std::vector<double> lastRowCtrlErrors(ctrlRows, 0.0);
        std::vector<int> lastRowCtrlElements(ctrlRows, 0);
        std::vector<double> previousSeedMean;
        int previousSeedMeanOrient = 0;
        const bool incrementalOwen =
            EnvFlagEnabled("MBS_AUTOFULL_OWEN_INCREMENTAL", true);
        std::vector<std::vector<double>> seedControlSums;
        std::vector<double> seedEnergySums;
        int accumulatedOrient = 0;
        if (incrementalOwen)
        {
            seedControlSums.assign(m_owenAverageSeeds.size(),
                                   std::vector<double>(ctrlValues, 0.0));
            seedEnergySums.assign(m_owenAverageSeeds.size(), 0.0);
            if (m_mpiRank == 0)
            {
                std::cout << "  Incremental Owen control batches enabled"
                          << " (MBS_AUTOFULL_OWEN_INCREMENTAL=0 disables)"
                          << std::endl;
                adaptiveLogLines.push_back(
                    "Incremental Owen control batches enabled\n");
            }
        }
        for (int iter = 0; iter < 15; ++iter)
        {
            totalOrient = nOrient;
            const int batchStart = incrementalOwen ? accumulatedOrient : 0;
            const int batchCount = incrementalOwen
                ? totalOrient - accumulatedOrient
                : totalOrient;
            std::vector<std::vector<double>> seedCtrl;
            std::vector<double> seedEnergy;
            seedCtrl.reserve(m_owenAverageSeeds.size());
            seedEnergy.reserve(m_owenAverageSeeds.size());

            for (size_t seedIndex = 0; seedIndex < m_owenAverageSeeds.size();
                 ++seedIndex)
            {
                const unsigned int seed = m_owenAverageSeeds[seedIndex];
                if (m_mpiRank == 0)
                {
                    std::cout << "  control seed " << seed
                              << ", N=" << totalOrient;
                    if (incrementalOwen)
                        std::cout << " (new " << std::max(0, batchCount)
                                  << ")";
                    std::cout << std::endl;
                }
                auto seedTimeStart =
                    std::chrono::high_resolution_clock::now();
                std::vector<double> ctrl;
                double energy = 0.0;
                if (incrementalOwen)
                {
                    EvaluateOwenControlBatch(
                        batchStart, batchCount, totalOrient, seed, 1.0,
                        betaSym, gammaSym, ctrlSphere, ctrlIdx, nAz,
                        ctrl, energy);
                    for (int i = 0; i < ctrlValues
                         && i < (int)ctrl.size(); ++i)
                    {
                        seedControlSums[seedIndex][i] += ctrl[i];
                    }
                    seedEnergySums[seedIndex] += energy;
                    ctrl.assign(ctrlValues, 0.0);
                    const double invOrient =
                        totalOrient > 0 ? 1.0 / totalOrient : 0.0;
                    for (int i = 0; i < ctrlValues; ++i)
                        ctrl[i] = seedControlSums[seedIndex][i] * invOrient;
                    energy = seedEnergySums[seedIndex] * invOrient;
                }
                else
                {
                    EvaluateOwenControlSample(
                        totalOrient, seed, betaSym, gammaSym,
                        ctrlSphere, ctrlIdx, nAz, ctrl, energy);
                }
                if (projectSymmetryInError)
                    ProjectMuellerControlValues(ctrl);
                if (m_mpiRank == 0)
                {
                    double seedSec = std::chrono::duration<double>(
                        std::chrono::high_resolution_clock::now()
                        - seedTimeStart).count();
                    std::cout << "    control seed time: "
                              << std::fixed << std::setprecision(2)
                              << seedSec << " s" << std::endl;
                }
                seedCtrl.push_back(ctrl);
                seedEnergy.push_back(energy);
            }
            if (incrementalOwen)
                accumulatedOrient = totalOrient;

            double dEnergyMax = 0.0;
            double dCtrlMax = 0.0;
            int dCtrlMaxIdx = ctrlIdx.empty() ? 0 : ctrlIdx[0];
            int dCtrlMaxElement = 0;
            std::vector<double> rowCtrlErrors(ctrlRows, 0.0);
            std::vector<int> rowCtrlElements(ctrlRows, 0);
            std::vector<double> seedMean(ctrlValues, 0.0);
            if (!seedCtrl.empty())
            {
                for (const std::vector<double> &ctrl : seedCtrl)
                    for (int i = 0; i < ctrlValues && i < (int)ctrl.size(); ++i)
                        seedMean[i] += ctrl[i];
                const double invSeeds = 1.0 / (double)seedCtrl.size();
                for (double &value : seedMean)
                    value *= invSeeds;
            }
            std::vector<double> rowStepErrors(
                ctrlRows, std::numeric_limits<double>::infinity());
            if ((int)previousSeedMean.size() == ctrlValues)
            {
                for (int row = 0; row < ctrlRows; ++row)
                {
                    int element = 0;
                    rowStepErrors[row] = MuellerRowRelativeErrorValues(
                        &seedMean[row * 16],
                        &previousSeedMean[row * 16],
                        &element);
                }
                if (!backConeCtrlRows.empty())
                {
                    std::vector<double> coneMean =
                        AggregateControlRows(seedMean, backConeCtrlRows);
                    std::vector<double> conePrev =
                        AggregateControlRows(previousSeedMean,
                                             backConeCtrlRows);
                    int coneElement = 0;
                    const double coneStep = MuellerRowRelativeErrorValues(
                        coneMean.data(), conePrev.data(), &coneElement);
                    for (int row : backConeCtrlRows)
                    {
                        if (row >= 0 && row < (int)rowStepErrors.size())
                            rowStepErrors[row] = coneStep;
                    }
                }
            }

            const bool meanErrorCriterion = seedCtrl.size() >= 3;
            if (meanErrorCriterion)
            {
                dEnergyMax = OwenMeanScalarRelativeError(seedEnergy);
                int dCtrlMaxRow = 0;
                if (backConeCtrlRows.empty())
                {
                    dCtrlMax = OwenMeanMuellerControlError(
                        seedCtrl, ctrlRows, &rowCtrlErrors, &rowCtrlElements,
                        &dCtrlMaxRow, &dCtrlMaxElement);
                }
                else
                {
                    dCtrlMax = OwenMeanMuellerSelectedRowsError(
                        seedCtrl, ctrlRows, nonBackConeCtrlRows,
                        &rowCtrlErrors, &rowCtrlElements,
                        &dCtrlMaxRow, &dCtrlMaxElement);
                    std::vector<std::vector<double>> coneSeedCtrl =
                        AggregateSeedControlRows(seedCtrl, backConeCtrlRows);
                    int coneElement = 0;
                    const double coneErr = OwenMeanMuellerControlError(
                        coneSeedCtrl, 1, nullptr, nullptr, nullptr,
                        &coneElement);
                    for (int row : backConeCtrlRows)
                    {
                        if (row >= 0 && row < ctrlRows)
                        {
                            rowCtrlErrors[row] = coneErr;
                            rowCtrlElements[row] = coneElement;
                        }
                    }
                    if (std::isfinite(coneErr) && coneErr > dCtrlMax)
                    {
                        dCtrlMax = coneErr;
                        dCtrlMaxRow = backConeCtrlRows.back();
                        dCtrlMaxElement = coneElement;
                    }
                }
                dCtrlMaxIdx = ctrlIdx[std::max(0,
                    std::min(dCtrlMaxRow, (int)ctrlIdx.size() - 1))];
            }
            else
            {
                std::vector<std::vector<double>> coneSeedCtrl;
                if (!backConeCtrlRows.empty())
                    coneSeedCtrl =
                        AggregateSeedControlRows(seedCtrl, backConeCtrlRows);
                for (size_t a = 0; a < seedCtrl.size(); ++a)
                {
                    for (size_t b = a + 1; b < seedCtrl.size(); ++b)
                    {
                        double denomE = std::max(
                            0.5 * (std::fabs(seedEnergy[a])
                                   + std::fabs(seedEnergy[b])),
                            1e-30);
                        dEnergyMax = std::max(
                            dEnergyMax,
                            std::fabs(seedEnergy[a] - seedEnergy[b]) / denomE);

                        for (int row = 0; row < ctrlRows; ++row)
                        {
                            if (row < (int)isBackConeCtrlRow.size()
                                && isBackConeCtrlRow[row])
                                continue;
                            int worstElement = 0;
                            double d = MuellerRowRelativeErrorValues(
                                &seedCtrl[a][row * 16],
                                &seedCtrl[b][row * 16],
                                &worstElement);
                            if (d > dCtrlMax)
                            {
                                dCtrlMax = d;
                                dCtrlMaxIdx = ctrlIdx[row];
                                dCtrlMaxElement = worstElement;
                            }
                            if (d > rowCtrlErrors[row])
                            {
                                rowCtrlErrors[row] = d;
                                rowCtrlElements[row] = worstElement;
                            }
                        }
                        if (!coneSeedCtrl.empty())
                        {
                            int worstElement = 0;
                            double d = MuellerRowRelativeErrorValues(
                                coneSeedCtrl[a].data(),
                                coneSeedCtrl[b].data(),
                                &worstElement);
                            for (int row : backConeCtrlRows)
                            {
                                if (row >= 0 && row < ctrlRows
                                    && d > rowCtrlErrors[row])
                                {
                                    rowCtrlErrors[row] = d;
                                    rowCtrlElements[row] = worstElement;
                                }
                            }
                            if (d > dCtrlMax)
                            {
                                dCtrlMax = d;
                                dCtrlMaxIdx = ctrlIdx[backConeCtrlRows.back()];
                                dCtrlMaxElement = worstElement;
                            }
                        }
                    }
                }
            }

            for (int row = 0; row < ctrlRows; ++row)
            {
                const int globalRow = ctrlIdx[row];
                if (globalRow < 0 || globalRow >= (int)rowOrientRequirement.size())
                    continue;
                const double thetaDeg =
                    RadToDeg(hp->m_sphere.GetZenith(globalRow));
                const int thetaZone = AutoFullThetaZone(thetaDeg);
                const double rowOrientEps =
                    eps * AutoFullRowOrientSafetyFactor(thetaZone);
                if (rowOrientRequirement[globalRow] == 0
                    && rowOrientEps > 0.0
                    && previousSeedMeanOrient > 0
                    && rowCtrlErrors[row] <= rowOrientEps
                    && rowStepErrors[row] <= rowOrientEps)
                {
                    rowOrientRequirement[globalRow] = previousSeedMeanOrient;
                }
            }
            previousSeedMean.swap(seedMean);
            previousSeedMeanOrient = totalOrient;
            lastRowCtrlErrors = rowCtrlErrors;
            lastRowCtrlElements = rowCtrlElements;

            double dMax = std::max(dEnergyMax, dCtrlMax);
            lastDMax = dMax;
            lastDCtrl = dCtrlMax;
            lastCtrlIdx = dCtrlMaxIdx;
            lastCtrlElement = dCtrlMaxElement;
            if (m_mpiRank == 0)
            {
                std::ostringstream line;
                line << std::fixed << std::setprecision(2);
                line << "  N=" << totalOrient
                     << (meanErrorCriterion
                         ? "  OwenMeanError dE="
                         : "  OwenInterseed dE=")
                     << dEnergyMax * 100.0 << "%"
                     << (meanErrorCriterion
                         ? "  dMuellerMean="
                         : "  dMuellerCtrl=")
                     << dCtrlMax * 100.0 << "%"
                     << "@" << RadToDeg(hp->m_sphere.GetZenith(dCtrlMaxIdx))
                     << "deg/" << MuellerElementName(dCtrlMaxElement)
                     << "  max=" << dMax * 100.0 << "%";
                std::cout << line.str() << std::endl;
                adaptiveLogLines.push_back(line.str() + "\n");
            }

            if (dMax <= eps)
                ++convergedCount;
            else
                convergedCount = 0;
            RecordConvergenceStep(
                "orientations", iter, totalOrient,
                (int)m_owenAverageSeeds.size(), dMax,
                RadToDeg(hp->m_sphere.GetZenith(dCtrlMaxIdx)),
                dCtrlMaxElement,
                dMax <= eps ? "pass" : "refine");

            if (convergedCount >= requiredStablePasses)
            {
                converged = true;
                if (m_mpiRank == 0)
                {
                    std::ostringstream line;
                    line << "Converged at N=" << totalOrient
                         << " by Owen "
                         << (meanErrorCriterion ? "mean-error"
                                                : "inter-seed")
                         << " controls within "
                         << eps * 100.0 << "%";
                    std::cout << line.str() << std::endl;
                    adaptiveLogLines.push_back(line.str() + "\n");
                }
                break;
            }

            long long nextOrient = (long long)nOrient * 2;
            if (nextOrient > maxOrient && totalOrient < maxOrient)
            {
                nOrient = maxOrient;
                continue;
            }
            nOrient = ClampOrientCount(nextOrient);
            if (nOrient > maxOrient)
            {
                if (m_mpiRank == 0)
                {
                    std::ostringstream line;
                    line << "WARNING: Max orientations reached (N="
                         << totalOrient << ", limit=" << maxOrient
                         << "). Owen "
                         << (m_owenAverageSeeds.size() >= 3
                             ? "mean-error"
                             : "inter-seed")
                         << " target accuracy "
                         << eps * 100.0 << "% may not be achieved.";
                    std::cout << line.str() << std::endl;
                    adaptiveLogLines.push_back(line.str() + "\n");
                    if (maxOrientFromOldautoCap)
                    {
                        std::cout << "  Reached oldauto-based maximum; not"
                                  << " extrapolating beyond that cap."
                                  << std::endl;
                        adaptiveLogLines.push_back(
                            "Reached oldauto-based maximum; not extrapolating beyond that cap.\n");
                    }
                    else
                    {
                        std::cout << "  To improve: use --maxorient "
                                  << maxOrient * 2 << std::endl;
                        adaptiveLogLines.push_back(
                            "  To improve: use --maxorient "
                            + std::to_string(maxOrient * 2) + "\n");
                    }
                }
                break;
            }
        }

        if (!converged && strictConvergence)
        {
            const bool acceptOldautoCap =
                maxOrientFromOldautoCap
                && totalOrient >= maxOrient
                && EnvFlagEnabled("MBS_AUTOFULL_ACCEPT_OLDAUTO_CAP", false);
            if (acceptOldautoCap)
            {
                m_lastAdaptiveAcceptedOldautoCap = true;
                std::ostringstream warn;
                warn << "WARNING: AUTOFULL reached oldauto-based orientation"
                     << " cap N=" << totalOrient << " before Owen target "
                     << eps * 100.0 << "% (last max="
                     << lastDMax * 100.0 << "%, control="
                     << lastDCtrl * 100.0 << "% @ "
                     << RadToDeg(hp->m_sphere.GetZenith(lastCtrlIdx))
                     << "deg/" << MuellerElementName(lastCtrlElement)
                     << "). Accepting oldauto cap as the maximum estimate.";
                std::cout << warn.str() << std::endl;
                adaptiveLogLines.push_back(warn.str() + "\n");
            }
            else
            {
                std::ostringstream err;
                err << "ERROR: AUTOFULL did not converge to target "
                    << eps * 100.0 << "% by N=" << totalOrient
                    << " (last max=" << lastDMax * 100.0
                    << "%, control=" << lastDCtrl * 100.0 << "% @ "
                    << RadToDeg(hp->m_sphere.GetZenith(lastCtrlIdx)) << "deg/"
                    << MuellerElementName(lastCtrlElement) << "). "
                    << "Increase --maxorient to at least " << maxOrient * 2
                    << " or loosen --autofull eps.";
                std::cerr << err.str() << std::endl;
                std::exit(2);
            }
        }

        for (int row = 0; row < ctrlRows; ++row)
        {
            const int globalRow = ctrlIdx[row];
            if (globalRow < 0 || globalRow >= (int)rowOrientRequirement.size())
                continue;
            if (rowOrientRequirement[globalRow] == 0)
                rowOrientRequirement[globalRow] = totalOrient;
            if (row < (int)lastRowCtrlErrors.size())
                m_lastAdaptiveRowOrientError[globalRow] = lastRowCtrlErrors[row];
            if (row < (int)lastRowCtrlElements.size())
                m_lastAdaptiveRowOrientElement[globalRow] =
                    lastRowCtrlElements[row];
        }
        m_lastAdaptiveRowOrient.swap(rowOrientRequirement);
        if (m_mpiRank == 0)
        {
            const std::string orientMapName =
                m_resultDirName + "_autofull_orient_by_theta.dat";
            std::ofstream orientMap(orientMapName.c_str(), std::ios::out);
            orientMap << std::setprecision(17);
            orientMap << "# theta_deg required_Norient last_orient_error_pct"
                      << " worst_element\n";
            for (int t = 0; t <= nZen; ++t)
            {
                orientMap << RadToDeg(hp->m_sphere.GetZenith(t)) << ' '
                          << m_lastAdaptiveRowOrient[t] << ' '
                          << m_lastAdaptiveRowOrientError[t] * 100.0 << ' '
                          << MuellerElementName(
                                 m_lastAdaptiveRowOrientElement[t])
                          << '\n';
            }
            orientMap.close();
            std::cout << "Adaptive orientation map written: "
                      << orientMapName << std::endl;
        }
        if (m_mpiRank == 0)
        {
            int knownRows = 0;
            int minRowOrient = totalOrient;
            long long sumRowOrient = 0;
            for (int value : m_lastAdaptiveRowOrient)
            {
                if (value <= 0)
                    continue;
                ++knownRows;
                minRowOrient = std::min(minRowOrient, value);
                sumRowOrient += value;
            }
            if (knownRows > 0)
            {
                std::ostringstream line;
                line << "Adaptive per-theta N_orient map: "
                     << knownRows << " rows, min=" << minRowOrient
                     << ", avg=" << std::fixed << std::setprecision(1)
                     << ((double)sumRowOrient / knownRows)
                     << ", max=" << totalOrient;
                std::cout << line.str() << std::endl;
                adaptiveLogLines.push_back(line.str() + "\n");
            }
        }

        if (!runFinalDiffraction)
        {
            if (m_mpiRank == 0)
                std::cout << "\nFinal diffraction deferred; selected N="
                          << totalOrient << std::endl;
            return totalOrient;
        }

        if (m_mpiRank == 0)
            std::cout << "\nFinal: full diffraction with N=" << totalOrient
                      << " (first Owen seed; averaging is autofull-only)"
                      << std::endl;
        hp->M.ClearArr();
        hp->M_noshadow.ClearArr();
        hp->CleanJ();
        m_incomingEnergy = 0;
        hp->m_outputEnergy = 0;
        hp->m_extinctionCrossSectionOt = 0;
        hp->m_hasExtinctionOt = false;
        TraceFromSobolSeed(totalOrient, m_owenAverageSeeds.front(),
                           betaSym, gammaSym);
        return totalOrient;
    }

    // Generate ALL Sobol points up to maxOrient at once (deterministic)
    Sobol2D sobol_gen(42);
    std::vector<double> su_all, sv_all;
    sobol_gen.generate(maxOrient, su_all, sv_all);

    // Accumulator: each batch is averaged internally and then combined by
    // its orientation count. This keeps incremental Sobol identical to a
    // single run over the same prefix of Sobol points.
    hp->M.ClearArr();
    hp->M_noshadow.ClearArr();
    hp->CleanJ();
    m_incomingEnergy = 0;
    hp->m_outputEnergy = 0;
    hp->m_extinctionCrossSectionOt = 0;
    hp->m_hasExtinctionOt = false;

    double prevEnergy = 0;
    std::vector<double> prevCtrl(ctrlValues, 0.0);
    int totalOrient = 0;
    int convergedCount = 0;
    bool converged = false;
    double lastDMax = std::numeric_limits<double>::infinity();
    double lastDCtrl = std::numeric_limits<double>::infinity();
    int lastCtrlIdx = ctrlIdx.empty() ? 0 : ctrlIdx[0];
    int lastCtrlElement = 0;
    std::vector<double> ctrlWeightedSum(ctrlValues, 0.0); // sum(batch_average * batch_size)
    double energyWeightedSum = 0.0;                           // sum(batch_average * batch_size)

    for (int iter = 0; iter < 15; ++iter)
    {
        int batchStart = totalOrient;
        int batchEnd = nOrient;  // nOrient = target total after this iteration
        int batchSize = batchEnd - batchStart;

        if (batchSize <= 0) { nOrient *= 2; continue; }

        // Trace and diffract only the NEW orientations [batchStart..batchEnd).
        // Each batch is averaged with weight=1/batchSize, then accumulated
        // with weight=batchSize/totalOrient. This is required because after
        // the first doubling the added Sobol batches have different sizes.

        // MPI: each rank processes a subset of this batch
        int myBatchStart = m_mpiRank * batchSize / m_mpiSize;
        int myBatchEnd = (m_mpiRank + 1) * batchSize / m_mpiSize;
        int myBatchSize = myBatchEnd - myBatchStart;

        double batchEnergy = 0;
        double weight = 1.0 / batchSize;  // global weight (not per-rank)
        std::vector<Beam> outBeams;

        std::vector<double> batchCtrl(ctrlValues, 0.0);

        // Process in sub-chunks to limit memory (max 4096 per chunk)
        int subChunkMax = std::min(4096, myBatchSize);
        for (int sc = 0; sc < myBatchSize; sc += subChunkMax)
        {
            int scSize = std::min(subChunkMax, myBatchSize - sc);
            std::vector<PreparedOrientation> chunkPrep(scSize);

            for (int i = 0; i < scSize; ++i)
            {
                int idx = batchStart + myBatchStart + sc + i;
                double beta  = acos(1.0 - (1.0 - cosBetaSym) * su_all[idx]);
                double gamma = gammaSym * sv_all[idx];
                m_particle->Rotate(beta, gamma, 0);
                if (!shadowOff) m_scattering->FormShadowBeam(outBeams);
                bool ok = m_scattering->ScatterLight(0, 0, outBeams);
                if (ok)
                    hp->PrepareBeams(outBeams, weight, chunkPrep[i]);
                else
                    chunkPrep[i].sinZenith = weight;
                batchEnergy += m_scattering->GetIncedentEnergy() * weight;
                outBeams.clear();
            }

            // Diffract selected control theta rows only, but keep all 16
            // Mueller elements. This uses the same local Mueller path as the
            // final calculation on a tiny non-uniform theta grid.
            Arr2D ctrlM(nAz + 1, ctrlRows, 4, 4);
            ctrlM.ClearArr();
            Arr2D ctrlMns(nAz + 1, ctrlRows, 4, 4);
            ctrlMns.ClearArr();

            ScatteringRange savedSphere = hp->m_sphere;
            hp->m_sphere = ctrlSphere;
            bool usedGpuCtrl = false;
            if (hp->IsGpuEnabled())
            {
                usedGpuCtrl = true;
                for (int gpuStart = 0; gpuStart < scSize; )
                {
                    int gpuBatchSize = hp->SelectGpuOrientationBatchSize(
                        chunkPrep, gpuStart, scSize - gpuStart);
                    int gpuEnd = std::min(gpuStart + gpuBatchSize, scSize);
                    if (!hp->HandleOrientationsToLocalGpu(
                            chunkPrep, gpuStart, gpuEnd - gpuStart,
                            ctrlM, ctrlMns))
                    {
                        usedGpuCtrl = false;
                        ctrlM.ClearArr();
                        ctrlMns.ClearArr();
                        break;
                    }
                    gpuStart = gpuEnd;
                }
            }

            if (!usedGpuCtrl)
            {
                std::vector<Arr2DC> localJ, localJns;
                if (hp->isCoh)
                {
                    Arr2DC tmp(nAz + 1, ctrlRows, 2, 2);
                    tmp.ClearArr();
                    localJ.push_back(tmp);
                    Arr2DC tmpNs(nAz + 1, ctrlRows, 2, 2);
                    tmpNs.ClearArr();
                    localJns.push_back(tmpNs);
                }

                for (int i = 0; i < scSize; ++i)
                {
                    if (!chunkPrep[i].beams.empty())
                        hp->HandleBeamsToLocal(chunkPrep[i], ctrlM, localJ,
                                               hp->isCoh ? &localJns : nullptr);
                    if (hp->isCoh && !localJ.empty())
                    {
                        double w = chunkPrep[i].sinZenith;
                        HandlerPO::AddToMuellerLocal(localJ, w, ctrlM,
                                                     nAz, ctrlRows - 1);
                        localJ[0].ClearArr();
                        localJns[0].ClearArr();
                    }
                }
            }
            hp->m_sphere = savedSphere;

            if (m_mirrorGamma)
                ApplyMirrorGammaMueller(ctrlM, nAz, ctrlRows - 1);

            for (int row = 0; row < ctrlRows; ++row)
            {
                matrix averaged = AzimuthAverageOutputMatrix(
                    ctrlM, ctrlSphere, nAz, row);
                double *dst = &batchCtrl[row * 16];
                for (int r = 0; r < 4; ++r)
                    for (int c = 0; c < 4; ++c)
                        dst[r * 4 + c] += averaged[r][c];
            }
        } // sub-chunks

        // MPI: reduce only THIS BATCH's control points + energy.
#ifdef USE_MPI
        if (m_mpiSize > 1)
        {
            std::vector<double> send(batchCtrl.size() + 1, 0.0);
            std::vector<double> recv(batchCtrl.size() + 1, 0.0);
            for (size_t k = 0; k < batchCtrl.size(); ++k)
                send[k] = batchCtrl[k];
            send.back() = batchEnergy;
            MPI_Allreduce(send.data(), recv.data(), (int)send.size(),
                          MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            for (size_t k = 0; k < batchCtrl.size(); ++k)
                batchCtrl[k] = recv[k];
            batchEnergy = recv.back();
        }
#endif

        for (size_t k = 0; k < ctrlWeightedSum.size(); ++k)
            ctrlWeightedSum[k] += batchCtrl[k] * batchSize;
        energyWeightedSum += batchEnergy * batchSize;

        totalOrient = batchEnd;

        // Control points from a tiny full-Mueller grid.
        double energyAvg = (totalOrient > 0) ? energyWeightedSum / totalOrient : 0;
        std::vector<double> ctrlAvg(ctrlValues, 0.0);
        for (size_t k = 0; k < ctrlAvg.size(); ++k)
            ctrlAvg[k] = (totalOrient > 0) ? ctrlWeightedSum[k] / totalOrient : 0.0;

        auto relChange = [](double current, double previous) {
            double denom = std::max(std::fabs(previous), 1e-30);
            return std::fabs(current - previous) / denom;
        };

        double dEnergy = (iter > 0) ? relChange(energyAvg, prevEnergy) : 1.0;
        double dCtrlMax = iter > 0 ? 0.0 : 1.0;
        int dCtrlMaxIdx = ctrlIdx.empty() ? 0 : ctrlIdx[0];
        int dCtrlMaxElement = 0;
        for (int row = 0; row < ctrlRows; ++row)
        {
            if (row < (int)isBackConeCtrlRow.size()
                && isBackConeCtrlRow[row])
                continue;
            int worstElement = 0;
            double d = (iter > 0)
                ? MuellerRowRelativeErrorValues(&ctrlAvg[row * 16],
                                                &prevCtrl[row * 16],
                                                &worstElement)
                : 1.0;
            if (d > dCtrlMax)
            {
                dCtrlMax = d;
                dCtrlMaxIdx = ctrlIdx[row];
                dCtrlMaxElement = worstElement;
            }
        }
        if (iter > 0 && !backConeCtrlRows.empty())
        {
            std::vector<double> coneCurrent =
                AggregateControlRows(ctrlAvg, backConeCtrlRows);
            std::vector<double> conePrevious =
                AggregateControlRows(prevCtrl, backConeCtrlRows);
            int worstElement = 0;
            double d = MuellerRowRelativeErrorValues(
                coneCurrent.data(), conePrevious.data(), &worstElement);
            if (d > dCtrlMax)
            {
                dCtrlMax = d;
                dCtrlMaxIdx = ctrlIdx[backConeCtrlRows.back()];
                dCtrlMaxElement = worstElement;
            }
        }
        double dMax = std::max(dEnergy, dCtrlMax);
        lastDMax = dMax;
        lastDCtrl = dCtrlMax;
        lastCtrlIdx = dCtrlMaxIdx;
        lastCtrlElement = dCtrlMaxElement;

        std::cout << std::fixed << std::setprecision(2);
        if (m_mpiRank == 0)
        {
            std::ostringstream line;
            line << std::fixed << std::setprecision(2);
            line << "  N=" << totalOrient << " (+" << batchSize << ")"
                 << "  dE=" << dEnergy*100 << "%"
                 << "  dMuellerCtrl=" << dCtrlMax*100 << "%"
                 << "@" << RadToDeg(hp->m_sphere.GetZenith(dCtrlMaxIdx))
                 << "deg/" << MuellerElementName(dCtrlMaxElement)
                 << "  max=" << dMax*100 << "%";
            std::cout << line.str() << std::endl;
            adaptiveLogLines.push_back(line.str() + "\n");
        }

        bool all_ok = (dMax <= eps && iter > 0);

        if (all_ok)
            convergedCount++;
        else
            convergedCount = 0;
        RecordConvergenceStep(
            "orientations", iter, totalOrient, batchSize, dMax,
            RadToDeg(hp->m_sphere.GetZenith(dCtrlMaxIdx)),
            dCtrlMaxElement, all_ok ? "pass" : "refine");

        if (convergedCount >= requiredStablePasses)
        {
            converged = true;
            if (m_mpiRank == 0)
            {
                std::ostringstream line;
                line << "Converged at N=" << totalOrient
                     << " (energy + all Mueller elements on " << ctrlIdx.size()
                     << " theta controls within "
                     << eps*100
                     << "% for " << requiredStablePasses
                     << " consecutive step(s))";
                std::cout << line.str() << std::endl;
                adaptiveLogLines.push_back(line.str() + "\n");
            }
            break;
        }

        prevEnergy = energyAvg;
        prevCtrl = ctrlAvg;
        nOrient *= 2;
        if (nOrient > maxOrient)
        {
            if (m_mpiRank == 0)
            {
                std::ostringstream line;
                if (all_ok)
                {
                    line << "WARNING: Max orientations reached (N=" << totalOrient
                         << ", limit=" << maxOrient << ") after one passing step. "
                         << "Two-step confirmation of target accuracy "
                         << eps*100 << "% was not completed.";
                }
                else
                {
                    line << "WARNING: Max orientations reached (N=" << totalOrient
                         << ", limit=" << maxOrient << "). Target accuracy "
                         << eps*100 << "% may not be achieved.";
                }
                std::cout << line.str() << std::endl;
                std::cout << "  To improve: use --maxorient " << maxOrient*2 << std::endl;
                adaptiveLogLines.push_back(line.str() + "\n");
                adaptiveLogLines.push_back("  To improve: use --maxorient " + std::to_string(maxOrient*2) + "\n");
            }
            break;
        }
    }

    if (!converged && strictConvergence)
    {
        std::ostringstream err;
        err << "ERROR: AUTOFULL did not converge to target "
            << eps * 100.0 << "% by N=" << totalOrient
            << " (last max=" << lastDMax * 100.0
            << "%, control=" << lastDCtrl * 100.0 << "% @ "
            << RadToDeg(hp->m_sphere.GetZenith(lastCtrlIdx)) << "deg/"
            << MuellerElementName(lastCtrlElement) << "). "
            << "Increase --maxorient to at least " << maxOrient * 2
            << " or loosen --autofull eps.";
        std::cerr << err.str() << std::endl;
        std::exit(2);
    }

    // =================================================================
    // FINAL PHASE: full diffraction via TraceFromSobol (re-traces).
    // Sobol is deterministic → same orientations. Phase 1 = ~5% overhead.
    // Memory = O(chunkSize), not O(totalOrient). Chunked + OpenMP + MPI.
    // =================================================================
    if (!runFinalDiffraction)
    {
        if (m_mpiRank == 0)
            std::cout << "\nFinal diffraction deferred; selected N="
                      << totalOrient << std::endl;
        return totalOrient;
    }

    if (m_mpiRank == 0)
        std::cout << "\nFinal: full diffraction with N=" << totalOrient
                  << " (re-tracing, chunked)" << std::endl;

    hp->M.ClearArr();
    hp->M_noshadow.ClearArr();
    hp->CleanJ();
    m_incomingEnergy = 0;
    hp->m_outputEnergy = 0;
    hp->m_extinctionCrossSectionOt = 0;
    hp->m_hasExtinctionOt = false;

    // TraceFromSobol handles file output, MPI reduce, and cleanup.
    // It re-traces all orientations (Sobol deterministic → same results)
    // using chunked streaming (O(chunkSize) memory).
    TraceFromSobol(totalOrient, betaSym, gammaSym);

    if (m_mpiRank == 0) {
        auto t_end = std::chrono::high_resolution_clock::now();
        double total_sec = std::chrono::duration<double>(t_end - t_start).count();
        std::cout << "Adaptive total time: " << std::fixed
                  << std::setprecision(1) << total_sec << " s" << std::endl;
        std::ostringstream log;
        log << "\n";
        for (const std::string &line : adaptiveLogLines)
            log << line;
        log << "Adaptive total time: " << std::fixed << std::setprecision(1)
            << total_sec << " s\n";
        AppendTextLog(log.str());
    }
    return totalOrient;
}

// =============================================================================
// TraceAutoFull: 3D sequential optimization n → N_phi → N_orient
// Step 1: Increase n until Q_sca converges (cheap: tracing only)
// Step 2: Increase N_phi until Q_sca converges (medium: new grid)
// Step 3: Increase N_orient until all control points converge (expensive)
// =============================================================================
static bool SameAdaptiveGrid(const ScatteringRange &left,
                             const ScatteringRange &right)
{
    if (left.nAzimuth != right.nAzimuth
        || left.nZenith != right.nZenith
        || left.isNonUniform != right.isNonUniform)
        return false;
    for (int row = 0; row <= left.nZenith; ++row)
        if (std::fabs(left.GetZenith(row) - right.GetZenith(row)) > 1e-12)
            return false;
    return true;
}

void TracerPOTotal::TraceAutoConverged(double eps, double betaSym,
                                       double gammaSym,
                                       int maxOrientOverride,
                                       bool tuneReflections,
                                       bool regularEulerFinal,
                                       ScatteringRange &conus,
                                       bool tunePhi,
                                       bool tuneTheta)
{
    HandlerPO *handler = dynamic_cast<HandlerPO*>(m_handler);
    if (!handler)
        throw std::runtime_error("automatic convergence requires HandlerPO");
    if (!(eps > 0.0 && eps < 1.0))
        throw std::invalid_argument(
            "automatic convergence tolerance must be in (0, 1)");

    const std::string mode = regularEulerFinal
        ? "diffraction-autofull"
        : (tuneReflections ? "autofull" : "auto");
    ResetConvergenceReport(mode, eps);

    const double reflectionEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.reflectionTolerance, eps);
    const double phiEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.phiTolerance, eps);
    const double thetaEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.thetaTolerance, eps);
    const double orientationEps = ResolveAdaptiveTolerance(
        m_adaptiveLimits.orientationTolerance, eps);

    if (tuneTheta
        && handler->m_sphere.nZenith + 1 < m_adaptiveLimits.minThetaPoints)
    {
        ScatteringRange startup(
            0.0, M_PI,
            tunePhi ? m_adaptiveLimits.minPhiPoints
                    : handler->m_sphere.nAzimuth,
            m_adaptiveLimits.minThetaPoints - 1);
        handler->SetScatteringSphere(startup);
    }
    else if (tunePhi
             && handler->m_sphere.nAzimuth < m_adaptiveLimits.minPhiPoints)
    {
        ScatteringRange startup = handler->m_sphere;
        startup.nAzimuth = m_adaptiveLimits.minPhiPoints;
        startup.azinuthStep = M_2PI / startup.nAzimuth;
        startup.ComputeSphereDirections(m_incidentLight);
        handler->SetScatteringSphere(startup);
    }

    int selectedReflection = m_scattering->GetMaxReflections();
    int selectedPhi = handler->m_sphere.nAzimuth;
    int selectedOrient = 0;
    int selectedBeta = 0;
    int selectedGamma = 0;
    int basePilot = std::max(
        m_adaptiveLimits.minPilotOrientations,
        std::min(256, AutoFullPilotOrientations(orientationEps)));
    ScatteringRange previousGrid = handler->m_sphere;
    int previousReflection = -1;
    int previousPhi = -1;
    int previousOrient = -1;
    int previousBeta = -1;
    int previousGamma = -1;
    bool jointStable = false;
    int pilot = basePilot;
    int jointPilotCap = m_adaptiveLimits.maxPilotOrientations;
    if (maxOrientOverride > 0)
        jointPilotCap = std::min(jointPilotCap,
                                 std::max(16, maxOrientOverride));
    basePilot = std::min(basePilot, jointPilotCap);
    pilot = basePilot;

    std::cout << "===== " << mode << ": unified convergence ====="
              << std::endl;
    std::cout << "Order: " << (tuneReflections ? "n -> " : "")
              << (tunePhi ? "N_alpha(N_phi) -> " : "N_alpha fixed -> ")
              << (tuneTheta ? "theta -> " : "theta fixed -> ")
              << "orientations; repeat until all settings stabilize" << std::endl;
    std::cout << "Targets: n=" << reflectionEps * 100.0
              << "%, alpha=" << phiEps * 100.0
              << "%, theta=" << thetaEps * 100.0
              << "%, orientations=" << orientationEps * 100.0
              << "%" << std::endl;

    const int maxJointSweeps = std::max(
        1, m_adaptiveLimits.maxJointSweeps);
    for (int sweep = 1; sweep <= maxJointSweeps; ++sweep)
    {
        std::cout << "--- joint sweep " << sweep
                  << ", pilot N=" << pilot << " ---" << std::endl;

        if (tuneReflections)
        {
            selectedReflection = TraceAdaptiveReflections(
                reflectionEps, pilot, betaSym, gammaSym,
                m_adaptiveLimits.minReflections);
        }
        if (tunePhi)
            selectedPhi = TraceAdaptivePhi(
                phiEps, pilot, betaSym, gammaSym);
        if (tuneTheta)
            TraceAdaptiveTheta(pilot, betaSym, gammaSym,
                               thetaEps, 12, true);
        conus = handler->m_sphere;

        if (regularEulerFinal)
        {
            TraceAdaptiveEuler(orientationEps, betaSym, gammaSym,
                               maxOrientOverride, selectedBeta,
                               selectedGamma, false);
            const long long count = (long long)selectedBeta * selectedGamma;
            selectedOrient = count > std::numeric_limits<int>::max()
                ? std::numeric_limits<int>::max() : (int)count;
        }
        else
        {
            selectedOrient = TraceAdaptive(
                orientationEps, betaSym, gammaSym,
                maxOrientOverride, false, true);
            selectedBeta = 0;
            selectedGamma = 0;
        }

        const int nextPilot = std::max(
            16, std::min(selectedOrient, jointPilotCap));
        const bool sameSettings = previousReflection == selectedReflection
            && previousPhi == selectedPhi
            && previousOrient == selectedOrient
            && previousBeta == selectedBeta
            && previousGamma == selectedGamma
            && SameAdaptiveGrid(previousGrid, handler->m_sphere);
        const bool pilotFixedPoint = nextPilot == pilot;
        const bool same = sameSettings || pilotFixedPoint;
        RecordConvergenceStep("joint_sweep", sweep, selectedReflection,
                              selectedPhi, same ? 0.0 : 1.0,
                              0.0, -1, same ? "pass" : "refine");
        RecordConvergenceStep("joint_orientations", sweep,
                              regularEulerFinal ? selectedBeta : selectedOrient,
                              regularEulerFinal ? selectedGamma : 0,
                              same ? 0.0 : 1.0, 0.0, -1,
                              same ? "pass" : "refine");
        if (same)
        {
            std::cout << "Joint settings accepted: "
                      << (pilotFixedPoint
                          ? "orientation pilot reached its coupled fixed point"
                          : "all selected values repeated on the refined pilot")
                      << std::endl;
            jointStable = true;
            break;
        }
        previousReflection = selectedReflection;
        previousPhi = selectedPhi;
        previousOrient = selectedOrient;
        previousBeta = selectedBeta;
        previousGamma = selectedGamma;
        previousGrid = handler->m_sphere;
        pilot = nextPilot;
    }

    if (!jointStable)
    {
        std::ostringstream message;
        message << "automatic n/phi/theta/orientation settings did not stabilize after "
                << maxJointSweeps
                << " joint sweeps; increase controller.max_joint_sweeps, adaptive limits, or tolerances";
        throw std::runtime_error(message.str());
    }

    if (regularEulerFinal)
    {
        TraceFromEulerQuadrature(selectedBeta, selectedGamma,
                                 betaSym, gammaSym);
    }
    else
    {
        RecordConvergenceStep("orientations", 0, selectedOrient, 0,
                              0.0, 0.0, -1, "selected");
        TraceFromSobol(selectedOrient, betaSym, gammaSym);
    }

    conus = handler->m_sphere;
    std::cout << "Unified convergence selected: n="
              << m_scattering->GetMaxReflections()
              << ", N_phi=" << handler->m_sphere.nAzimuth
              << ", N_theta=" << handler->m_sphere.nZenith + 1
              << std::endl;
    std::cout << "Convergence report: " << m_resultDirName
              << "_convergence.tsv" << std::endl;
}

#include "GpuSupport.h"
#include "GpuProcessLock.h"
#include "GpuAnalyticFacet.h"

#include <cstdlib>
#include <map>
#include <mutex>
#include <sstream>

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif

#ifndef MBS_GPU_BUILD_ARCH
#define MBS_GPU_BUILD_ARCH 0
#endif

#ifndef USE_CUDA
bool EvaluateAnalyticFacetGpu(const AnalyticGpuModel&,
    const std::vector<std::array<AnalyticBackscatter::Vec,3>>&,
    const std::vector<double>&,const std::vector<double>&,int,
    std::vector<double>&,std::vector<double>&,
    std::vector<AnalyticFacetAverage::Components>*,std::string*error,const PrismAzimuth::Frame*)
    { if(error)*error="binary was built without CUDA support";return false; }
bool EvaluateAnalyticAzimuthGaussianGpu(
    const std::vector<std::vector<AnalyticAzimuthGaussian::Beam>>&,
    const std::vector<double>&,const std::vector<double>&,int,
    std::vector<double>&,std::vector<double>&,
    std::vector<AnalyticAzimuthGaussian::Values>*) { return false; }
#endif

#ifdef USE_CUDA
// Each persistent worker runs many requests on the same thread. Only the
// first context initialization needs to wait for another process's GPU
// trace. A diagnostic memory read must not queue behind its aperture splits.
// Never cache a free-memory value or a failed device check.
static thread_local int initializedRuntimeDevice = -1;

// cudaGetDeviceProperties fills every attribute of a device and takes
// milliseconds; a persistent fullauto worker asked for it on every request.
// Device properties cannot change while a process runs, so keep each device's
// first successful answer. Free memory is still queried on every call.
static cudaError_t CachedDeviceProperties(cudaDeviceProp &prop, int device)
{
    static std::mutex mutex;
    static std::map<int, cudaDeviceProp> cache;
    std::lock_guard<std::mutex> lock(mutex);
    const auto found = cache.find(device);
    if (found != cache.end())
    {
        prop = found->second;
        return cudaSuccess;
    }
    const cudaError_t err = cudaGetDeviceProperties(&prop, device);
    if (err == cudaSuccess)
        cache.emplace(device, prop);
    return err;
}
#endif

bool MatchingVisibleGpuPair(const std::string& original,const std::string& destination)
{
#if defined(USE_CUDA) && defined(CUDART_VERSION) && CUDART_VERSION >= 9020
    int count = 0;
    cudaDeviceProp a, b;
    if (original == destination || cudaGetDeviceCount(&count) != cudaSuccess || count != 2
        || CachedDeviceProperties(a,0) != cudaSuccess || CachedDeviceProperties(b,1) != cudaSuccess)
        return false;
    const auto uuid = [](const cudaDeviceProp& prop) {
        static const char digits[] = "0123456789abcdef";
        std::string id = "GPU-";
        for (int i=0; i<16; ++i) {
            if (i==4 || i==6 || i==8 || i==10) id += '-';
            const unsigned byte = static_cast<unsigned char>(prop.uuid.bytes[i]);
            id += digits[byte >> 4]; id += digits[byte & 15];
        }
        return id;
    };
    // CUDA 13 removed computeMode from cudaDeviceProp. Query the attribute
    // directly and reject a handoff if either device cannot report its mode.
    int sourceMode=-1, destinationMode=-1;
    return uuid(a)==original && uuid(b)==destination && a.major==b.major && a.minor==b.minor
        && a.totalGlobalMem==b.totalGlobalMem && a.multiProcessorCount==b.multiProcessorCount
        && a.ECCEnabled==b.ECCEnabled && std::string(a.name)==b.name
        && cudaDeviceGetAttribute(&sourceMode,cudaDevAttrComputeMode,0)==cudaSuccess
        && cudaDeviceGetAttribute(&destinationMode,cudaDevAttrComputeMode,1)==cudaSuccess
        && sourceMode==cudaComputeModeDefault && destinationMode==cudaComputeModeDefault;
#else
    (void)original; (void)destination; return false;
#endif
}

bool CheckGpuRuntime(GpuDeviceInfo &info, std::string &error)
{
#ifndef USE_CUDA
    error = "binary was built without CUDA support; rebuild with make USE_CUDA=1";
    return false;
#else
    auto getEnvInt = [](const char *name, int fallback) {
        const char *value = std::getenv(name);
        if (!value || !*value)
            return fallback;
        char *end = nullptr;
        long parsed = std::strtol(value, &end, 10);
        return (end && *end == '\0' && parsed >= 0) ? (int)parsed : fallback;
    };

    int count = 0;
    cudaError_t err = cudaGetDeviceCount(&count);
    if (err != cudaSuccess)
    {
        error = std::string("cudaGetDeviceCount failed: ") + cudaGetErrorString(err);
        return false;
    }
    if (count <= 0)
    {
        error = "no CUDA devices found";
        return false;
    }

    int localRank = getEnvInt("OMPI_COMM_WORLD_LOCAL_RANK",
                    getEnvInt("MPI_LOCALRANKID",
                    getEnvInt("SLURM_LOCALID", 0)));
    int deviceId = localRank % count;

    info.visibleDevices.clear();
    for (int index = 0; index < count; ++index)
    {
        cudaDeviceProp visibleProp;
        err = CachedDeviceProperties(visibleProp, index);
        if (err != cudaSuccess)
        {
            error = std::string("cudaGetDeviceProperties failed for device ")
                + std::to_string(index) + ": " + cudaGetErrorString(err);
            return false;
        }
        GpuVisibleDeviceInfo visible;
        visible.deviceId = index;
        visible.name = visibleProp.name;
        visible.totalGlobalMem = (long long)visibleProp.totalGlobalMem;
        visible.computeMajor = visibleProp.major;
        visible.computeMinor = visibleProp.minor;
        info.visibleDevices.push_back(visible);
    }

    cudaDeviceProp prop;
    err = CachedDeviceProperties(prop, deviceId);
    if (err != cudaSuccess)
    {
        error = std::string("cudaGetDeviceProperties failed: ") + cudaGetErrorString(err);
        return false;
    }

    err = cudaSetDevice(deviceId);
    if (err != cudaSuccess)
    {
        error = std::string("cudaSetDevice failed: ") + cudaGetErrorString(err);
        return false;
    }
    // Development experiment: how the host thread waits for the GPU
    // (MBSDEV_GPU_SYNC=spin|yield|blocking; unset keeps the CUDA default,
    // which spins when there are more CPU cores than GPUs).
    if (const char *sync = std::getenv("MBSDEV_GPU_SYNC"))
    {
        const std::string mode(sync);
        const unsigned flags = mode == "blocking" ? cudaDeviceScheduleBlockingSync
            : mode == "yield" ? cudaDeviceScheduleYield
            : mode == "spin" ? cudaDeviceScheduleSpin : cudaDeviceScheduleAuto;
        err = cudaSetDeviceFlags(flags);
        if (err != cudaSuccess)
        {
            error = std::string("cudaSetDeviceFlags failed: ") + cudaGetErrorString(err);
            return false;
        }
    }

    if (initializedRuntimeDevice != deviceId)
    {
        GpuProcessLock processLock(deviceId);
        err = cudaFree(0);
        if (err != cudaSuccess)
        {
            error = std::string("CUDA context initialization failed: ") + cudaGetErrorString(err);
            return false;
        }
    }
    size_t freeBytes = 0;
    size_t totalBytes = 0;
    err = cudaMemGetInfo(&freeBytes, &totalBytes);
    if (err != cudaSuccess)
    {
        initializedRuntimeDevice = -1;
        error = std::string("cudaMemGetInfo failed: ") + cudaGetErrorString(err);
        return false;
    }
    initializedRuntimeDevice = deviceId;

    int runtimeVersion = 0;
    int driverVersion = 0;
    cudaRuntimeGetVersion(&runtimeVersion);
    cudaDriverGetVersion(&driverVersion);

    info.deviceId = deviceId;
    info.name = prop.name;
    info.totalGlobalMem = (long long)prop.totalGlobalMem;
    info.freeGlobalMem = (long long)freeBytes;
    info.computeMajor = prop.major;
    info.computeMinor = prop.minor;
    info.runtimeVersion = runtimeVersion;
    info.driverVersion = driverVersion;
    info.buildArch = MBS_GPU_BUILD_ARCH;
    info.visibleDeviceCount = count;
    return true;
#endif
}

bool QueryActiveGpuMemory(long long &freeBytes, long long &totalBytes,
                          std::string &error)
{
#ifndef USE_CUDA
    freeBytes = 0;
    totalBytes = 0;
    error = "CUDA support is not compiled into this binary";
    return false;
#else
    // Startup and final resource reports inspect an active context. No
    // trace workspace is allocated here. Actual trace launches retain
    // their per-device process lock.
    size_t freeValue = 0;
    size_t totalValue = 0;
    const cudaError_t err = cudaMemGetInfo(&freeValue, &totalValue);
    if (err != cudaSuccess)
    {
        initializedRuntimeDevice = -1;
        error = std::string("cudaMemGetInfo failed: ") + cudaGetErrorString(err);
        return false;
    }
    freeBytes = (long long)freeValue;
    totalBytes = (long long)totalValue;
    error.clear();
    return true;
#endif
}

int VisibleGpuDeviceCount()
{
#ifndef USE_CUDA
    return 0;
#else
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess ? count : 0;
#endif
}

bool QueryVisibleGpuMemory(int device,long long& freeBytes,long long& totalBytes,std::string& error){
#ifndef USE_CUDA
    (void)device;freeBytes=totalBytes=0;error="CUDA support is not compiled";return false;
#else
    int previous=0;cudaGetDevice(&previous);const auto selected=cudaSetDevice(device);
    if(selected!=cudaSuccess){error=cudaGetErrorString(selected);return false;}
    size_t freeValue=0,totalValue=0;const auto result=cudaMemGetInfo(&freeValue,&totalValue);cudaSetDevice(previous);
    if(result!=cudaSuccess){error=cudaGetErrorString(result);return false;}
    freeBytes=freeValue;totalBytes=totalValue;error.clear();return true;
#endif
}

// Same as QueryVisibleGpuMemory, for a process that holds no CUDA state yet
// (the fullauto controller before it starts workers): reading free memory
// creates a CUDA context, which would otherwise keep a few hundred MiB of the
// card for the whole run, and on an exclusive-process GPU would lock the
// workers out. The context is destroyed again here. The previous device is
// not selected again: since CUDA 12 cudaSetDevice creates that device's
// context at once.
bool QueryVisibleGpuMemoryTransient(int device,long long& freeBytes,long long& totalBytes,std::string& error){
#ifndef USE_CUDA
    (void)device;freeBytes=totalBytes=0;error="CUDA support is not compiled";return false;
#else
    const auto selected=cudaSetDevice(device);
    if(selected!=cudaSuccess){error=cudaGetErrorString(selected);return false;}
    size_t freeValue=0,totalValue=0;const auto result=cudaMemGetInfo(&freeValue,&totalValue);
    cudaDeviceReset();
    initializedRuntimeDevice = -1;
    if(result!=cudaSuccess){error=cudaGetErrorString(result);return false;}
    freeBytes=freeValue;totalBytes=totalValue;error.clear();return true;
#endif
}

// True when several processes may use the device at once (the default compute
// mode). Exclusive-process and prohibited modes refuse a second worker. Reads a
// device attribute only, so no CUDA context is created.
bool VisibleGpuAllowsSharedProcesses(int device){
#ifndef USE_CUDA
    (void)device;return false;
#else
    int mode=-1;
    return cudaDeviceGetAttribute(&mode,cudaDevAttrComputeMode,device)==cudaSuccess&&mode==cudaComputeModeDefault;
#endif
}

std::string FormatGpuInfo(const GpuDeviceInfo &info)
{
    std::ostringstream out;
    out << "CUDA device " << info.deviceId << ": " << info.name
        << ", cc " << info.computeMajor << "." << info.computeMinor
        << ", memory " << (info.totalGlobalMem / (1024LL * 1024LL)) << " MiB"
        << ", free " << (info.freeGlobalMem / (1024LL * 1024LL)) << " MiB";
    if (info.visibleDeviceCount > 1)
        out << ", visible devices " << info.visibleDeviceCount
            << " (auto multi-GPU)";
    if (info.buildArch > 0)
        out << ", build sm_" << info.buildArch;
    if (info.runtimeVersion > 0 || info.driverVersion > 0)
        out << ", CUDA runtime " << info.runtimeVersion
            << ", driver " << info.driverVersion;
    if (!info.visibleDevices.empty())
    {
        out << "\nVisible CUDA devices:";
        for (const GpuVisibleDeviceInfo &device : info.visibleDevices)
        {
            out << "\n  [" << device.deviceId << "] " << device.name
                << ", cc " << device.computeMajor << "." << device.computeMinor
                << ", " << device.totalGlobalMem / (1024LL * 1024LL)
                << " MiB";
        }
    }
    return out.str();
}

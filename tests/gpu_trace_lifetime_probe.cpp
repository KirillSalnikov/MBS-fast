// Link against the actual CUDA tracer. Count successful calls instead of free
// device memory: other calculations can legitimately be using the same card.
#include <cuda_runtime.h>
#include "GpuTraceSupport.h"
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>

struct Counts {
    std::atomic<int> made{0}, released{0};
    bool balanced() const { return made.load() == released.load(); }
};
static Counts device, pinned, streams, events;

#define COUNT_CREATE(name, type, group) \
    extern "C" cudaError_t __real_##name(type *p, size_t n); \
    extern "C" cudaError_t __wrap_##name(type *p, size_t n) { \
        const auto rc = __real_##name(p, n); \
        if (rc == cudaSuccess && *p) ++group.made; \
        return rc; \
    }
#define COUNT_RELEASE(name, type, group) \
    extern "C" cudaError_t __real_##name(type p); \
    extern "C" cudaError_t __wrap_##name(type p) { \
        const auto rc = __real_##name(p); \
        if (rc == cudaSuccess && p) ++group.released; \
        return rc; \
    }
COUNT_CREATE(cudaMalloc, void *, device)
COUNT_CREATE(cudaMallocHost, void *, pinned)
COUNT_RELEASE(cudaFree, void *, device)
COUNT_RELEASE(cudaFreeHost, void *, pinned)
COUNT_RELEASE(cudaStreamDestroy, cudaStream_t, streams)
COUNT_RELEASE(cudaEventDestroy, cudaEvent_t, events)
#undef COUNT_CREATE
#undef COUNT_RELEASE

extern "C" cudaError_t __real_cudaStreamCreateWithFlags(cudaStream_t *, unsigned);
extern "C" cudaError_t __wrap_cudaStreamCreateWithFlags(cudaStream_t *s, unsigned flags) {
    auto rc = __real_cudaStreamCreateWithFlags(s, flags);
    if (rc == cudaSuccess) ++streams.made;
    return rc;
}
extern "C" cudaError_t __real_cudaEventCreate(cudaEvent_t *);
extern "C" cudaError_t __wrap_cudaEventCreate(cudaEvent_t *e) {
    auto rc = __real_cudaEventCreate(e);
    if (rc == cudaSuccess) ++events.made;
    return rc;
}

static bool batch() {
    Beam beam;
    beam.SetTracingParams(0, 0, Location::In);
    beam.direction = Point3f(0, 0, 1);
    beam.AddVertex(Point3f(0, 0, 0));
    beam.AddVertex(Point3f(1, 0, 0));
    beam.AddVertex(Point3f(0, 1, 0));
    Facet facets[9];
    for (int k = 0; k < 9; ++k) {
        facets[k].AddVertex(Point3f(0, 0, k));
        facets[k].AddVertex(Point3f(1, 0, k));
        facets[k].AddVertex(Point3f(0, 1, k));
        facets[k].SetNormal();
        facets[k].SetCenter();
    }
    const int count = 128;
    std::vector<IntArray> ids(count);
    std::vector<std::vector<unsigned char>> masks(count);
    std::vector<GpuTraceBeamFacets> input(count);
    for (int i = 0; i < count; ++i) {
        for (int j = 1; j <= 8; ++j) ids[i].Add(j);
        input[i].beam = &beam;
        input[i].facetIds = &ids[i];
        input[i].mayIntersect = &masks[i];
        input[i].sortedOnGpu = nullptr;
    }
    GpuTraceInvalidateFacetCache();
    if (!GpuTracePrepareBeamFacetBatch(facets, 10.0, input)) return false;
    const int first = device.made;
    return GpuTracePrepareBeamFacetBatch(facets, 10.0, input) && device.made == first;
}

int main() {
    setenv("MBS_GPU_TRACE_TIMING", "1", 1);
    setenv("MBS_GPU_TRACE_NONBLOCKING_STREAM", "1", 1);
    setenv("MBS_GPU_TRACE_MIN_CANDIDATES", "1024", 1);
    for (int i = 0; i < 16; ++i) {
        bool ok = false;
        std::thread producer([&] { ok = batch(); });
        producer.join();
        if (!ok) { std::fprintf(stderr, "trace test failed at worker %d\n", i); return 2; }
    }
    std::printf("created/released device=%d/%d pinned=%d/%d streams=%d/%d events=%d/%d\n",
        int(device.made), int(device.released), int(pinned.made), int(pinned.released),
        int(streams.made), int(streams.released), int(events.made), int(events.released));
    return device.made >= 32 && pinned.made >= 16 && streams.made == 16 &&
           events.made == 48 && device.balanced() && pinned.balanced() &&
           streams.balanced() && events.balanced() ? 0 : 1;
}

// Include the same packing and diffraction code as the FullAuto executable.
#if defined(MBS_GPU_PHASE_DS) && !defined(MBS_GPU_DS_LEGACY_PHASE) && !defined(MBS_GPU_LOCAL_PHASE_EDGES)
#ifndef MBS_GPU_PO_CONTOUR
#define MBS_GPU_PO_CONTOUR
#endif
#endif
#include "cuda/GpuDiffraction.cu"
#include "Hexagonal.h"
#include "TracerPO.h"
#include "Scattering.h"
#include <memory>
#include <omp.h>
#include <algorithm>
#include <cstdlib>

template <int Max>
static inline void prepare_po(const PreparedBeam &b,int i,double k,GpuCompactBeam<Max> &out) {
    pack_prepared_gpu_compact_beam(b,i,1.,1.,false,k,k,0.,out);
}

static_assert(sizeof(GpuReal) == sizeof(float), "The Jones worker protocol uses FP32");
namespace {
void check(cudaError_t e) {
    if (e != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(e));
}
template <class T> struct Buffer {
    T *p = nullptr;
    size_t size = 0;
    void reserve(size_t n) {
        if (size >= n)
            return;
        check(cudaFree(p));
        p = nullptr;
        check(cudaMalloc((void **)&p, n * sizeof(T)));
        size = n;
    }
    void upload(const std::vector<T> &data) {
        reserve(data.size());
        if (!data.empty())
            check(cudaMemcpy(p, data.data(), data.size() * sizeof(T), cudaMemcpyHostToDevice));
    }
    ~Buffer() { cudaFree(p); }
};
struct Frame {
    GpuReal cb, sb, cg, sg;
};
struct Detector {
    GpuReal x, y, z, fx, fy, fz;
};
__device__ void rotate(const Frame &r, GpuReal x, GpuReal y, GpuReal z, GpuReal &a, GpuReal &b,
                       GpuReal &c) {
    GpuReal t = r.cg * x - r.sg * y;
    a = r.cb * t + r.sb * z;
    b = r.sg * x + r.cg * y;
    c = -r.sb * t + r.cb * z;
}
template <int Max>
__device__ __forceinline__ bool contribution(const GpuCompactBeam<Max> &b, GpuReal x, GpuReal y, GpuReal z,
                                             GpuReal u, GpuReal v, GpuReal w, GpuReal tx, GpuReal ty,
                                             GpuReal tz, GpuReal k, GpuReal wave, GpuReal *a) {
    return compute_beam_jones_context_limited_gpu<GpuCompactBeam<Max>, Max, true>(
        b, x, y, 1, -z, x, y, z, u, v, w, tx, ty, tz, k, k * k, 1e9 * DBL_EPSILON, 1e6 * DBL_EPSILON, 0,
        -wave / (4 * M_PI * M_PI), 0, 1 / wave, 0, 1, a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]);
}
// Allow up to 72 registers per thread on GA102 to limit spills in the edge loop.
template <int Max>
__global__ void __launch_bounds__(128, 7)
    jones_kernel(const GpuCompactBeam<Max> *__restrict__ beams, const int *offsets, const Frame *frames,
                 const Detector *grid, int count, GpuReal wave, GpuReal k, GpuReal *dst) {
    int q = blockIdx.x * blockDim.x + threadIdx.x, i = blockIdx.y;
    if (q >= count)
        return;
    const auto &r = frames[i];
    const auto &g = grid[q];
    GpuReal x, y, z, u, v, w, tx, ty, tz;
    rotate(r, g.x, g.y, g.z, x, y, z);
    rotate(r, g.fx, g.fy, g.fz, u, v, w);
    transverse_basis_gpu(u, v, w, x, y, z, tx, ty, tz);
    GpuReal j[8] = {};
    for (int b = offsets[i]; b < offsets[i + 1]; ++b) {
        GpuReal a[8];
        // The primitive only uses cp,sp multiplied by sin(theta).
        // Pass x,y,1 to avoid a pole singularity in the particle frame.
        const auto &beam = beams[b];
        const bool ok = contribution(beam, x, y, z, u, v, w, tx, ty, tz, k, wave, a);
        if (ok) {
#pragma unroll
            for (int t = 0; t < 8; ++t)
                j[t] += a[t];
        }
    }
#pragma unroll
    for (int t = 0; t < 8; ++t)
        dst[(i * count + q) * 8 + t] = j[t];
}
template <class T> void read_all(T *p, size_t n) {
    if (fread(p, sizeof(T), n, stdin) != n)
        throw std::runtime_error("short input");
}
template <class T> void send(const T *p, size_t n) {
    if (fwrite(p, sizeof(T), n, stdout) != n || fflush(stdout) != 0)
        throw std::runtime_error("short output");
}
struct Worker {
    Hexagonal particle;
    TracerPO tracer;
    HandlerPO handler;
    std::vector<Beam> rays;
    Worker(double height, double diameter, double ri, double wave, int depth)
        : particle(::complex(ri, 0), diameter, height), tracer(&particle, depth, ""),
          handler(&particle, &tracer.m_incidentLight, 0, wave) {
        handler.isCoh = true;
        tracer.SetHandler(&handler);
    }
    void prepare(double beta, double gamma, PreparedOrientation &o) {
        particle.Rotate(beta, gamma, 0);
        rays.clear();
        tracer.m_scattering->FormShadowBeam(rays);
        tracer.m_scattering->ScatterLight(beta, gamma, rays);
        handler.PrepareBeams(rays, 1., o);
    }
};
} // namespace
int main(int argc, char **argv) try {
    if (argc != 9 && argc != 10)
        return 2;
    const double height = atof(argv[1]), diameter = atof(argv[2]), ri = atof(argv[3]),
                 wave = atof(argv[4]);
    const int depth = atoi(argv[5]), max_batch = atoi(argv[6]), nd = atoi(argv[7]), ipc = atoi(argv[8]);
    if (max_batch < 1 || max_batch > 4096 || nd < 1 || int64_t(nd) * max_batch > INT_MAX / 8)
        return 3;
    const double k = 2 * M_PI / wave;
    // The CLI imports PyTorch while this process initializes CUDA.
    check(cudaFree(nullptr));
    std::vector<Detector> grid(nd);
    read_all(grid.data(), nd);
    Buffer<Detector> dg;
    dg.upload(grid);
    Buffer<GpuReal> output;
    output.reserve(size_t(max_batch) * nd * 8);
    if (ipc) {
        cudaIpcMemHandle_t handle;
        check(cudaIpcGetMemHandle(&handle, output.p));
        send(&handle, 1);
    }
    std::vector<std::unique_ptr<Worker>> workers;
    const int threads = std::min(max_batch, omp_get_max_threads());
    for (int i = 0; i < threads; ++i)
        workers.emplace_back(new Worker(height, diameter, ri, wave, depth));
    if (argc == 10)
        for (auto &worker : workers)
            worker->handler.m_beamCutoffImportanceRel = atof(argv[9]);
    std::vector<PreparedOrientation> o(max_batch);
    Buffer<GpuCompactBeam<8>> db;
    Buffer<GpuCompactBeam<32>> large;
    // Keep an identical 32-vertex path for a batch containing any larger
    // polygon and for regression comparisons of both layouts.
    const bool forceWide = std::getenv("PO_CUDA_WIDE") != nullptr;
    bool compact;
    Buffer<Frame> df;
    Buffer<int> di;
    std::vector<GpuCompactBeam<8>> beams;
    std::vector<GpuCompactBeam<32>> wide;
    std::vector<GpuReal> host;
    std::vector<double> dirs;
    std::vector<Frame> frames;
    std::vector<int> offsets;
    // A negative IPC count promises one more batch. Positive counts retain
    // the original one-request protocol (also used for host output).
    auto prepare = [&](int count) {
        if (!count || count > max_batch || count < -max_batch || (count < 0 && !ipc))
            throw std::runtime_error("invalid PO batch size");
        const int n = std::abs(count);
        dirs.resize(n * 2);
        read_all(dirs.data(), dirs.size());
        frames.resize(n);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
        for (int i = 0; i < n; ++i) {
            double beta = M_PI - dirs[2 * i], gamma = -dirs[2 * i + 1];
            workers[omp_get_thread_num()]->prepare(beta, gamma, o[i]);
            frames[i] = {(GpuReal)cos(beta), (GpuReal)sin(beta), (GpuReal)cos(gamma),
                         (GpuReal)sin(gamma)};
        }
        offsets.resize(n + 1);
        offsets[0] = 0;
        compact = !forceWide;
        for (int i = 0; i < n; ++i) {
            for (const auto &b : o[i].beams) {
                if (!b.edgeData.valid || b.edgeData.nVertices < 3 || b.edgeData.nVertices > 32)
                    throw std::runtime_error("unsupported aperture");
                if (b.edgeData.nVertices > 8)
                    compact = false;
            }
            offsets[i + 1] = offsets[i] + o[i].beams.size();
        }
        if (compact)
            beams.resize(offsets.back());
        else
            wide.resize(offsets.back());
#pragma omp parallel for num_threads(threads)
        for (int i = 0; i < n; ++i) {
            int pos = offsets[i];
            if (compact) {
                for (const auto &b : o[i].beams)
                    prepare_po(b, i, k, beams[pos++]);
            } else {
                for (const auto &b : o[i].beams)
                    prepare_po(b, i, k, wide[pos++]);
            }
        }
    };
    int count;
    while (fread(&count, sizeof(int), 1, stdin) == 1 && count) {
        prepare(count);
        for (;;) {
            const int n = std::abs(count);
            df.upload(frames);
            di.upload(offsets);
            const dim3 blocks((nd + 127) / 128, n);
            if (compact) {
                db.upload(beams);
                jones_kernel<<<blocks, 128>>>(db.p, di.p, df.p, dg.p, nd, wave, k, output.p);
            } else {
                large.upload(wide);
                jones_kernel<<<blocks, 128>>>(large.p, di.p, df.p, dg.p, nd, wave, k, output.p);
            }
            check(cudaGetLastError());
            // The input buffers have already been uploaded. Reuse host memory
            // while diffraction runs. The device output is still owned by
            // this batch until the consumer confirms its IPC copy.
            int next = 0;
            if (count < 0) {
                if (fread(&next, sizeof(next), 1, stdin) != 1) {
                    // Closing a series early can leave this launch in flight.
                    check(cudaDeviceSynchronize());
                    if (feof(stdin))
                        return 0;
                    throw std::runtime_error("cannot read next PO batch");
                }
                prepare(next);
            }
            check(cudaDeviceSynchronize());
            if (ipc)
                send(&n, 1);
            else {
                host.resize(size_t(n) * nd * 8);
                check(cudaMemcpy(host.data(), output.p, host.size() * sizeof(GpuReal),
                                 cudaMemcpyDeviceToHost));
                send(host.data(), host.size());
            }
            if (!next)
                break;
            unsigned char ack = 0;
            if (fread(&ack, 1, 1, stdin) != 1 && feof(stdin))
                return 0; // consumer stopped between batches
            if (ack != 1)
                throw std::runtime_error("invalid PO copy acknowledgement");
            count = next;
        }
    }
    return 0;
} catch (const std::exception &e) {
    fprintf(stderr, "PO CUDA: %s\n", e.what());
    return 1;
}

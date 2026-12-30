// Include the same packing and diffraction code as the FullAuto executable.
#if defined(MBS_GPU_PHASE_DS) && !defined(MBS_GPU_DS_LEGACY_PHASE) && !defined(MBS_GPU_LOCAL_PHASE_EDGES)
#ifndef MBS_GPU_PO_CONTOUR
#define MBS_GPU_PO_CONTOUR
#endif
#endif
#include "cuda/GpuDiffraction.cu"
#include "po_particle.h"
#include "TracerPO.h"
#include "Scattering.h"
#include "po_field.h"
#include <limits>
#include <exception>
#include <memory>
#include <omp.h>
#include <algorithm>
#include <cstdlib>
#include <functional>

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
#if defined(MBS_GPU_DS_FUSED_PHASE) && defined(MBS_GPU_PO_CONTOUR)
// With |detector|, |frame| and |axes| components <= 1.01, the rotated
// components are bounded by (3.1, 2.1, 3.1), so |A|,|B| < 10. For scaled
// coordinates <= 2048 each product is < 20480 and the complete phase
// is < 65536. The dot2 residual is < .004, the normalized centre residual
// < .001 and the final TwoSum residual < .002. Even together they are
// well inside po_sincos's 1/16 low-word limit. Check once per beam.
bool bounded_beam(const GpuCompactBeam<8> &b) {
    for (float v : {b.horAx,b.horAy,b.horAz,b.verAx,b.verAy,b.verAz,b.bdx,b.bdy})
        if (!(fabsf(v) <= 1.01f))
            return false;
    for (float v : {b.cenx,b.ceny,b.cenz})
        if (!(fabsf(v) <= 2048.f))
            return false;
    for (int j = 0; j < b.nVertices; ++j)
        if (!(fabsf(b.x[j]) <= 2048.f && fabsf(b.y[j]) <= 2048.f))
            return false;
    if (b.contour.paired)
        for (float v : {b.contour.mx,b.contour.my,b.contour.mxx,b.contour.myy})
            if (!(fabsf(v) <= 2048.f))
                return false;
    return true;
}
#endif
template <bool Bounded, int Max>
__device__ __forceinline__ bool contribution(const GpuCompactBeam<Max> &b, GpuReal x, GpuReal y, GpuReal z,
                                             GpuReal u, GpuReal v, GpuReal w, GpuReal tx, GpuReal ty,
                                             GpuReal tz, GpuReal k, GpuReal wave, GpuReal *a) {
    return compute_beam_jones_context_limited_gpu<GpuCompactBeam<Max>, Max, true, 0, Bounded>(
        b, x, y, 1, -z, x, y, z, u, v, w, tx, ty, tz, k, k * k, 1e9 * DBL_EPSILON, 1e6 * DBL_EPSILON, 0,
        -wave / (4 * M_PI * M_PI), 0, 1 / wave, 0, 1, a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]);
}
// One CTA handles 128 detectors of a single incidence. Every lane uses
// the same beams in the same order: stage their geometry once per CTA.
// Keep the global-memory kernel for wide polygons and A/B comparisons.
template <int Max, int Shared = 0, bool Bounded = false>
__global__ void __launch_bounds__(128, (Shared ? 6 : 7))
    jones_kernel(const GpuCompactBeam<Max> *__restrict__ beams, const int *offsets, const Frame *frames,
                 const Detector *grid, int count, GpuReal wave, GpuReal k, GpuReal *dst) {
    int q = blockIdx.x * blockDim.x + threadIdx.x, i = blockIdx.y;
    const bool valid = q < count;
    if (!Shared && !valid)
        return;
    // The final partial CTA still has to participate in both barriers.
    if (!valid)
        q = 0;
    using Beam = GpuCompactBeam<Max>;
    static_assert(sizeof(Beam) % sizeof(unsigned) == 0, "unaligned beam");
    constexpr int words = sizeof(Beam) / sizeof(unsigned);
    __shared__ __align__(16) unsigned scratch[Shared ? Shared * words : 1];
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
        constexpr int stride = Shared ? Shared : 1;
        const int slot = (b - offsets[i]) % stride;
        if (Shared && !slot) {
            __syncthreads();
            const int size = min(offsets[i + 1] - b, Shared) * words;
            const auto *src = reinterpret_cast<const unsigned char *>(beams + b);
            for (int j = threadIdx.x; j < size; j += blockDim.x)
                memcpy(scratch + j, src + j * sizeof(unsigned), sizeof(unsigned));
            __syncthreads();
        }
        const auto &beam = Shared ? reinterpret_cast<const Beam *>(scratch)[slot] : beams[b];
        // The packer accepts polygons only. Make this bound visible to
        // the compiler so the unused degenerate contour fallback drops out.
        if (Shared && beam.nVertices < 3)
            continue;
        const bool ok = contribution<Bounded>(beam, x, y, z, u, v, w, tx, ty, tz, k, wave, a);
        if (ok) {
#pragma unroll
            for (int t = 0; t < 8; ++t)
                j[t] += a[t];
        }
    }
    if (!valid)
        return;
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
// The compact kernel uses at most 32 edges. Evaluate larger apertures from
// the original polygon and add complex fields before the SO(3) contraction.
// The CUDA wire format is twice the Jones amplitude. CudaSource._receive
// divides the entire batch by two, including these CPU-normalized terms.
__global__ void add_apertures(GpuReal *row, const GpuReal *extra, int n) {
    int q = blockIdx.x * blockDim.x + threadIdx.x;
    if (q < n)
        row[q] += 2.f * extra[q];
}
#include "go_ray.cuh"
struct JonesHandler : po_field::Field {
    using po_field::Field::Field;
    using HandlerPO::ApplyPreparedFallback;
};
struct Worker {
    std::unique_ptr<Particle> particle;
    TracerPO tracer;
    JonesHandler handler;
    std::vector<Beam> rays;
    const bool matched;
    Worker(int argc, char **argv, double wave, int depth, bool pair, bool strict)
        : particle(po_particle::create(argc, argv, 9)), tracer(particle.get(), depth, ""),
          handler(particle.get(), &tracer.m_incidentLight, 0, wave),
          matched(po_particle::matched(argc, argv, 9)) {
        handler.isCoh = true;
        po_particle::absorption(handler, argc, argv, 9);
        tracer.SetHandler(&handler);
        if (strict && (particle->nFacets != 8 && particle->nFacets != 18))
            throw std::invalid_argument("Strict surface requires type 1 or 10");
        if (strict || (pair && particle->nFacets == 18))
            tracer.m_scattering->restriction = std::numeric_limits<double>::infinity();
        if (pair) {
            const bool extended = argc > 10;
            const double n = std::atof(argv[3]);
            if (depth < 1 || depth > 30 || !(n >= 1.) || !std::isfinite(n) ||
                (argc > 9 && std::atof(argv[9]) != 0.) ||
                (particle->nFacets != 8 && particle->nFacets != 18) ||
                (extended && (argc < 17 || std::atof(argv[11]) != 0. ||
                              std::strcmp(argv[15], "--particle") ||
                              (std::atof(argv[16]) != 1. && std::atof(argv[16]) != 10.))))
                throw std::invalid_argument("Surface pairs require type 1 or 10, real n>=1, no cutoff, depth 1..30");
            tracer.m_scattering->SetTrackIdsRequired(true);
        }
    }
    void prepare(double beta, double gamma, PreparedOrientation &o, po_field::Row *delta, bool strict) {
        if (matched)
            return; // All slots stay empty for this material.
        particle->Rotate(beta, gamma, 0);
        rays.clear();
        tracer.m_scattering->FormShadowBeam(rays);
        if (!tracer.m_scattering->ScatterLight(beta, gamma, rays) && (delta || strict))
            throw std::runtime_error("Incomplete set of surface rays");
        handler.PrepareBeams(rays, 1., o);
        if (delta)
            *delta = po_field::reciprocal_increment(handler, o, rays, particle->nFacets);
    }
};
} // namespace
int main(int argc, char **argv) try {
    const double traceJones = po_particle::takeTraceJones(argc, argv);
    using coherent_go::Profile;
    double po_power = -1.;
    if (argc > 2 && !std::strcmp(argv[1], "--po-power")) {
        char *end = nullptr;
        po_power = std::strtod(argv[2], &end);
        if (end == argv[2] || *end || !(po_power >= 0. && po_power <= 1.))
            throw std::invalid_argument("PO power fraction must be in [0,1]");
        argc -= 2;
        argv += 2;
    }
    Profile profile = Profile::Full;
    if (argc > 1 && !std::strcmp(argv[1], "--go-packet"))
        profile = Profile::Ray;
    else if (argc > 1 && !std::strcmp(argv[1], "--moment-gaussian"))
        profile = Profile::Gaussian;
    else if (argc > 1 && !std::strcmp(argv[1], "--moment-sinc"))
        profile = Profile::Sinc;
    const bool moments = profile == Profile::Gaussian || profile == Profile::Sinc;
    const bool rays = profile == Profile::Ray;
    if ((po_power >= 0. && profile == Profile::Full) || (moments && po_power < 0.))
        throw std::invalid_argument("Missing aperture profile or PO power budget");
    const bool paired = argc > 1 && !std::strcmp(argv[1], "--surface-paired");
    const bool strict = argc > 1 && !std::strcmp(argv[1], "--surface-strict");
    if (paired || strict || moments || rays) {
        ++argv;
        --argc;
    }
    if (!po_particle::valid(argc, argv, 9))
        return 2;
    const double wave = atof(argv[4]);
    const int depth = atoi(argv[5]), max_batch = atoi(argv[6]), nd = atoi(argv[7]), ipc = atoi(argv[8]);
    if (max_batch < 1 || max_batch > 4096 || nd < 1 || int64_t(nd) * max_batch > INT_MAX / 8)
        return 3;
    if (moments || rays) {
        const double index = std::atof(argv[3]);
        if (!(wave > 0) || !std::isfinite(wave) || !std::isfinite(index) || index < 1 ||
            (argc > 10 && (argc < 17 || std::atof(argv[11]) != 0. ||
                           std::strcmp(argv[15], "--particle") ||
                           (std::atof(argv[16]) != 1. && std::atof(argv[16]) != 10.))))
            throw std::invalid_argument("Ray packets require a type 1 or 10 column and real n >= 1");
    }
    if (paired && !ipc)
        throw std::invalid_argument("Surface pairs require CUDA IPC");
    const double k = 2 * M_PI / wave;
    // The CLI imports PyTorch while this process initializes CUDA.
    check(cudaFree(nullptr));
    std::vector<Detector> grid(nd);
    read_all(grid.data(), nd);
    Buffer<Detector> dg;
    dg.upload(grid);
    coherent_go::Batch<coherent_go::Packet> packets(moments ? max_batch : 0);
    coherent_go::Batch<coherent_go::Ray> angular(rays ? max_batch : 0);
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
        workers.emplace_back(new Worker(argc, argv, wave, depth, paired, strict));
    if (traceJones && paired) throw std::invalid_argument("Paired paths require an uncut trace");
    if (traceJones)
        for (auto &worker : workers)
            worker->tracer.m_scattering->m_traceCutoffJRel = traceJones;
    if (argc >= 10)
        for (auto &worker : workers)
            worker->handler.m_beamCutoffImportanceRel = atof(argv[9]);
    std::vector<PreparedOrientation> o(max_batch);
    // The following packet is traced before the current acknowledgment.
    // Keep distinct tiny host buffers. No second aperture pass is needed.
    std::vector<po_field::Row> patches(paired ? max_batch : 0), pending(patches.size());
    std::vector<std::exception_ptr> failures(max_batch);
    Buffer<GpuCompactBeam<8>> db;
    Buffer<GpuCompactBeam<32>> large;
    // Keep an identical 32-vertex path for a batch containing any larger
    // polygon and for regression comparisons of both layouts.
    const bool forceWide = std::getenv("PO_CUDA_WIDE") != nullptr;
    const bool stageBeams = std::getenv("PO_CUDA_GLOBAL_BEAMS") == nullptr;
#if defined(MBS_GPU_DS_FUSED_PHASE) && defined(MBS_GPU_PO_CONTOUR)
    const bool boundedGrid = stageBeams && !std::getenv("PO_CUDA_GENERIC_PHASE") &&
        std::all_of(grid.begin(), grid.end(), [](const Detector &g) {
            return fabsf(g.x) <= 1.01f && fabsf(g.y) <= 1.01f && fabsf(g.z) <= 1.01f;
        });
#endif
    bool compact;
    Buffer<Frame> df;
    Buffer<int> di;
    std::vector<GpuCompactBeam<8>> beams;
    std::vector<GpuCompactBeam<32>> wide;
    std::vector<GpuReal> host;
    std::vector<double> dirs;
    std::vector<Frame> frames;
    std::vector<int> offsets;
    std::vector<int> exceptional;
    std::vector<GpuReal> extra;
    Buffer<GpuReal> de;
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
            try {
                workers[omp_get_thread_num()]->prepare(beta, gamma, o[i], paired ? &patches[i] : nullptr, strict);
                if (moments)
                    packets.split(i, o[i], {beta, gamma}, wave, po_power);
                if (rays)
                    angular.split(i, o[i], {beta, gamma}, wave, po_power);
            } catch (...) {
                failures[i] = std::current_exception();
            }
            frames[i] = {(GpuReal)cos(beta), (GpuReal)sin(beta), (GpuReal)cos(gamma),
                         (GpuReal)sin(gamma)};
        }
        for (int i = 0; i < n; ++i)
            if (failures[i])
                std::rethrow_exception(failures[i]);
        offsets.resize(n + 1);
        offsets[0] = 0;
        exceptional.clear();
        if (moments)
            packets.gather(n, threads, o);
        if (rays)
            angular.gather(n, threads, o);
        compact = !forceWide;
        for (int i = 0; i < n; ++i) {
            int packed = 0;
            for (const auto &b : o[i].beams) {
                if (!b.edgeData.valid && b.fallback)
                    continue;
                if (!b.edgeData.valid || b.edgeData.nVertices < 3 || b.edgeData.nVertices > 32)
                    throw std::runtime_error("invalid aperture without a source polygon");
                ++packed;
                if (b.edgeData.nVertices > 8)
                    compact = false;
            }
            if (size_t(packed) < o[i].beams.size())
                exceptional.push_back(i);
            offsets[i + 1] = offsets[i] + packed;
        }
        if (compact)
            beams.resize(offsets.back());
        else
            wide.resize(offsets.back());
#pragma omp parallel for num_threads(threads)
        for (int i = 0; i < n; ++i) {
            int pos = offsets[i];
            for (const auto &b : o[i].beams) {
                if (!b.edgeData.valid)
                    continue;
                if (compact)
                    prepare_po(b, i, k, beams[pos++]);
                else
                    prepare_po(b, i, k, wide[pos++]);
            }
        }
    };
    int count;
    while (fread(&count, sizeof(int), 1, stdin) == 1 && count) {
        prepare(count);
        for (;;) {
            const int n = std::abs(count);
            packets.upload();
            angular.upload();
            df.upload(frames);
            di.upload(offsets);
            const dim3 blocks((nd + 127) / 128, n);
            if (compact) {
                db.upload(beams);
#if defined(MBS_GPU_DS_FUSED_PHASE) && defined(MBS_GPU_PO_CONTOUR)
                if (boundedGrid && std::all_of(beams.begin(), beams.end(), bounded_beam) &&
                    std::all_of(frames.begin(), frames.end(), [](const Frame &f) {
                        return fabsf(f.cb) <= 1.01f && fabsf(f.sb) <= 1.01f &&
                               fabsf(f.cg) <= 1.01f && fabsf(f.sg) <= 1.01f;
                    }))
                    jones_kernel<8, 16, true><<<blocks, 128>>>(db.p, di.p, df.p, dg.p, nd, wave, k, output.p);
                else
#endif
                if (stageBeams)
                    jones_kernel<8, 16><<<blocks, 128>>>(db.p, di.p, df.p, dg.p, nd, wave, k, output.p);
                else
                    jones_kernel<<<blocks, 128>>>(db.p, di.p, df.p, dg.p, nd, wave, k, output.p);
            } else {
                large.upload(wide);
                jones_kernel<<<blocks, 128>>>(large.p, di.p, df.p, dg.p, nd, wave, k, output.p);
            }
            check(cudaGetLastError());
            // The PO and approximate terms share the 2F convention. Add their
            // complex Jones amplitudes before the spherical projection.
            if (!packets.host.empty()) {
                if (profile == Profile::Sinc)
                    coherent_go::packet_field<true><<<blocks, 128>>>(
                        packets.device.p, packets.device_offsets.p, dg.p, nd, output.p);
                else
                    coherent_go::packet_field<false><<<blocks, 128>>>(
                        packets.device.p, packets.device_offsets.p, dg.p, nd, output.p);
                check(cudaGetLastError());
            }
            if (!angular.host.empty()) {
                coherent_go::ray_field<<<blocks, 128>>>(
                    angular.device.p, angular.device_offsets.p, dg.p, nd, output.p);
                check(cudaGetLastError());
            }
            for (int i : exceptional) {
                std::vector<const PreparedBeam *> polygons;
                for (const auto &b : o[i].beams)
                    if (!b.edgeData.valid)
                        polygons.push_back(&b);
                extra.assign(size_t(nd) * 8, 0);
                const double beta = M_PI - dirs[2*i], gamma = -dirs[2*i+1];
                const double cb = cos(beta), sb = sin(beta), cg = cos(gamma), sg = sin(gamma);
                auto rotate_host = [&](double x, double y, double z) {
                    double t = cg*x - sg*y;
                    return Point3d(cb*t + sb*z, sg*x + cg*y, -sb*t + cb*z);
                };
#pragma omp parallel for num_threads(threads)
                for (int q = 0; q < nd; ++q) {
                    const auto &g = grid[q];
                    auto d = rotate_host(g.x, g.y, g.z);
                    auto f = rotate_host(g.fx, g.fy, g.fz);
                    for (auto *b : polygons) {
                        auto a = workers[omp_get_thread_num()]->handler.ApplyPreparedFallback(*b, d, f);
                        for (int j = 0; j < 4; ++j) {
                            extra[q*8 + 2*j] += real(a[j/2][j%2]);
                            extra[q*8 + 2*j + 1] += imag(a[j/2][j%2]);
                        }
                    }
                }
                de.upload(extra);
                add_apertures<<<(size_t(nd)*8+127)/128, 128>>>(output.p + i*nd*8, de.p, nd*8);
                check(cudaGetLastError());
            }
            // The input buffers have already been uploaded. Reuse host memory
            // while diffraction runs. The device output is still owned by
            // this batch until the consumer confirms its IPC copy.
            if (paired)
                patches.swap(pending);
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
            if (ipc) {
                send(&n, 1);
                if (paired) {
                    static_assert(sizeof(po_field::Row) == 8 * sizeof(double), "Jones correction layout");
                    send(pending.data(), n);
                }
            } else {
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
    if (moments || rays)
        fprintf(stderr, "GO fields: %zu rays, %zu PO apertures\n",
                packets.packet_count + angular.packet_count, packets.exact_count + angular.exact_count);
    return 0;
} catch (const std::exception &e) {
    fprintf(stderr, "PO CUDA: %s\n", e.what());
    return 1;
}

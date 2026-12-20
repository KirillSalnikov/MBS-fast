// FP64 coherent PO on a grid fixed to the particle. Binary stdin and stdout.
#include "HandlerPO.h"
#include "HandlerPO_fast.h"
#include "po_particle.h"
#include "Scattering.h"
#include "TracerPO.h"
#include "po_simd.h"
#ifdef PO_INTERIOR
#include "po_volume.h"
#endif
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <exception>
#include <memory>
#include <limits>
#include <omp.h>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#include <sys/stat.h>
#endif

// Set before any OpenMP worker starts. Only the opt-in surface-strict
// mode and the two internal-field probes keep all nondegenerate fragments.
static bool keepFragments = false;
#ifdef PO_FRESNEL
static bool edgePower = false;
#endif
using Row = std::array<double, 8>;
// The surface worker and the finite-aperture worker can optionally
// reconstruct reciprocal paths. The volume integral has no surface exit list.
#if !defined(PO_INTERIOR) || defined(PO_FRESNEL)
#define PO_PATH_PAIRS
#include "path_pairs.h"
static int pairOrder = 0;
static bool splitCorrection = false;
#endif
struct Detector {
    double x, y, z, fx, fy, fz;
};

class Field : public HandlerPO {
  public:
    using HandlerPO::HandlerPO;
#ifdef PO_DETECTOR_SIMD
    po_simd::Wave wave() const {
        return {m_waveIndex, m_wi2, m_eps1, m_eps2, m_complWave, -m_invComplWave};
    }
#endif
#ifdef PO_INTERIOR
    po_volume::Capture volume;
#endif
    template<bool Split = false>
    Row evaluate(const PreparedOrientation &o, const Point3d &d, const Point3d &f,
                 std::vector<Row> *split = nullptr) const {
        Row total = {};
        if (Split) split->assign(o.beams.size(), Row{});
        for (const auto &b : o.beams) {
            Row &j = Split ? (*split)[&b-o.beams.data()] : total;
            const auto &e = b.edgeData;
            if (!e.valid) {
                auto a = ApplyPreparedFallback(b, d, f);
                for (int k = 0; k < 4; ++k) {
                    j[2 * k] += real(a[k / 2][k % 2]);
                    j[2 * k + 1] += imag(a[k / 2][k % 2]);
                }
                continue;
            }
            auto q = diffract_inline(e.x, e.y, e.nVertices, e.slope_yx, e.edge_valid_x, e.slope_xy,
                                     e.edge_valid_y, b.horAx, b.horAy, b.horAz, b.verAx, b.verAy,
                                     b.verAz, b.bdx, b.bdy, b.bdz, d.x, d.y, d.z, b.beam_area,
                                     m_waveIndex, m_wi2, m_eps1, m_eps2, m_complWave, -m_invComplWave);
#ifdef PO_INTERIOR
            const size_t i = &b - o.beams.data();
            if (i >= volume.exterior) {
                const auto &src = volume.sources[i - volume.exterior];
                q *= fast_exp_im(m_waveIndex * (src.path - (d.x*b.cenx + d.y*b.ceny + d.z*b.cenz)));
                double x, y, z;
                compute_transverse_basis_inline(f.x, f.y, f.z, d.x, d.y, d.z, x, y, z);
                po_volume::collect<double>(j.data(), src, volume.index, {d.x, d.y, d.z}, {x, y, z},
                                           {f.x, f.y, f.z}, real(q), imag(q));
                continue;
            }
#endif
            q *= fast_exp_im(-m_waveIndex * (d.x * b.cenx + d.y * b.ceny + d.z * b.cenz));
            double r[4];
            rotate_jones_inline(b.pNTx, b.pNTy, b.pNTz, b.pNPx, b.pNPy, b.pNPz, b.pnxDTx, b.pnxDTy,
                                b.pnxDTz, b.pnxDPx, b.pnxDPy, b.pnxDPz, f.x, f.y, f.z, d.x, d.y, d.z,
                                r[0], r[1], r[2], r[3]);
            const double a[4] = {b.jp00r, b.jp00i, b.jp01r, b.jp01i};
            const double c[4] = {b.jp10r, b.jp10i, b.jp11r, b.jp11i};
            for (int v = 0; v < 4; v += 2)
                for (int p = 0; p < 4; p += 2) {
                    double x = r[v] * a[p] + r[v + 1] * c[p], y = r[v] * a[p + 1] + r[v + 1] * c[p + 1];
                    j[2 * v + p] += real(q) * x - imag(q) * y;
                    j[2 * v + p + 1] += imag(q) * x + real(q) * y;
                }
        }
        return total;
    }
};

// Tracing mutates the particle and its beam list. Each OpenMP worker owns
// both when different incidences share the same detector grid.
struct Worker {
    std::unique_ptr<Particle> particle;
    TracerPO tracer;
    Field field;
    std::vector<Beam> rays;
    PreparedOrientation o;
    std::vector<unsigned char> shapes;
    bool use_simd = false;
    const bool matched;
#ifdef PO_PATH_PAIRS
    Row difference = {};
#endif

    Worker(int argc, char **argv)
        : particle(po_particle::create(argc, argv, 6)),
          tracer(particle.get(), std::atoi(argv[5]), ""),
          field(particle.get(), &tracer.m_incidentLight, 0, std::atof(argv[4])),
          matched(po_particle::matched(argc, argv, 6)) {
        field.isCoh = true;
        po_particle::absorption(field, argc, argv, 6);
        if (argc >= 7)
            field.m_beamCutoffImportanceRel = std::atof(argv[6]);
        if (keepFragments)
            tracer.m_scattering->restriction = std::numeric_limits<double>::infinity();
#ifdef PO_INTERIOR
        field.volume.index = std::atof(argv[3]);
        field.volume.wavelength = std::atof(argv[4]);
        if (!(field.volume.index >= 1.) || !std::isfinite(field.volume.index) ||
            std::atoi(argv[5]) < 1 || (argc > 6 && std::atof(argv[6]) != 0.) ||
            (argc > 7 && std::atof(argv[8]) != 0.))
            throw std::invalid_argument("Internal diffraction needs real n>=1, depth>=1 and no cutoff");
#endif
        tracer.SetHandler(&field);
#ifdef PO_PATH_PAIRS
        if (pairOrder) {
            // The compact protocol describes the regular hexagonal prism.
            // Extended requests carry the native --particle type and kappa.
            const bool extended = argc > 7;
            const int depth = std::atoi(argv[5]);
            const double n = std::atof(argv[3]);
            if (depth < 1 || depth > 30 || !(n >= 1.) || !std::isfinite(n) ||
                (argc > 6 && std::atof(argv[6]) != 0.) ||
                (particle->nFacets != 8 && particle->nFacets != 18) ||
                (extended && (argc < 14 || std::atof(argv[8]) != 0. ||
                              std::strcmp(argv[12], "--particle") ||
                              (std::atof(argv[13]) != 1. && std::atof(argv[13]) != 10.))))
                throw std::invalid_argument("Pairing requires type 1 or 10, real n>=1, no cutoff, depth 1..30");
            tracer.m_scattering->SetTrackIdsRequired(true);
        }
#endif
#ifdef PO_FRESNEL
        if (edgePower && argc > 7 &&
            (argc < 14 || std::strcmp(argv[12], "--particle") || (std::atof(argv[13]) != 1. && std::atof(argv[13]) != 10.)))
            throw std::invalid_argument("Edge power requires particle type 1 or 10");
        field.volume.edge_power = edgePower;
        field.volume.pair_paths = pairOrder > 0;
        tracer.m_scattering->SetSurfaceShadow(true);
#endif
    }

    void trace(double beta, double gamma) {
        if (matched)
            return; // This worker's beam list is always empty.
        particle->Rotate(beta, gamma, 0);
        rays.clear();
#ifdef PO_INTERIOR
        po_volume::Scope observer(field.volume);
#ifdef PO_FRESNEL
        tracer.m_scattering->FormShadowBeam(rays);
#endif
        if (!tracer.m_scattering->ScatterLight(beta, gamma, rays))
            throw std::runtime_error("Incomplete set of internal rays");
        field.volume.finish(rays);
        if (rays.empty())
            throw std::runtime_error("No rays for the internal diffraction integral");
#else
        tracer.m_scattering->FormShadowBeam(rays);
        if (!tracer.m_scattering->ScatterLight(beta, gamma, rays) && (keepFragments || pairOrder))
            throw std::runtime_error("Incomplete set of surface rays");
#endif
    }

    // An exception must not escape an OpenMP worker. Each worker is owned
    // by just one thread. Fail the complete batch before writing any result.
    std::exception_ptr failure;
    void check() const {
        if (failure)
            std::rethrow_exception(failure);
    }
    void prepare(double beta, double gamma, bool simd, bool report) try {
        if (failure)
            return;
        trace(beta, gamma);
        if (matched)
            return;
        field.PrepareBeams(rays, 1., o);
#ifdef PO_INTERIOR
        po_volume::prepare(field.volume,o);
#endif
#ifdef PO_PATH_PAIRS
        if (pairOrder) {
            // Recover each Jones component *before* squaring, in fixed transverse axes.
            std::vector<Row> pieces;
            field.evaluate<true>(o, Point3d(0.,0.,1.), Point3d(0.,-1.,0.), &pieces);
#ifdef PO_FRESNEL
            const size_t exterior = field.volume.exterior;
#else
            const size_t exterior = rays.size();
#endif
            difference = pathpair::correction(rays, exterior, particle->nFacets, pieces);
        }
#endif
        if (report)
            std::fprintf(stderr, "%zu %zu\n", rays.size(), o.beams.size());
        classify(simd);
    } catch (...) {
        failure = std::current_exception();
    }

    void classify(bool simd) {
#ifdef PO_DETECTOR_SIMD
        use_simd = simd;
        if (simd) {
            shapes.resize(o.beams.size());
            for (size_t i = 0; i < o.beams.size(); ++i) {
                const auto &e = o.beams[i].edgeData;
                if (!e.valid || e.nVertices < 3 || e.nVertices > 32) {
                    use_simd = false;
                    break;
                }
                shapes[i] = po_simd::classify(e, field.wave().k);
            }
        }
#endif
    }

    void evaluate(double beta, double gamma, const Detector *grid, size_t points, Row *output,
                  bool parallel, bool simd, bool report) {
        prepare(beta, gamma, simd, report);
        propagate(beta, gamma, grid, points, output, parallel);
    }

    // In a convex prism, terminating early removes only later outgoing rays.
    // Compute J_low and J_extra once. Add amplitudes BEFORE forming Mueller
    // matrices so that the coherent cross term survives the subtraction.
    void paired(double beta, double gamma, const Detector *grid, size_t points,
                Row *high, Row *low, int depth, bool simd) {
        trace(beta, gamma);
        if (matched)
            return; // both buffers are zero initialized
        auto keep = [depth](const Beam &b) {
            return b.lastFacetId == __INT_MAX__ || b.nActs <= depth;
        };
        // A relative threshold depends on the maximum at each depth. If
        // these differ, share the trace only. PrepareBeams mutates its input.
        if (field.m_beamCutoffImportanceRel > 0) {
            double allMax = 0, lowMax = 0;
            for (auto &b : rays) {
                if (b.lastFacetId == __INT_MAX__) continue;
                const double w = b.J.Norm() * b.Area();
                allMax = std::max(allMax, w);
                if (keep(b)) lowMax = std::max(lowMax, w);
            }
            if (lowMax != allMax) {
                std::vector<Beam> subset;
                for (const auto &b : rays)
                    if (keep(b)) subset.push_back(b);
                field.PrepareBeams(subset, 1., o);
                classify(simd);
                propagate(beta, gamma, grid, points, low, false);
                field.PrepareBeams(rays, 1., o);
                classify(simd);
                propagate(beta, gamma, grid, points, high, false);
                return;
            }
        }
        field.PrepareBeams(rays, 1., o);
        PreparedOrientation extra;
        size_t kept = 0;
        for (auto &b : o.beams) {
            if (!b.isExternal && b.nActs > depth) {
                extra.beams.emplace_back(std::move(b));
            } else {
                if (&o.beams[kept] != &b) o.beams[kept] = std::move(b);
                ++kept;
            }
        }
        o.beams.resize(kept);
        classify(simd);
        propagate(beta, gamma, grid, points, low, false);
        o.beams.swap(extra.beams);
        classify(simd);
        propagate(beta, gamma, grid, points, high, false);
        for (size_t j = 0; j < points; ++j)
            for (int k = 0; k < 8; ++k)
                high[j][k] += low[j][k];
    }

    void propagate(double beta, double gamma, const Detector *grid, size_t points, Row *output,
                   bool parallel) const {
        if (failure)
            return;
#ifdef PO_PATH_PAIRS
        // The T projector reserves one extra detector for the common-axis
        // 2x2 increment. Its exact outgoing transform is a rank-two product.
        if (splitCorrection) {
            if (!points) return;
            output[--points] = difference;
        }
#endif
        const double cb = cos(beta), sb = sin(beta), cg = cos(gamma), sg = sin(gamma);
        // R_y(beta) R_z(gamma) maps the incident (e_theta,e_phi,d) to (-x,y,-z).
        auto rot = [&](double x, double y, double z) {
            return Point3d(cb * (cg * x - sg * y) + sb * z, sg * x + cg * y,
                           -sb * (cg * x - sg * y) + cb * z);
        };
        int first = 0;
#ifdef PO_DETECTOR_SIMD
        const auto wave = field.wave();
        if (use_simd) {
            first = (int(points) / 8) * 8;
            const int tile = 8;
#pragma omp parallel for schedule(static) if (parallel)
            for (int q = 0; q < first; q += tile * 8) {
                po_simd::Directions dir[tile] = {};
                po_simd::Jones acc[tile] = {};
                const int n = std::min(tile, (first - q) / 8);
                for (int k = 0; k < n; ++k)
                    for (int i = 0; i < 8; ++i) {
                        const auto &g = grid[q + 8 * k + i];
                        dir[k].set(i, rot(g.x, g.y, g.z), rot(g.fx, g.fy, g.fz));
                    }
                for (size_t i = 0; i < o.beams.size(); ++i) {
                    const auto &beam = o.beams[i];
#ifdef PO_INTERIOR
                    const auto &v = field.volume;
                    if (i >= v.exterior) {
                        const auto &src = v.sources[i - v.exterior];
                        for (int k = 0; k < n; ++k) {
                            if (shapes[i] == 2)
                                po_volume::accumulate<2>(acc[k], beam, dir[k], wave, src, v.index);
                            else if (shapes[i] == 4)
                                po_volume::accumulate<4>(acc[k], beam, dir[k], wave, src, v.index);
                            else
                                po_volume::accumulate<0>(acc[k], beam, dir[k], wave, src, v.index);
                        }
                        continue;
                    }
#endif
                    switch (shapes[i]) {
                    case 2:
                        for (int k = 0; k < n; ++k)
                            acc[k].accumulate<2>(beam, dir[k], wave);
                        break;
                    case 4:
                        for (int k = 0; k < n; ++k)
                            acc[k].accumulate<4>(beam, dir[k], wave);
                        break;
                    default:
                        for (int k = 0; k < n; ++k)
                            acc[k].accumulate(beam, dir[k], wave);
                    }
                }
                for (int k = 0; k < n; ++k)
                    for (int i = 0; i < 8; ++i)
                        for (int h = 0; h < 8; ++h)
                            output[q + 8 * k + i][h] = acc[k].j[h][i];
            }
        }
#endif
#pragma omp parallel for schedule(static) if (parallel && first == 0)
        for (int q = first; q < int(points); ++q) {
            auto &g = grid[q];
            output[q] = field.evaluate(o, rot(g.x, g.y, g.z), rot(g.fx, g.fy, g.fz));
        }
#ifdef PO_PATH_PAIRS
        if (pairOrder && !splitCorrection) {
#pragma omp parallel for schedule(static) if (parallel && points >= 512)
            for (int i = 0; i < int(points); ++i) {
                const auto &g = grid[i];
                pathpair::apply(output[i], difference, pairOrder, rot(g.x,g.y,g.z), rot(g.fx,g.fy,g.fz));
            }
        }
#endif
    }
};

#ifdef __linux__
// Shared grid, incident angles and one or two alternating output buffers.
// The producer needs one credit on stdin before using a slot. Return its
// index on stdout after the OpenMP barrier. Only one process writes a slot.
static int mapped(int argc, char **argv, int fd, bool simd) {
    if (!po_particle::valid(argc, argv, 6)) return 2;
    struct stat s;
    if (fd < 3 || fstat(fd, &s) || s.st_size < 32)
        return 8;
    void *base = mmap(nullptr, s.st_size, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (base == MAP_FAILED)
        return 8;
    const auto *meta = static_cast<const uint64_t *>(base);
    const size_t count = meta[0], points = meta[1], batch = meta[2], slots = meta[3];
    if (!count || count > 10000000 || !points || points > 10000000 || !batch || batch > count ||
        (slots != 1 && slots != 2))
        return 8;
    const size_t bytes =
        32 + 16 * count + sizeof(Detector) * points + sizeof(Row) * batch * points * slots;
    if (bytes != size_t(s.st_size))
        return 8;
    const double *inc = reinterpret_cast<const double *>(meta + 4);
    const Detector *grid = reinterpret_cast<const Detector *>(inc + 2 * count);
    Row *out = reinterpret_cast<Row *>(static_cast<char *>(base) + 32 + 16 * count +
                                       sizeof(Detector) * points);
    // For few incidences and many detectors, parallelize both stages.
    // Bound the number of simultaneous deep ray trees independently of SMT.
    const int nt = simd ? omp_get_max_threads() : 1;
    const bool wide =
        nt > 1 && batch > 1 && points >= 16384 && (batch < size_t(nt) || batch * points > (1u << 20));
    const int workers = wide ? std::min({int(batch), nt, 6}) : (batch >= size_t(nt) ? nt : 1);
    std::vector<std::unique_ptr<Worker>> pool;
    for (int i = 0; i < workers; ++i)
        pool.emplace_back(new Worker(argc, argv));
    for (size_t start = 0; start < count; start += batch) {
        const int slot = (start / batch) % slots;
        if (std::getc(stdin) != slot)
            return 9;
        Row *dst = out + slot * batch * points;
        const int n = int(std::min(count - start, batch));
        if (wide) {
            for (int i = 0; i < n; i += workers) {
                const int active = std::min(workers, n - i);
#pragma omp parallel for num_threads(active)
                for (int j = 0; j < active; ++j) {
                    const double *ab = inc + 2 * (start + i + j);
                    pool[j]->prepare(M_PI - ab[0], -ab[1], simd, false);
                    // PreparedOrientation owns its data. Release deep ray trees
                    // before touching the much larger mapped detector output.
                    if (pool[j]->rays.capacity() > 4096)
                        std::vector<Beam>().swap(pool[j]->rays);
                }
                for (int j = 0; j < active; ++j) {
                    const double *ab = inc + 2 * (start + i + j);
                    pool[j]->propagate(M_PI - ab[0], -ab[1], grid, points, dst + (i + j) * points,
                                       true);
                }
            }
        } else if (workers == 1) {
            for (int i = 0; i < n; ++i) {
                const double *ab = inc + 2 * (start + i);
                pool[0]->evaluate(M_PI - ab[0], -ab[1], grid, points, dst + i * points, true, simd,
                                  false);
            }
        } else {
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
            for (int i = 0; i < n; ++i) {
                const double *ab = inc + 2 * (start + i);
                pool[omp_get_thread_num()]->evaluate(M_PI - ab[0], -ab[1], grid, points,
                                                     dst + i * points, false, simd, false);
            }
        }
        for (const auto &w : pool) w->check();
        if (std::putc(slot, stdout) == EOF || std::fflush(stdout))
            return 9;
    }
    return munmap(base, s.st_size) ? 8 : 0;
}
#endif

// One scattering plane per incidence. The wire layout is documented by
// hybrid.planes. A negative lower depth requests just the target amplitude.
static int planes(int argc, char **argv, int lower, bool simd) {
    if (!po_particle::valid(argc, argv, 6) || lower < -1 || lower >= std::atoi(argv[5]))
        return 2;
    uint64_t sizes[2];
    if (std::fread(sizes, sizeof(uint64_t), 2, stdin) != 2 || !sizes[0] || !sizes[1] ||
        sizes[0] > 4096 || sizes[1] > 181*64 || sizes[0]*sizes[1] > (1u << 20))
        return 3;
    const size_t count = sizes[0], n = sizes[1], total = count * n;
    std::vector<std::array<double, 2>> angles(count);
    std::vector<Detector> grids(total);
    std::vector<Row> out((lower < 0 ? 1 : 2) * total);
    if (std::fread(angles.data(), sizeof(angles[0]), count, stdin) != count ||
        std::fread(grids.data(), sizeof(Detector), total, stdin) != total)
        return 4;
    const int workers = std::min(int(count), omp_get_max_threads());
    std::vector<std::unique_ptr<Worker>> pool;
    for (int i = 0; i < workers; ++i)
        pool.emplace_back(new Worker(argc, argv));
    std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
    for (int i = 0; i < int(count); ++i) {
        try {
            Worker &w = *pool[omp_get_thread_num()];
            const double beta = M_PI - angles[i][0], gamma = -angles[i][1];
            const Detector *g = grids.data() + i*n;
            Row *high = out.data() + i*n;
            if (lower < 0)
                w.evaluate(beta, gamma, g, n, high, false, simd, false);
            else
                w.paired(beta, gamma, g, n, high, high+total, lower, simd);
        } catch (...) {
#pragma omp critical
            { if (!failure) failure = std::current_exception(); }
        }
    }
    if (failure) std::rethrow_exception(failure);
    for (const auto &w : pool) w->check();
    return std::fwrite(out.data(), sizeof(Row), out.size(), stdout) == out.size() ? 0 : 6;
}

static int writeFacets(int argc, char **argv) {
    if (!po_particle::valid(argc, argv, 6))
        return 2;
    auto p = po_particle::create(argc, argv, 6);
    p->Rotate(0., 0., 0.);
    std::printf("%d %.17g\n", int(p->nFacets), p->Volume());
    for (int i = 0; i < p->nFacets; ++i) {
        const auto &face = p->facets[i];
        std::printf("%d", int(face.nVertices));
        for (int j = 0; j < face.nVertices; ++j)
            for (int k = 0; k < 3; ++k)
                std::printf(" %.17g", face.arr[j].coordinates[k]);
        std::putchar('\n');
    }
    return std::ferror(stdout) ? 6 : 0;
}

int main(int argc, char **argv) try {
    if (argc > 1 && !std::strcmp(argv[1], "--facets"))
        return writeFacets(argc - 1, argv + 1);
#ifdef PO_PATH_PAIRS
    if (argc > 1 && (!std::strcmp(argv[1], "--pair-order") ||
                     !std::strcmp(argv[1], "--split-pair-order"))) {
        splitCorrection = !std::strcmp(argv[1], "--split-pair-order");
        if (argc < 3) return 2;
        char *end = nullptr;
        const long order = std::strtol(argv[2], &end, 10);
        if (!end || *end || order < 1 || order > 65536) return 2;
        pairOrder = int(order);
#ifdef PO_FRESNEL
        edgePower = true;
#endif
        argc -= 2;
        argv += 2;
    }
    if (pairOrder && argc >= 8 && !std::strcmp(argv[argc - 2], "--planes")) {
        if (splitCorrection)
            throw std::invalid_argument("A split pole increment needs a common detector grid");
        if (std::atoi(argv[argc - 1]) >= 0)
            throw std::invalid_argument("Backward pairing requires a separate trace for each depth");
    }
#endif
#ifdef PO_FRESNEL
    if (argc > 1 && !std::strcmp(argv[1], "--edge-power")) {
        edgePower = true;
        --argc;
        ++argv;
    }
#endif
    if (argc > 1 && !std::strcmp(argv[1], "--keep-fragments")) {
        keepFragments = true;
        --argc;
        ++argv;
    }
    const bool report = std::getenv("PO_REPORT_BEAMS") != nullptr;
#ifdef PO_INTERIOR
    keepFragments = true;
    if (argc >= 8 && !std::strcmp(argv[argc - 2], "--planes") && std::atoi(argv[argc - 1]) >= 0)
        throw std::invalid_argument("Paired depths require two independent internal-field calculations");
#endif
    const bool simd = std::getenv("PO_CPU_SCALAR") == nullptr;
    if (argc >= 8 && !std::strcmp(argv[argc - 2], "--planes"))
        return planes(argc - 2, argv, std::atoi(argv[argc - 1]), simd);
#ifdef __linux__
    if (argc >= 8 && !std::strcmp(argv[argc - 2], "--mmap"))
        return mapped(argc - 2, argv, std::atoi(argv[argc - 1]), simd);
#endif
    if (!po_particle::valid(argc, argv, 6))
        return 2;
    // The optional batch hint changes scheduling only. The binary protocol
    // remains a detector grid followed by headers with a zero grid length.
    const char *hint = std::getenv("PO_CPU_INPUTS");
    const int count = hint ? std::atoi(hint) : 1;
    if (count < 1 || count > 4096)
        return 2;
    const int workers = simd && !report && count >= omp_get_max_threads() ? omp_get_max_threads() : 1;
    std::vector<std::unique_ptr<Worker>> pool;
    for (int i = 0; i < workers; ++i)
        pool.emplace_back(new Worker(argc, argv));
    static_assert(sizeof(Detector) == 6 * sizeof(double), "binary layout");
    std::vector<Detector> grid;
    std::vector<Row> output;
    std::vector<std::array<double, 3>> headers(workers > 1 ? count : 1);
    while (std::fread(headers[0].data(), sizeof(double), 3, stdin) == 3) {
        const double n = headers[0][2];
        if (n > 0) {
            if (!(n <= 10000000 && n == std::floor(n)))
                return 3;
            grid.resize(static_cast<size_t>(n));
            if (std::fread(grid.data(), sizeof(Detector), grid.size(), stdin) != grid.size())
                return 4;
        }
        if (grid.empty())
            return 5;
        if (workers > 1 && headers.size() * grid.size() > (1u << 20))
            return 3;
        for (size_t i = 1; i < headers.size(); ++i)
            if (std::fread(headers[i].data(), sizeof(double), 3, stdin) != 3 || headers[i][2] != 0)
                return 4;
        output.resize(headers.size() * grid.size());
        if (workers == 1) {
            pool[0]->evaluate(M_PI - headers[0][0], -headers[0][1], grid.data(), grid.size(),
                              output.data(), true, simd, report);
        } else {
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
            for (int i = 0; i < count; ++i) {
                pool[omp_get_thread_num()]->evaluate(M_PI - headers[i][0], -headers[i][1], grid.data(),
                                                     grid.size(), output.data() + i * grid.size(),
                                                     false, simd, false);
            }
        }
        for (const auto &w : pool) w->check();
        if (std::fwrite(output.data(), sizeof(Row), output.size(), stdout) != output.size())
            return 6;
        std::fflush(stdout);
    }
    return std::ferror(stdin) ? 7 : 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "PO CPU: %s\n", e.what());
    return 1;
}

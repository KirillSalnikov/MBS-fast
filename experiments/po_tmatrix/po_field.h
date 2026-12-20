#pragma once
// Shared host-side Jones amplitudes for individual physical-optics paths.
// Keep the scalar coherent convention identical in CPU and CUDA workers.
#include "HandlerPO.h"
#ifndef __CUDACC__
#include "HandlerPO_fast.h"
#endif
#include <array>
#include <vector>
namespace po_field {
using Row = std::array<double, 8>;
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
                 std::vector<Row> *split = nullptr) const;
};

#ifndef __CUDACC__
// The scalar host code uses HandlerPO_fast.h, which also includes x86 SIMD
// intrinsics. Build it with the host compiler, not the CUDA device parser.
template<bool Split>
Row Field::evaluate(const PreparedOrientation &o, const Point3d &d, const Point3d &f,
                    std::vector<Row> *split) const {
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
#endif
// Host-side contribution carried alongside the CUDA batch.
Row reciprocal_increment(const Field &field, const PreparedOrientation &orientation,
                         const std::vector<Beam> &rays, int facets);
} // namespace po_field

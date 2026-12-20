// Keep SIMD host arithmetic and the processor-specific headers out of nvcc.
#include "po_field.h"
#include "path_pairs.h"

namespace po_field {
Row reciprocal_increment(const Field &field, const PreparedOrientation &orientation,
                         const std::vector<Beam> &rays, int facets) {
    std::vector<Row> pieces;
    field.evaluate<true>(orientation, Point3d(0., 0., 1.), Point3d(0., -1., 0.), &pieces);
    return pathpair::correction(rays, rays.size(), facets, pieces);
}
} // namespace po_field

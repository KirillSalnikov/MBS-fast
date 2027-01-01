// Included in the private average.cuh, inside namespace eik and __CUDACC__.
// Only the azimuth proposal sees this index. All illuminated patches, including
// the ones absent from the guide, stay in the coherent field at both depths.
__device__ __forceinline__ bool inBeamGuide(const Packed& p) {
    return !(p.j[2].w < 3.e-6f);
}

// Each warp owns one disjoint FarField tile. The original incidence offsets
// reserve enough space even if every patch qualifies. BuildBeams ranks by
// (weight, x, y, width), so the order of the warp reservations is immaterial.
struct IndexBeamGuide {
    const Packed* in;
    const Tile* tiles;
    const int* offsets;
    int *lengths, *indices;
    EHD void operator()(int i) const {
#ifdef __CUDA_ARCH__
        const auto tile = tiles[i >> 5];
        const unsigned lane = i & 31;
        for (int first = tile.first; first < tile.end; first += 32) {
            const int k = first + int(lane);
            const bool keep = k < tile.end && inBeamGuide(in[k]);
            const unsigned mask = __ballot_sync(0xffffffffu, keep);
            if (!mask) continue;
            int base = 0;
            if (!lane) base = atomicAdd(lengths + tile.pose, __popc(mask));
            base = __shfl_sync(0xffffffffu, base, 0);
            if (keep) {
                const int rank = __popc(mask & ((1u << lane) - 1));
                indices[offsets[tile.pose] + base + rank] = k;
            }
        }
#else
        (void)i;
#endif
    }
};

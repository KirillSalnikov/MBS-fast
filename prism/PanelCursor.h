// Included in the private prism.cuh inside eik, after Bounds. Each thread
// has its own cursor. There is no warp-wide union of destinations.
struct PanelCursor {
    unsigned pending = 0;
    int scanned = 0;

    // Consecutive threads usually hit different facets. First do the cheap
    // visibility test in face order, then clip each ray's first surviving
    // polygon, second surviving polygon, etc. A 32-bit mask is a window,
    // not a limit on the number of faces.
    EHD int next(const Face* faces, int count, int from, Vec dir,
                 const Bounds& bound, bool ranked) {
        if (!ranked) {
            while (scanned < count) {
                const int face = scanned++;
                if (face != from && intersects(faces[face], dir, true, bound)) return face;
            }
            return -1;
        }
        while (!pending && scanned < count) {
            const int end = scanned + 32 < count ? scanned + 32 : count;
            for (int face = scanned; face < end; ++face)
                if (face != from && intersects(faces[face], dir, true, bound))
                    pending |= 1u << (face - scanned);
            scanned += 32;
        }
        if (!pending) return -1;
#ifdef __CUDA_ARCH__
        const int offset = __ffs(static_cast<int>(pending)) - 1;
#else
        int offset = 0;
        while (!(pending & (1u << offset))) ++offset;
#endif
        pending &= pending - 1;
        return scanned - 32 + offset;
    }
};

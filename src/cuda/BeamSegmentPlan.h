#pragma once

#include <algorithm>
#include <cstddef>

// Host-side planning for a coherent Jones field. The caller checks the
// supported CUDA kernel, scalar type and launch geometry before using it.
namespace BeamSegmentPlan {
// A Volta thread owns a whole output direction in the split 4/8/generic
// layout. Use the actual number of directions on one grid rather than the
// number of orientations the current memory allowance happens to admit.
inline bool WideVoltaGrid(int major, int minor, int block, int directions)
{
    return major == 7 && minor == 0 && block == 64 && directions >= 1024;
}

inline int Standard(std::size_t cells, std::size_t beamsPerOrientation)
{
    if (!cells || cells > 8192) return 0;
    const auto wanted = (65536 + cells - 1) / cells;
    return static_cast<int>(std::min<std::size_t>({256, wanted, beamsPerOrientation / 64}));
}

inline int Consumer(std::size_t cells, std::size_t beamsPerOrientation)
{
    const int standard = Standard(cells, beamsPerOrientation);
    if (!standard || beamsPerOrientation < 8192) return standard;
    // At 128-256 cells the longer final reduction can consume the whole gain.
    // Narrow grids with very few azimuths benefit only for large beam sets.
    if (cells < 512 && !(cells <= 64 && beamsPerOrientation >= 32768))
        return standard;
    // At least 32 apertures per segment on average. Limit temporary storage
    // to 2^20 Jones fields (32 MiB for eight FP32 components).
    const int wide = static_cast<int>(std::min<std::size_t>(
        {512, 1048576 / cells, beamsPerOrientation / 32}));
    return std::max(standard, wide);
}
}

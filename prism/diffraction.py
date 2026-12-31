"""Specialize the existing projected CUDA integral in the private FEM tree."""
from overlay import replace


def diffraction(n, data):
    if n=='src/far_field.cuh':
        # Both depth terms must use the same summation path. A suffix
        # appends its field to the existing detector, never its intensity.
        for prefix, destination in [('tiles.size * stride, ', ''), ('tiles.size*stride,', 'prior.')]:
            sep=', ' if not destination else ','
            payload=sep.join(('pack.p','tiles.p',destination+'det.p',destination+'result.p','width','stride'))
            call='d.run('+prefix+'Mixed<true>{'+payload+'});'
            data=replace(data,call,'projectedField(d, tiles.size, Mixed<true>{'+payload+'});')
        return data
    if n!='src/mixed.cuh':
        return data

    # Keep one copy of the exact edge expression, including the small
    # phase and nearly tangential limits. Expose the common trip counts
    # to the compiler without triangulating or changing winding order.
    first=data.index(b'    float q2 = U * U + V * V;')
    stop=data.index(b'__device__ __forceinline__ float4 axpy',first)
    body=data[first:stop].decode()
    if body.count('const int n = int(p.u.w) - 1;')!=1 or body.count('for (int k = 0; k < n; ++k)')!=1:
        raise ValueError('unexpected FEM polygon integral')
    data=replace(data,body,'''    if (p.u.w == 4.f) return polygonField<3>(p, U, V, ph);
    if (p.u.w == 5.f) return polygonField<4>(p, U, V, ph);
    if (p.u.w == 6.f) return polygonField<5>(p, U, V, ph);
    return polygonField<0>(p, U, V, ph);
}
''')
    signature='__device__ __forceinline__ float2 aperture32('
    body=body.replace('const int n = int(p.u.w) - 1;',
                      'const int n = fixed ? fixed : int(p.u.w) - 1;')
    data=replace(data,signature,'''template <int fixed>
__device__ __forceinline__ float2 polygonField(const Packed& p, float U, float V, float2 ph) {
'''+body+signature)

    data=replace(data,'template <bool projected>\n__device__ __forceinline__ Jones integrate32(',
                 'template <bool projected, int step = 1>\n__device__ __forceinline__ Jones integrate32(')
    data=replace(data,'for (int h = lo; h < hi; ++h) {','for (int h = lo; h < hi; h += step) {')
    data=replace(data,'template <bool projected> struct Mixed {','''
// A single on-axis detector used to leave 31 lanes inactive. Each lane
// now integrates its own subset of the same (at most 64) apertures.
// Combine all eight real field components in double before any Mueller
// product. The launch is a whole number of warps, including the last tile.
__device__ __forceinline__ double warpField(double value) {
#pragma unroll
    for (int delta = 16; delta; delta /= 2)
        value += __shfl_down_sync(0xffffffffu, value, delta);
    return value;
}
template <bool projected, bool pole = false> struct Mixed {''')
    data=replace(data,'        int p = i % stride;','        int p = pole ? 0 : i % stride;')
    data=replace(data,'        Tile tile = tiles[i / stride];','        Tile tile = tiles[pole ? (i >> 5) : i / stride];')
    data=replace(data,'        Jones sum = integrate32<projected>(in, tile.first, tile.end, d);','''        Jones sum;
        if constexpr (pole) {
            const int lane = i & 31;
            auto a = integrate32<projected, 32>(in, tile.first + lane, tile.end, d);
            sum = {{warpField(a.a.r), warpField(a.a.i)}, {warpField(a.b.r), warpField(a.b.i)},
                   {warpField(a.c.r), warpField(a.c.i)}, {warpField(a.d.r), warpField(a.d.i)}};
            if (lane) return;
        } else {
            sum = integrate32<projected>(in, tile.first, tile.end, d);
        }''')
    return replace(data,'} // namespace eik\n#endif','''inline void projectedField(Device& d, int count, Mixed<true> job) {
    if (job.width == 1 && job.stride == 32 && d.parallelPole) {
        d.run(count * 32, Mixed<true, true>{job.in, job.tiles, job.detectors, job.result, 1, 32});
        d.poleTiles += count;
    } else {
        d.run(count * job.stride, job);
    }
}
} // namespace eik
#endif''')

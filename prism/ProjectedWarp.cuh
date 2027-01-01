// Body of finishWarp(). One warp computes one (rotation,theta) sum.
// Exchange one half of the components at each butterfly. After the last
// exchange each group of 32/terms lanes owns one complete component.
// The per-component tree still uses FP64 additions in order 16,8,4,2,1.
#pragma unroll
    for (int half = terms / 2; half; half /= 2) {
        const int stride = half * (32 / terms);
        const bool upper = (lane & stride) != 0;
#pragma unroll
        for (int h = 0; h < half; ++h) {
            double left = v[h], right = v[h + half];
            double other = __shfl_xor_sync(0xffffffffu, upper ? left : right, stride);
            v[h] = upper ? other + right : left + other;
        }
    }
    double sum = v[0];
#pragma unroll
    for (int stride = 16 / terms; stride; stride /= 2)
        sum += __shfl_down_sync(0xffffffffu, sum, stride);
    if (lane % (32 / terms) == 0) {
        const int component = lane / (32 / terms);
        // Only the eight mirror-even components have a known control mean.
        if (component < 8 && r.cv.gain > 0.) {
            Mueller plus{};
            r.cv.restore(plus, double(samples) / rot.weight);
#pragma unroll
            for (int h = 0; h < 8; ++h)
                if (component == h) sum += plus.m[col[h]];
        }
        auto dst = mu[rot.replica * nout + r.index].m;
        atomicAdd(dst + col[component], sum * (scale * rot.weight));
    }

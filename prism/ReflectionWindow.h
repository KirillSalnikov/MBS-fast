// Included inside eik, after WalkPrism. Order 0 establishes all cutoffs
// and the direct shadow before these kernels can read either buffer.
#ifdef __CUDACC__
struct OrderResult {
    Progress inside, outside;
    int begin;
};

// Each order is still a separate kernel in the same stream. The previous
// order's counters are final when the next kernel reads them. If a buffer
// filled, no subsequent kernel can write into this order's input. Cleared
// counters propagate that stop through the rest of the window.
template <bool imported> struct InteriorOrder {
    WalkPrism<imported> walk;
    const OrderResult* prior;
    OrderResult* result;
    int start, capacity;

    EHD void operator()(int i) const {
        int pos = start;
        if (prior) {
            const int live = prior->inside.regions;
            if (i >= live || live > capacity || prior->inside.overflow || prior->outside.overflow)
                return;
            const int exits = prior->outside.regions;
            if (exits < 0 || exits > walk.exit.cap - prior->begin) return;
            pos = prior->begin + exits;
        }
        if (!i) result->begin = pos;
        auto step = walk;
        step.exit.rows += pos;
        step.exit.cap -= pos;
        step(i);
    }
};

template <bool imported>
inline int interiorWindows(Device& d, const Shape* model, double* threshold, int depth, double tau,
                           double flux, double aperture, Guide guide, Buffer<Mode>* front,
                           Buffer<Mode>* next, Buffer<Mode>& rows, Transport& t, int count, int available) {
    constexpr int limit = 16;
    const int width = std::min(limit, d.reflectionWindow);
    Buffer<OrderResult> device(d, width);
    OrderResult host[limit];
    int level = 1;
    while (count) {
        if (level > depth) throw std::logic_error("reflection beyond depth limit");
        const int steps = std::min(width, depth - level + 1);
        device.clear();
        for (int j = 0; j < steps; ++j) {
            auto* in = j & 1 ? next : front;
            auto* out = j & 1 ? front : next;
            auto* r = device.p + j;
            const int order = level + j;
            WalkPrism<imported> walk{model, in->p, threshold, false, order == depth, tau, flux, aperture,
                {out->p, &r->inside, out->size}, {rows.p, &r->outside, rows.size},
                {guide.depth - order, guide.flux, guide.aperture}};
            // Only the first live count is known on the host. Later kernels
            // check the actual count on the device before reading a mode.
            d.run(j ? in->size : count,
                  InteriorOrder<imported>{walk, j ? r - 1 : nullptr, r, available, in->size});
        }
        device.get(host, steps);
        ++d.interiorReads;
        for (int j = 0; j < steps && count; ++j) {
            const auto& r = host[j];
            if (r.begin != available) throw std::logic_error("discontinuous reflection output");
            if (r.inside.overflow || r.outside.overflow) throw PatchOverflow(level);
            check_front(r.inside.regions, r.inside.overflow);
            check_front(r.outside.regions, r.outside.overflow);
            if (r.inside.regions > next->size || r.outside.regions > rows.size - available) {
                if (r.outside.regions > INT_MAX - available)
                    throw std::runtime_error("too many exits, reduce --batch");
                // Commit only complete orders. Retain the current input and
                // the accepted prefix of exits, then retry exactly this order.
                rows.grow(available + r.outside.regions, available);
                next->grow(r.inside.regions, 0);
                ++d.interiorGrows;
                break;
            }
            ++d.interiorOrders;
            t.modes += count;
            t.depth = std::max(t.depth, level);
            t.tir += r.inside.tir;
            if (level == depth) t.remaining += count;
            available += r.outside.regions;
            if (level == t.prefixDepth) t.prefixExits = available;
            std::swap(front, next);
            count = r.inside.regions;
            ++level;
        }
    }
    return available;
}
#endif

// Included in the private device.hpp, inside namespace eik after BatchBudget.
// Retain two lengths, never pointers or ray data. The four transport depths
// may have very different footprints even for the same incidence interval.
struct FrontSizes {
    int left, right;
};
struct FrontCapacity {
    struct Entry {
        int depth = -1, batch = 0;
        FrontSizes size{};
    } entries[4];
    bool enabled = false;
    long long reused = 0, retries = 0;

    template <class Pass, class Reset>
    int trace(int depth, int batch, size_t freeModes, Pass pass, Reset reset) {
        if (batch <= 0 || batch > INT_MAX / 64) throw std::invalid_argument("invalid incidence count");
        const int base = 64 * batch;
        FrontSizes size{base, base};
        if (!enabled) return pass(size);
        Entry* slot = nullptr;
        for (auto& e : entries) {
            if (e.depth == depth) { slot = &e; break; }
            if (!slot && e.depth == -1) slot = &e;
        }
        if (!slot) return pass(size);
        const auto old = slot->size;
        if (slot->batch == batch && (old.left > base || old.right > base) &&
            size_t(old.left) + old.right < freeModes / 4) {
            size = old;
            ++reused;
            try {
                const int n = pass(size);
                slot->size = size;
                return n;
            } catch (const BatchBudget&) {
                // This entire pass precedes diffraction and accumulation.
                // Restore the original counters and retry the *same* rays
                // at cold capacity before considering a smaller batch.
                ++retries;
                reset();
                size = {base, base};
                slot->batch = 0;
            }
        }
        const int n = pass(size);
        *slot = {depth, batch, size};
        return n;
    }
};

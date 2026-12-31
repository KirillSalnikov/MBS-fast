// Included in the private FEM cone.hpp inside namespace eik.
// The uniform part of the polar marginal already has a known mass.
// Replace a fraction of that mass, keeping all other channels, with
// a log-uniform density in h + 1 - |cos(beta)|. Unlike the 180-degree
// law this also resolves off-axis rings at several angular scales.
struct PlateCone {
    static constexpr double share = .125;
    double h = 0., span = 0.;
    void enable(double kd) {
        h = std::clamp(8. / (kd * kd), 1.e-10, 1.);
        span = std::log1p(1. / h);
    }
    double draw(double x) const {
        if (!span) return x;
        const double s = 1. - x;
        if (s >= share) return x / (1. - share);
        return std::clamp(1. - h * std::expm1(span * s / share), 0., 1.);
    }
    // Apply this also at points chosen by the other channels. It changes
    // the density of the uniform-in-azimuth channel, and therefore both
    // the conditional azimuth distribution and the final joint weight.
    double correction(double x, double flat) const {
        if (!span) return 0.;
        return flat * share * (1. / (span * (h + (1. - x))) - 1.);
    }
};

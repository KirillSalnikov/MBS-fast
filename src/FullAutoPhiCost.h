#pragma once

#include "FullAuto.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace FullAutoPhiCost {

// The common trace reaches the longest prefix in whole budget doublings.
// Rows that need less work save diffraction only. Charge their measured
// wall time, then price only the excess trace, without counting the part
// already overlapped with diffraction twice. This is a ranking heuristic.
inline double TraceMultiplier(double peak,double minimum,double maximum) {
    if(!(peak>minimum) || !(minimum>0.))return minimum;
    return std::min(maximum,minimum*std::exp2(std::ceil(std::log2(peak/minimum))));
}

inline double TraceAwareSeconds(double seconds,double rows,double peak,
                                double traceSeconds) {
    const double mean=seconds*rows;
    if(!(traceSeconds>0.)||!std::isfinite(traceSeconds)||!std::isfinite(peak))
        return mean;
    return mean+std::min(seconds,traceSeconds)*std::max(0.,peak-rows);
}

// Timings for two standalone validation seeds fluctuate on a shared GPU.
// In a narrow band around the *lowest* predicted cost, prefer a material
// reduction of row samples if the peak prediction is no worse. Bounding
// from the minimum prevents a series of adjacent ties from drifting up.
inline bool PreferFewerSamples(double cost, double minimumCost,
                               double rows, double previousRows,
                               double peak, double previousPeak)
{
    return cost<=1.05*minimumCost && rows*1.05<previousRows
           && peak<=(1.+1.e-6)*previousPeak;
}

// Each theta row has a separate orientation budget. Price the mean of
// their required work, including rows which already hit the minimum.
// The convergence tests still use the maximum over all rows and elements.
inline double RowMultiplier(const FullAuto::Statistics &stats, bool ratios,
                            double budget, double minimum)
{
    if (stats.interval.empty() || !(budget>0) || !(minimum>=0) ||
        (ratios && stats.interval.size()!=stats.ratioInterval.size()))
        throw std::invalid_argument("Invalid azimuth pilot intervals");
    double sum=0.;
    for (size_t r=0;r<stats.interval.size();++r) {
        double error=0.;
        for (size_t j=0;j<16;++j) {
            error=std::max(error,stats.interval[r][j]);
            if (ratios) error=std::max(error,stats.ratioInterval[r][j]);
        }
        const double ratio=error/budget;
        sum+=std::max(minimum,ratio*ratio);
    }
    return sum/stats.interval.size();
}

// For a single orientation and a uniformly shifted azimuth rule, Q_P-Q_2P
// isolates the odd multiples of P. The mean square of that difference
// over paired pilot scrambles measures their effect on the sampled mean.
// Keep it separate from the fitted controls and all acceptance decisions.
inline double NestedRms(const FullAuto::Samples &coarse, const FullAuto::Samples &fine)
{
    if (fine.empty() || fine.size()!=coarse.size() || fine.front().empty())
        throw std::invalid_argument("Unpaired azimuth pilots");
    const size_t rows=fine.front().size();
    for (size_t s=0;s<fine.size();++s)
        if (fine[s].size()!=rows || coarse[s].size()!=rows)
            throw std::invalid_argument("Inconsistent azimuth pilot grids");
    double total=0.;
    for (size_t r=0;r<rows;++r) {
        double scale=0.;
        for (const auto &matrix:fine) scale+=matrix[r][0];
        scale/=fine.size();
        if (!(scale>0.)) return -1.;
        for (size_t s=0;s<fine.size();++s)
            for (size_t j=0;j<16;++j) {
                double delta=(fine[s][r][j]-coarse[s][r][j])/scale;
                total+=delta*delta;
            }
    }
    return std::sqrt(total/(16.*rows*fine.size()));
}
}

#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>

namespace FullAutoAngleReuse {

// Price a few more observation directions on an already required trace.
// Only broad, complete production packets count. Short calibration jobs
// and the fitted Mueller matrices themselves are not timing evidence.
struct Rates {
    std::map<unsigned,double> widths;
    void observe(unsigned seed, size_t rows, double trace, double diffraction) {
        if (rows < 8 || !(trace>0. && diffraction>0.)
            || !std::isfinite(trace) || !std::isfinite(diffraction)) return;
        const double capacity=rows*std::min(1.,trace/diffraction);
        auto entry=widths.emplace(seed,capacity);
        if (!entry.second) entry.first->second=std::min(entry.first->second,capacity);
    }

    size_t width() const {
        if (widths.size()<4) return 0;
        std::vector<double> samples;
        for (const auto& w:widths) samples.push_back(w.second);
        std::sort(samples.begin(),samples.end());
        // Leave headroom for transfer, imperfect overlap and clock changes.
        return std::min<size_t>(96,size_t(.75*samples[(samples.size()-1)/2]));
    }
};

struct Plan {
    size_t width=0;
    std::vector<int> demand;

    // Append only requested theta rows on the very same Sobol interval.
    // Do not open a new seed, change a partially completed packet, or
    // claim that any of the extra rows has passed a convergence check.
    size_t extend(const std::vector<double>& theta, int count, int offset,
                  const std::vector<std::set<double>>& covered,
                  std::vector<double>& missing) const {
        if (missing.empty() || missing.size()>=width || demand.size()!=theta.size()
            || !std::is_sorted(missing.begin(),missing.end())
            || covered.size()!=8 || count<=0 || offset<0) return 0;
        for (const auto& seen:covered)
            for (double x:missing) if (seen.count(x)) return 0;

        struct Candidate {double angle, distance;int budget;};
        std::vector<Candidate> candidates;
        const long long end=static_cast<long long>(offset)+count;
        for (size_t i=0;i<theta.size();++i) {
            // A row far below this interval is unlikely to ask for it in
            // the next two doublings. Its original budget stays unchanged.
            if (4LL*demand[i]<end || demand[i]>2*end) continue;
            const double x=theta[i];
            const auto next=std::lower_bound(missing.begin(),missing.end(),x);
            if (next!=missing.end() && *next==x) continue;
            if (std::any_of(covered.begin(),covered.end(),
                            [x](const std::set<double>& seen){return seen.count(x);})) continue;
            double distance=next==missing.end()?360.:*next-x;
            if (next!=missing.begin()) distance=std::min(distance,x-*(next-1));
            candidates.push_back({x,distance,demand[i]});
        }
        const size_t extra=std::min(width-missing.size(),candidates.size());
        std::partial_sort(candidates.begin(),candidates.begin()+extra,candidates.end(),
            [](const Candidate& a,const Candidate& b) {
                if (a.budget!=b.budget) return a.budget>b.budget;
                if (a.distance!=b.distance) return a.distance<b.distance;
                return a.angle<b.angle;
            });
        for (size_t i=0;i<extra;++i) missing.push_back(candidates[i].angle);
        std::sort(missing.begin(),missing.end());
        return extra;
    }
};

} // namespace FullAutoAngleReuse

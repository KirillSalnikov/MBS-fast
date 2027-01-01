#pragma once
#include "Transport.h"
#include <algorithm>
namespace mbsprism {
// A near-grazing plate ray can split far more often than an incidence in
// the body of the angular grid. Remember three separate launch ceilings
// so that a retry at 180 degrees does not throttle neighbouring angles.
// The byte budget enforced by Device remains the hard limit in all cases.
using PlateLimits = std::array<int,3>; // ordinary, 175 <= theta < 180, pole
inline PlateLimits plateLimits(const Model& m,unsigned budget,int depth,int fallback){
    if(m.cpu || !m.mixed || m.mesh() || m.D<=2.*m.H || m.extra<=m.depth+2 ||
       m.tau!=1.e-7 || m.phi!=32 || budget<3584)return {};
    const bool roomy=budget>=5120;
    PlateLimits plan{std::max(fallback,roomy?512:256),
                     depth<=160 && roomy?256:128,
                     depth<=128?64:budget>=8192?32:16};
    if(m.batchLimit>0)for(int& n:plan)n=std::min(n,m.batchLimit);
    return plan;
}

// The integrator separates the rear proposal from the exact pole before
// forming an active set. Its longer ray fans can exhaust the packet budget.
// Large detector sets spend almost all their time in diffraction. Avoid
// doubling their working set, then widen again as individual angles converge.
inline int columnPacketLimit(int active,double firstAngle){
    return active>256 || (firstAngle>=175. && firstAngle<180.) ? 512 : 1024;
}

// Initial incidence counts, not sample counts. Device enforces its byte
// budget on every allocation. A short packet is expensive even when very
// few rays survive, because every live reflection order reads a counter.
inline Counts incidentPlan(const Model& m, int panels, bool convex, double lastAngle,
                           unsigned freeBudgetMiB, Counts limits) {
    const bool tail=m.extra>m.depth+2 && m.tau==1.e-7;
    const bool simple=!m.mesh() || (convex && panels>0 && panels<=24);
    // At grazing incidence a single plate can produce a very long fan.
    // Keep the conservative limits in the rear proposal and on untested
    // aspect ratios. Do the same if the headroom is already small.
    const bool widePlate=!m.mesh() && m.D>2.*m.H && (lastAngle>=175. || m.D>8.*m.H);
    if(!m.cpu && m.mixed && tail && simple && !widePlate && freeBudgetMiB>=2048) {
        const bool dense=m.kind==0 || m.kind==4;
        const bool large=!dense && freeBudgetMiB>=2700;
        const int full=large?512:256;
        limits={4096,large?2048:1024,full,full};
        // A 1024-incidence packet reaches ~2750 MiB near backscatter.
        // Keep the ordinary byte cap, including when several jobs share a GPU.
        // The extra order can reach 256 even for a depth-192 estimate.
        // Its wider live front needs a separate, smaller launch ceiling.
        if(!m.mesh() && m.H>=m.D && m.H<=5.*m.D && m.phi==32 && freeBudgetMiB>=2800){
            if(m.depth<=192)limits[2]=1024;
            if(m.extra<=192)limits[3]=1024;
        }
    }
    if(m.batchLimit>0)for(int& n:limits)n=std::min(n,m.batchLimit);
    return limits;
}
}

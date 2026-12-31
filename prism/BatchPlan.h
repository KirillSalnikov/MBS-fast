#pragma once
#include "Transport.h"
#include <algorithm>
namespace mbsprism {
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
    }
    if(m.batchLimit>0)for(int& n:limits)n=std::min(n,m.batchLimit);
    return limits;
}
}

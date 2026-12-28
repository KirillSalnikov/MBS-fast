#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
namespace FullAutoThetaPilotPlan {
// A 512-pose, 64-azimuth pilot fits the same 16 Mi cell budget as
// Count() below. Leave room for nonuniform grids refined at both poles.
constexpr uint64_t pilotCells=UINT64_C(16)*1024*1024;
constexpr size_t compactRows=pilotCells/(512*64);
// A change of viewing direction by dtheta can change an aperture pair's
// phase by k*D*2*sin(dtheta/2). If even the requested grid commonly spans
// a quarter cycle per step, the coarser guards tend to trigger repeated
// tracing. This schedules direct rows, never certifies angular resolution.
inline bool PreferDirect(const std::vector<double>& theta, int initial,
                         double diameter, double wavelength) {
    if (initial<2 || theta.size()<=2*size_t(initial)-1 || theta.size()>compactRows
        || !(diameter>0. && wavelength>0.) || !std::isfinite(diameter)
        || !std::isfinite(wavelength)) return false;
    const double radians=std::acos(-1.)/180.;
    size_t wide=0;
    for (size_t i=1;i<theta.size();++i) {
        const double step=theta[i]-theta[i-1];
        if (!(step>0. && step<=180.)) return false;
        if (8.*diameter*std::sin(.5*radians*step)>=wavelength) ++wide;
    }
    return 2*wide>=theta.size()-1;
}

// Only a startup geometry proposal, never a production accuracy certificate.
// Keep every requested theta; bound implicit orientation/azimuth work instead.
inline int Count(int requested,size_t rows,int phi,bool explicitCount,
                 uint64_t budget=pilotCells){
    if(explicitCount||requested<=32||!rows||phi<=0)return requested;
    const uint64_t per=uint64_t(rows)>UINT64_MAX/uint64_t(phi)?UINT64_MAX:uint64_t(rows)*uint64_t(phi);
    int count=requested;
    while(count>32&&uint64_t(count)>budget/per)count=std::max(32,count/2);
    return count;
}
}

// Standalone, no CUDA device or optical calculation required.
#include "FullAutoPrismControls.h"
#include <cassert>
#include <limits>

int main() {
    using namespace FullAutoPrismControls;
    constexpr double coarse=9.9993845115759e-5, local=4.16929284e-6;
    const std::vector<double> rows{coarse,local,0.};
    assert(Refinement(coarse,rows,3,1)==local);
    assert(Refinement(coarse,rows,3,2)==0.);
    assert(Refinement(coarse,rows,3,0)==coarse);
    assert(Refinement(coarse,rows,4,1)==coarse);
    assert(Refinement(coarse,rows,3,3)==coarse);
    assert(Refinement(coarse,{},3,1)==coarse);
    // At 39.596 degrees the packet maximum comes from a different
    // direction. The row-local estimate must still use epsilon / 64.
    const double factor=0.0010712462004860022/coarse;
    assert(factor*coarse>.06/64 && factor*Refinement(coarse,rows,3,1)<.06/64);
    std::vector<double> v(2,0.);
    IncludeBound(v,0,rows,3,1,coarse);
    IncludeBound(v,1,rows,3,2,coarse);
    IncludeBound(v,0,{0.,.5*local},2,1,coarse);
    IncludeBound(v,1,rows,3,0,coarse);
    assert(v.size()==2 && v[0]==local && v[1]==coarse);
    // A legacy leg invalidates the narrow bound for the entire prefix.
    IncludeBound(v,0,{},3,1,coarse);
    IncludeBound(v,0,rows,3,1,coarse);
    assert(v.empty());
    for (double x:{-1.,2.*coarse,std::numeric_limits<double>::quiet_NaN()}) {
        assert(Refinement(coarse,{x},1,0)==coarse);
        v.assign(1,0.);
        IncludeBound(v,0,{x},1,0,coarse);
        assert(v.empty());
    }
}

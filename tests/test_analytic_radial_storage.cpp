// Verify checkpointed prefixes against the old forward recurrence. This
// compares all intervals, not just grid corners coinciding with edges.
#include "../src/AnalyticFacetAverage.cpp"
#include <iostream>
#include <stdexcept>

int main()
{
    using namespace AnalyticFacetAverage;
    Green green;
    size_t checks=0;
    for(double step:{.06,.03,.015})for(size_t n:{4,512,513,514,517,1025,32769,65539,1763,33}){
        green.Reset(step,n,4);
        for(size_t i=0;i<n;++i){
            green.g[i]=std::sin(.17*i)/(1.+.001*i);
            green.d[i]=.15*std::cos(.17*i);
        }
        green.BuildPrefixes();
        if(green.sums.size()>(n+Green::block-1)/Green::block)
            throw std::runtime_error("unbounded prefix storage");
        std::vector<double> I(n),J(n);
        for(size_t i=0;i+1<n;++i){
            double a,b,c,e;green.Polynomial(i,a,b,c,e);
            double h=a+b/2+c/3+e/4;
            I[i+1]=I[i]+step*h;
            J[i+1]=J[i]+step*(i*step)*h+step*step*(a/2+b/3+c/4+e/5);
        }
        if(green.Same(0.)!=0.)throw std::runtime_error("coincident origin");
        for(size_t k=0;k+1<n;++k){
            const double z=(k+.731)*step;
            const size_t i=size_t(z/step);
            double t=(z-i*step)/step,a,b,c,e;
            green.Polynomial(i,a,b,c,e);
            double h=t*(a+t*(b/2+t*(c/3+t*e/4)));
            double j=t*t*(a/2+t*(b/3+t*(c/4+t*e/5)));
            double A=I[i]+step*h,B=J[i]+step*(i*step)*h+step*step*j;
            const double full=2/z*(A-B/z),actual=green.Same(z);
            if(!std::isfinite(actual)||std::abs(full-actual)>2.e-13*std::max(1.,std::abs(full)))
                throw std::runtime_error("radial prefix mismatch");
            ++checks;
        }
    }
    // A worker can see long, short and then long rows in a single pass.
    // Reused storage must never leak an earlier row into a later one.
    Basis basis(128,5000.,.06);
    Moments moments({1.3116,0.},128);
    for(double q:{8.,218.,.15,71.,1120.,130.,80.}){
        const auto a=moments.At(.31+q*1.e-4);
        const auto full=basis.Combine(a,q);
        basis.CombineInto(green,a,q,-1);
        if(full.g!=green.g||full.d!=green.d||full.Same(q)!=green.Same(q))
            throw std::runtime_error("retained scratch data after a size change");
    }
    std::cout<<"PASS "<<checks<<" prefix cells and 7 changes in radial length\n";
}

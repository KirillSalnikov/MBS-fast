#include "FullAutoPhiCost.h"
#include "handler/AzimuthBandlimit.h"
#include <cassert>
#include <iostream>

namespace {
const double twoPi=2.*std::acos(-1.);
// One term from a pair of aperture points, with the largest allowed
// polarization shift. No Fourier recurrences are used in this reference.
double periodic(int p, double x, int shift) {
    double sum=0.;
    for(int j=0;j<p;++j) {
        double phi=twoPi*j/p+.417;
        sum+=std::cos(x*std::cos(phi-.213)+shift*phi+.159);
    }
    return sum/p;
}
template<class Fn> void invalid(Fn fn) {
    bool caught=false;
    try {fn();} catch (const std::invalid_argument&) {caught=true;}
    assert(caught);
}
}

int main() {
    using namespace FullAutoPhiCost;
    assert(TraceAwareSeconds(2.,3.,15.,0.)==6.);
    assert(TraceMultiplier(1.5,2.,64.)==2.);
    assert(TraceMultiplier(13.13,2.,64.)==16.);
    assert(TraceMultiplier(17.86,2.,64.)==32.);
    assert(TraceMultiplier(24.,2.,64.)==32.);
    assert(TraceMultiplier(100.,2.,64.)==64.);
    assert(TraceAwareSeconds(2.,3.,15.,.25)==9.);
    assert(TraceAwareSeconds(2.,3.,15.,1.)==18.);
    assert(TraceAwareSeconds(2.,3.,3.,1.)==6.);
    using namespace FullAuto;
    using AzimuthFourier::ProductNodes;
    using AzimuthFourier::HarmonicOrder;
    assert(HarmonicOrder(0.)==0);
    int last=0;
    for (int j=1;j<=8192;++j) {
        const double x=double(j)/8;
        const int n=HarmonicOrder(std::nextafter(x,0.));
        assert(n>=last && n>x && std::sqrt((n-x)*(n+x))-n*std::acosh(n/x)<=-53.);
        assert(HarmonicOrder(x)>=n);
        last=n;
    }
    for (double x:{1.e-10,1.e-4,9.,1024.,1024.1,100000.}) {
        const int n=HarmonicOrder(x);
        assert(n>x && std::sqrt((n-x)*(n+x))-n*std::acosh(n/x)<=-53.);
    }
    invalid([]{HarmonicOrder(-1.);});
    invalid([]{HarmonicOrder(NAN);});
    for (double x:{0.,1.e-9,.001,.1,1.,2.,11.25,99.,217.,711.,2500.}) {
        int n=ProductNodes(x,1.e-10);
        assert(n>x+4 && ProductNodes(x,1.e-17)>=n);
        for(int shift=-4;shift<=4;++shift)
            assert(std::abs(periodic(n,x,shift)-periodic(16384,x,shift))<1.01e-10);
    }
    invalid([]{ProductNodes(-1.,1.e-11);});
    invalid([]{ProductNodes(0.,0.);});
    Statistics stats;
    invalid([&]{RowMultiplier(stats,false,1.,1.);});
    stats.interval.resize(2);
    stats.interval[0][15]=.06;
    invalid([&]{RowMultiplier(stats,true,.02,1.);});
    stats.ratioInterval.resize(2);
    stats.ratioInterval[1][11]=.04;
    assert(std::abs(RowMultiplier(stats,false,.02,1.)-5.)<1.e-12);
    assert(std::abs(RowMultiplier(stats,true,.02,1.)-6.5)<1.e-12);
    assert(PreferFewerSamples(10.1,9.9,2.94,4.69,66.56,66.56));
    assert(!PreferFewerSamples(10.6,9.9,2.94,4.69,66.56,66.56));
    assert(!PreferFewerSamples(10.1,9.9,4.60,4.69,66.56,66.56));
    assert(!PreferFewerSamples(10.1,9.9,2.94,4.69,67.,66.56));
    invalid([&]{RowMultiplier(stats,false,0.,1.);});
    Samples coarse(8,Matrix(2)),fine=coarse;
    assert(NestedRms(coarse,fine)<0.);
    for(int i=0;i<8;i++) {
        for(int r=0;r<2;++r) coarse[i][r][0]=fine[i][r][0]=2.;
        // Q4 keeps harmonic 4. Q8 removes it. Both keep harmonic 8.
        const auto q=[i](int p){
            double sum=0.;
            for(int j=0;j<p;j++) {
                double a=twoPi*(i/32.+double(j)/p);
                sum+=std::cos(4.*a)+7.*std::cos(8.*a);
            }
            return sum/p;
        };
        coarse[i][1][5]=q(4);
        fine[i][1][5]=q(8);
    }
    assert(std::abs(NestedRms(coarse,fine)-.0625)<1.e-13);
    coarse[1].pop_back();
    invalid([&]{NestedRms(coarse,fine);});
    std::cout<<"PASS: azimuth product tail, row budgets and nested harmonics\n";
}

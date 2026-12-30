#include "PrismHaar.h"
#include <cassert>
#include <cmath>
#include <iostream>

static void checkInverse(double width,double mass) {
    for(int i=0;i<=10000;++i) {
        const double q=i/10000.;
        double x=q;
        double h=PrismHaar::Proposal::draw(x,width,mass);
        const double r=width+(1.-x);
        const double F=x*(1.-mass+mass*width/r);
        assert(x>=0. && x<=1. && h>0. && std::isfinite(h));
        assert(std::abs(q-F)<2.e-15+2.e-15/width);
    }
}

int main() {
    const double pi=std::acos(-1.);
    for(const double w:{1.e-6,1.e-4,.001,.1,1.,2.,15.})
        for(const double mass:{.055,.52,.85})checkInverse(w,mass);
    const auto band=PrismHaar::Band::make(220.1,.532);
    assert(band.weight(pi)==1 && band.weight(pi-0.01*pi/180.)==1);
    assert(band.weight(170.*pi/180.)==0);
    assert(std::abs(band.weight(pi-16./band.scale)-.5)<2.e-13);

    for(int nu:{1,2})for(int nv:{1,2,6,12}) {
        // Midpoint cubature of the push-forward in every sector, including
        // folds across the equator and unreduced gamma. Test mixed moments.
        const auto p=PrismHaar::Proposal::make(8.,3.,1.,1.-nu,nv*pi/6.);
        const int n=1024;
        double m=0.,mu=0.,mv=0.,muv=0.;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
            double u=(i+.5)/n,v=(j+.5)/n;
            const double w=p(u,v)/(n*n);
            assert(u>=0. && u<=1. && v>=0. && v<=1. && w>0. && w*n*n<=1./.425);
            m+=w;mu+=w*u;mv+=w*v*v;muv+=w*u*v;
        }
        assert(std::abs(m-1.)<2.e-5 && std::abs(mu-.5)<2.e-5);
        assert(std::abs(mv-1./3)<2.e-5 && std::abs(muv-.25)<2.e-5);
    }
    std::cout<<"PASS prism Haar inverse, angular window, constant, first and mixed moments\n";
}

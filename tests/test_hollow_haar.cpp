// g++ -O2 -std=c++11 -Isrc/math tests/test_hollow_haar.cpp -o /tmp/test_hollow_haar
#include "HollowHaar.h"
#include <cassert>
#include <complex>
#include <iostream>
#include <set>

namespace {
void checkLattice(){
    HollowHaar::ShiftedLattice grid, other;
    grid.reset(9013);
    other.reset(9014);
    for (unsigned n : {16u,64u,256u,512u,1024u}) {
        std::set<unsigned> xs,ys,zs;
        std::complex<double> nonresonant{}, resonant{};
        for(unsigned j=0;j<n;++j) {
            double x,y,z, a,b,c;
            grid.get(j,x,y,z);
            other.get(j,a,b,c);
            assert(x!=a && y!=b && z!=c);
            assert(x>=0 && x<1 && y>=0 && y<1 && z>=0 && z<1);
            xs.insert(unsigned(x*n));ys.insert(unsigned(y*n));zs.insert(unsigned(z*n));
            const double tau=2*std::acos(-1.);
            nonresonant+=std::polar(1.,tau*(x+2*y-z));
            resonant+=std::polar(1.,tau*(39*x-y));
        }
        assert(xs.size()==n && ys.size()==n && zs.size()==n);
        assert(std::abs(nonresonant)<1e-12*n);
        if(n<=256) assert(std::abs(std::abs(resonant)-n)<1e-12*n);
    }
}
double edge(double x,double s) {
    return s*(1+s)/((1+s-x)*(1+s-x));
}
double part(double x,const HollowHaar::Focus& spot) {
    return (spot.primitive(x)-spot.primitive(0.))/(spot.primitive(1.)-spot.primitive(0.));
}
double cdf(double x,const HollowHaar::Focus& spot,const HollowHaar::Focus& rear,
           double s,double a,double b,double c) {
    return x*(1-a-b-c)+a*s*x/(1+s-x)+b*part(x,spot)+c*part(x,rear);
}
double density(double x,const HollowHaar::Focus& spot) {
    const double d=x-spot.centre;
    return spot.width*spot.width/
        (std::pow(d*d+spot.width*spot.width,1.5)*(spot.primitive(1.)-spot.primitive(0.)));
}
void check(const HollowHaar::Joint& p){
    double mass=0.,xmean=0.,ymean=0.,moment=0.;
    const int n=320;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
        const double a=(i+.5)/n,b=(j+.5)/n;
        double x=a,y=b;
        const double weight=p(x,y),s=p.base.betaWidth,t=p.base.gammaWidth;
        const double h=edge(x,s),g=edge(y,t),f=density(x,p.beta);
        const double r=density(x,p.rearU);
        const double d=1-2*p.base.strip-p.base.corner-p.mass-p.tilt
            +p.base.strip*(h+g)+p.base.corner*h*g+p.mass*f*density(y,p.gamma)
            +p.tilt*r*density(y,p.rearV);
        assert(x>=0&&x<=1&&y>=0&&y<=1&&weight>0&&weight<=1/.72);
        assert(std::fabs(d*weight-1.)<2e-12);
        const double e=p.base.strip+p.base.corner;
        const double marginal=1-e-p.mass-p.tilt+e*h+p.mass*f+p.tilt*r;
        assert(std::fabs(cdf(x,p.beta,p.rearU,s,e,p.mass,p.tilt)-a)<1e-12);
        assert(std::fabs(cdf(y,p.gamma,p.rearV,t,(p.base.strip+p.base.corner*h)/marginal,
                             p.mass*f/marginal,p.tilt*r/marginal)-b)<1e-12);
        mass+=weight;xmean+=x*weight;ymean+=y*weight;moment+=x*x*y*weight;
    }
    const double q=1./(n*n);
    assert(std::fabs(mass*q-1.)<3e-5 && std::fabs(xmean*q-.5)<3e-5);
    assert(std::fabs(ymean*q-.5)<3e-5 && std::fabs(moment*q-1./6.)<3e-5);
}
}
int main(){
    checkLattice();
    const HollowHaar::Proposal p{{.6,.02},{.4,.05},{.8,.14},{.75,.25},4};
    assert(HollowHaar::Proposal::decode(p.encode()).encode()==p.encode());
    assert(!HollowHaar::isLattice(p.encode()));
    assert(HollowHaar::isLattice("rank1-v1,"+p.encode()));
    assert(HollowHaar::Proposal::decode("rank1-v1,"+p.encode()).encode()==p.encode());
    for(double s:{.003,.02,.2})check(p.density(s));
    for(int i=0;i<32;++i) {
        const double w=std::ldexp(1.,i-32);
        for(int bits:{0,1,4,6,16})assert(HollowHaar::shift(HollowHaar::shift(w,bits),32-bits)==w);
    }
    for(const auto* bad:{"1,2,3","0,0,0,0,1,1,1,1,1","1,0,1,1,1,1,1,1,32",
                         "0,0,.1,.1,.5,.5,.1,.1,1x","-.1,0,.1,.1,.5,.5,.1,.1,1",
                         "1,0,.1,.1,.8,.5,.1,0,4"}) {
        bool rejected=false;
        try {HollowHaar::Proposal::decode(bad);}catch(const std::invalid_argument&) {rejected=true;}
        assert(rejected);
    }
    std::cout<<"PASS hollow Haar density, Jacobian, moments, azimuth bits and spectral lattice\n";
}

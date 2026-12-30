#include "PrismAzimuth.h"
#include <cassert>
#include <cmath>
#include <iostream>

int main() {
    const double pi=std::acos(-1.);
    double worst=0.,mirror=0.;
    const int n=1<<18;
    for(double beta:{.08,.7,1.3,1.546,2.4})for(double angle:{0.,.01,.5,1.43,2.62,3.10,3.141,pi}) {
        const double alpha=.249321;
        const auto frame=PrismAzimuth::Frame::make(alpha,beta,11810.,2599.,1.3116);
        const auto reflected=PrismAzimuth::Frame::make(-alpha,beta,11810.,2599.,1.3116);
        const double ct=std::cos(angle),st=std::sin(angle);
        double integrals[7]={};
        for(int i=0;i<n;++i) {
            const double phi=(i+.5)/n;
            const double x=std::cos(phi*2*pi),y=std::sin(phi*2*pi);
            const auto v=frame.draw(ct,st,phi,x,y),u=reflected.draw(ct,st,1.-phi,x,-y);
            const double w=v.densityInv;
            assert(w>0. && w<=7.151);
            assert(std::abs(v.c*v.c+v.s*v.s-1.)<2e-14);
            assert(std::abs(v.rc*x-v.rs*y-v.c)<2e-14 && std::abs(v.rs*x+v.rc*y-v.s)<2e-14);
            mirror=std::fmax(mirror,std::abs(v.c-u.c)+std::abs(v.s+u.s)+std::abs(w-u.densityInv));
            if(angle==pi || angle==0.)assert(w==1. && v.c==x && v.s==y && v.rs==0.);
            integrals[0]+=w;
            double c=v.c,s=v.s;
            for(int j=1;j<=5;j+=2) {
                integrals[j]+=w*c;
                integrals[j+1]+=w*s;
                const double t=c*v.c-s*v.s;
                s=c*v.s+s*v.c;
                c=t;
            }
        }
        for(int j=0;j<7;++j)worst=std::fmax(worst,std::abs(integrals[j]/n-(j==0?1.:0.)));
    }
    // A formerly discontinuous decision was |x| <= 1+4w. Cross both
    // signs with identical coordinates; no other component should move
    // off its own continuous quantile when a branch leaves the cone.
    const double beta=1.107, alpha=.7531, kH=2.*pi*112.2/1.55;
    const auto frame=PrismAzimuth::Frame::make(alpha,beta,kH,2.*pi*73.72/1.55,1.2906);
    double maxJump=0.;
    for(double sign:{-1.,1.}) {
        // For z=-cos(beta), |x| = cot(beta) tan(theta/2).
        // sin(beta)sin(theta)+4*side = cos(beta)(1-cos(theta)).
        const double a=beta+std::acos(std::cos(beta)-4.*frame.side);
        const double angle=sign<0.?a:pi-a;
        for(int i=0;i<4096;++i) {
            const double p=(i+.5)/4096;
            const auto draw=[&](double dt){return frame.draw(std::cos(angle+dt),
                std::sin(angle+dt),p,std::cos(2.*pi*p),std::sin(2.*pi*p));};
            const auto u=draw(-1.e-10),v=draw(1.e-10);
            maxJump=std::fmax(maxJump,std::abs(u.c-v.c)+std::abs(u.s-v.s)
                              +std::abs(u.densityInv-v.densityInv));
        }
    }
    assert(maxJump<1.e-6);
    std::cout<<"largest change across visibility boundary "<<maxJump<<std::endl;
    std::cout<<"moment error "<<worst<<" mirror "<<mirror<<std::endl;
    assert(worst<2.e-4 && mirror<1.e-7);
}

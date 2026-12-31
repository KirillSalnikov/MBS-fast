#include "multilevel.hpp"
#include <iostream>
#include <stdexcept>
using namespace eik;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void normalization(double kd){
    BasalIncidence b;
    double fixed=.09;
    require(b.invert(fixed)==1. && fixed==.09,"disabled warp changed an incidence");
    b.enable(kd);
    constexpr int n=1<<18;
    const double h=b.h, p=b.fraction;
    double mass=0.,moment=0.,spike=0.,prev=-1.;
    for(int i=0;i<n;++i){
        const double r=(i+.5)/n;
        double u=r;
        const double d=b.invert(u),f=(1.-p)*u+p*u*(1.+h)/(h+u);
        require(u>prev && u<1. && d>0. && std::abs(r-f)<2.e-15,"bad inverse CDF");
        prev=u;
        mass+=1./d;
        moment+=u*u/d;
        spike+=h*(1.+h)/((h+u)*(h+u)*d);
    }
    require(std::abs(mass/n-1.)<2.e-6 && std::abs(moment/n-1./3.)<1.e-9 &&
            std::abs(spike/n-1.)<1.5e-5,"wrong Jacobian of the normal-incidence channel");
}
void composite(){
    constexpr double kd=1200.,kh=180.;
    Lattice previous(82091,.01,32,false,false,true),focus=previous;
    focus.focusBase(kd);
    for(int j=0;j<512;++j){
        Light a(0.,0.),b(0.,0.);
        Rotation r{},s{};
        previous.sample(a,r,j,3);focus.sample(b,s,j,3);
        require(a.d.x==b.d.x && a.d.y==b.d.y && a.d.z==b.d.z && r.c==s.c &&
                r.s==s.s && r.weight==s.weight,"ordinary sampling changed");
    }
    focus.focusBackscatter(kh,kd/kh);
    constexpr int n=65536;
    int near=0;
    double mass=0.,cos2=0.,azimuth=0.;
    for(int k=0;k<shifts;++k)for(int j=0;j<n;++j){
        Light l(0.,0.);
        Rotation rot{};
        focus.sample(l,rot,j,k);
        require(rot.replica==k && rot.weight>0 && std::isfinite(rot.weight),"invalid replica");
        const double w=rot.weight/(shifts*n);
        mass+=w;cos2+=w*l.d.z*l.d.z;
        azimuth+=w*std::cos(6.*std::atan2(-l.d.y,l.d.x));
        near+=1.+l.d.z<8./(kd*kd);
    }
    require(near>shifts*n/20,"lost the basal lobe");
    std::cout<<"weighted moments "<<mass<<" "<<cos2<<" "<<azimuth<<" near "<<near<<std::endl;
    require(std::abs(mass-1.)<2.e-4 && std::abs(cos2-1./3.)<2.e-4 &&
            std::abs(azimuth)<2.e-4,"incorrect product of the three incidence weights");
}
}
int main(){
    for(double kd:{1.,42.,1200.,18000.,4.e5})normalization(kd);
    composite();
}

#include "multilevel.hpp"
#include <iostream>
#include <stdexcept>
using namespace eik;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void panelOrder(){
    Face panels[256]{};
    Bounds bound{{.5,.5,0.},.25,{.25,0.,0.},{0.,.25,0.}};
    const Vec d{0.,0.,1.};
    for(int count:{1,13,20,31,32,33,63,64,65,191,255,256}){
        for(int mode=0;mode<5;mode++){
            for(int i=0;i<count;++i){
                auto& f=panels[i];
                const bool valid=mode==1 || (mode==2 && (i==31 || i==96 || i==count-1)) ||
                    (mode==3 && (i%32==31 || i%32==0)) || (mode==4 && (i%3)==1);
                f.a={0.,0.,1.};f.n={0.,0.,valid?1.:-1.};
                f.dualU={1.,0.,0.};f.dualV={0.,1.,0.};
            }
            for(int from:{0,count/2,count-1}) {
                PanelCursor serial,ranked;
                for(int face=0;face<count;++face){
                    if(face==from || panels[face].n.z<0.)continue;
                    require(serial.next(panels,count,from,d,bound,false)==face,"serial panel order");
                    require(ranked.next(panels,count,from,d,bound,true)==face,"ranked panel order");
                }
                require(serial.next(panels,count,from,d,bound,false)==-1 &&
                        ranked.next(panels,count,from,d,bound,true)==-1,"extra target panel");
            }
        }
    }
}
void apertureMoments(){
    Mask m{};
    m.full(0);
    auto near=[](float x,double y){return std::abs(x-y)<2.e-5;};
    auto verify=[&](){
        // Uniform (U,V) on the unit square. X=2U, Y=U+3V.
        // Var(X)=1/3, Cov(X,Y)=1/6, Var(Y-X/2)=3/4.
        auto g=ApertureGuide::make(m,{2,-1,0},{0,-3,0},{0,0,1},{0,1,0},1.);
        require(near(g.azimuth,1./3.) && near(g.polar,.75) && near(g.slope,.5),
                "incorrect projected second moments");
        float u=1.f,v=1.f;
        auto shift=g.adjust(.001f,.03f,.5f,u,v);
        require(near(u,2.2/3.) && near(v,1.65) && near(shift,.03),"wrong conditional peak");
        require(std::abs(g.adjust(1.f,.9f,.00001f,u,v))<=.12001f && u>0.f && v>0.f,
                "unbounded center in the far tail");
    };
    verify();
    for(int i=0;i<4;i++){m.v[i].x+=16.;m.v[i].y-=24.;}
    std::reverse(m.v,m.v+4);
    verify();
    m.full(1);
    auto triangle=ApertureGuide::moments(m,1,0,0,1);
    require(near(triangle.azimuth,1./18.) && near(triangle.polar,1./24.) &&
            near(triangle.slope,-.5),"wrong triangle covariance");
    require(!ApertureGuide::moments(m,1,2,2,4).azimuth &&
            !ApertureGuide::make(m,{1,0,0},{0,1,0},{0,0,1},{0,0,1},2.).azimuth,
            "degenerate projections should use the area law");
    m.n=0;
    require(!ApertureGuide::moments(m,1,0,0,1).azimuth,"empty footprint");
}
void azimuthDensity(){
    // Test the proposal with overlapping broad and very narrow components.
    // Weight against the full mixture, including when a uniform point wins.
    BeamLobes g{};
    double x=.6,y=.8;
    require(g.draw(.92,x,y)==1. && x==.6 && y==.8,"uniform detector changed");
    g.push({1.f,0.f,.001f,.25f});
    g.push({.99995f,.01f,.03f,.20f});
    g.push({-.8f,.6f,.25f,.15f});
    g.push({0.f,-1.f,.0002f,.10f});
    require(g.count==BeamLobes::limit,"missing azimuth component");
    constexpr int n=1<<20;
    double mass=0.,c1=0.,s1=0.,c2=0.,s2=0.;
    for(int i=0;i<n;++i){
        const double w=g.draw(.87+(i+.5)/n,x,y);
        require(w>0. && w<3.334 && std::abs(x*x+y*y-1.)<3.e-15,"bad guide direction or weight");
        mass+=w;c1+=x*w;s1+=y*w;c2+=(x*x-y*y)*w;s2+=2.*x*y*w;
    }
    require(std::max({std::abs(mass-n),std::abs(c1),std::abs(s1),std::abs(c2),std::abs(s2)})/n<1.e-5,
            "biased azimuthal moments");
}
void frontCapacity(){
    FrontCapacity fronts;
    fronts.enabled=true;
    int calls=0,resets=0;
    auto grow=[&](FrontSizes& v){
        ++calls;
        require(v.left==512 && v.right==512,"unexpected cold size");
        v={1300,1024};return 27;
    };
    auto clear=[&](){++resets;};
    require(fronts.trace(96,8,24000,grow,clear)==27,"first front");
    fronts.trace(24,8,24000,grow,clear);
    // At low headroom the solver leaves the initial sizes unchanged.
    fronts.trace(96,8,8192,grow,clear);
    auto limited=[&](FrontSizes& v){
        if (v.left==1300 && v.right==1024)throw BatchBudget();
        return grow(v);
    };
    require(fronts.trace(96,8,24000,limited,clear)==27,"capacity retry failed");
    require(calls==4 && resets==1 && fronts.reused==1 && fronts.retries==1,"capacity retry count");
    auto invalid=[](FrontSizes&)->int{throw std::logic_error("other failure");};
    bool propagated=false;
    try { fronts.trace(96,8,24000,invalid,clear); } catch (const std::logic_error&) {propagated=true;}
    require(propagated && resets==1,"hid an unrelated failure");
    auto small=[](FrontSizes& v){
        require(v.left==128 && v.right==128,"length from a different packet");return 9;
    };
    fronts.trace(96,2,24000,small,clear);
}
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
void plateCone(){
    PlateCone polar;
    require(polar.draw(.7)==.7 && polar.correction(.7,.57)==0.,"disabled plate proposal");
    for (double kd:{400.,1500.,18000.}) {
        polar.enable(kd);
        // The inverse map has two increasing branches. The weights
        // must account for both branches even where they overlap.
        constexpr int count=1<<18;
        double mass=0.,second=0.,ridge=0.;
        for(int i=0;i<count;++i){
            double x=polar.draw((i+.5)/count);
            double q=1.+polar.correction(x,1.);
            require(x>=0. && x<=1. && q>=1.-PlateCone::share,"invalid plate density");
            mass+=1./q;
            second+=x*x/q;
            ridge+=1./(polar.span*(polar.h+(1.-x))*q);
        }
        require(std::abs(mass/count-1.)<2.e-8 && std::abs(second/count-1./3.)<2.e-8 &&
                std::abs(ridge/count-1.)<2.e-7,"incorrect polar marginal");
    }
    // Include overlap with the original horizontal, critical and side channels.
    // The test probes both the base normal and the azimuthal conditional law.
    constexpr double kd=1500.,kh=220.;
    std::vector<double> grid{175.,177.3,179.1,179.98,180.};
    Lattice previous(82091,.01,32,false,false,true),focus=previous;
    focus.focusPlateCone();
    for(int k=0;k<256;k++){
        Light l(0.,0.),r(0.,0.);Rotation a{},b{};
        previous.sample(l,a,k,2);focus.sample(r,b,k,2);
        require(l.d.x==r.d.x && l.d.z==r.d.z && a.weight==b.weight,"plate focus leaked into side angles");
    }
    focus.focusCone(kh,kd/kh,1.3116,grid);
    constexpr int n=1<<16;
    double mass=0.,moment=0.,azimuth=0.,near=0.;
    for(int k=0;k<shifts;++k)for(int j=0;j<n;++j){
        Light l(0.,0.);Rotation r{};
        focus.sample(l,r,j,k);
        require(r.replica==k && r.weight>0 && std::isfinite(r.weight),"invalid plate weight");
        const double w=r.weight/(n*shifts);
        mass+=w;moment+=w*l.d.z*l.d.z;
        azimuth+=w*std::cos(6.*std::atan2(-l.d.y,l.d.x));
        if (1.+l.d.z<1.e-4)near+=w;
    }
    std::cout<<"plate cone moments "<<mass<<" "<<moment<<" "<<azimuth<<" near "<<near<<std::endl;
    require(std::abs(mass-1.)<5.e-4 && std::abs(moment-1./3.)<5.e-4 &&
            std::abs(azimuth)<5.e-4 && std::abs(near-1.e-4)<2.e-6,"incorrect plate cone Jacobian");
}
void sideIncidence(){
    constexpr int n=1<<16;
    for(bool bullet:{false,true})for(double k:{1200.,18000.}){
        const Domain domain{bullet ? 2. : 1.,pi/6.,true};
        Lattice focused(82091,.01,32,false,false,true,domain);
        focused.focusSides(k);
        double mass=0.,mu=0.,mu2=0.,az=0.,cross=0.;
        int side=0;
        for(int i=0;i<shifts;i++)for(int j=0;j<n;j++){
            Light l(0.,0.);
            Rotation rot{};
            focused.sample(l,rot,j,i);
            require(rot.replica==i && rot.weight>0 && rot.weight<2.4,"side weight or shift");
            const double w=rot.weight/(shifts*n),z=-l.d.z;
            const double gamma=std::atan2(-l.d.y,l.d.x);
            const double a=std::cos(6.*gamma);
            mass+=w;mu+=w*z;mu2+=w*z*z;az+=w*a;cross+=w*a*z;
            side+=gamma>.99*domain.gammaRange;
        }
        std::cout<<"side moments "<<bullet<<" kL="<<k<<' '<<mass<<' '<<mu<<' '<<mu2<<' '<<az<<' '<<cross<<std::endl;
        require(side>shifts*n/8,"missed the narrow side lobe");
        require(std::abs(mass-1.)<2.e-4 && std::abs(mu-(bullet?0.:.5))<2.e-4 &&
                std::abs(mu2-1./3.)<2.e-4 && std::abs(az)<2.e-4 &&
                std::abs(cross)<2.e-4,"incorrect side Jacobian or folded symmetry");
    }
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
    panelOrder();
    apertureMoments();
    azimuthDensity();
    frontCapacity();
    for(double kd:{1.,42.,1200.,18000.,4.e5})normalization(kd);
    plateCone();
    sideIncidence();
    composite();
}

#include "Transport.h"
#include "AzimuthOrbit.h"
#include "multilevel.hpp"
#include "IceGeometry.h"
#include <iostream>

namespace {
using namespace eik;
using mbsprism::AzimuthOrbit;

void require(bool ok){
    if(!ok)throw std::runtime_error("incorrect gamma folding");
}
Z component(Vec v,int spin){
    const double r=std::sqrt(.5);
    return spin==0?Z{v.z,0.}:Z{r*v.x,-spin*r*v.y};
}
Z entry(double beta,double gamma,double theta,double phi,Jones j,int a,int b){
    auto l=Light(beta,gamma);
    Frame i=Detector::make(l,0.,phi).axes,o=Detector::make(l,theta,phi).axes;
    Z u=component(o.p,a),v=component(o.s,a);
    return (u*j.a+v*j.c)*component(i.p,b).conj()+(u*j.b+v*j.d)*component(i.s,b).conj();
}
void exercise(int kind,double height,double width,double theta){
    const int full=96,depth=8;
    const double beta=62.341*pi/180.,az=13.671*pi/180.;
    mbsprism::Model m{height,width,.532,1.3116,0.,1.e-7,.01,4,depth,depth,depth+2,
            32,0,330472,2048,false,true,false,kind};
    auto mesh=mbsprism::icePanels(m);
    Shape shape(m.re,kind==1?width/height:1.,0.,true);
    if(kind!=1)shape.attach(mesh.panels.data(),int(mesh.panels.size()),mesh.req,mesh.rims.data());
    const double k=2.*pi*(kind==1?height:mesh.length)/m.lambda;
    Device d(true);
    Buffer<Mode> data(d);
    auto orbit=AzimuthOrbit::forKind(kind);
    orbit.check(kind==1?Domain{}:mesh.domain());
    int traces=0;
    auto illumination=[&](double gamma,Jones* reflected){
        ++traces;
        Light sun(beta,gamma);
        eik::Transport a{};
        int n=kind==1?prism(d,&shape,&sun,1,depth,m.tau,data,a,0.,0.,faces,{},0)
                     :prism<true>(d,&shape,&sun,1,depth,m.tau,data,a,0.,0.,shape.count,{},0);
        FarField far(d,&shape,data,n,1,a.lastDirect,0.,true,&sun,int(mesh.screen.size()));
        Radiation job{far.shape,far.rows,far.src.p,nullptr,nullptr,nullptr,0,0,k};
        auto field=[&](double phi){
            Detector det=Detector::make(sun,theta,phi);
            return det.finish(job.integrate(0,far.begin[1],det),k);
        };
        if(reflected)*reflected=field(-az);
        return field(az);
    };
    auto z=orbit.sector<Jones>(full,illumination);
    require(traces==full/12);
    auto c=orbit.spectrum(z,[](double x){return cis(x);});
    Mueller spectral{},ref{};
    for(auto term:c){
        auto y=Mueller::from(term);
        for(int p=0;p<16;++p)spectral.m[p]+=y.m[p];
    }
    double energy=0.,err=0.;
    for(int i=0;i<full;++i){
        double g=(i+.5)*2.*pi/full;
        Jones j=illumination(g,nullptr);
        auto y=Mueller::from(j);
        for(int p=0;p<16;++p)ref.m[p]+=y.m[p]/full;
        for(int a=-1;a<=1;++a)for(int b=-1;b<=1;++b){
            Z actual=entry(beta,g,theta,az,j,a,b),recovered{};
            for(int t=0;t<int(c.size());++t){
                int h=orbit.harmonic(t-int(c.size())/2,a,b);
                recovered=recovered+entry(beta,0.,theta,az,c[t],a,b)*cis(g*h);
            }
            energy+=actual.sq();err+=(actual-recovered).sq();
        }
    }
    require(energy>0. && ref.m[0]>0.);
    for(int p=0;p<16;++p)require(std::abs(spectral.m[p]-ref.m[p])<1.e-8*ref.m[0]);
    require(err<1.e-16*energy);
    std::cout<<"orbit "<<kind<<" theta "<<theta*180./pi<<" lab error "<<std::sqrt(err/energy)<<'\n';
}
}
int main(){
    auto file=AzimuthOrbit::forKind(0);
    file.check(Domain::sphere());
    require(file.traces(96)==96);
    bool rejected=false;
    try{file.check(Domain{});}catch(const std::logic_error&){rejected=true;}
    require(rejected);
    for(double deg:{0.,22.,174.1,180.}){
        double theta=deg*pi/180.;
        exercise(1,354.8,131.1,theta);
        exercise(1,17.1,100.,theta);
        exercise(2,44.67,25.3,theta);
        exercise(4,63.1,63.1,theta);
    }
}

// Compare the closed apertures and angle tables to the full edge integral.
#include "GpuAnalyticFacet.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace {
void check(const std::vector<double>& x,const std::vector<double>& y){
    if(x.size()!=y.size()||x.empty())throw std::runtime_error("incomplete angular grid");
    const double peak=*std::max_element(x.begin(),x.end());
    for(size_t i=0;i<x.size();++i)
        if(!(std::abs(x[i]-y[i])<=3e-12*peak+2e-10*std::abs(x[i])))
            throw std::runtime_error("closed aperture differs from edge integral");
}
}
int main(){
    AnalyticGpuModel model;
    model.indexReal=1.3116;
    // Both polygon windings, a skew parallelogram, repeated phases and
    // triangle normals parallel to the incident wave on the first frame.
    for(int axis=0;axis<3;++axis)for(int sign:{-1,1})for(int shape=0;shape<3;++shape){
        AnalyticGpuPatch p={};
        p.normal[axis]=sign;p.horizontal[(axis+1)%3]=1;p.vertical[(axis+2)%3]=sign;
        p.firstVertex=model.verticesXY.size()/2;
        p.vertices=shape==0?4:3;
        if(!shape){
            for(double d:{-7.,-4.,5.,-4.,7.,4.,-5.,4.})model.verticesXY.push_back(d);
            p.area=96.;
        }else{
            for(double d:{-3.,-4.,6.,-4.,-3.,8.})model.verticesXY.push_back(shape==1?d:3*d);
            if(shape==2)for(int j=0;j<2;++j)std::swap(model.verticesXY[2*p.firstVertex+j],model.verticesXY[2*p.firstVertex+2+j]);
            p.area=shape==1 ? 54. : 486.;
        }
        model.patches.push_back(p);
    }
    const double pi=std::acos(-1.);
    using Frame=std::array<AnalyticBackscatter::Vec,3>;
    std::vector<Frame> frames;
    std::vector<double> weights,theta{0.,1e-12,1.e-7,1.e-4};
    for(int i=1;i<=29;++i)theta.push_back(i==29?pi:i*pi/29);
    for(int i=0;i<37;++i) {
        const double a=i*.47,b=i*.12,ca=cos(a),sa=sin(a),cb=cos(b),sb=sin(b);
        frames.push_back({{{ca*cb,sa*cb,-sb},{-sa,ca,0},{ca*sb,sa*sb,cb}}});
        weights.push_back((1+i%3)/73.);
    }
    for(int mode=0;mode<3;++mode)for(int phi:{1,8,17,64})for(double radius:{1.,19.})for(double wave:{.532,1.064}){
        model.shadowMode=mode;model.indexImag=mode==2?.02:0.;
        model.wave=wave;model.circleRadius=radius;
        std::string error;
        std::vector<double> a,b,c,d;
        model.reducedApertures=true;
        if(!EvaluateAnalyticFacetGpu(model,frames,weights,theta,phi,a,b,nullptr,&error))throw std::runtime_error(error);
        model.reducedApertures=false;
        if(!EvaluateAnalyticFacetGpu(model,frames,weights,theta,phi,c,d,nullptr,&error))throw std::runtime_error(error);
        check(c,a);check(d,b);
    }
    std::puts("PASS CUDA hollow triangles, parallelograms and angle tables");
}

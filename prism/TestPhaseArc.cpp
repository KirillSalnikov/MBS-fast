#include "PhaseArc.h"
#include "PhaseGrid.h"
#include <complex>
#include <iostream>

namespace {
void require(bool ok){if(!ok)throw std::runtime_error("invalid reference phase");}
using namespace phasearc;
using Z=std::complex<double>;
Z cis(double x){return {std::cos(x),std::sin(x)};}
void check(double h,double kr){
    const double c=2.94;
    Box b;
    b.add({kr*.51,-.08*kr,9.3*kr});
    b.add({kr*.69, .14*kr,15.8*kr});
    auto mid=b.centre();
    Budget plan(h);int rank=plan.rank(b,1024);
    require(rank>2&&rank<1024);
    std::vector<double> x;
    for(int j=0;j<=126;++j)x.push_back(c+h*std::cos(j*.214));
    x.push_back(c+h);x.push_back(c-h);x.push_back(c+h*std::cos(std::acos(-1.)*.5/rank));
    Rule interpolation;
    interpolation.make(x,rank,c,h);
    double maxError=0.;
    std::vector<Z> nodes(rank);
    for(double a:{-.5,0.,.5})for(double d:{-.5,.2,.5})for(int l:{-1,0,1}){
        Point v{mid.u+a*(b.hi.u-b.lo.u),mid.v+d*(b.hi.v-b.lo.v),mid.p+7.13};
        auto field=[&](double theta){return cis(Shift(theta-c).phase(v)+l*theta);};
        for(int i=0;i<rank;++i)
            nodes[i]=field(interpolation.theta[i])*cis(-interpolation.phase[i].phase(mid));
        for(size_t j=0;j<x.size();++j){
            Z z=0.;
            for(int i=0;i<rank;++i)z+=nodes[i]*interpolation.weights[j*rank+i];
            z*=cis(Shift(x[j]-c).phase(mid));
            maxError=std::max(maxError,std::abs(z-field(x[j])));
        }
    }
    require(maxError<3.e-10);
    // A constant optical path shift cannot change the necessary rank.
    b.hi.p+=1.e6;
    require(rank==plan.rank(b,1024));
    require(plan.rank(b,4)<=4);
}
void groups(){
    std::vector<Aperture> a;
    for(int i=0;i<256;++i){
        double u=(i%2?1.:-1.)*(800.+(i%29));
        Box b;b.add({u,-1.,i%2?.1:5.});b.add({u+9.,7.,i%2?.2:6.});b.beams=1;b.edges=5;
        a.push_back({b,i});
    }
    Partition p;
    require(p.make(a,96,Budget(.05))&&p.groups.size()>=2);
    int end=0;
    for(auto g:p.groups){
        require(g.first==end&&g.last>g.first&&g.r<=96&&
                g.r>=Budget(.05).rank(g.b,96));
        end=g.last;
    }
    require(end==256&&!p.make(a,2,Budget(.05))&&!p.make(a,96,Budget(0.)));
}
void deviceTable(){
    struct Node {double ct,st;};
    phasegrid::Table table;
    for(auto count:{48,64,127,253})for(double centre:{.001,1.54,3.1414}){
        const double kr=7000.,h=count*.68/kr;
        std::vector<Node> nodes{{1.,0.}};
        for(int i=0;i<count;++i){
            double t=centre+h*std::cos(std::acos(-1.)*i/(count-1.));
            nodes.push_back({std::cos(t),std::sin(t)});
        }
        require(!table.make(nodes,1,25,kr).valid());
        const auto g=table.make(nodes,1,count+1,kr);
        require(g.valid()&&g.m==count&&g.r*4<=g.m*3 && g.bins>=4&&g.bins<=12);
        auto phase=[&](int i){return Z{table.data.at(i),table.data.at(i+1)};};
        for(int k=0;k<g.bins;++k){
            double q=g.radius*((2.*k+1)/g.bins-1.);
            for(double u:{-g.du,g.du})for(double v:{-g.radius,g.radius})for(int l:{-1,0,1}){
                auto f=[&](Z dir){
                    auto offset=dir*std::conj(Z{g.ct,g.st});
                    return cis(-(q+u)*offset.imag()+v*(1.-offset.real()))*
                           (l>0?dir:l<0?std::conj(dir):Z{1.,0.});
                };
                std::vector<Z> low;
                for(int j=0;j<g.r;++j)low.push_back(f(phase(g.child+2*j))*phase(g.down+2*(k*g.r+j)));
                for(int i=0;i<count;++i){
                    Z r{};
                    for(int j=0;j<g.r;++j)r+=low[j]*table.data.at(g.weights+j*count+i);
                    r*=phase(g.up+2*(k*count+i));
                    require(std::abs(r-f({nodes[1+i].ct,nodes[1+i].st}))<5.e-11);
                }
            }
        }
    }
}
}
int main(){
    check(.01,440.);check(.051,3700.);check(.002,17120.);
    groups();deviceTable();
    std::cout<<"phase enclosure and disjoint groups passed\n";
}

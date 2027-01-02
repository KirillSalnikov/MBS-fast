#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

// The device shares a real interpolation matrix across illumination
// directions. A carrier changes the transverse slope, not the current
// or the physical width of any projected polygon.
namespace phasegrid {
struct Band {
    int m=0,r=0,bins=0;
    int child=0,down=0,up=0,weights=0;
    double radius=0.,ct=1.,st=0.,du=0.;
    bool valid()const{return r>0;}
};
struct Table {
    std::vector<double> data;
    // Invert the same Bernstein envelope as phasearc::Budget at a
    // fixed warp-friendly rank.  The unshifted radial component is
    // bounded by radius.  The polarisation frame contributes exp(y).
    static double width(int r,double h,double radius,double tol){
        double best=0.;
        for(int i=1;i<=128;++i){
            const double a=i/16.,x=h*std::cosh(a),y=h*std::sinh(a);
            if(y>32.)break;
            const double s=(r-1)*a-std::log(4./(tol*std::expm1(a)))-y;
            if(s>0.)best=std::max(best,s/std::sinh(y)-radius*std::min(1.,x));
        }
        return best;
    }
    void phase(double x){data.push_back(std::cos(x));data.push_back(std::sin(x));}
    template<class Nodes>
    Band make(const Nodes& nodes,int start,int stop,double radius){
        constexpr double pi=3.1415926535897932384626433832795;
        int n=stop-start;
        if(n<40 || n>320 || !(radius>0. && std::isfinite(radius)))return {};
        std::vector<double> theta(n);
        for(int i=0;i<n;++i){
            const auto v=nodes[start+i];
            double t=std::atan2(v.st,v.ct);
            if(!std::isfinite(t))return {};
            if(i && t-theta[0]>pi)t-=2.*pi;
            if(i && theta[0]-t>pi)t+=2.*pi;
            theta[i]=t;
        }
        auto p=std::minmax_element(theta.begin(),theta.end());
        const double c=.5*(*p.first+*p.second);
        double h=std::max(*p.second-c,c-*p.first);
        if(!(h>0. && h<=1.57))return {};
        Band s;
        s.radius=radius*1.0001;
        s.ct=std::cos(c);s.st=std::sin(c);
        s.m=n;
        for(int r:{24,32,64,96,128,160}){
            if(4*r>3*n)break;
            const double du=width(r,h,s.radius,1.e-10/32.);
            if(du<.139*s.radius)continue;
            s.r=r;
            s.du=std::min(du,.44*s.radius);
            s.bins=std::min(12,std::max(4,int(std::ceil(1.42*s.radius/s.du))));
            break;
        }
        if(!s.r)return {};
        std::vector<double> roots(s.r),b(s.r);
        s.child=int(data.size());
        for(int j=0;j<s.r;++j){
            double t=pi*(j+.5)/s.r;
            roots[j]=std::cos(t);
            b[j]=std::sin(t)*(j%2?-1.:1.);
            phase(c+h*roots[j]);
        }
        // Remove -q*sin(theta-c) at the reduced nodes. The phase at
        // the centre is a constant and need never be evaluated twice.
        s.down=int(data.size());
        for(int k=0;k<s.bins;++k){
            const double q=s.radius*((2.*k+1)/s.bins-1.);
            for(double x:roots)phase(q*std::sin(h*x));
        }
        s.up=int(data.size());
        for(int k=0;k<s.bins;++k){
            const double q=s.radius*((2.*k+1)/s.bins-1.);
            for(double t:theta)phase(-q*std::sin(t-c));
        }
        // Store consecutive target coefficients together for a warp.
        s.weights=int(data.size());data.resize(data.size()+n*s.r);
        for(int i=0;i<n;++i){
            const double t=(theta[i]-c)/h;
            double sum=0.;
            int match=-1;
            for(int j=0;j<s.r;++j){
                if(std::abs(t-roots[j])<2.e-15){match=j;break;}
                sum+=(data[s.weights+j*n+i]=b[j]/(t-roots[j]));
            }
            for(int j=0;j<s.r;++j){
                auto& w=data[s.weights+j*n+i];
                w=match<0?w/sum:double(match==j);
            }
        }
        return s;
    }
};
}

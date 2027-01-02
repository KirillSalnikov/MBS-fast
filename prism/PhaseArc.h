#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The coordinates below include the wavenumber. For z=theta-centre the
// phase of a vertex is p - u sin(z) + v*(1-cos(z)). The internal optical
// path only enters p. Subtract a common phase before interpolation, then
// restore it before adding fields from different groups.
namespace phasearc {
struct Point {
    double u=0.,v=0.,p=0.;
};
struct Box {
    Point lo{1.e100,1.e100,1.e100},hi{-1.e100,-1.e100,-1.e100};
    int beams=0,edges=0;
    void add(Point a){
        lo.u=std::min(lo.u,a.u);hi.u=std::max(hi.u,a.u);
        lo.v=std::min(lo.v,a.v);hi.v=std::max(hi.v,a.v);
        lo.p=std::min(lo.p,a.p);hi.p=std::max(hi.p,a.p);
    }
    void join(const Box& b){
        if(!b.beams)return;
        add(b.lo);add(b.hi);beams+=b.beams;edges+=b.edges;
    }
    Point centre()const{
        return {.5*(hi.u+lo.u),.5*(hi.v+lo.v),.5*(hi.p+lo.p)};
    }
};
struct Shift {
    double s,d;
    explicit Shift(double t){
        double x=std::sin(.5*t);
        s=std::sin(t);d=2.*x*x;
    }
    double phase(Point a)const{return a.p-a.u*s+a.v*d;}
};

// |Re z|<=X=h cosh(a), |Im z|<=Y=h sinh(a) on the Bernstein ellipse
// rho=exp(a). The transverse axes contribute exp(Y) in an envelope
// norm for the four currents. The phase-stripped plane wave contributes
// exp((du+min(1,X)*dv)sinh(Y)). Include aliasing and the Chebyshev tail.
struct Budget {
    struct Axis {double u,v,b;};
    std::vector<Axis> axes;
    explicit Budget(double h,double tol=1.e-10/32.){
        if(!(h>0. && h<=1.58 && tol>0. && tol<1.))return;
        for(int j=1;j<=128;++j){
            double a=double(j)/16.,x=h*std::cosh(a),y=h*std::sinh(a);
            if(y>32.)break;
            double e=std::sinh(y)/a;
            axes.push_back({e,e*std::min(1.,x),(std::log(4./(tol*std::expm1(a)))+y)/a});
        }
    }
    int rank(const Box& b,int cap)const{
        const double du=.5*(b.hi.u-b.lo.u),dv=.5*(b.hi.v-b.lo.v);
        double value=cap;
        for(auto q:axes)value=std::min(value,q.b+q.u*du+q.v*dv);
        return std::min(cap,std::max(2,1+int(std::ceil(value))));
    }
};
struct Aperture { Box b; int id; };
struct Group { Box b; int first,last,r; };

// Compare the direct and reduced work on the same apertures. The small
// interpolation and complex rotation charges affect speed only. They
// cannot lower the analytic rank or alter an orientation coefficient.
struct Partition {
    struct Decision {Group group; int a=-1,b=-1; double cost;};
    std::vector<Decision> nodes;
    std::vector<Group> groups;
    static double cost(const Box& b,int r,int n){
        double aperture=.3*b.beams+.175*b.edges;
        if(r>=n)return aperture*n;
        return aperture*r+.37*r+(.16+.007*r)*n;
    }
    int visit(const std::vector<Aperture>& a,int start,int stop,int depth,int n,const Budget& plan){
        Box b;
        for(int i=start;i<stop;++i)b.join(a[i].b);
        int r=std::min(n,(plan.rank(b,n)+1)&~1);
        if(cost(b,r,n)>=cost(b,n,n))r=n;
        int id=int(nodes.size());
        nodes.push_back({{b,start,stop,r},-1,-1,cost(b,r,n)});
        if(depth>0 && stop-start>=4){
            int mid=(start+stop)/2;
            int left=visit(a,start,mid,depth-1,n,plan);
            int right=visit(a,mid,stop,depth-1,n,plan);
            double split=nodes[left].cost+nodes[right].cost;
            auto& v=nodes[id];
            if(split<v.cost){v.a=left;v.b=right;v.cost=split;}
        }
        return id;
    }
    void emit(int i){
        const auto& d=nodes[i];
        if(d.a<0)groups.push_back(d.group);
        else{emit(d.a);emit(d.b);}
    }
    bool make(std::vector<Aperture>& a,int n,const Budget& plan){
        nodes.clear();groups.clear();
        if(a.empty()||n<2||plan.axes.empty())return false;
        std::sort(a.begin(),a.end(),[](const Aperture& v,const Aperture& w){
            const double x=v.b.centre().u,y=w.b.centre().u;
            return x==y?v.id<w.id:x<y;
        });
        int root=visit(a,0,int(a.size()),5,n,plan);
        if(nodes[root].cost>=cost(nodes[root].group.b,n,n))return false;
        emit(root);return true;
    }
};
struct Rule {
    std::vector<double> theta,weights;
    std::vector<Shift> phase;
    // Interpolate at an arbitrary set of requested (possibly unordered)
    // nodes. Constant-phase terms are allowed, even at a matched node.
    void make(const std::vector<double>& target,int r,double c,double h){
        const double pi=std::acos(-1.);
        const int n=int(target.size());
        theta.resize(r);weights.resize(n*r);phase.clear();
        std::vector<double> u(r),b(r);
        for(int i=0;i<r;++i){
            const double t=pi*(i+.5)/r;
            u[i]=std::cos(t);b[i]=std::sin(t)*(i%2?-1.:1.);
            theta[i]=c+h*u[i];phase.emplace_back(theta[i]-c);
        }
        for(int i=0;i<n;++i){
            double x=(target[i]-c)/h,den=0.;int match=-1;
            double* y=weights.data()+i*r;
            for(int j=0;j<r;++j){
                if(std::abs(x-u[j])<8.*std::numeric_limits<double>::epsilon()){match=j;break;}
                den+=(y[j]=b[j]/(x-u[j]));
            }
            if(match>=0){std::fill_n(y,r,0.);y[match]=1.;}
            else{
                double scale=1./den;
                for(int j=0;j<r;++j)y[j]*=scale;
            }
        }
    }
};
}

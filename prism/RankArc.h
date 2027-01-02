#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#include <stdexcept>
// First-kind Chebyshev collocation of all four complex currents on one meridian.
namespace arc {
struct Budget { int count=0; double relative=0.; };
inline Budget bound(double kr,double h,double accuracy,int cap=1024){
    Budget best{cap+1,1.};
    if(!(kr>0. && h>0. && h<=1.58 && accuracy>0. && accuracy<1.))return best;
    const double limit=std::log(accuracy);
    // Both the exact Chebyshev tail and its aliasing are bounded by the same
    // geometric series. The axes contribute exp(y), |Im(theta)| <= y on E_rho.
    for(int k=1;k<=128;++k){
        const double a=double(k)/16., y=h*std::sinh(a);
        if(y>32.)break;
        const double base=std::log(4.)-std::log(std::expm1(a))+kr*std::sinh(y)+y;
        if(!std::isfinite(base)||base-limit>a*cap)continue;
        // |a_j|<=2 M rho^{-j}; sum starting at j=m yields rho^{1-m}.
        const int count=std::max(2,1+int(std::ceil((base-limit)/a)));
        const double rel=std::exp(base-a*(count-1));
        if(count<best.count||(count==best.count&&rel<best.relative))best={count,rel};
    }
    return best;
}
struct Plan {
    int rank=0;
    std::vector<double> nodes,matrix;
    double estimate=0.;
    void make(const std::vector<double>& theta,double kr,double tol,int overrideRank=0){
        if(theta.size()<=1||!std::is_sorted(theta.begin(),theta.end()))throw std::runtime_error("invalid meridian");
        const int n=int(theta.size());
        const double c=(theta.front()+theta.back())*.5,h=(theta.back()-theta.front())*.5;
        auto params=bound(kr,h,tol);estimate=params.relative;
        rank=overrideRank>0?overrideRank:params.count;
        if(rank>1024||h<=0.)throw std::runtime_error("excessive meridian width");
        nodes.resize(rank);matrix.resize(n*rank);
        std::vector<double> x(rank),b(rank);
        const double pi=std::acos(-1.);
        for(int p=0;p<rank;++p){
            double t=pi*(double(p)+.5)/rank;
            x[p]=std::cos(t);b[p]=std::sin(t)*(p%2?-1.:1.);nodes[p]=c+h*x[p];
        }
        for(int j=0;j<n;++j){
            double u=(theta[j]-c)/h,den=0.;int match=-1;
            for(int r=0;r<rank;++r){
                if(std::abs(u-x[r])<8.*std::numeric_limits<double>::epsilon()){match=r;break;}
                den+=(matrix[j*rank+r]=b[r]/(u-x[r]));
            }
            for(int r=0;r<rank;++r)matrix[j*rank+r]=match>=0?double(r==match):matrix[j*rank+r]/den;
        }
    }
};
}

// Indices are local to the original view vector. Grouping never changes a
// detector, its azimuth proposal, or a statistical or depth prefix.
namespace arc {
struct Node { double ct,st; int group; };
struct Target { int row,group,first,count,coeff; };
// One load of the Jones vector can serve up to four adjacent rows. All
// four must have the same span of collocation points and the same law.
struct Quartet { int index,size; };
struct Range { int start,stop; };
// On a fixed meridian, each outgoing plane wave is a periodic entire
// function of theta, including its degree-one transverse projection.
// Restrict the spectrum by contour shift. The sum of both tails above
// B is <= 2 exp(kr sinh(a)-B a)/(1-exp(-a)), for any a>0.
struct Spectrum {
    double band=0.,beta=0.;
    explicit Spectrum(double kr,double tol){
        if(!(kr>0. && kr<1.e9 && tol>0. && tol<1.))return;
        double m=std::numeric_limits<double>::infinity();
        for(int i=1;i<=128;++i){
            const double a=i*(1./32.);
            m=std::min(m,(kr*std::sinh(a)+std::log(512./(-std::expm1(-a)))-std::log(tol))/a);
        }
        band=std::ceil(m);
        // Parseval + Cauchy-Schwarz for the kept harmonics. The omitted
        // harmonics can be amplified by at most 1+2*radius <= 129.
        beta=std::log(8.*std::sqrt(2.*band+1.))-std::log(tol);
    }
};
// Real row interpolative decomposition of exp(i omega theta). The selected
// rows are physical detector locations. A single operator reconstructs all
// other angles for any coherent field with the given spectral envelope.
struct HarmonicStencil {
    int rank=0;
    double boundError=0.,maxRow=0.,maxNorm=0.;
    std::vector<int> chosen;
    std::vector<double> matrix;
    bool build(const std::vector<double>& x,const Spectrum& s,int cap,double tol=1.e-10){
        *this=HarmonicStencil{};
        const int n=int(x.size());
        if(n<18 || n>512 || s.band<1. || cap<4 || !(x.back()>x.front()))return false;
        const double half=(x.back()-x.front())*.5, center=x.front()+half;
        const double budget=tol/std::sqrt(2*s.band+1.);
        const auto limit=bound(s.band,half,budget/1024.,156);
        if(limit.count>156)return false;
        const int m=(limit.count+1)&~1;
        if(m>156 || m<2)return false;
        const int r=std::min({n-1,m,cap,128});
        const double gain=2.*std::sqrt(double(m));
        std::vector<double> a(n*m),f(m/2);
        // Symmetry fills the other half of the Chebyshev frequency grid.
        for(int p=0;p<m/2;++p)
            f[p]=s.band*std::cos((p+.5)*3.14159265358979323846/m);
        for(int j=0;j<n;++j)for(int p=0;p<m/2;++p){
            double t=f[p]*(x[j]-center);
            a[j*m+2*p]=std::cos(t);a[j*m+2*p+1]=std::sin(t);
        }
        auto u=a;
        std::vector<double> Q(n*r);
        while(rank<r){
            double worst=0.;int row=0,axis=0;
            for(int i=0;i<n;++i)for(int p=0;p<m;++p){
                const double err=std::abs(u[i*m+p]);
                if(err>worst){worst=err;row=i;axis=p;}
            }
            if(worst*gain<.5*budget)break;
            // Complete pivoting. Keep the interpolation operator from the
            // original sampled fields to all requested rows.
            const double inv=1./u[row*m+axis];
            for(int i=0;i<n;++i)if(i!=row){
                const double scale=u[i*m+axis]*inv;
                if(scale==0.)continue;
                for(int p=0;p<m;++p)u[i*m+p]-=u[row*m+p]*scale;
                for(int j=0;j<rank;++j)Q[i*r+j]-=Q[row*r+j]*scale;
                u[i*m+axis]=0.;
                Q[i*r+rank]=scale;
            }
            std::fill_n(u.data()+row*m,m,0.);
            std::fill_n(Q.data()+row*r,rank,0.);
            Q[row*r+rank]=1.;
            chosen.push_back(row); ++rank;
        }
        if(!rank)return false;
        // Exchange pivots to bound interpolation noise in the native mixed field.
        std::vector<double> delta(rank);
        for(int pass=0;pass<3*rank;++pass){
            int row=0,col=0;double worst=1.1;
            for(int i=0;i<n;++i)for(int k=0;k<rank;++k)
                if(std::abs(Q[i*r+k])>worst){row=i;col=k;worst=std::abs(Q[i*r+k]);}
            if(worst<=1.1)break;
            const double inv=1./Q[row*r+col];
            for(int k=0;k<rank;++k)delta[k]=(Q[row*r+k]-(k==col))*inv;
            for(int i=0;i<n;++i){
                const double scale=Q[i*r+col];
                if(scale==0.)continue;
                for(int k=0;k<rank;++k)Q[i*r+k]-=scale*delta[k];
            }
            std::fill_n(Q.data()+row*r,rank,0.);
            Q[row*r+col]=1.;
            chosen[col]=row;
        }
        matrix.resize(n*rank);
        for(int i=0;i<n;++i){
            double e=0.,d=0.;
            auto* res=u.data()+i*m;
            std::copy_n(a.data()+i*m,m,res);
            for(int k=0;k<rank;++k){
                const double w=Q[i*r+k];
                matrix[i*rank+k]=w;
                e+=std::abs(w);d+=w*w;
                if(w!=0.)for(int p=0;p<m;++p)res[p]-=w*a[chosen[k]*m+p];
            }
            if(!(e<=16. && d<=6.25))return false;
            maxRow=std::max(maxRow,e);maxNorm=std::max(maxNorm,std::sqrt(d));
            double worst=0.;
            for(int p=0;p<m;++p)worst=std::max(worst,std::abs(res[p]));
            // DCT orthogonality bounds interpolation of the sampled complex
            // residual by 2 sqrt(m) times its largest real or imaginary part.
            // Add the two analytic frequency tails and the omitted harmonics.
            const double residual=(gain*worst+(1+e)*(budget/1024.))/budget+(1+e)/256.;
            if(!(residual<=1.))return false;
            boundError=std::max(boundError,residual*tol);
        }
        return true;
    }
};
// Infinite cardinal interpolation is exact below pi-(beta+1)/radius.
// cosh(beta sqrt(1-z^2)) sinc(z) is entire of type beta+1 and integrable
// in squared modulus. Truncating at |x|>=radius leaves an error <=
// 2(1+1/radius)/(pi cosh(beta)) for a unit Fourier mode. This is a
// componentwise absolute bound on each exponential before cancellation.
struct Window {
    int radius=0,nodes=0,rows=0;
    double step=0.,beta=0.;
    static constexpr double pi=3.14159265358979323846;
    static double sinc(double x){return x==0.?1.:std::sin(x)/x;}
    double weight(double x) const {
        const double z=x/radius;
        return sinc(pi*x)*sinc(z)*std::cosh(beta*std::sqrt(std::max(0.,1.-z*z)))/std::cosh(beta);
    }
    void plan(const std::vector<double>& x,const Spectrum& s,int cap){
        *this=Window{};
        if(x.size()<256 || cap<64 || !(s.band>0.))return;
        for(int p=8;p<=64 && 2*p<=cap;++p){
            const double h=(pi-(s.beta+1.)/p)/s.band;
            if(!(h>0.))continue;
            const double stop=x.front()+h*(cap-2*p+1);
            int n=int(std::lower_bound(x.begin(),x.end(),stop)-x.begin());
            while(n>=256 && (x[n-1]-x[0])/h>=cap-2*p+1)--n;
            if(n<256)continue;
            const int work=int((x[n-1]-x[0])/h)+2*p;
            if(work>cap || 4*work>=n)continue;
            if(rows && static_cast<long long>(work)*rows>=static_cast<long long>(nodes)*n)continue;
            *this={p,work,n,h,s.beta};
        }
    }
    int start(double t)const {return int(t/step);}
    double node(int s)const {return (s-radius+1)*step;}
};
struct Work {
    int windowRows=0,windowNodes=0;
    int pivotRows=0,pivotNodes=0;
    std::vector<Target> targets;
    std::vector<Node> nodes;
    std::vector<double> coeff;
    std::vector<int> representatives,fallback;
    std::vector<Range> batches;
    std::vector<Quartet> quads;
    std::vector<int> row0,node0,quad0;
    int widest=0;
    void index(){
        const int n=int(representatives.size());
        row0.assign(n+1,0);node0.assign(n+1,0);quad0.assign(n+1,0);
        quads.clear();
        for(const auto& r:targets)++row0[r.group+1];
        for(const auto& r:nodes)++node0[r.group+1];
        for(int i=0;i<int(targets.size());){
            const auto& a=targets[i];
            int width=1;
            while(width<4 && i+width<int(targets.size())){
                const auto& b=targets[i+width];
                if(b.group!=a.group || b.first!=a.first || b.count!=a.count ||
                        b.coeff!=a.coeff+width*a.count)break;
                ++width;
            }
            ++quad0[a.group+1]; quads.push_back({i,width}); i+=width;
        }
        for(int i=1;i<=n;++i){
            row0[i]+=row0[i-1];node0[i]+=node0[i-1];quad0[i]+=quad0[i-1];
        }
        widest=0;
        for(auto g:batches)widest=std::max(widest,node0[g.stop]-node0[g.start]);
    }
};
template<class Views>
Work split(const Views& row,double kr,bool guided,int capacity,double tol=1.e-10){
    Work out;
    const int n=int(row.size());
    auto usable=[&](int i) {
        return row[i].st>1.e-13 && std::isfinite(row[i].ct) && std::isfinite(row[i].st);
    };
    auto common=[&](int a,int b) {
        if(!guided)return true;
        const auto& x=row[a];const auto& y=row[b];
        return x.guide==y.guide && (!x.guide ||
               (x.proposalSt==y.proposalSt && x.proposalCt==y.proposalCt && x.moments==y.moments));
    };
    std::vector<double> x;
    int offset=0;
    Spectrum spectrum(n>=32 && capacity>=16?kr:0.,tol);
    auto addGroup=[&](int i,int m){
        const int group=int(out.representatives.size()),first=int(out.nodes.size());
        if(out.batches.empty() || first-offset+m>capacity){
            out.batches.push_back({group,group}); offset=first;
        }
        ++out.batches.back().stop;
        out.representatives.push_back(i);
    };
    for(int i=0;i<n;){
        if(!usable(i) || capacity<8 || n-i<18 || !common(i,i+1)){
            out.fallback.push_back(i++);continue;
        }
        x.clear();
        // Generate the same meridian at every collocation node. Only the
        // polar angle changes. Never continue across a pole or a wide gap.
        const int span=capacity>=64 ? std::min(n-i,8192) : std::min(n-i,192);
        for(int j=i;j<i+span && common(i,j) && usable(j);++j){
            double t=std::atan2(row[j].st,row[j].ct);
            if(!x.empty() && (t<=x.back() || (t-x.back())*kr>1.))break;
            x.push_back(t);
        }
        Window w;w.plan(x,spectrum,capacity);
        // A short meridian has too few targets to amortize a padded Fourier
        // grid. Factor the phase kernel on its actual (possibly irregular)
        // directions. For long arcs the compact window is normally cheaper.
        if(spectrum.band>0. && x.size()>=32 && (!w.rows ||
                (w.rows<600 && 6*w.nodes>w.rows))){
            int l=int(std::min<size_t>(x.size(),512));
            if(x.size()>512 && x.size()<1024)l=int((x.size()+1)/2);
            while(l>=32 && (x[l-1]-x[0])*kr>106.)--l;
            if(l>=32){
                int maxRank=std::min(capacity,2*l/3);
                if(w.rows)maxRank=std::min(maxRank,(w.nodes*l-1)/w.rows);
                if(l<=192)maxRank=std::min(maxRank,bound(kr,(x[l-1]-x[0])*.5,tol).count-1);
                HarmonicStencil stencil;
                if(stencil.build(std::vector<double>(x.begin(),x.begin()+l),spectrum,maxRank,tol)){
                    const int group=int(out.representatives.size()),first=int(out.nodes.size());
                    const int m=stencil.rank;
                    addGroup(i,m);
                    std::vector<int> direct(l,-1);
                    for(int k=0;k<m;++k){
                        int j=stencil.chosen[k];
                        direct[j]=k;
                        out.nodes.push_back({row[i+j].ct,row[i+j].st,group});
                    }
                    for(int j=0;j<l;++j)if(direct[j]<0){
                        out.targets.push_back({i+j,group,first,m,int(out.coeff.size())});
                        auto at=stencil.matrix.begin()+j*m;
                        out.coeff.insert(out.coeff.end(),at,at+m);
                    }
                    int unit=int(out.coeff.size());
                    out.coeff.push_back(1.);
                    for(int j=0;j<l;++j)if(direct[j]>=0)
                        out.targets.push_back({i+j,group,first+direct[j],1,unit});
                    out.pivotNodes+=m;out.pivotRows+=l;
                    i+=l;continue;
                }
            }
        }
        if(w.rows){
            const int group=int(out.representatives.size()),first=int(out.nodes.size());
            addGroup(i,w.nodes);
            for(int j=0;j<w.nodes;++j){
                const double t=x.front()+w.node(j);
                out.nodes.push_back({std::cos(t),std::sin(t),group});
            }
            for(int j=0;j<w.rows;++j){
                const double t=x[j]-x.front();
                const int start=w.start(t);
                out.targets.push_back({i+j,group,first+start,2*w.radius,int(out.coeff.size())});
                const double offset=t/w.step-start;
                for(int r=1-w.radius;r<=w.radius;++r)out.coeff.push_back(w.weight(offset-r));
            }
            out.windowRows+=w.rows;out.windowNodes+=w.nodes;
            i+=w.rows;continue;
        }
        if(x.size()>192)x.resize(192);
        while(x.size()>1 && (x.back()-x.front())*kr>48.)x.pop_back();
        int len=int(x.size());
        if(len<18){for(int j=0;j<len;++j)out.fallback.push_back(i++);continue;}
        auto need=[&](int l){return bound(kr,(x[l-1]-x[0])*.5,tol).count;};
        if(need(len)>capacity){
            int lo=1, hi=len;
            while(lo+1<hi){
                int mid=(lo+hi)/2;
                if(need(mid)>capacity)hi=mid; else lo=mid;
            }
            len=lo;x.resize(len);
        }
        int m=len>1?need(len):len;
        if(len<18 || m>capacity || 3*m>2*len){
            for(int j=0;j<len;++j)out.fallback.push_back(i++);
            continue;
        }
        Plan p;p.make(x,kr,tol);
        const int group=int(out.representatives.size()),first=int(out.nodes.size());
        addGroup(i,m);
        for(double t:p.nodes)out.nodes.push_back({std::cos(t),std::sin(t),group});
        for(int j=0;j<len;++j)
            out.targets.push_back({i+j,group,first,m,int(out.coeff.size())+j*m});
        out.coeff.insert(out.coeff.end(),p.matrix.begin(),p.matrix.end());
        i+=len;
    }
    out.index();
    return out;
}
// Scoped to one integrateBatches call. A cache entry contains only the
// integration operator. No incident ray, field, or random variable is
// retained. Geometry and law are checked exactly, including in-place changes.
struct Cache {
    struct Key {
        double c,s,pc,ps;
        bool guide,moments;
        bool same(const Key& b)const{
            return c==b.c && s==b.s && pc==b.pc && ps==b.ps && guide==b.guide && moments==b.moments;
        }
    };
    template<class V>static Key key(const V& v,bool guided){
        const bool g=guided && v.guide;
        return {v.ct,v.st,g?v.proposalCt:0.,g?v.proposalSt:0.,g,g && v.moments};
    }
    std::vector<Key> keys;
    Work value;
    int limit=0;
    double phase=-1.;
    bool beams=false;
    template<class Views>const Work& get(const Views& x,double kr,bool guided,int cap){
        if(kr==phase && beams==guided && keys.size()==x.size() &&
               (cap==limit || (value.widest>0 && value.widest<=cap &&
                  (cap<=limit || cap<2LL*limit || value.nodes.size()<=size_t(limit))))) {
            size_t i=0;
            while(i<x.size() && keys[i].same(key(x[i],guided)))++i;
            if(i==x.size())return value;
        }
        phase=-1.;
        value=split(x,kr,guided,cap);
        keys.clear();keys.reserve(x.size());
        for(const auto& v:x)keys.push_back(key(v,guided));
        beams=guided;limit=cap;phase=kr;
        return value;
    }
};
}

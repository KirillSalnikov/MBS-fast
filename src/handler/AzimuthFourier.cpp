#include "AzimuthFourier.h"
#include "AzimuthBandlimit.h"
#include "HandlerPO.h"
#include "Mueller.hpp"
#include "PoleMueller.h"
#ifdef USE_CUDA
#include "Scattering.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <new>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <stdexcept>
#include <vector>

#if defined(__AVX512F__) && defined(__GNUC__) && !defined(__clang__)
#pragma GCC target("prefer-vector-width=512")
#endif

namespace AzimuthFourier {
namespace {
// Neighbouring theta rows share the geometry and nearly the same order.
// Vectorize the independent one-sided recurrences across those rows.
#ifndef MBS_FOURIER_LANES
#if defined(__AVX512F__)
#define MBS_FOURIER_LANES 8
#elif defined(__AVX2__)
#define MBS_FOURIER_LANES 4
#else
#define MBS_FOURIER_LANES 1
#endif
#endif
struct Spot {
    double x, y, radius;
};

// The common phase introduced by translating all apertures cancels in
// Parseval's sum. A different translation for each beam would lose interference.
Spot extent(const PreparedOrientation &pose, double k, std::vector<double> *radii=nullptr) {
    double l=0.,r=0.,b=0.,t=0.;
    bool first=true;
    for (const auto &beam : pose.beams) {
        const auto &e=beam.edgeData;
        if (!e.valid || e.nVertices<3 || e.nVertices>BeamEdgeData::MAX_EDGES)
            throw std::runtime_error("Fourier azimuth requires finite polygon apertures with 3..32 vertices");
        for (int j=0;j<e.nVertices;++j) {
            double x=k*(beam.cenx + beam.horAx*e.x[j] + beam.verAx*e.y[j]);
            double y=k*(beam.ceny + beam.horAy*e.x[j] + beam.verAy*e.y[j]);
            if(!std::isfinite(x)||!std::isfinite(y))
                throw std::runtime_error("Non-finite aperture vertex in Fourier azimuth");
            if (first) {l=r=x; b=t=y; first=false;}
            l=std::min(l,x); r=std::max(r,x); b=std::min(b,y); t=std::max(t,y);
        }
    }
    const double originX=(l+r)*.5, originY=(b+t)*.5;
    double rr=0.;
    if (radii) radii->reserve(pose.beams.size());
    for (const auto &beam : pose.beams) {
        double support2=0.;
        const auto &e=beam.edgeData;
        for (int j=0;j<e.nVertices;++j) {
            const double x=k*(beam.cenx+beam.horAx*e.x[j]+beam.verAx*e.y[j])-originX;
            const double y=k*(beam.ceny+beam.horAy*e.x[j]+beam.verAy*e.y[j])-originY;
            support2=std::max(support2,x*x+y*y);
        }
        rr=std::max(rr,support2);
        if (radii) radii->push_back(std::sqrt(support2));
    }
    if (!std::isfinite(rr) || rr>1.e10)
        throw std::runtime_error("Invalid or oversized transverse support for Fourier azimuth");
    return {originX,originY,std::sqrt(rr)};
}

// The Miller recurrences hold one SIMD vector of adjacent theta rows.
// These vectors need a matching alignment on both the stack and heap.
// In C++11 the default allocator only guarantees max_align_t.
#if defined(__linux__) && defined(__GNUC__) && !defined(__clang__) && \
    (MBS_FOURIER_LANES==2 || MBS_FOURIER_LANES==4 || MBS_FOURIER_LANES==8)
#define MBS_FOURIER_VECTOR
#define MBS_FOURIER_INLINE __attribute__((always_inline))
template<int N> struct LaneVector;
template<> struct LaneVector<2> {typedef double type __attribute__((vector_size(16)));};
template<> struct LaneVector<4> {typedef double type __attribute__((vector_size(32)));};
template<> struct LaneVector<8> {typedef double type __attribute__((vector_size(64)));};

template<class T>
struct LaneAllocator : std::allocator<T> {
    template<class U> struct rebind {using other=LaneAllocator<U>;};
    template<class U> LaneAllocator(const LaneAllocator<U>&) noexcept {}
    LaneAllocator() noexcept = default;
    T *allocate(size_t n) {
        if (n>size_t(-1)/sizeof(T)) throw std::bad_alloc();
        void *storage=nullptr;
        if (posix_memalign(&storage,alignof(T),sizeof(T)*n)!=0)
            throw std::bad_alloc();
        return static_cast<T *>(storage);
    }
    void deallocate(T *p,size_t) noexcept {std::free(p);}
};
template<class T> using Buffer=std::vector<T,LaneAllocator<T>>;
#else
#define MBS_FOURIER_INLINE
template<class T> using Buffer=std::vector<T>;
#endif

// Adapt the vector width for one- and two-row FullAuto packets. The
// Miller recurrences and the coherent sum use the same code at each width.
template<int lanes>
struct Harmonics {
#ifdef MBS_FOURIER_VECTOR
    struct V {
        using Data=typename LaneVector<lanes>::type;
        Data value;
        V()=default;
        V(const Data &d):value(d){}
        V(double x) {for(int j=0;j<lanes;++j)value[j]=x;}
        double operator[](int i) const {return value[i];}
        double& operator[](int i){return value[i];}
        MBS_FOURIER_INLINE friend V operator+(const V& a,const V& b){return V(a.value+b.value);}
        MBS_FOURIER_INLINE friend V operator-(const V& a,const V& b){return V(a.value-b.value);}
        MBS_FOURIER_INLINE friend V operator*(const V& a,const V& b){return V(a.value*b.value);}
        MBS_FOURIER_INLINE friend V operator-(const V& a){return V(-a.value);}
    };
#else
    struct V {
        double value[lanes];
        V() = default;
        V(double v) { for (int j=0;j<lanes;++j) value[j]=v; }
        double operator[](int i) const { return value[i]; }
        double &operator[](int i) {return value[i];}
        MBS_FOURIER_INLINE friend V operator+(const V &a,const V &b) {V v;for(int j=0;j<lanes;++j) v[j]=a[j]+b[j];return v;}
        MBS_FOURIER_INLINE friend V operator-(const V &a,const V &b) {V v;for(int j=0;j<lanes;++j) v[j]=a[j]-b[j];return v;}
        MBS_FOURIER_INLINE friend V operator*(const V &a,const V &b) {V v;for(int j=0;j<lanes;++j) v[j]=a[j]*b[j];return v;}
        MBS_FOURIER_INLINE friend V operator-(const V &a) {V v;for(int j=0;j<lanes;++j) v[j]=-a[j];return v;}
    };
#endif
    struct Z {
        V re,im;
        Z() : re(0.),im(0.) {}
        Z(const V &x,const V &y):re(x),im(y){}
        MBS_FOURIER_INLINE friend Z operator+(const Z &a,const Z &b) {return Z(a.re+b.re,a.im+b.im);}
        MBS_FOURIER_INLINE friend Z operator-(const Z &a,const Z &b) {return Z(a.re-b.re,a.im-b.im);}
        MBS_FOURIER_INLINE friend Z operator*(const Z &a,const Z &b) {
            return Z(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re);
        }
        MBS_FOURIER_INLINE friend Z operator*(const Z &a,const V &b) {return Z(a.re*b,a.im*b);}
        MBS_FOURIER_INLINE friend Z &operator+=(Z &a,const Z &b) { a=a+b;return a; }
        MBS_FOURIER_INLINE friend Z &operator-=(Z &a,const Z &b) { a=a-b;return a; }
    };
    using Jones=std::array<Z,4>;
    using Mueller=std::array<double,16>;

    struct First {
        V a,x,y;
        V radius2() const {return x*x+y*y;}
        V size2() const {return a*a+radius2();}
    };


    // Coefficients of exp(i(a+x cos(phi)+y sin(phi))). Downward Miller
    // recurrence, normalized by J_0+2 sum_{k>0} J_{2k}=1. Work about m=0.
    MBS_FOURIER_INLINE static inline void phase(const First &p, int n, Z *out, V *j) {
        Z centre,u;
        V inv, cut;
        int top=0;
        double minimum=1.e300;
        for (int l=0;l<lanes;++l) {
            const double r=std::sqrt(p.x[l]*p.x[l]+p.y[l]*p.y[l]);
            minimum=std::min(minimum,r);
            centre.re[l]=std::cos(p.a[l]);
            centre.im[l]=std::sin(p.a[l]);
            inv[l]=r>1.e-14?2./r:0.;
            u.re[l]=p.y[l]*(.5*inv[l]);
            u.im[l]=p.x[l]*(.5*inv[l]);
            // For tiny arguments a high starting order can overflow
            // Miller's recurrence. At r=1e-4 even (r/2)^6 / 6! < 3e-29.
            const int hi=r<=1.e-14?0:(r<1.e-4?6:HarmonicOrder(r));
            cut[l]=std::min(n,hi);
            top=std::max(top,int(cut[l]));
        }
        if (top<n) {
            std::fill(out-n,out-top,Z());
            std::fill(out+top+1,out+n+1,Z());
        }
        V a(1.e-100),b(0.),scale(0.);
        // Most packets have comparable radii. All lanes can safely start
        // at the longest order if the smallest argument is not too small.
        // The other packets start each Miller recurrence independently.
        if(top<=512 && minimum*4.>=top) {
            for(int m=top;m>0;--m) {
                j[m]=a;
                if (!(m&1)) scale=scale+a;
                V next=double(m)*inv*a-b;
                b=a; a=next;
            }
        } else {
            for (int m=top;m>0;--m) {
                V next=double(m)*inv*a-b;
                V raw=a;
                for(int l=0;l<lanes;++l) {
                    if (m>cut[l]) {raw[l]=0.;next[l]=1.e-100;}
                }
                j[m]=raw;
                if (!(m&1)) scale=scale+raw;
                b=raw; a=next;
            }
        }
        for (int l=0;l<lanes;++l) scale[l]=1./(a[l]+2.*scale[l]);
        out[0]=centre*(a*scale);
        Z z(1.,0.);
        for(int m=1;m<=top;++m) {
            z=z*u;
            const Z v=z*(j[m]*scale);
            out[m]=centre*v;
            out[-m]=centre*Z((m&1)?-v.re:v.re,(m&1)?v.im:-v.im);
        }
    }

    // Solve p(phi) g(phi) = f(phi) for a regular quotient. Factor
    // p=D(1-u exp(i phi))(1-v exp(-i phi)), with |u|,|v|<=1.
    // Both one-sided recurrences start in the discarded Bessel tail.
    // No evaluation at a pole and no dense tridiagonal matrix are needed.
    template<class Input, class Output>
    MBS_FOURIER_INLINE static inline void divide(const First &p, int n, Z *scratch, const Input& read, const Output& save) {
        const V r2=p.radius2();
        bool onCircle=n>0;
        for(int l=0;l<lanes;++l)
            if(!(p.a[l]*p.a[l] < (1.-1.e-6)*r2[l])) onCircle=false;
        if (onCircle) {
            // p = A*z + a + conj(A)/z, A=(x-i*y)/2, z=exp(i*phi).
            // Separate simple roots on the unit circle allow both Fourier
            // recurrences to advance inwards. With w=A/|A| this gives
            // g[m+1] = w*((f[m]-a*g[m])/|A| - w*g[m-1]).
            // Both starting tails are negligible. Read before writing:
            // the final aperture division can alias its own input.
            V invR;
            for (int l=0;l<lanes;++l) invR[l]=2./std::sqrt(r2[l]);
            const Z w=Z(p.x,-p.y)*(invR*V(.5));
            const Z conjugate(w.re,-w.im);
            const V a=p.a*invR;
            Z left,right,prevL,prevR;
            for(int m=-n;m<0;++m) {
                const Z l=read(m)*invR-left*a-prevL;
                const Z r=read(-m)*invR-right*a-prevR;
                save(m,left);
                save(-m,right);
                prevL=w*left;
                prevR=conjugate*right;
                left=w*l;
                right=conjugate*r;
            }
            save(0,(left+right)*V(.5));
            return;
        }
        Z inv, gain;
        bool regular=true;
        for (int l=0;l<lanes;++l) {
            const double gap=p.a[l]*p.a[l]-(p.x[l]*p.x[l]+p.y[l]*p.y[l]);
            const double a=.5*(p.a[l]+std::copysign(std::sqrt(std::max(0.,gap)),p.a[l]));
            const double b=.5*std::sqrt(std::max(0.,-gap));
            const double d=1./(a*a+b*b);
            inv.re[l]=a*d;inv.im[l]=-b*d;
            if (std::abs(gap)<=1.e-6*(a*a+b*b))regular=false;
            else if(gap>0.) gain.re[l]=std::copysign(1./std::sqrt(gap),p.a[l]);
            else gain.im[l]=-1./std::sqrt(-gap);
        }
        const Z u=Z(-.5*p.x,.5*p.y)*inv,v=Z(-.5*p.x,-.5*p.y)*inv;
        if (regular) {
            // 1/p = gain * (1/(1-u z) + 1/(1-v/z) - 1), gain=1/(2D-p.a).
            // Partial fractions allow the two causal filters to run together.
            // Near a repeated root use the sequential factorization below.
            Z left,right;
            for(int m=-n;m<0;++m) {
                left=read(m)+left*u;
                right=read(-m)+right*v;
                scratch[m]=left;
                scratch[-m]=right;
            }
            const Z middle=read(0);
            left=middle+left*u;
            right=middle+right*v;
            save(0,(left+right-middle)*gain);
            for(int m=1;m<=n;++m) {
                const Z l=read(m),r=read(-m);
                // The input at m occurs in both sums and is subtracted
                // once. Retain the propagated term before adding the input.
                const Z p=left*u,q=right*v;
                left=l+p;right=r+q;
                save(m,(p+scratch[m])*gain);
                save(-m,(q+scratch[-m])*gain);
            }
            return;
        }
        Z z;
        for(int m=-n;m<=n;++m) {
            z=read(m)+z*u;
            scratch[m]=z;
        }
        z=Z();
        for(int m=n;m>=-n;--m) {
            z=scratch[m]+z*v;
            save(m,z*inv);
        }
    }

    struct Workspace {
        int capacity = -1;
        Buffer<Z> initial, step, next, quotient, aperture;
        Buffer<Jones> field;
        Buffer<V> bessel;
        void reset(int n) {
            if (n>capacity) {
                const int size=2*n+1;
                for (auto v:{&initial,&step,&next,&quotient,&aperture}) v->resize(size);
                bessel.resize(n+1);
                field.resize(size+4);
                capacity=n;
            }
            std::fill(field.begin(),field.begin()+2*n+5,Jones{});
        }
    };

    // If the whole aperture is almost in phase on this cone, computing two
    // divided differences would amplify roundoff. Integrate the same quadratic
    // Taylor polynomial as the native PO kernel. On a triangle (0,a,b), the
    // average of exp(i p) is 1+i(p_a+p_b)/3-(p_a^2+p_a*p_b+p_b^2)/12+O(p^3).
    static void smallPhase(const PreparedBeam &beam, const First &A, const First &B,
                    const First &centre, double wavelength, int n, Workspace &w, const V &use) {
        const auto &e=beam.edgeData;
        Z vertex[BeamEdgeData::MAX_EDGES][3];
        for(int j=0;j<e.nVertices;++j) {
            const V a=e.x[j]*A.a+e.y[j]*B.a;
            const V x=e.x[j]*A.x+e.y[j]*B.x;
            const V y=e.x[j]*A.y+e.y[j]*B.y;
            vertex[j][0]=Z(.5*x,.5*y);
            vertex[j][1]=Z(a,0.);
            vertex[j][2]=Z(.5*x,-.5*y);
        }
        Z moment[5];
        double area=0.,scale=0.;
        for (int i=0;i<e.nVertices;++i) {
            const int j=i+1==e.nVertices?0:i+1;
            const double weight=e.x[i]*e.y[j]-e.y[i]*e.x[j];
            area+=weight;
            scale+=std::abs(weight);
            const Z *a=vertex[i],*b=vertex[j];
            for (int l=0;l<3;++l) {
                moment[l+1]+=(a[l]+b[l])*Z(0.,weight/3.);
                for (int r=0;r<3;++r)
                    moment[l+r]-=(a[l]*a[r]+a[l]*b[r]+b[l]*b[r])*V(weight/12.);
            }
        }
        const double inv=std::abs(area)>1.e-12*scale?1./area:0.;
        for (auto &v:moment) v=v*V(inv);
        moment[2]+=Z(1.,0.);
        Z *base=w.initial.data()+n;
        phase(centre,n,base,w.bessel.data());
        for (int m=-n;m<=n;++m) {
            Z sum;
            for (int j=std::max(-2,m-n);j<=std::min(2,m+n);++j)
                sum+=moment[2+j]*base[m-j];
            const Z amp=sum*Z(0.,-beam.beam_area/wavelength);
            for (int l=0;l<lanes;++l) if (use[l]) {
                w.aperture[n+m].re[l]=amp.re[l];
                w.aperture[n+m].im[l]=amp.im[l];
            }
        }
    }

    // All edge phases, including the phase from the beam centre, use
    // exactly the same origin. q_x and q_y are the projections of
    // k*(outgoing beam direction - observation direction) onto the spot.
    static void aperture(const PreparedBeam &beam, const Spot &o, double k, double wavelength,
                  V st, V ct, int n, Workspace &w) {
        const auto &e=beam.edgeData;
        const auto component=[&](double x,double y,double z) -> First {
            return {k*(beam.bdx*x+beam.bdy*y+(beam.bdz+ct)*z),-k*st*x,-k*st*y};
        };
        const First A=component(beam.horAx,beam.horAy,beam.horAz);
        const First B=component(beam.verAx,beam.verAy,beam.verAz);
        const First centre={k*ct*beam.cenz,-st*(k*beam.cenx-o.x),-st*(k*beam.ceny-o.y)};
        const auto vertex=[&](int i) -> First {
            const double x=e.x[i],y=e.y[i];
            return {centre.a+A.a*x+B.a*y,centre.x+A.x*x+B.x*y,centre.y+A.y*x+B.y*y};
        };
        Z *F=w.aperture.data()+n;
        const V normA=A.size2(),normB=B.size2();
        V useX,small(1.);
        for(int l=0;l<lanes;++l) useX[l]=double(normA[l]>normB[l]);
        bool anySmall=true;
        for(int i=0;i<e.nVertices && anySmall;++i) {
            anySmall=false;
            const V a=e.x[i]*A.a+e.y[i]*B.a;
            const V x=e.x[i]*A.x+e.y[i]*B.x;
            const V y=e.x[i]*A.y+e.y[i]*B.y;
            const V r2=x*x+y*y;
            for(int l=0;l<lanes;++l) {
                if (std::abs(a[l])+std::sqrt(r2[l])>1.e-3) small[l]=0.;
                anySmall|=small[l]!=0.;
            }
        }
        std::fill(F-n,F+n+1,Z());
        Z *a=w.initial.data()+n,*b=w.next.data()+n,*scratch=w.step.data()+n;
        Z *edge=w.quotient.data()+n;
        phase(vertex(0),n,a,w.bessel.data());
        for (int i=0;i<e.nVertices;++i) {
            const int j=i+1<e.nVertices ? i+1 : 0;
            if (j) phase(vertex(j),n,b,w.bessel.data());
            else b=w.initial.data()+n;
            const double dx=e.x[j]-e.x[i],dy=e.y[j]-e.y[i];
            V weight;
            First q={A.a*dx+B.a*dy,A.x*dx+B.x*dy,A.y*dx+B.y*dy};
            const V norm=q.size2();
            bool coincident=false;
            for (int l=0;l<lanes;++l) {
                weight[l]=useX[l]?dy:-dx;
                if(norm[l]<1.e-15) {
                    coincident=true;
                    q.a[l]=1.; q.x[l]=q.y[l]=0.;
                }
            }
            // Form the edge spectrum on demand and accumulate into the
            // aperture immediately. Keep both endpoint spectra live until
            // the reverse recurrence has consumed them.
            auto save=[&](int m,const Z& z){F[m]+=z*weight;};
            auto read=[&](int m){const Z z=b[m]-a[m];return Z(z.im,-z.re);};
            if (!coincident) divide(q,n,edge,read,save);
            else divide(q,n,edge,[&](int m){
                Z z=read(m);
                for(int l=0;l<lanes;++l)if(norm[l]<1.e-15){
                    z.re[l]=.5*(a[m].re[l]+b[m].re[l]);
                    z.im[l]=.5*(a[m].im[l]+b[m].im[l]);
                }
                return z;
            },save);
            a=b;
            std::swap(b,scratch);
        }
        First axis;
        for(int l=0;l<lanes;++l) {
            const First &p=useX[l]?A:B;
            axis.a[l]=small[l]?1.:p.a[l];
            axis.x[l]=small[l]?0.:p.x[l];
            axis.y[l]=small[l]?0.:p.y[l];
        }
        const V norm(-1./wavelength);
        divide(axis,n,w.next.data()+n,[&](int m){return F[m];},[&](int m,const Z& z){F[m]=z*norm;});
        if(anySmall) smallPhase(beam,A,B,centre,wavelength,n,w,small);
    }

    // In the laboratory frame the two outgoing transverse basis vectors are
    // f=(-sin(phi), cos(phi), 0) and t=(-ct cos(phi), -ct sin(phi), -st).
    // RotateJones therefore contains only orders 0,+1,-1. Multiply with the
    // aperture series and *coherently* add all beams before forming powers.
    static void accumulate(const PreparedBeam &b, V st, V ct, int n, int offset, Workspace &w) {
        const First rot[4]={
            {-.5*st*b.pnxDTz, -.5*(ct*b.pnxDTx+b.pNTy), .5*(-ct*b.pnxDTy+b.pNTx)},
            {-.5*st*b.pnxDPz, -.5*(ct*b.pnxDPx+b.pNPy), .5*(-ct*b.pnxDPy+b.pNPx)},
            {-.5*st*b.pNTz, .5*(b.pnxDTy-ct*b.pNTx), -.5*(b.pnxDTx+ct*b.pNTy)},
            {-.5*st*b.pNPz, .5*(b.pnxDPy-ct*b.pNPx), -.5*(b.pnxDPx+ct*b.pNPy)}
        };
        const Z j[]={Z(b.jp00r,b.jp00i),Z(b.jp01r,b.jp01i),
                     Z(b.jp10r,b.jp10i),Z(b.jp11r,b.jp11i)};
        Jones d0,dm,dp;
        for (int a=0;a<4;a++) {
            const auto &r=rot[a&2],&s=rot[(a&2)+1];
            const Z x=j[a&1],y=j[(a&1)+2];
            d0[a]=x*r.a+y*s.a;
            dp[a]=(x*Z(r.x,-r.y)+y*Z(s.x,-s.y))*V(.5);
            dm[a]=(x*Z(r.x,r.y)+y*Z(s.x,s.y))*V(.5);
        }
        const Z *q=w.aperture.data();
        Jones *field=w.field.data()+2+offset;
        // Sweep each output order once. Its three terms arrive in order
        // from the preceding, current and following aperture harmonics.
        Z before,last;
        for(int m=0;m<=2*n;++m) {
            const Z next=q[m];
            for(int a=0;a<4;++a) {
                field[m-1][a]+=before*dp[a];
                field[m-1][a]+=last*d0[a];
                field[m-1][a]+=next*dm[a];
            }
            before=last;last=next;
        }
        for(int a=0;a<4;++a) {
            field[2*n][a]+=before*dp[a];
            field[2*n][a]+=last*d0[a];
            field[2*n+1][a]+=last*dp[a];
        }
    }

    static void sumPower(const Workspace &w, int n, int lane, bool pole, double weight, Mueller &out) {
        const Jones *field=w.field.data()+n+2;
        const auto get=[&](int m,int a) { return ::complex(field[m][a].re[lane],field[m][a].im[lane]); };
        if (pole) {
            ::complex j[4];
            for(int m=-n-1;m<=n+1;++m) for (int a=0;a<4;++a) j[a]+=get(m,a);
            AddMuellerFromJones(out.data(),j[0],j[1],j[2],j[3],weight);
            return;
        }
        // Right rotation of the incident Jones basis by [[c,s],[-s,c]]
        // implements the native Stokes correction L(-phi).
        for(int m=-n-2;m<=n+2;++m) {
            ::complex j[4];
            for (int a=0;a<4;a+=2) {
                const ::complex p=m>-n-2?get(m-1,a) : ::complex();
                const ::complex q=m< n+2?get(m+1,a) : ::complex();
                const ::complex r=m>-n-2?get(m-1,a+1) : ::complex();
                const ::complex s=m< n+2?get(m+1,a+1) : ::complex();
                j[a]=(p+q+::complex(0.,1.)*(r-s))*.5;
                j[a+1]=(r+s-::complex(0.,1.)*(p-q))*.5;
            }
            AddMuellerFromJones(out.data(),j[0],j[1],j[2],j[3],weight);
        }
    }

    static int evaluate(const std::vector<PreparedOrientation> &poses, const ScatteringRange &grid,
            double wavelength, Arr2D &output) {
        if (grid.nAzimuth!=1 || !(wavelength>0.))
            throw std::invalid_argument("Fourier azimuth requires one output cell and positive wavelength");
        const double k=2.*M_PI/wavelength;
        std::vector<Spot> bounds;
        bounds.reserve(poses.size());
        std::vector<std::vector<double>> radii(poses.size());
        for(size_t i=0;i<poses.size();++i) bounds.push_back(extent(poses[i],k,&radii[i]));
        const int count=grid.nZenith+1;
        std::vector<int> order(count);
        for(int t=0;t<count;++t) order[t]=t;
        const auto sine=[&](int t) {
            const double a=grid.GetZenith(t);
            return (PoleMueller::IsForward(a)||PoleMueller::IsBackward(a))?0.:std::sin(a);
        };
        // Balance work across threads. Start from the longest harmonic series.
        std::sort(order.begin(),order.end(),[&](int a,int b){return sine(a)>sine(b);});
        const int groups=(count+lanes-1)/lanes;
        // A small number of requested rows must not serialize a whole batch.
        // Reduction order is fixed for each thread count, independent of timing.
#ifdef _OPENMP
        const int threads=omp_get_max_threads();
#else
        const int threads=1;
#endif
        const int tiles=std::min<int>(poses.size(),(4*threads+groups-1)/groups);
        std::vector<Mueller> partial(size_t(tiles)*count);
        int maxOrder=0;
        std::exception_ptr failure;
#pragma omp parallel reduction(max:maxOrder)
        {
            Workspace w;
    #pragma omp for schedule(dynamic,1)
            for (int task=0;task<groups*tiles;++task) {
                const int tile=task%tiles;
                const int base=task/tiles*lanes;
                try {
                    const int num=std::min(lanes,count-base);
                    V st,ct;
                    for(int l=0;l<lanes;++l){
                        int t=order[base+std::min(l,num-1)];
                        st[l]=sine(t);
                        ct[l]=std::cos(grid.GetZenith(t));
                    }
                    Mueller M[lanes]={};
                    for(size_t i=tile;i<poses.size();i+=tiles) {
                        const auto &pose=poses[i];
                        if(pose.beams.empty()) continue;
                        const int n=HarmonicOrder(st[0]*bounds[i].radius);
                        maxOrder=std::max(maxOrder,n+2);
                        w.reset(n);
                        // Preserve a common origin and index zero for interference.
                        // A small spot near the axis needs fewer modes than the
                        // largest radius of this orientation.
                        for (size_t j=0;j<pose.beams.size();++j) {
                            const auto &beam=pose.beams[j];
                            const int nb=std::min(n,HarmonicOrder(st[0]*radii[i][j]));
                            aperture(beam,bounds[i],k,wavelength,st,ct,nb,w);
                            accumulate(beam,st,ct,nb,n-nb,w);
                        }
                        for(int l=0;l<num;++l)
                            sumPower(w,n,l,st[l]==0.,pose.sinZenith,M[l]);
                    }
                    for(int l=0;l<num;++l){
                        double *row=partial[size_t(tile)*count+order[base+l]].data();
                        for(int a=0;a<16;++a) {
                            if(!std::isfinite(M[l][a])) throw std::runtime_error("Non-finite Fourier azimuth");
                            row[a]+=M[l][a];
                        }
                    }
                } catch (...) {
            #pragma omp critical(po_fourier_error)
                    { if(!failure) failure=std::current_exception(); }
                }
            }
        }

        if (failure) std::rethrow_exception(failure);
        for (int t=0;t<count;++t) {
            double *row=output.RawCell(0,t);
            for(int b=0;b<tiles;++b)for(int a=0;a<16;++a)row[a]+=partial[size_t(b)*count+t][a];
        }
        return maxOrder;
    }
};
#undef MBS_FOURIER_INLINE
#undef MBS_FOURIER_VECTOR
} // namespace

int Add(const std::vector<PreparedOrientation> &poses, const ScatteringRange &grid,
        double wavelength, Arr2D &output) {
#if MBS_FOURIER_LANES > 2
    if (grid.nZenith < 2)
        return Harmonics<2>::evaluate(poses,grid,wavelength,output);
#endif
    return Harmonics<MBS_FOURIER_LANES>::evaluate(poses,grid,wavelength,output);
}

#ifdef USE_CUDA
void AddGrid(const std::vector<PreparedOrientation>& poses, const HandlerPO& source,
             Particle *particle, Light *light, Scattering *scattering,
             unsigned long long cacheToken, Arr2D& output, GridStats& stats)
{
    const auto &grid=source.m_sphere;
    const double wavelength=scattering->m_wave;
    if (grid.nAzimuth!=1 || !(wavelength>0.) || !source.IsGpuEnabled() || !source.isCoh)
        throw std::invalid_argument("Band-limited azimuth requires coherent CUDA PO and one output cell");
    const double k=2.*M_PI/wavelength;
    double diameter=0.;
    for (const auto& pose:poses)
        diameter=std::max(diameter,2.*extent(pose,k).radius);
    if (diameter==0.) return;
#ifdef MBS_GPU_FLOAT
    const double tolerance=1.e-10;
#else
    const double tolerance=1.e-17;
#endif
    struct Row {int index,nodes;};
    std::vector<Row> rows;
    for(int t=0;t<=grid.nZenith;++t) {
        const double angle=grid.GetZenith(t);
        const bool pole=PoleMueller::IsForward(angle)||PoleMueller::IsBackward(angle);
        const int nodes=pole?1:ProductNodes(diameter*std::abs(std::sin(angle)),tolerance);
        rows.push_back({t,nodes});
    }
    // Pack the actual quadrature cells into one direct CUDA launch per
    // tile. A short polar row no longer inherits the largest order in its
    // band. Maintain the native polarization basis at both poles.
    HandlerPO handler(particle,light,source.nTheta,wavelength);
    handler.ConfigureForThreadLocalPrepare(source,scattering);
    handler.isCoh=true;
    handler.SetFullOnly(true);
    for(size_t begin=0;begin<rows.size();) {
        size_t end=begin, cells=0;
        while(end<rows.size() && (end==begin || cells+rows[end].nodes<=131072)) {
            cells+=rows[end].nodes;
            ++end;
        }
        std::vector<double> theta,phi;
        theta.reserve(cells);
        phi.reserve(cells);
        for(size_t r=begin;r<end;++r) {
            const double angle=grid.GetZenith(rows[r].index);
            const double step=M_2PI/rows[r].nodes;
            for(int j=0;j<rows[r].nodes;++j) {
                theta.push_back(angle);
                phi.push_back(j*step);
            }
        }
        handler.SetAzimuthQuadrature(std::move(theta),std::move(phi));
        const int total=poses.size();
        for(int i=0;i<total;) {
            const int batch=std::min(total-i,handler.SelectGpuOrientationBatchSize(poses,i,total-i));
            if(batch<=0 || !handler.HandleOrientationsToLocalGpuCached(
                    poses,i,batch,handler.M,handler.M_noshadow,1.,0.,cacheToken))
                throw std::runtime_error("CUDA diffraction failed in band-limited azimuth");
            i+=batch;
        }
        // Same M(phi) L(-phi) as the native output writer. The final pole
        // projector is applied by the writer after all chunks have merged.
        int cell=0;
        for(size_t row=begin;row<end;++row) {
            const int p=rows[row].nodes;
            const double step=M_2PI/p;
            double *b=output.RawCell(0,rows[row].index);
            for(int j=0;j<p;++j) {
                const double c=std::cos(2.*j*step),s=std::sin(2.*j*step);
                const double *a=handler.M.RawCell(0,cell++);
                for(int r=0;r<16;r+=4) {
                    b[r]+=a[r]/p;
                    b[r+1]+=(a[r+1]*c+a[r+2]*s)/p;
                    b[r+2]+=(a[r+2]*c-a[r+1]*s)/p;
                    b[r+3]+=a[r+3]/p;
                }
            }
            stats.maxNodes=std::max(stats.maxNodes,p);
        }
        stats.cells+=poses.size()*cells;
        stats.rows+=poses.size()*(end-begin);
        begin=end;
    }
}
#endif
} // namespace AzimuthFourier

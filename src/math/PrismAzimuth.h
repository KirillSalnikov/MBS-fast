#pragma once

#include <cmath>

#ifdef __CUDACC__
#define MBS_PRISM_HD __host__ __device__
#else
#define MBS_PRISM_HD
#endif

// Conditional sampling of detector azimuth for an extruded crystal. For
// each incidence and theta the six candidate axial momenta come from
// conservation on the side wall and refraction/reflection at the caps.
// See FEM/src/azimuth.hpp (7a40994). Here the integration variable is
// the third Haar coordinate of MBS, reflected in the meridional plane.
// Retain the uniform part even when the central-ray model misses a peak.
namespace PrismAzimuth {
struct Sample {
    double c, s, densityInv;
    double rc, rs;  // cos and sin of the change in detector azimuth

    // MBS applies L(-phi_grid) after the reduction. Compensate in the
    // incident Jones basis now so that the product is L(-phi_sample).
    template<class T> MBS_PRISM_HD void rotate(T& a,T& b) const {
        const T x=a;
        a=x*T(rc)-b*T(rs);
        b=x*T(rs)+b*T(rc);
    }
};
struct Frame {
    double turn, ca, sa, cb, sb, side, cap, jump;
    static Frame make(double alpha,double beta,double kH,double kD,double index) {
        const double pi=std::acos(-1.);
        const double z=std::cos(beta);
        if(z<0.)alpha+=pi;
        double a=alpha/(2.*pi);
        a-=std::floor(a);
        return {a,std::cos(alpha),std::sin(alpha),std::abs(z),std::sin(beta),
                4./kH,5./kD,index*index-1.};
    }

    MBS_PRISM_HD Sample draw(double ct,double st,double phase,double c0,double s0) const {
        const Sample plain{c0,s0,1.,1.,0.};
        const double t=sb*st;
        // Sample a fixed pair of axial branches for all neighbouring theta.
        // On [0,pi], a pair has CDF
        //   F(phi) = atan2(a sin(phi), cos(phi)-b) / pi ,
        // where a>0, |b|<1. The two foci +/-1 are the ends of the cosine
        // interval. The confocal ellipse through (z/t,w/t) gives a,b.
        // There is no branch insertion or deletion at a caustic. Moving
        // far outside the cone recovers the uniform law (a=1, b=0).
        if(t<=1.e-10)return plain;
        struct Lobe { double a,b,mass; };
        Lobe peaks[6];
        int used=0;
        const double flat=.2;
        double total=flat;
        const double t2=t*t;
        for(int j=0;j<6;++j) {
            const double z2=cb*cb+(j<2?0.:j<4?-jump:jump);
            if(z2<0. || z2>1.)continue;
            const double z=(j&1?sqrt(z2):-sqrt(z2))+cb*ct;
            const double w=j<2?side:cap, d=z*z+w*w-t2;
            const double r=sqrt(d*d+4.*w*w*t2);
            const double extra=d<0.?2.*w*w*t2/(r-d):.5*(d+r);
            const double inv=1./(t2+extra);
            const double mass=j<2?.375:.12;
            const double bound=1.-1.e-14;
            peaks[used++]={sqrt(extra*inv),fmax(-bound,fmin(bound,z*t*inv)),mass};
            total+=mass;
        }
        double u=phase-turn;
        if(u<0.)u+=1.;
        const bool reversed=u>.5;
        double q=(reversed?2.*(1.-u):2.*u)*total;
        Lobe choice{1.,0.,flat};
        if(q>=flat) {
            q-=flat;
            for(int j=0;j<used;++j) {
                choice=peaks[j];
                if(q<choice.mass || j==used-1)break;
                q-=choice.mass;
            }
        }
        const double f=fmax(0.,fmin(1.,q/choice.mass));
        double x,y;
#ifdef __CUDA_ARCH__
        sincospi(f,&y,&x);
#else
        y=std::sin(3.14159265358979323846*f);
        x=std::cos(3.14159265358979323846*f);
#endif
        // Solve y*cos(phi)-a*x*sin(phi)=b*y, choosing the solution
        // on [0,pi]. The denominator stays positive even at f=0 or 1.
        const double ax=choice.a*x, b=choice.b;
        const double disc=sqrt(ax*ax+(1.-b*b)*y*y);
        const double inv=1./(ax*ax+y*y);
        const double c=(b*y*y+ax*disc)*inv;
        const double s=(reversed?-y:y)*(disc-b*ax)*inv;
        double density=flat;
        for(int j=0;j<used;++j) {
            const Lobe l=peaks[j];
            const double dx=c-l.b,dy=s*l.a;
            density+=l.mass*l.a*(1.-c*l.b)/(dx*dx+dy*dy);
        }
        const double cp=ca*c-sa*s, sp=sa*c+ca*s;
        return {cp,sp,total/density,cp*c0+sp*s0,sp*c0-cp*s0};
    }
};
}
#undef MBS_PRISM_HD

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
        // Exact poles and unresolved lobes keep the ordinary basis.
        if(t<=1.e-10 || (side>.75*t && cap>.75*t))return plain;
        struct Lobe { double c,s,width,mass; };
        Lobe peaks[6];
        int used=0;
        const double flat=.2;
        double total=flat;
        for(int j=0;j<6;++j) {
            const double z2=cb*cb+(j<2?0.:j<4?-jump:jump);
            if(z2<0. || z2>1.)continue;
            const double x=((j&1?sqrt(z2):-sqrt(z2))+cb*ct)/t;
            const double w=(j<2?side:cap)/t;
            if(w>.75 || fabs(x)>1.+4.*w)continue;
            const double c=fmax(-1.,fmin(1.,x)), y2=fmax(0.,1.-c*c);
            const double width=fmin(1.,.5*w/sqrt(y2+.5*w));
            if(!(width>1.e-14))continue;
            const double mass=j==0?.55:j==1?.20:.12;
            peaks[used++]={c,sqrt(y2),width,mass};
            total+=mass;
        }
        if(!used)return plain;
        // Mirrored orientations (+/-alpha), with mirrored phi indices, must
        // draw a mirrored direction. Each lobe is sampled on the entire
        // circle in one half, then reflected. The uniform half covers [0,pi].
        double u=phase-turn;
        if(u<0.)u+=1.;
        const bool reversed=u>.5;
        double q=(reversed?2.*(1.-u):2.*u)*total;
        Lobe choice{1.,0.,1.,flat};
        double f=.5*q/flat+.5;
        if(q>=flat) {
            q-=flat;
            for(int j=0;j<used;++j) {
                choice=peaks[j];
                if(q<choice.mass || j==used-1)break;
                q-=choice.mass;
            }
            f=fmin(1.,q/choice.mass);
        }
        double a,b;
#ifdef __CUDA_ARCH__
        sincospi(f-.5,&a,&b);
#else
        a=std::sin(3.14159265358979323846*(f-.5));
        b=std::cos(3.14159265358979323846*(f-.5));
#endif
        a*=choice.width;
        const double inv=1./(a*a+b*b);
        const double cs=(b*b-a*a)*inv, sn=2.*a*b*inv;
        const double c=choice.c*cs-choice.s*sn;
        const double s=(reversed?-1.:1.)*(choice.s*cs+choice.c*sn);
        double density=flat;
        for(int j=0;j<used;++j) {
            const Lobe l=peaks[j];
            const double dx=c-l.c,dy=s-l.s,dyMirror=s+l.s;
            const double v=l.width*l.width,r=1.-v,base=4.*v+r*dx*dx;
            density+=2.*l.width*l.mass*(1./(base+r*dy*dy)+1./(base+r*dyMirror*dyMirror));
        }
        const double cp=ca*c-sa*s, sp=sa*c+ca*s;
        return {cp,sp,total/density,cp*c0+sp*s0,sp*c0-cp*s0};
    }
};
}
#undef MBS_PRISM_HD

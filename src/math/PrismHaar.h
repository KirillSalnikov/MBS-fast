#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Importance sampling for solid hexagonal columns. These are coordinates
// of the *incident direction* in the body frame, not the outgoing azimuth.
// In a 2 x 6 mirror sector u=1-cos(beta), v=gamma/(pi/6) are uniform.
// The other sectors are congruent copies, alternately traversed in reverse.
namespace PrismHaar {
// Taper over 12 < k D (pi-theta) < 20. The cap excludes broad low-kD
// regions where the asymptotic side-wall model has not been validated.
struct Band {
    double scale;
    static Band make(double diameter,double wavelength) {
        const double pi=std::acos(-1.);
        return {std::max(2.*pi*diameter/wavelength,20./(6.*pi/180.))};
    }
    double weight(double theta) const {
        const double d=(std::acos(-1.)-theta)*scale;
        if(d<=12.)return 1.;
        if(d>=20.)return 0.;
        const double x=(20.-d)/8.;
        return x*x*(3.-2.*x);
    }
};

struct Proposal {
    double s, t;
    int uCells, vCells;

    static Proposal make(double height, double diameter, double wavelength,
                         double cosBetaMax, double gammaMax) {
        const double pi=std::acos(-1.);
        const int nu=int(std::round(1.-cosBetaMax)), nv=int(std::round(6.*gammaMax/pi));
        if((nu!=1 && nu!=2) || nv<1 || nv>12 ||
           std::abs(1.-cosBetaMax-nu)>1.e-12 || std::abs(6.*gammaMax/pi-nv)>1.e-12)
            throw std::invalid_argument("prism incidence needs whole 90 x 30 degree symmetry sectors");
        const double a=wavelength/(pi*height), b=5.*wavelength/(pi*diameter);
        if(!(a>0. && b>0. && std::isfinite(a) && std::isfinite(b)))
            throw std::invalid_argument("invalid prism incidence dimensions");
        return {a,b,nu,nv};
    }

    // Invert F(x)=x*(1-m+m*s/(s+1-x)). Work with the distance to
    // the edge and a nonnegative discriminant, even for narrow lobes.
    static double draw(double& q,double width,double mass) {
        const double a=1.-mass;
        const double z=a+width+q;
        const double d=std::sqrt((a+width-q)*(a+width-q)+4.*mass*width*q);
        q=std::min(1.,2.*q*(1.+width)/(z+d));
        const double r=width+(1.-q);
        return (width/r)*((1.+width)/r);
    }
    static int fold(double& x,int cells) {
        if(cells==1)return 0;
        x*=cells;
        const int part=std::min(cells-1,int(x));
        x-=part;
        if(part&1)x=1.-x;
        return part;
    }
    static double unfold(double x,int cells,int part) {
        return cells==1?x:(part+((part&1)?1.-x:x))/cells;
    }
    double operator()(double& u,double& v) const {
        const int i=fold(u,uCells),j=fold(v,vCells);
        // Mixture of uniform, beta edge, gamma edge and joint corner.
        // The inverse density is bounded by 1/0.425. Never divide by
        // the realized sum of weights: disjoint prefixes must add.
        const double h=draw(u,s,.055);
        const double px=.945+.055*h;
        const double g=draw(v,t,(.52+.045*h)/px);
        u=unfold(u,uCells,i);
        v=unfold(v,vCells,j);
        return 1./(.425+.010*h+(.520+.045*h)*g);
    }
};
} // namespace PrismHaar

#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>

namespace HollowHaar {
// A frozen recipe is also the sampling identity of every correction,
// half-prefix, window and checkpoint. The original nine numbers alone
// always select the Owen-scrambled Sobol net.
inline bool isLattice(const std::string& value) {
    return value.compare(0,9,"rank1-v1,")==0;
}

// For N=2^m the bit reversal visits {j/N} in nested order. With a uniform
// independent shift the average is unbiased for fixed N. Fourier terms h
// vanish unless h.g is divisible by N. Select a single generator independent
// of the simulated intensities and use the same shift for every paired leg.
class ShiftedLattice {
    std::uint32_t x_=0, y_=0, z_=0;
    static std::uint32_t reverse(std::uint32_t v) {
        v=((v & 0x55555555u)<<1)|((v>>1)&0x55555555u);
        v=((v & 0x33333333u)<<2)|((v>>2)&0x33333333u);
        v=((v & 0x0f0f0f0fu)<<4)|((v>>4)&0x0f0f0f0fu);
        v=((v & 0x00ff00ffu)<<8)|((v>>8)&0x00ff00ffu);
        return (v<<16)|(v>>16);
    }
public:
    void reset(std::uint32_t seed) {
        std::mt19937 rng(seed);
        x_=rng(); y_=rng(); z_=rng();
    }
    void get(std::uint32_t i,double& u,double& v,double& w) const {
        // Unsigned wrap implements addition modulo 1 on a 32-bit grid.
        // Odd components guarantee distinct samples in every 1D projection.
        const std::uint32_t t=reverse(i);
        u=std::ldexp(double(std::uint32_t(x_+t)),-32);
        v=std::ldexp(double(std::uint32_t(y_+96202023u*t)),-32);
        w=std::ldexp(double(std::uint32_t(z_+235359721u*t)),-32);
    }
};

// In the verified 2 x 6 mirror sector u=1-cos(beta), v=gamma/(pi/6).
// The side-face normal lies at (1,1). h_s(x)=s(1+s)/(1+s-x)^2
// resolves its edge strips and integrates to one on [0,1].
struct Map {
    double betaWidth, gammaWidth, strip, corner;
};

struct Focus {
    // Smooth localized density normalized on the finite interval.
    double centre, width;
    double primitive(double x) const {
        const double d=x-centre;
        return d/std::sqrt(width*width+d*d);
    }
    bool valid() const {
        return centre>=0. && centre<=1. && width>=.001 && width<=1.;
    }
    double density(double x,double span) const {
        const double d=x-centre, q=width*width+d*d;
        return width*width/(span*q*std::sqrt(q));
    }
};

struct Joint {
    Map base;
    Focus beta,gamma;
    double mass;
    Focus rearU,rearV;
    double tilt;

    struct Draw { double edge,spot,band; };
    static Draw invert(double& t,double s,double edge,double spot,double band,
                       const Focus& f,const Focus& r) {
        const double a=f.primitive(0.),b=f.primitive(1.)-a;
        const double c=r.primitive(0.),d=r.primitive(1.)-c;
        double l=0.,h=1.;
        for(int i=0;i<50;++i) {
            const double x=.5*(l+h);
            const double cdf=x*(1-edge-spot-band+edge*s/(1+s-x))
                +spot*(f.primitive(x)-a)/b+band*(r.primitive(x)-c)/d;
            if(cdf<t) l=x; else h=x;
        }
        t=.5*(l+h);
        return {s*(1+s)/((1+s-t)*(1+s-t)),f.density(t,b),r.density(t,d)};
    }
    double operator()(double& u,double& v) const {
        // Rosenblatt inverse: first the marginal of u, then v|u. The
        // returned weight is 1/p(u,v), with no sample-dependent rescaling.
        const double wb=base.strip+base.corner;
        const auto x=invert(u,base.betaWidth,wb,mass,tilt,beta,rearU);
        const double pb=1-wb-mass-tilt+wb*x.edge+mass*x.spot+tilt*x.band;
        const double wg=(base.strip+base.corner*x.edge)/pb;
        const double mg=mass*x.spot/pb,rg=tilt*x.band/pb;
        const auto y=invert(v,base.gammaWidth,wg,mg,rg,gamma,rearV);
        return 1/(pb*(1-wg-mg-rg+wg*y.edge+mg*y.spot+rg*y.band));
    }
};

// A single independent pilot supplies the centres and widths for every
// depth, phi subrule, correction prefix and production scramble. Serialize
// the exact rounded parameters into the recipe and the checkpoint identity.
struct Proposal {
    Focus beta,gamma,rearU,rearV;
    int bits;
    std::string encode() const {
        std::ostringstream s;
        s.imbue(std::locale::classic());
        s<<std::fixed<<std::setprecision(4)<<beta.centre<<','<<gamma.centre
         <<','<<beta.width<<','<<gamma.width<<','<<rearU.centre<<','<<rearV.centre
         <<','<<rearU.width<<','<<rearV.width<<','<<bits;
        return s.str();
    }
    static Proposal decode(const std::string& value) {
        Proposal p{};
        std::istringstream s(isLattice(value) ? value.substr(9) : value);
        s.imbue(std::locale::classic());
        const auto invalid=[](){throw std::invalid_argument("invalid hollow-column Haar proposal");};
        for(double *x:{&p.beta.centre,&p.gamma.centre,&p.beta.width,&p.gamma.width,
                       &p.rearU.centre,&p.rearV.centre,&p.rearU.width,&p.rearV.width}) {
            if(!(s>>*x)||s.get()!=',')invalid();
        }
        if(!(s>>p.bits)||s.peek()!=std::char_traits<char>::eof()||p.bits<0||p.bits>16
           || !p.beta.valid()||!p.gamma.valid()||!p.rearU.valid()||!p.rearV.valid())invalid();
        return p;
    }
    Joint density(double waveOverCircumference) const {
        const double s=std::max(.0001,std::min(.2,waveOverCircumference));
        // 72% uniform, 1.5% per edge, 3% corner, 7% backward increment,
        // 15% rear band. Weights are bounded above by 1/0.72.
        return {{s,3*s,.015,.03},beta,gamma,.07,rearU,rearV,.15};
    }
};

// The top p azimuth bits only permute a periodic rule of 2^p nodes.
// Rotate them to the end of the word instead of discarding random bits.
inline double shift(double w,int bits) {
    if(bits<=0 || bits>=32)return w;
    const std::uint32_t u=static_cast<std::uint32_t>(std::ldexp(w,32));
    return std::ldexp(double((u>>bits)|(u<<(32-bits))),-32);
}
} // namespace HollowHaar

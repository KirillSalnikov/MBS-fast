#pragma once
#include <cmath>
#include <stdexcept>
#include <vector>

// The rotation is in the body's frame. Detector azimuth and the polar
// scattering angle are independent variables and are NOT shortened.
namespace mbsprism {
struct AzimuthOrbit {
    int order;
    bool vertical,horizontal;
    static constexpr double turn=6.283185307179586476925286766559;
    static AzimuthOrbit forKind(int kind){
        switch(kind){
            case 0:return {1,false,false}; // no assumed symmetry on files
            case 1:case 4:return {6,true,true};
            case 2:return {6,true,false}; // a single tip
            default:throw std::invalid_argument("unrecognised azimuth domain");
        }
    }
    int sectors()const{return order*(vertical?2:1);}
    double span()const{return turn/sectors();}
    template<class Domain> void check(const Domain& domain)const{
        if(domain.mirror!=(horizontal||vertical) ||
           !(std::abs(domain.gammaRange-span())<1.e-12) ||
           domain.cosineRange!=(horizontal?1.:2.))
            throw std::logic_error("inconsistent incidence symmetry");
    }
    // e_s=(x+i*s*y)/sqrt(2), e_0=z. Light(gamma) uses R_z(-gamma).
    // Only the following spin residue exists for that entry of the
    // lab-frame dyadic. In the rotating Jones basis both shifts are 0.
    int harmonic(int k,int outSpin=0,int inSpin=0)const{
        return k*order+outSpin-inSpin;
    }
    int traces(int full)const{
        if(full<=0 || full%sectors())throw std::invalid_argument("incomplete gamma orbit");
        return full/sectors();
    }
    // Uniform midpoint rule only. At a fixed beta, illumination on the
    // reflected half needs another detector azimuth but no new trace.
    // J(g,phi)=diag(1,-1) J(-g,-phi) diag(1,-1), with both polarizations
    // transformed before any coherent operation.
    template<class J,class F> std::vector<J> sector(int full,F&& trace)const{
        int n=traces(full);
        std::vector<J> z(full/order);
        for(int i=0;i<n;++i){
            J reflected{};
            z[i]=trace(turn*(i+.5)/full,vertical?&reflected:nullptr);
            if(vertical)z[2*n-i-1]={reflected.a,reflected.b*(-1.),reflected.c*(-1.),reflected.d};
        }
        return z;
    }
    // A compact DFT for spectral validation, never applied to a shifted
    // importance lattice. Input is a single reconstructed period. No
    // forbidden harmonics are computed or stored. The signs at negative
    // frequencies matter because the samples are at cell midpoints.
    template<class J,class Cis> std::vector<J> spectrum(const std::vector<J>& z,Cis cis)const{
        const int n=int(z.size());
        if(!n)throw std::invalid_argument("empty gamma sector");
        std::vector<J> a(n);
        for(int i=0;i<n;++i){
            const int k=i-n/2;
            for(int j=0;j<n;++j)a[i]=a[i]+z[j]*(cis((-turn*k/n)*(j+.5))*(1./n));
        }
        return a;
    }
};
}

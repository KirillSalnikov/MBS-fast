#pragma once
#include "Transport.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
namespace mbsprism {
constexpr double student = 2.3646242516; // t(0.975, 7)
inline double margin(double sum) {return student*std::sqrt(sum/56.);}
struct Statistics {
    Cell mean{}, width{}, ratioWidth{};
    double scaled=0.,ratio=0.,paired=0.,change=0.;
    double worst()const{return std::max(scaled,ratio);}
};
// This is an independent scheduling pilot, never the production gate.
// If one measured shift exceeds the budget, extra samples on the other
// rows cannot make this depth pass the pilot. Otherwise keep settled
// rows fixed and extend just the paired prefixes that straddle the budget.
enum class PilotAction { accept, deepen, refine, limit };
constexpr int pilotStart=128, pilotCeiling=2048;
inline PilotAction depthPilotStep(const std::vector<Statistics>& rows,
                                  double budget,int cap,std::vector<int>& counts){
    const int limit=std::min(cap,pilotCeiling);
    if(rows.empty()||rows.size()!=counts.size()||limit<pilotStart)
        throw std::invalid_argument("invalid depth pilot grid");
    bool pending=false;
    for(size_t i=0;i<rows.size();++i){
        if(rows[i].change>budget)return PilotAction::deepen;
        if(rows[i].paired>budget)pending=true;
    }
    if(!pending)return PilotAction::accept;
    for(size_t i=0;i<rows.size();++i)
        if(rows[i].paired>budget && counts[i]>=limit)return PilotAction::limit;
    for(size_t i=0;i<rows.size();++i)
        if(rows[i].paired>budget)counts[i]=std::min(limit,2*counts[i]);
    return PilotAction::refine;
}
// A wide interval calls for more orientations. The largest observed
// shift and the largest upper bound need not belong to the same entry.
// For the entry with the largest shift, paired - change is an upper
// bound on its own half-width. Do not reject an entire depth from a
// large but noisy shift on one of thousands of detector angles.
inline bool rejectDepth(const Statistics& s,int count,int cap,double budget){
    if(s.paired<=budget)return false;
    if(count>=std::min(cap,65536))return true;
    const double marginBound=std::max(0.,s.paired-s.change);
    return count>=2048 && s.change>budget+2.*marginBound && s.worst()<=std::max(.05,2.*budget);
}
// A pilot is only for scheduling. A marginal estimate with a broad
// interval must pass the full per-angle test just like an accepted pilot.
inline bool refineOnGrid(double shift,double upper,double budget){
    return shift<=budget || shift-budget<=2.*std::max(0.,upper-shift);
}
inline Cell meanOf(const Samples& a) {
    Cell m{};
    for(auto& row:a)for(int j=0;j<16;++j){
        if(!std::isfinite(row[j]))throw std::runtime_error("nonfinite replica");
        m[j]+=row[j]*.125;
    }
    return m;
}
// Same eight shifts at both depths. For ratios, linearize the two
// ratios of means before taking the variance of their paired difference.
inline Statistics measure(const Samples& a,const Samples& b){
    Statistics s;
    auto& m=s.mean;m=meanOf(a);auto p=meanOf(b);
    if(!(m[0]>0 && p[0]>0)){
        s.scaled=s.ratio=s.paired=s.change=1e20;return s;
    }
    for(int j=0;j<16;++j){
        double va=0.,vr=0.,vd=0.,vp=0.;
        const double r=m[j]/m[0], q=p[j]/p[0], d=m[j]-p[j];
        for(int k=0;k<8;++k){
            const double e=a[k][j]-m[j],f=b[k][j]-p[j];
            const double u=(e-r*(a[k][0]-m[0]))/m[0],v=(f-q*(b[k][0]-p[0]))/p[0];
            va+=e*e;vr+=u*u;vd+=(e-f)*(e-f);vp+=(u-v)*(u-v);
        }
        s.width[j]=margin(va)/m[0];s.ratioWidth[j]=margin(vr);
        s.scaled=std::max(s.scaled,s.width[j]);s.ratio=std::max(s.ratio,s.ratioWidth[j]);
        s.change=std::max({s.change,std::abs(d)/p[0],std::abs(r-q)});
        s.paired=std::max({s.paired,(std::abs(d)+margin(vd))/p[0],std::abs(r-q)+margin(vp)});
    }
    if(!std::isfinite(s.worst()+s.paired))throw std::runtime_error("nonfinite uncertainty");
    return s;
}
inline Statistics measure(const Row& r){return measure(r.final,r.deeper);}

// Minimal eigenvalue of normalized Cloude coherency matrix. Diagonalize
// the real representation. Do not modify a Mueller element to pass a test.
inline double minimumCoherency(const Cell& m) {
    using C=std::complex<double>;
    static const C s[4][4]={{1.,0.,0.,1.},{1.,0.,0.,-1.},{0.,1.,1.,0.},{0.,C(0.,-1.),C(0.,1.),0.}};
    double a[8][8]{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int h=0;h<4;h++)for(int k=0;k<4;k++){
        C z=s[i][h]*std::conj(s[j][k])*(.25*m[i*4+j]/m[0]);
        int r=h/2*2+k/2,c=h%2*2+k%2;
        a[r][c]+=z.real();a[r+4][c+4]+=z.real();
        a[r][c+4]-=z.imag();a[r+4][c]+=z.imag();
    }
    for(int iter=0;iter<64;++iter){
        double maxOff=0.;
        for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
            const double b=a[i][j];
            maxOff=std::max(maxOff,std::abs(b));
            if(std::abs(b)<1e-15)continue;
            double tau=(a[j][j]-a[i][i])/(2*b);
            double t=std::copysign(1./(std::abs(tau)+std::hypot(1.,tau)),tau);
            double c=1./std::sqrt(1.+t*t),u=c*t;
            for(int k=0;k<8;++k)if(k!=i&&k!=j){
                double x=a[k][i],y=a[k][j];
                a[k][i]=a[i][k]=x*c-y*u;
                a[k][j]=a[j][k]=x*u+y*c;
            }
            a[i][i]-=t*b;a[j][j]+=t*b;a[i][j]=a[j][i]=0.;
        }
        if(maxOff<2e-15)break;
    }
    double v=a[0][0];for(int i=1;i<8;++i)v=std::min(v,a[i][i]);
    return v;
}
inline bool physical(const Cell& m){
    if(!(m[0]>0.))return false;
    for(double a:m)if(!std::isfinite(a)||std::abs(a)>m[0]*(1.+2e-10))return false;
    return minimumCoherency(m)>=-2.e-10;
}
}

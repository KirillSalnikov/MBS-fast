#pragma once
#include "../math/PrismAzimuth.h"
#include "../../third_party/fem_pairs/pair_packet.hpp"
#include <vector>

// The same 8 nonzero cells, pilot packets, geometric projections and
// orientation weights are used by both implementations. The GPU reduces
// only the sampled term. The host supplies the exact integral exactly once.
namespace PrismPairControl {
struct Sample {
    eik::Light light;
    PrismAzimuth::Frame f;
    double ca,sa,weight;
};

struct Detector {
    eik::RingTable table;
    double ct,st;
};

struct Sum {
    double x[8];
    EHD void add(const eik::Jones& a,double factor){
        const auto m=eik::Mueller::from(a);
        x[0]+=factor*m.m[0];x[1]+=factor*m.m[1];
        x[2]+=factor*m.m[4];x[3]+=factor*m.m[5];
        x[4]+=factor*m.m[10];x[5]+=factor*m.m[11];
        x[6]+=factor*m.m[14];x[7]+=factor*m.m[15];
    }
    EHD void observe(const Sample& node,const Detector& det,double phase,double cp,double sp){
        const auto v=node.f.draw(det.ct,det.st,phase,cp,sp);
        const double c=-(v.c*node.ca+v.s*node.sa),s=v.s*node.ca-v.c*node.sa;
        const auto& l=node.light;
        const eik::Vec ray=l.d*det.ct+(l.axes.p*c+l.axes.s*s)*det.st;
        eik::Jones a;double jac;
        if(det.table.sample(l.d,ray,a,jac))add(a,node.weight*v.densityInv*jac);
        if(det.table.turns&&det.table.turnSample(l.d,ray,a,jac))add(a,node.weight*v.densityInv*jac);
    }
};
#ifdef USE_CUDA
bool GpuMoments(const std::vector<Sample>&,const std::vector<int>&,
                const std::vector<Detector>&,const std::vector<eik::Packet>&,
                const std::vector<double>&,const std::vector<double>&,
                std::vector<Sum>&);
#endif
}

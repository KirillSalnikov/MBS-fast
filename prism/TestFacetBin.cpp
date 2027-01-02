#include "multilevel.hpp"
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <type_traits>
#include <vector>

// The optional FEM overlay changes only storage. Generate every occupancy,
// including two-page charts and insertion past the ranking limit.
using namespace eik;
namespace {
void require(bool ok, const char* text) {
    if (!ok) throw std::runtime_error(text);
}
Echo makeEcho(int i) {
    const double r = (i * 13 + 7) % 23 + .125;
    return {.1*i, -.0625*(i+4), .5*r, {{r, -1.}, {-.125*r, .375},
            {4., .2*r}, {-2.*r, r}}, i-.375, -i+.25};
}
void identical(Jones a, Jones b) {
    static_assert(sizeof(Jones) == 8 * sizeof(double));
    require(!std::memcmp(&a, &b, sizeof(a)), "different complex field");
}
void testPower() {
    using F=FacetPower;
    std::vector<float> grid(F::length),other(F::length);
    auto mass=F::build({{-1.,-1.},{1.,-1.},{1.,1.},{-1.,1.}},grid.data());
    const double s=pairs::PairMean::overlap(1.,1.);
    require(std::abs(mass-s*s)<1.e-6,"square integral");
    const auto joined=F::build({{0,0},{2,0},{2,2},{0,0},{0,0},
                                 {0,0},{2,2},{0,2},{0,0},{0,0}},other.data());
    require(std::abs(joined-mass)<1.e-9,"triangle seam changed mean");
    for(size_t i=0;i<grid.size();++i)
        require(std::abs(grid[i]-other[i])<1.e-7,"triangle seam changed transform");
    for(int j=0;j<=F::intervals;j+=2)for(int i=0;i<=F::intervals;++i){
        const double x=F::step*i-F::extent,y=F::step*j-F::extent;
        const double z=specSinc(x)*specSinc(y);
        require(std::abs(F::interpolate(grid.data(),x,y)-z*z)<3.e-8,"square transform");
    }
    // Test a genuinely nonseparable transform and an exact integral of
    // the interpolant that does not read the analytical quadrature weights.
    mass=F::build({{0.,0.},{2.,0.},{0.,2.}},grid.data());
    double reversed=F::build({{5.,8.},{7.,6.},{5.,6.}},other.data());
    require(std::abs(mass-reversed)<1.e-9 && mass>0.,"phase or orientation dependence");
    require(std::abs(F::interpolate(grid.data(),pi,pi)-1./(pi*pi))<1.e-7,
            "triangle transform along its hypotenuse normal");
    FacetBin cell{};cell.n=1;cell.first=makeEcho(3);cell.power=grid.data();
    SlabChart t{{0.,0.,1.},{1.,0.,0.},{0.,1.,0.},90.,180.,.95,.5,0,1};
    double sum=0.;
    for(int j=0;j<F::intervals;++j)for(int i=0;i<F::intervals;++i){
        double u=(F::step*(i+.5)-F::extent)/t.sx,v=(F::step*(j+.5)-F::extent)/t.sy;
        const Vec q{u,v,std::sqrt(1.-u*u-v*v)};
        Jones a{},b{};
        double w,z;
        require(t.sample(q,{},&cell,a,w,b,z) && z==0.,"missed nonseparable cell");
        identical(a,cell.first.A);
        sum+=w/q.z;
    }
    require(std::abs(sum*F::step*F::step/t.mass-mass)<1.e-10,"inconsistent Haar mean");
    require(!F::build({{0.,0.},{0.,1.},{0.,2.}},other.data()),"degenerate chart");
}
void testConstantRoll() {
    const Vec a{}, b{1,0,0}, c{0,1.3,0}, d{.2,.3,.9};
    auto mesh=Mesh::iceFaces({{a,c,b},{a,b,d},{b,c,d},{c,a,d}});
    require(mesh.convex && mesh.panels.size()==4, "expected tetrahedron");
    Shape body{1.3194,1.,0.};
    body.attach(mesh.panels.data(),4,mesh.req,mesh.rims.data());
    const auto& f=body.facet(0);
    pairs::SlabPilot g{};
    g.faces={0};
    g.n=f.n;g.u=unit(f.u);g.v=unit(cross(g.n,g.u));
    g.width=g.height=1.;
    require(g.constantRoll(mesh,body,2),"missed roll-independent face");
    Device host(true);
    pairs::FacetSpectra spectra(host);
    spectra.build({g},mesh,body,2,sizeof(float)*FacetPower::length);
    require(spectra.table.size==FacetPower::length,"missing face table");
    Visibility eyes{mesh, {}, {}};
    const double step=2.*pi/128.;
    for (double h : {.13,.55,.99}) {
        Packet reference{};
        for(int j=0;j<128;++j) {
            Packet row{};
            g.gather(row,mesh,body,850.,h,std::sqrt(1.-h*h),(j+.5)*step,2,0.,0.,eyes);
            require(row.n==1 && row.entries[0].omega==0.,"nonconstant external reflection");
            FacetBin bin;
            Mueller mean{};
            require(spectra.apply(0,bin,row,mean) && bin.power!=nullptr && mean.m[0]>0.,
                    "single return did not use polygon power");
            auto duplicate=row;duplicate.keep(row.entries[0]);
            require(!spectra.apply(0,bin,duplicate,mean),"interference lost from pair model");
            auto& profile=spectra.slots[0];
            profile.pieces=2;
            const double single=mean.m[0];
            require(!spectra.apply(0,bin,row,mean) && spectra.apply(0,bin,duplicate,mean)
                    && std::abs(mean.m[0]-4.*single)<1.e-12,"incoherent subaperture sum");
            duplicate.entries[1].A=duplicate.entries[1].A*Z{-1.,0.};
            require(spectra.apply(0,bin,duplicate,mean) && mean.m[0]<1.e-20,
                    "lost destructive interference");
            profile.pieces=1;
            if(!j) reference=row;
            identical(reference.field(-2.,1.7,-.5),row.field(-2.,1.7,j*.12));
            const auto v=pairs::PairMean::cell(row,step), z=pairs::PairMean::cell(reference,step);
            for(int i=0;i<16;++i)require(v.m[i]==z.m[i],"roll-dependent mean");
        }
    }
    g.turn=1;require(!g.constantRoll(mesh,body,1),"collapsed a turning chart");g.turn=0;
    g.tilt=1;require(!g.constantRoll(mesh,body,1),"collapsed a tilted chart");g.tilt=-1;
    mesh.convex=false;require(!g.constantRoll(mesh,body,1),"ignored visibility");mesh.convex=true;
    mesh.panels[1].n=-g.n;
    require(g.constantRoll(mesh,body,1)&&!g.constantRoll(mesh,body,2),
            "ignored a parallel face with an internal return");
}
}
int main() {
    testPower();
    testConstantRoll();
    static_assert(std::is_trivially_copyable<FacetBin>::value);
    static_assert(sizeof(FacetBin) < sizeof(Packet) / 4);
    std::vector<Echo> flat;
    std::vector<FacetBin> bins;
    std::vector<Packet> old;
    for (int n=0; n<=25; ++n) {
        MeshPacket input{};
        for (int j=0; j<n; ++j) input.keep(makeEcho(j));
        for (int page=0; page<2; ++page) {
            Packet prior{};
            for (int i=0; i<input.n; ++i)
                if (i/Packet::limit == page) prior.keep(input.entries[i]);
            old.push_back(prior);
            FacetBin cell;
            cell.assign(prior, flat);
            bins.push_back(cell);
        }
    }
    size_t cursor=0;
    for (size_t j=0;j<bins.size();++j) {
        auto& b=bins[j];
        require(b.n==old[j].n,"wrong echo count");
        if (b.n>1) {
            b.tail=flat.data()+cursor;
            cursor+=size_t(b.n-1);
        } else require(!b.tail, "unexpected empty tail");
    }
    require(cursor==flat.size(),"wrong contiguous tail length");
    for (int step=-8;step<=8;++step) {
        double x=.325*step,y=-.0625*step,t=.147*step;
        for (size_t j=0;j<bins.size();j+=2) {
            SlabChart chart{};
            chart.offset=int(j);
            chart.pages=1;
            Jones left=old[j].field(x,y,t);
            identical(left,chart.fieldAt(bins.data(),0,x,y,t));
            chart.pages=2;
            identical(left+old[j+1].field(x,y,t),chart.fieldAt(bins.data(),0,x,y,t));
        }
    }
    std::cout << "compact charts agree bitwise with both dense pages\n";
}

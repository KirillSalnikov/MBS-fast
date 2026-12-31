#include "PatchTransfer.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace mbsprism;
namespace {
void require(bool ok,const char* text){if(!ok)throw std::runtime_error(text);}
void compare(const Row& a,const Row& b){
    require(a.counts==b.counts,"changed sample counts");
    for(int k=0;k<8;++k)for(int j=0;j<16;++j){
        require(std::isfinite(a.final[k][j]) && std::isfinite(a.deeper[k][j]),"nonfinite sum");
        require(a.final[k][j]==b.final[k][j] && a.deeper[k][j]==b.deeper[k][j],
                "recovered sums differ from wide geometry");
    }
}
void check(bool pilot){
    // Restrict only this test's compact build to 11 vertices. The first
    // six orders fit, while later real droxtal apertures need more space.
    Model m{0.,63.1,.4,1.3194,0.,1e-7,.004,6,6,6,12,4,0,82091,2048,false,true,false,4};
    std::vector<double> angles{179.6,180.};
    auto adaptive=make(m,angles);
    auto reference=makeWide(m,angles,{});
    require(adaptive->timing().patchLimit==11,"expected constrained test geometry");
    PatchTransfer invalid;
    invalid.order=7;
    invalid.identity="different quadrature";
    bool rejected=false;
    try { makeWide(m,angles,invalid); } catch(const std::runtime_error&) { rejected=true; }
    require(rejected,"accepted incompatible geometry");
    auto step=[&](Transport& t,int count){
        if(pilot)t.fillPilot({128,count},true);
        else t.fill({Counts{128,128,128,128},Counts{count,count,count,count}});
    };
    for(int count:{128,256}){
        step(*adaptive,count);
        step(*reference,count);
        auto t=adaptive->timing();
        require(t.widenedAt>=6 && t.patchLimit==48,"missing transition after completed prefixes");
        // Only the interrupted extension can be retraced.
        require(t.traced>=reference->timing().traced && t.traced<reference->timing().traced+8*128,
                "replayed one or more complete prefixes");
        for(int i=0;i<2;++i){
            if(pilot)compare(adaptive->readPilot(i,true),reference->readPilot(i,true));
            else compare(adaptive->read(i),reference->read(i));
        }
        step(*adaptive,count);
        require(t.traced==adaptive->timing().traced,"repeated an accepted target");
    }
}
}
int main(){
    check(true);
    check(false);
    std::cout<<"Recovered pilot and production prefixes match direct wide geometry.\n";
}

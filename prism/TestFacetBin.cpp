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
}
int main() {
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

#include "FullAutoAngleReuse.h"

#include <cassert>
#include <iostream>
#include <limits>

int main()
{
    using namespace FullAutoAngleReuse;
    Rates rates;
    rates.observe(1,7,1.,1.);
    rates.observe(1,181,1.,0.);
    rates.observe(2,181,std::numeric_limits<double>::quiet_NaN(),1.);
    assert(rates.widths.empty());
    for(unsigned seed : {11u,23u,37u}) rates.observe(seed,160,1.,1.);
    assert(!rates.width());
    rates.observe(11,160,1.,4.);
    assert(!rates.width()); // Repeated native packets are not independent.
    rates.observe(43,160,2.,1.);
    assert(rates.width()==96);
    rates.observe(23,160,1.,2.);
    assert(rates.width()==60);

    Plan plan;
    plan.width=5;
    const std::vector<double> theta={0,10,20,30,40,50,60,70,80,90};
    plan.demand={1024,512,1024,64,256,256,512,128,4096,0};
    std::vector<std::set<double>> covered(8);
    covered[6].insert(0.);
    std::vector<double> rows={10,50};
    assert(plan.extend(theta,512,512,covered,rows)==3);
    assert((rows==std::vector<double>{10,20,40,50,60}));
    assert(!plan.extend(theta,512,512,covered,rows));
    rows={10,50};
    covered[1].insert(10.);
    assert(!plan.extend(theta,512,512,covered,rows)); // Interrupted packet.
    assert((rows==std::vector<double>{10,50}));
    covered[1].clear();
    assert(!plan.extend(theta,512,512,{},rows));
    assert(!plan.extend(theta,0,512,covered,rows));
    assert(!plan.extend(theta,512,-1,covered,rows));
    assert(!plan.extend({},512,512,covered,rows));
    rows={50,10};
    assert(!plan.extend(theta,512,512,covered,rows));
    rows.clear();
    assert(!plan.extend(theta,512,512,covered,rows));
    rows={20};
    plan.width=2;
    plan.demand.assign(theta.size(),256);
    assert(plan.extend(theta,256,0,covered,rows)==1);
    assert((rows==std::vector<double>{10,20})); // Stable tie break.
    std::cout<<"PASS trace timing, partial seed coverage, budget and width limits\n";
}

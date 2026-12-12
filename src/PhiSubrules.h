#pragma once

#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// --phi-subrules N1,N2,...: besides its own output at --phi-points P, a seeded
// Haar Sobol PO request also writes the azimuth averages of every rule N in the
// list, taken from the same Mueller cells. The worker's azimuths are p*2pi/P
// with no offset, so the grid of N is every (P/N)-th point of the grid of P.
// The angles are bit-identical only when P/N is a power of two: dividing 2pi/N
// by a power of two is exact. Any other ratio is refused here.
// Parse before the request allocates or traces anything.
inline std::vector<int> PhiSubrules(const std::string& value,int phiPoints){
    if(phiPoints<=0)throw std::invalid_argument("--phi-subrules requires a positive --phi-points");
    std::vector<int> rules;
    int rule=0;bool digits=false;
    for(size_t i=0;i<=value.size();++i){
        if(i==value.size()||value[i]==','){
            if(!digits||rule<=0||rule>=phiPoints)
                throw std::invalid_argument("each --phi-subrules count must be positive and below --phi-points");
            if(phiPoints%rule!=0)
                throw std::invalid_argument("each --phi-subrules count must divide --phi-points");
            const int stride=phiPoints/rule;
            if((stride&(stride-1))!=0)
                throw std::invalid_argument("--phi-points divided by each --phi-subrules count must be a power of two");
            if(!rules.empty()&&rule<=rules.back())
                throw std::invalid_argument("--phi-subrules counts must increase strictly");
            rules.push_back(rule);
            rule=0;digits=false;
        }else{
            const int digit=value[i]-'0';
            if(digit<0||digit>9||rule>(std::numeric_limits<int>::max()-digit)/10)
                throw std::invalid_argument("invalid integer in --phi-subrules");
            rule=rule*10+digit;digits=true;
        }
    }
    return rules;
}

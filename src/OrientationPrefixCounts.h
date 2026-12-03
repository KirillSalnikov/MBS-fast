#pragma once

#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

// Prefix matrices record the same equally weighted scramble at fixed counts.
// Parse before starting any worker or allocating its accumulators.
inline std::vector<int> OrientationPrefixCounts(const std::string& value,int orientations){
    std::vector<int> counts;
    int count=0;
    for(size_t i=0;i<=value.size();++i){
        if(i==value.size()||value[i]==','){
            if(count<=0||count>=orientations||(!counts.empty()&&count<=counts.back()))
                throw std::invalid_argument("orientation prefix counts must increase strictly between 0 and N");
            counts.push_back(count);
            count=0;
        }else{
            const int digit=value[i]-'0';
            if(digit<0||digit>9||count>(std::numeric_limits<int>::max()-digit)/10)
                throw std::invalid_argument("invalid integer in --orientation-prefix-output");
            count=count*10+digit;
        }
    }
    return counts;
}

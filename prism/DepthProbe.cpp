#include "Diagnostics.h"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <set>
using namespace mbsprism;
int main(int argc,char**argv){
 if(argc<8)return 2;
 double h=std::stod(argv[1]),d=std::stod(argv[2]),w=std::stod(argv[3]),re=std::stod(argv[4]),lo=std::stod(argv[5]),hi=std::stod(argv[6]);
 if(!(h>0. && d>0. && w>0. && lo>=0. && lo<hi && hi<=180.))return 2;
 int N=std::ceil((hi-lo)*M_PI/180*16*std::hypot(h,d)/w);
 std::set<int> u;
 for(int k=0;k<=48;++k)u.insert(std::lround((double)k*N/48.));
 for(int k=1;k<=64;k*=2)if(k<N){u.insert(k);u.insert(N-k);}
 std::vector<double>x;
 for(int i:u)x.push_back(lo+(hi-lo)*i/N);
 std::cout<<std::setprecision(12);
 for(int j=7;j<argc;j++){
    int n=std::stoi(argv[j]);
    auto t=std::chrono::steady_clock::now();
    Model m{h,d,w,re,0.,0.,.024,6,std::min(12,n),n,n+2,32,128,769699,4194304,true,false};
    auto a=make(m,x);
    int samples=n>=14?1024:512;
    std::vector<Counts> k(x.size(),{samples,samples,samples,samples});
    a->fill(k);
    double change=0,upper=0,worst=0,stat=0;
    for(size_t i=0;i<x.size();++i){
     auto r=a->read(i);auto s=measure(r);
     if(upper<s.paired){upper=s.paired;worst=x[i];}
     stat=std::max(stat,s.worst());change=std::max(change,s.change);
     std::cout<<"row "<<n<<" "<<x[i]<<" "<<s.change<<" "<<s.paired<<" "<<s.mean[0]<<" "<<s.worst()<<"\n";
    }
    std::cout<<"depth "<<n<<" H "<<h<<" max "<<100*change<<"% upper "<<100*upper<<"% at "<<worst<<" sample "<<stat*100<<"% t "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<std::endl;
 }
}

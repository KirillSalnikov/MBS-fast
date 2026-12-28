#include "../src/FullAutoThetaPilotPlan.h"
#include <cassert>
#include <iostream>
int main(){using FullAutoThetaPilotPlan::Count;
 using FullAutoThetaPilotPlan::PreferDirect;
 std::vector<double> grid;
 for(int i=0;i<=180;++i)grid.push_back(i);
 assert(PreferDirect(grid,33,10.82,.532));
 assert(!PreferDirect(grid,33,1.,.532));
 assert(!PreferDirect(grid,91,10.82,.532));
 assert(!PreferDirect(grid,33,10.82,0.));
 std::vector<double> poles;
 for(int i=0;i<100;++i)poles.push_back(i*.05);
 for(int i=5;i<179;++i)poles.push_back(i);
 for(int i=0;i<=20;++i)poles.push_back(179.+i*.05);
 assert(poles.size()==295 && PreferDirect(poles,33,54.,.532));
 assert(Count(512,512,64,false)==512);
 assert(Count(512,513,64,false)==256);
 std::vector<double> large(513);
 for(int i=0;i<=512;++i)large[i]=i*180./512;
 assert(!PreferDirect(large,33,54.,.532));
 for(int i=0;i<180;++i)grid[i]=.01*i;
 assert(!PreferDirect(grid,33,10.82,.532)); // One large gap is insufficient.
 grid.resize(1);
 assert(!PreferDirect(grid,33,10.82,.532));
 assert(Count(256,12839,64,false)==32);
 assert(Count(256,12839,64,true)==256);
 assert(Count(16,12839,64,false)==16);
 assert(Count(256,65,4,false)==256);
 assert(Count(0,12839,64,false)==0);
 assert(Count(256,SIZE_MAX,2147483647,false)==32);
 for(size_t n:{1,65,1025,12839})for(int p:{1,4,64,1024})for(int requested:{0,16,32,64,128,256}){
  const int count=Count(requested,n,p,false);assert(count<=requested&&count>=std::min(requested,32));
  assert(!count||(count&(count-1))==0);assert(Count(requested,n,p,true)==requested);
 }
 std::cout<<"PASS implicit theta pilot work bound, explicit priority, small grids, overflow\n";
}

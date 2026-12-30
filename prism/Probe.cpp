#include "Transport.h"
#include <iostream>
#include <iomanip>
#include <filesystem>
#include <stdexcept>
#include <cmath>
#include <algorithm>
#include <omp.h>
using namespace mbsprism;
int main(int argc,char**argv){
 try {
   if((argc!=3&&argc!=9&&argc!=10) || (std::string(argv[1])!="cpu"&&std::string(argv[1])!="cuda"))throw std::runtime_error("probe cpu|cuda state.dat [H D wave index depth precision]");
   bool cpu=std::string(argv[1])=="cpu";
   Model m{112.2,73.72,.4,1.3194,0.,1e-7,.024,6,8,8,10,32,128,82091,4194304,!cpu,cpu};
   if(argc>3){
     m.H=std::stod(argv[3]);m.D=std::stod(argv[4]);m.lambda=std::stod(argv[5]);m.re=std::stod(argv[6]);
     m.depth=std::stoi(argv[7]);m.extra=m.depth+2;m.middle=std::min(m.depth,12);m.mixed=std::string(argv[8])=="mixed";
   }
   std::vector<double> theta{0.,1.,15.,25.,90.,150.,160.,170.,179.99,180.};
   if (argc>9) {
     int N=std::ceil(25*M_PI/180*16*std::hypot(m.H,m.D)/m.lambda);
     theta.clear();
     for(int i=0;i<=48;i++)theta.push_back(25.*std::nearbyint(i*N/48.)/N);
   }
   std::vector<Counts> n(theta.size(),{512,512,512,512});
   auto a=make(m,theta);
   a->fill(n);
   a->save(argv[2],.01);
   auto b=make(m,theta);
   b->load(argv[2]);
   std::cout<<std::setprecision(17);
   for(size_t i=0;i<theta.size();++i){
     auto r=a->read(i),s=b->read(i);
     if(r.final!=s.final || r.deeper!=s.deeper||r.counts!=s.counts)throw std::runtime_error("state changed");
     for(int k=0;k<8;++k){
       std::cout<<theta[i]<<' '<<k;
       for(double v:r.final[k])std::cout<<' '<<v;
       for(double v:r.deeper[k])std::cout<<' '<<v;
       std::cout<<'\n';
     }
   }
   n[0]={1024,512,512,512};b->fill(n);
   if(b->read(0).counts!=n[0])throw std::runtime_error("prefix growth");
   std::cerr<<"checkpoint and prefix growth OK, traced "<<b->timing().traced
            <<", peak "<<b->timing().peak/1048576.<<" MiB\n";
   return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}

// Independent transport probe for a fixed set of detector rows. Output is
// raw, paired eight-shift means. It is never a replacement for a solved job.
#include "Diagnostics.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
using namespace mbsprism;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
int parseInt(const char* x){
    std::istringstream s(x); int n=0;
    require(bool(s>>n)&&s.eof(),"invalid integer");
    return n;
}
double parseReal(const char* x){
    std::istringstream s(x); double v=0;
    require(bool(s>>v)&&s.eof()&&std::isfinite(v),"invalid real");
    return v;
}
}
int main(int argc,char** argv){
 try{
    require(argc>=13,"usage: far-depth cpu|cuda H D lambda real imag seed samples phi cutoff depth1 depth2 [...] < theta.txt");
    const bool cpu=std::string(argv[1])=="cpu";
    require(cpu||std::string(argv[1])=="cuda","invalid backend");
    const double h=parseReal(argv[2]),d=parseReal(argv[3]),w=parseReal(argv[4]),re=parseReal(argv[5]),im=parseReal(argv[6]);
    const int seed=parseInt(argv[7]),samples=parseInt(argv[8]),phi=parseInt(argv[9]);
    const double tau=parseReal(argv[10]);
    require(h>0&&d>0&&.05<=d/h&&d/h<=4&&w>0&&re>1&&re<=4&&im>=0&&im<=.0005,"invalid column");
    require(tau>=0&&tau<=1.e-7&&seed>=0&&seed<=2000000000&&samples>=128&&samples<=1048576&&
            !(samples&(samples-1))&&phi>=4&&phi<=256&&!(phi&(phi-1)),"invalid sampling");
    std::vector<int> depth;
    for(int k=11;k<argc;++k){
        int n=parseInt(argv[k]);
        require(n>=6&&n<=256&&(depth.empty()||n>depth.back()),"invalid depths");
        depth.push_back(n);
    }
    std::vector<double> theta; double angle;
    while(std::cin>>angle){
        require(angle>=0&&angle<=180&&theta.size()<2048&&
                (theta.empty()||angle>theta.back()),"invalid detector grid");
        theta.push_back(angle);
    }
    require(!theta.empty()&&std::cin.eof(),"expected a file with increasing detector angles");
    std::cout<<std::setprecision(17)<<"n,theta,shift";
    for(int j=1;j<=4;j++)for(int k=1;k<=4;k++)std::cout<<",M"<<j<<k;
    std::cout<<"\n";
    for(int n:depth){
        const auto start=std::chrono::steady_clock::now();
        Model opt{h,d,w,re,im,tau,.01,6,std::min(n,12),n,n+2,phi,0,seed,4194304,!cpu,cpu};
        auto solver=make(opt,theta);
        solver->fillPilot(samples,false);
        for(size_t i=0;i<theta.size();++i){
            const auto v=solver->readPilot(int(i),false);
            require(meanOf(v.final)[0]>0,"invalid mean");
            for(int j=0;j<8;++j){
                std::cout<<n<<","<<theta[i]<<","<<j;
                for(double x:v.final[j])std::cout<<","<<x;
                std::cout<<"\n";
            }
        }
        std::cout.flush();require(std::cout.good(),"unable to save shift means");
        auto stats=solver->timing();
        std::cerr<<n<<" "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()
                <<" "<<stats.peak<<" "<<stats.traced<<" "<<stats.transport<<" "<<stats.preparation<<" "<<stats.diffraction<<"\n";
    }
    return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
}

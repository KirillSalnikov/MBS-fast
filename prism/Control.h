#pragma once
#include "Diagnostics.h"
#include <chrono>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <unistd.h>
#include <fcntl.h>
#include <sys/file.h>
#include <omp.h>
#ifndef MBS_REV
#define MBS_REV "local"
#endif
namespace mbsprism {
namespace fs=std::filesystem;
constexpr char femRevision[]="ffbc03e4f4fdc89fae5bc7d5e0764cee18d113b1";
constexpr char tileRelease[]="26c844a49777df5b6f0e0dcb50fa2043a9cc1a7a";
constexpr char solver[]="MBS-fast / FEM projected pairs";
constexpr char scheme[]="fem-prism-direct-3";
constexpr double pi=3.1415926535897932384626433832795;
inline void check(bool valid,const std::string& msg){if(!valid)throw std::runtime_error(msg);}
inline std::string str(double value){
    check(std::isfinite(value),"nonfinite input or output");
    std::ostringstream s;s<<std::setprecision(17)<<value;return s.str();
}
inline std::string yes(bool b){return b?"true":"false";}
inline std::string quote(const std::string& s){
    std::string x="\"";
    for(unsigned char c:s){
        check(c>=32,"control character");
        if(c=='"'||c=='\\')x+='\\';
        x+=c;
    }
    return x+'"';
}
inline uint64_t hashData(const char* x,size_t n){
    uint64_t h=14695981039346656037ull;
    for(size_t j=0;j<n;++j){h^=static_cast<uint8_t>(x[j]);h*=1099511628211ull;}
    return h;
}
inline std::string digest(const std::string& s){
    std::ostringstream r;r<<std::hex<<std::setw(16)<<std::setfill('0')<<hashData(s.data(),s.size());return r.str();
}
inline std::string numbers(const Counts& a){
    return "["+std::to_string(a[0])+","+std::to_string(a[1])+","+std::to_string(a[2])+","+std::to_string(a[3])+"]";
}
inline bool dyadic(int n){return n>0&&(n&(n-1))==0;}
inline double unixTime(){return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();}
inline double monotonic(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
struct Options {
    double H=0.,D=0.,lambda=0.,re=0.,im=0.,epsilon=0.,a=0.,b=180.,tau=0.;
    int start=6,maxDepth=28,phi=32,seed=82091,cap=4194304,bins=128,rounds=512,threads=0;
    int tile=1024,checkpointSeconds=300,memory=1024,grid=0;
    bool joinDepth=false,shortPilot=false,independentDepth=false;
    bool mixed=true,cpu=false,checkpoint=false,finalChecks=true,explicitStart=false;
    fs::path out,importTiles;
    std::string priorIdentity;
    std::vector<double> explicitAngles;
    std::string readGrid(const std::string& path){
        check(fs::is_regular_file(path)&&fs::file_size(path)<=64u*1024u*1024u,
              "expected a regular theta file up to 64 MiB");
        std::ifstream in(path);
        check(bool(in),"cannot open the theta grid");
        std::string line,canonical;
        while(std::getline(in,line)){
            const auto comment=line.find('#');
            if(comment!=std::string::npos)line.resize(comment);
            std::istringstream row(line);
            row>>std::ws;
            if(row.eof())continue;
            double v=0.;
            check(bool(row>>v)&&std::isfinite(v)&&v>=0.&&v<=180.,
                  "expected one angle in degrees per line in [0,180]");
            row>>std::ws;
            check(row.eof(),"unexpected column in theta grid");
            check(explicitAngles.size()<1000000 &&
                  (explicitAngles.empty()||explicitAngles.back()<v),"expected strictly increasing theta grid up to 1000000 rows");
            explicitAngles.push_back(v);
            canonical+=str(v)+"\n";
        }
        check(in.eof()&&!explicitAngles.empty(),"empty or unreadable theta grid");
        return digest(canonical);
    }
    std::string identity,invocation;
    // A short n:n+2 test can miss a family returning after several facet
    // encounters. In an optically thin rear cone, test against the requested
    // ceiling. This bounds the comparison depth, not the physical series.
    double transverseOpticalDepth()const{return (4.*pi)*im*D/lambda;}
    bool useCeiling()const{
        return !explicitStart && b>=175. && maxDepth>20 && transverseOpticalDepth()<.1;
    }
    int depthFloor()const{
        const int base=std::min(maxDepth,b>=145.?18:6);
        return useCeiling()?std::max(base,maxDepth-2):base;
    }
    double depthBudget()const{return .25*epsilon;}
    double reserve()const{return .2744140625*epsilon;}
    // Do not consume the whole interpolation allowance merely because
    // every output row is direct. Keep extra room for independent shifts
    // on a dense rear cone. This is not a familywise confidence guarantee.
    double statBudget()const{return (b>=145.?.40:.53)*epsilon;}
    double angle(int j)const{
        if(!explicitAngles.empty())return explicitAngles[j];
        return j==0?a:j==grid-1?b:a+(b-a)*j/(grid-1);
    }
    Model model(int n,bool pilot=false)const{
        // Screened depth captures strong returning paths before the expensive
        // unscreened difference. Equal-prefix subtraction keeps the fine target.
        const int middle=n>=24?24:std::min(n,12);
        return {H,D,lambda,re,im,tau,statBudget(),std::min(n,6),middle,n,n+2,
                phi,bins,seed+(pilot?131071:0),cap,mixed,cpu,joinDepth};
    }
    Options(int argc,char**argv){
        bool customTile=false;
        bool enabled=false,coherent=false,solid=false,symmetry=false,wave=false,material=false;
        std::set<std::string> seen;
        std::string sig=std::string(scheme)+" "+femRevision+" "+MBS_REV;
        const auto prefixBytes=sig.size();
        invocation="[";
        for(int i=1;i<argc;++i){
            const int pos=i;
            const std::string k=argv[i];
            check(seen.insert(k).second,"duplicate option "+k);
            auto text=[&](){check(++i<argc,"missing argument to "+k);return std::string(argv[i]);};
            auto real=[&](){auto x=text();size_t l=0;double v=std::stod(x,&l);
                check(l==x.size()&&std::isfinite(v),"invalid number for "+k);return v;};
            auto integer=[&](int lo,int hi){double x=real();check(x>=lo&&x<=hi&&int(x)==x,"invalid integer for "+k);return int(x);};
            auto require=[&](const std::string& value){check(text()==value,"expected "+k+" "+value);};
            if(k=="--prism-fem")enabled=true;
            else if(k=="--method"){require("po");coherent=true;}
            else if(k=="--backend"){auto v=text();check(v=="cpu"||v=="cuda","invalid backend");cpu=v=="cpu";}
            else if(k=="--particle"){require("1");H=real();D=real();solid=true;}
            else if(k=="--symmetry"){require("2");require("6");symmetry=true;}
            else if(k=="--wavelength-um"){lambda=real();wave=true;}
            else if(k=="--ri"){re=real();im=real();material=true;}
            else if(k=="--fullauto")epsilon=real();
            else if(k=="--fullauto-theta-range"){a=real();b=real();}
            else if(k=="--theta-grid-file")sig+=" theta-values="+readGrid(text());
            else if(k=="--fullauto-depth-percent")integer(25,25);
            else if(k=="--fullauto-depth-start"){start=integer(6,28);explicitStart=true;}
            else if(k=="--fullauto-depth-max")maxDepth=integer(6,28);
            else if(k=="--fullauto-depth-search")require("on");
            else if(k=="--fullauto-cutoffs")require("staged");
            else if(k=="--fullauto-symmetry-checks")require("off");
            else if(k=="--fullauto-rotation-symmetry")require("off");
            else if(k=="--fullauto-mirror")require("auto");
            else if(k=="--fullauto-resources")require("off");
            else if(k=="--fullauto-workers")require("persistent");
            else if(k=="--fullauto-trace-backend")require("cuda");
            else if(k=="--fullauto-final-checks"){
                auto v=text();check(v=="on"||v=="off","expected on or off");finalChecks=v=="on";
            }
            else if(k=="--fullauto-final-audit")require("off");
            else if(k=="--fullauto-max-rounds")rounds=integer(1,65536);
            else if(k=="--fullauto-memory-mib")memory=integer(512,1048576);
            else if(k=="--fullauto-checkpoint-seconds")checkpointSeconds=integer(0,86400);
            else if(k=="--fullauto-gpus")require("0");
            else if(k=="--fullauto-dispatch-threads"||k=="--threads"){
                auto v=integer(1,1024);check(!threads||v==threads,"inconsistent thread limits");threads=v;
            }
            else if(k=="--phi-points")phi=integer(4,256);
            else if(k=="--pair-control")bins=integer(8,128);
            else if(k=="--prism-seed")seed=integer(0,2000000000);
            else if(k=="--max-orientations")cap=integer(1024,16777216);
            else if(k=="--trace-cutoff-jones")tau=real();
            else if(k=="--prism-precision"){auto v=text();check(v=="double"||v=="mixed","precision");mixed=v=="mixed";}
            else if(k=="--prism-tile"){tile=integer(1,2048);customTile=true;}
            else if(k=="--prism-independent-depth")independentDepth=true;
            else if(k=="--prism-join-depth")joinDepth=true;
            else if(k=="--prism-short-pilot")shortPilot=true;
            else if(k=="--prism-import-tiles"){importTiles=text();check(!importTiles.empty(),"empty checkpoint source");}
            else if(k=="--checkpoint")checkpoint=true;
            else if(k=="--close"){}
            else if(k=="--output")out=text();
            else throw std::invalid_argument("unsupported prism option "+k);
            for(int j=pos;j<=i;++j){
                if(j>1)invocation+=",";
                invocation+=quote(argv[j]);
                if(k!="--prism-import-tiles" && k!="--output" && k!="--close" && k!="--fullauto-checkpoint-seconds" && k!="--threads" &&
                   k!="--fullauto-dispatch-threads" && k!="--fullauto-max-rounds")sig+=" "+quote(argv[j]);
            }
        }
        invocation+="]";
        check(enabled&&coherent&&solid&&symmetry&&material&&wave,"expected --prism-fem --method po --particle 1 H D --symmetry 2 6 --ri n k --wavelength-um L");
        check(H>0.&&D>0.&&D/H>=.05&&D/H<=4.&&lambda>0.&&re>1.&&re<=4.&&im>=0.&&im<=.0005,"unsupported geometry or material");
        check(start<=maxDepth&&start%2==0&&maxDepth%2==0,"even depth interval required");
        check(tau>=0.&&tau<=1e-7&&epsilon>0.&&epsilon<=.2&&a>=0.&&a<=b&&b<=180.,"invalid cutoff, range or target");
        check(dyadic(phi)&&dyadic(cap)&&!out.empty()&&out.filename()!=".."&&out.filename()!=".","invalid phi, sample limit or output path");
        if(!explicitAngles.empty()){
            if(seen.count("--fullauto-theta-range"))
                check(a==explicitAngles.front()&&b==explicitAngles.back(),"theta range does not match the grid");
            a=explicitAngles.front();b=explicitAngles.back();
        }
        if(cpu)mixed=false;
        check(!independentDepth || !(joinDepth||shortPilot),"conflicting depth transport options");
        // Apply the shared prefix only on the tested CUDA path. The projected
        // high order and its audit use identical incident quadrature. Explicit
        // feature flags can also be benchmarked one at a time.
        if(!cpu && mixed && !independentDepth && !joinDepth && !shortPilot && b>=145. &&
           (phi==16 || phi==32) && transverseOpticalDepth()<.1 && maxDepth>=18)
            joinDepth=shortPilot=true;
        // The diffraction kernel subtiles detectors independently. Sharing
        // a wider set of angles reuses the costly incidence traces in depth.
        if(!cpu && !customTile && memory>=1024 && useCeiling())tile=2048;
        if(!threads)threads=std::min(16,omp_get_max_threads());
        omp_set_num_threads(threads);
        double n=std::ceil((b-a)*pi/180.*16.*std::hypot(H,D)/lambda);
        if(explicitAngles.empty()){
            check(n<=999999,"angular grid too large");
            grid=(a==b)?1:1+std::max(32,int(n));
        }else grid=static_cast<int>(explicitAngles.size());
        check(importTiles.empty() || checkpoint,"--prism-import-tiles requires --checkpoint");
        priorIdentity=digest(std::string(scheme)+" "+femRevision+" "+tileRelease+sig.substr(prefixBytes));
        identity=digest(sig);
    }
};
}

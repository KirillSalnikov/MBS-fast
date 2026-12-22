#ifndef MBS_FULLAUTO_RELOCATION_H
#define MBS_FULLAUTO_RELOCATION_H
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <set>

// A relocation is opt-in and specific to one output, controller pair and
// configuration. The receipt is for accidental mismatch detection, not an
// authentication mechanism. Only use receipts from a trusted installation.
namespace FullAutoRelocation {
inline void Check(bool ok,const char* s){if(!ok)throw std::runtime_error(std::string("fullauto relocation: ")+s);}
struct Ticket {
    std::string sourceHost,sourceRoot,sourceMask,sourceVersion,signature;
    int threads=0,meanThreads=0;
    bool verifyOnly=false;
    bool Active()const{return !sourceRoot.empty();}
};

inline std::string Profile(const std::string& version){
    // Compiler patch levels and target hardware are allowed to differ only
    // under the separate measured-replay contract. Keep *every* math switch.
    const std::string cuda="\nbackend-build: CUDA sm_",gcc="\ncompiler: GCC ";
    auto p=version.find('\n');
    Check(!version.compare(0,9,"MBS-fast ")&&p!=std::string::npos&&!version.compare(p,cuda.size(),cuda),"expected CUDA build");
    auto s=version.substr(p);
    auto a=cuda.size(),b=s.find(' ',a);
    Check(b!=std::string::npos&&b>a&&b-a<=3&&s.find_first_not_of("0123456789",a)==b,"invalid CUDA target");
    s.erase(a,b-a);
    a=s.find(gcc);Check(a!=std::string::npos,"expected GCC profile");a+=gcc.size();b=s.find('\n',a);
    Check(b!=std::string::npos&&b>a&&s.find_first_not_of("0123456789.",a)==b,"invalid compiler version");
    s.erase(a,b-a);
    Check(s.find(" precise-math\n")!=std::string::npos&&s.find("\nopenmp: ")!=std::string::npos&&s.find("\nmpi: ")!=std::string::npos,"incomplete math profile");
    return s;
}
inline void ValidateReplay(const std::string& text){
    // Each block identifies the exact native job. All sampled angles must
    // agree in the raw and normalized representations, including signed Mij.
    std::istringstream input(text);
    std::set<std::string> jobs;
    std::string id;
    const double limit=2e-4; // 0.02% of M11, or absolute for Mij/M11
    while(input>>id){
        int count=0;double integral=0;
        Check(jobs.insert(id).second&&bool(input>>count>>integral)&&count>0&&count<=100000
              &&std::isfinite(integral)&&integral>=0&&integral<=limit,"invalid job or integral mismatch");
        for(int i=0;i<count;++i){
            double x[2][18];
            for(auto& row:x)for(double& n:row)Check(bool(input>>n)&&std::isfinite(n),"malformed replay");
            const auto& a=x[0];const auto& b=x[1];
            Check(a[2]>0&&b[2]>0&&a[0]>=0&&a[0]<=180&&std::abs(a[0]-b[0])<1e-10
                  &&std::abs(a[1]-b[1])<1e-10,"grid, weight or intensity mismatch");
            for(int j=2;j<18;++j)
                Check(std::abs(a[j]-b[j])/a[2]<=limit&&std::abs(a[j]/a[2]-b[j]/b[2])<=limit,"matrix mismatch");
        }
    }
    Check(input.eof()&&jobs.size()>=3,"expected at least three distinct replay jobs");
}
template<typename Hash,typename Reader>
Ticket Verify(const std::string& text,const std::string& root,const std::string& host,
              const std::string& origin,const std::string& current,const std::string& version,Hash hash,Reader read){
    const auto split=text.find('\n');
    Check(split!=std::string::npos&&hash(text.substr(split+1))==text.substr(0,split),"receipt changed");
    std::istringstream data(text.substr(split+1));
    Ticket t;std::string magic,oldHash,newHash,command,oldVersion,replay,destination,targetHost,extra;
    Check(bool(data>>magic>>oldHash>>newHash>>t.signature>>command>>oldVersion>>replay>>
               t.sourceHost>>targetHost>>t.sourceRoot>>destination>>t.sourceMask>>t.threads>>t.meanThreads)
          &&!(data>>extra)&&magic=="MBS_FULLAUTO_RELOCATION_V1","unsupported receipt");
    Check(oldHash==origin&&newHash==current&&targetHost==host&&destination==root,"wrong executable, host or destination");
    Check(t.threads>0&&t.threads<=4096&&t.meanThreads>0&&t.meanThreads<=4096
          &&t.sourceMask.size()<=3&&t.sourceMask.find_first_not_of("0123456789")==std::string::npos,"invalid original execution layout");
    Check(t.sourceRoot.size()>1&&t.sourceRoot[0]=='/'&&t.sourceRoot!=root,"invalid original root");
    Check(read("configuration.txt")==t.signature+"\n"&&hash(read("controller_command.json"))==command,"wrong configuration or command");
    t.sourceVersion=read("relocation_origin.txt");
    Check(hash(t.sourceVersion)==oldVersion&&Profile(t.sourceVersion)==Profile(version),"precision, phase or build profile mismatch");
    const auto samples=read("relocation_replay.tsv");
    Check(hash(samples)==replay,"replay changed");
    ValidateReplay(samples);
    return t;
}
}
#endif

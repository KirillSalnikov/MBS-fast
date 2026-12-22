#pragma once
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// FullAuto requests --profile-phases internally for the phase table. A trace
// can also print a large CPU diagnostic for every orientation packet. Only
// these complete timer rows are summarized in a *new* successful worker log.
// Neither a result row nor a previous checkpoint is rewritten here.
namespace FullAutoWorkerLog {
inline bool Verbose(){
    for(const char* key:{"MBSDEV_LOG_ALL","MBS_ORIENTATION_TIMING"}){
        const char* value=std::getenv(key);
        if(value&&*value&&std::string(value)!="0")return true;
    }
    return false;
}
inline bool Field(const std::string& line,const char* key,double& result){
    const auto at=line.find(key);
    if(at==std::string::npos)return false;
    const auto start=line.c_str()+at+std::char_traits<char>::length(key);
    char* end=nullptr;
    result=std::strtod(start,&end);
    return end!=start&&(*end==' '||!*end)&&std::isfinite(result);
}
inline std::string Compact(const std::string& log){
    const std::string start="CPU orientation preparation: start=";
    if(log.size()<16384||log.find(start)==std::string::npos)return {};
    size_t slow=0,peak=0;
    std::vector<std::pair<size_t,size_t>> packets;
    double wall=0,maxWall=-1,hwm=-1,barrier=0,cpu=0,assigned=0;
    bool cpuKnown=true;
    for(size_t p=0;p<log.size();){
        const auto nl=log.find('\n',p);
        const size_t end=nl==std::string::npos?log.size():nl+1;
        if(nl!=std::string::npos&&log.compare(p,start.size(),start)==0){
            const auto line=log.substr(p,nl-p);
            const auto policy=line.find(" scratch_policy=");
            double t,w,b,c,n;
            if(policy!=std::string::npos&&
               (line.compare(policy,std::string::npos," scratch_policy=admission_estimate_not_growth_limit")==0||
                line.compare(policy,std::string::npos," scratch_policy=legacy")==0)
               &&Field(line," prepare_wall_s=",t)&&Field(line," hwm_MiB=",w)
               &&Field(line," barrier_sum_wall_s=",b)&&Field(line," thread_cpu_sum_s=",c)
               &&Field(line," count=",n)&&n>0&&t>=0&&b>=0&&w>=0){
                packets.emplace_back(p,end);
                if(t>maxWall){maxWall=t;slow=p;}
                if(w>hwm){hwm=w;peak=p;}
                wall+=t;assigned+=n;barrier+=b;
                if(c<0)cpuKnown=false;else cpu+=c;
            }
        }
        p=end;
    }
    const size_t rows=packets.size();
    if(rows<=8)return {};
    // Copy gaps verbatim, including unknown and truncated lines. Parse each
    // timer once, regardless of the total number of packets in a worker.
    std::string kept;
    size_t cursor=0;
    for(size_t i=1;i+1<rows;++i){
        const auto& span=packets[i];
        if(span.first==slow||span.first==peak)continue;
        kept.append(log,cursor,span.first-cursor);cursor=span.second;
    }
    kept.append(log,cursor,std::string::npos);
    std::ostringstream s;
    s<<std::setprecision(17)<<"FullAuto preparation summary: packets="<<rows
        <<" assigned="<<assigned<<" prepare_sum_wall_s="<<wall<<" prepare_max_wall_s="<<maxWall
        <<" barrier_sum_wall_s="<<barrier<<" thread_cpu_sum_s="<<(cpuKnown?cpu:-1)
        <<" hwm_MiB="<<hwm<<" samples=first,last,slowest,peak_rss\n";
    if(!kept.empty()&&kept.back()!='\n')kept+='\n';
    kept+=s.str();
    return kept.size()<log.size()?kept:std::string();
}
}

#include "../src/FullAutoWorkerLog.h"
#include <cassert>
#include <iostream>
int main(){
    using namespace FullAutoWorkerLog;
    const std::string before="PO preparation threads: 8\nVerified body rotation\n";
    const std::string after="Hard tree-limit hits: 0\nOrientations still incomplete: 0\n";
    const std::string other="Orientation average adaptive memory: measured 42, conservative 56 KiB/orientation\n";
    const std::string prefix="CPU orientation preparation: start=";
    std::string full=before;
    for(int i=0;i<160;++i){
        full+=prefix+std::to_string(i)+" count=1 prepare_wall_s="+(i==81?"2":"1")+
            " barrier_sum_wall_s=0.25 thread_cpu_sum_s=1 hwm_MiB="+(i==99?"73":"12")+
            " scratch_policy=legacy\n";
        if(i==32)full+=other;
    }
    const auto diagnostic=prefix+"999 count=1 incomplete or new diagnostic\n";
    full+=diagnostic+after;
    const auto out=Compact(full);
    assert(out.size()<full.size()/4);
    for(const auto& token:{before,after,other,diagnostic,prefix+"0 ",prefix+"159 ",prefix+"99 ",prefix+"81 "})
        assert(out.find(token)!=std::string::npos);
    assert(out.find("packets=160 assigned=160 prepare_sum_wall_s=161 prepare_max_wall_s=2")!=std::string::npos);
    assert(out.find("barrier_sum_wall_s=40 thread_cpu_sum_s=160 hwm_MiB=73")!=std::string::npos);
    assert(Compact(out).empty()&&Compact(std::string(50000,'x')).empty());
    std::cout<<"PASS bounded automatic CPU diagnostics and intact scientific evidence\n";
}

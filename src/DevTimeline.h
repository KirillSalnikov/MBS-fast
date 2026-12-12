#pragma once
// Development profiling only. MBSDEV_TIMELINE=FILE makes the fullauto controller
// and its workers append "pid monotonic_seconds label" lines at fixed points of a
// worker request, so the wall time outside native processing can be split into
// transport, start-up, output and collection. All processes of one machine share
// CLOCK_MONOTONIC, so the lines of controller and workers can be merged by time.
// The variable has no MBS_ prefix: it is not part of any run signature and it
// changes no decision. Without it every call is one getenv and a branch.
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <unistd.h>

namespace DevTimeline {
inline const char* Path(){static const char* path=std::getenv("MBSDEV_TIMELINE");return path;}
inline void Mark(const char* label){
    const char* path=Path();
    if(!path||!*path)return;
    timespec now{};clock_gettime(CLOCK_MONOTONIC,&now);
    if(FILE* file=std::fopen(path,"a")){
        std::fprintf(file,"%d %.6f %s\n",int(getpid()),double(now.tv_sec)+1e-9*double(now.tv_nsec),label);
        std::fclose(file);
    }
}
}

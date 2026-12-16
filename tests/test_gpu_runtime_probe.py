#!/usr/bin/env python3
"""Check the real device probe with an instrumented runtime, without a GPU."""
from pathlib import Path
import os
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]

RUNTIME = r'''
#pragma once
#include <cassert>
#include <cstddef>
using cudaError_t = int;
enum { cudaSuccess, cudaDeviceScheduleAuto, cudaDeviceScheduleSpin,
       cudaDeviceScheduleYield, cudaDeviceScheduleBlockingSync,
       cudaDevAttrComputeMode, cudaComputeModeDefault };
struct cudaDeviceProp {
    char name[32] = "test";
    int major=8, minor=0;
    size_t totalGlobalMem=4096;
};
static int device=0, freeBytes=2048, memoryQueries=0, locks=0, held=-1;
static bool oom=false, badInit=false;
int cudaGetDeviceCount(int* n) { *n=2; return 0; }
int cudaGetDeviceProperties(cudaDeviceProp*,int) { return 0; }
int cudaGetDevice(int* d) { *d=device; return 0; }
int cudaSetDevice(int d) { device=d; return 0; }
int cudaSetDeviceFlags(unsigned) { return 0; }
int cudaDeviceGetAttribute(int*,int,int) { return 0; }
int cudaDeviceReset() { return 0; }
int cudaFree(void*) { assert(held==device); return badInit; }
int cudaMemGetInfo(size_t* available,size_t* total) {
    ++memoryQueries;
    *available=freeBytes; *total=4096;
    return oom;
}
int cudaRuntimeGetVersion(int*) { return 0; }
int cudaDriverGetVersion(int*) { return 0; }
const char* cudaGetErrorString(int) { return "test error"; }
'''

CHECKS = r'''
#include "cuda/GpuSupport.cpp"
#include <thread>
GpuProcessLock::GpuProcessLock(int dev) {
    assert(held==-1);
    held=dev<0 ? device : dev;
    ++locks;
}
GpuProcessLock::~GpuProcessLock() { held=-1; }
int main() {
    setenv("OMPI_COMM_WORLD_LOCAL_RANK","0",1);
    GpuDeviceInfo gpu;
    long long available=0,total=0;
    std::string err;
    badInit=true;
    assert(!CheckGpuRuntime(gpu,err) && locks==1 && held==-1);
    badInit=false;
    assert(CheckGpuRuntime(gpu,err) && locks==2 && gpu.freeGlobalMem==2048);
    const int initial=memoryQueries;
    for (int i=0;i<32;++i) {
        --freeBytes;
        assert(CheckGpuRuntime(gpu,err) && gpu.freeGlobalMem==freeBytes);
        --freeBytes;
        assert(QueryActiveGpuMemory(available,total,err) && available==freeBytes);
        assert(locks==2 && total==4096);
    }
    assert(memoryQueries==initial+64);
    oom=true;
    assert(!QueryActiveGpuMemory(available,total,err));
    assert(!CheckGpuRuntime(gpu,err) && held==-1 && locks==3);
    oom=false;
    assert(CheckGpuRuntime(gpu,err) && locks==4);
    setenv("OMPI_COMM_WORLD_LOCAL_RANK","1",1);
    assert(CheckGpuRuntime(gpu,err) && gpu.deviceId==1 && locks==5);
    std::thread([&] { assert(CheckGpuRuntime(gpu,err) && locks==6); }).join();
    assert(CheckGpuRuntime(gpu,err) && locks==6);
    assert(QueryVisibleGpuMemoryTransient(1,available,total,err));
    assert(CheckGpuRuntime(gpu,err) && locks==7 && held==-1);
}
'''


def test_gpu_runtime_probe():
    with tempfile.TemporaryDirectory(prefix='mbs-gpu-probe-') as name:
        work = Path(name)
        (work / 'cuda_runtime.h').write_text(RUNTIME)
        (work / 'probe.cpp').write_text(CHECKS)
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++11', '-pthread',
                        '-DUSE_CUDA', '-I', name, '-I', str(ROOT / 'src'),
                        'probe.cpp', '-o', 'probe'], cwd=work, check=True)
        subprocess.run([str(work / 'probe')], cwd=work, check=True)


if __name__ == '__main__':
    test_gpu_runtime_probe()

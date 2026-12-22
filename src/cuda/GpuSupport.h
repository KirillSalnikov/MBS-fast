#pragma once

#include <string>
#include <vector>

struct GpuVisibleDeviceInfo
{
    int deviceId = -1;
    std::string name;
    long long totalGlobalMem = 0;
    int computeMajor = 0;
    int computeMinor = 0;
};

struct GpuDeviceInfo
{
    int deviceId = -1;
    std::string name;
    long long totalGlobalMem = 0;
    long long freeGlobalMem = 0;
    int computeMajor = 0;
    int computeMinor = 0;
    int runtimeVersion = 0;
    int driverVersion = 0;
    int buildArch = 0;
    int visibleDeviceCount = 0;
    std::vector<GpuVisibleDeviceInfo> visibleDevices;
};

bool CheckGpuRuntime(GpuDeviceInfo &info, std::string &error);
bool QueryActiveGpuMemory(long long &freeBytes, long long &totalBytes,
                          std::string &error);
int VisibleGpuDeviceCount();
// The controller can check a replacement board without creating a context
// or allocating workspace on the board named by the original checkpoint.
bool MatchingVisibleGpuPair(const std::string& original,const std::string& destination);
bool QueryVisibleGpuMemory(int device,long long& freeBytes,long long& totalBytes,std::string& error);
bool QueryVisibleGpuMemoryTransient(int device,long long& freeBytes,long long& totalBytes,std::string& error);
bool VisibleGpuAllowsSharedProcesses(int device);
std::string FormatGpuInfo(const GpuDeviceInfo &info);

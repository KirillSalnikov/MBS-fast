#pragma once
#include <algorithm>
#include <climits>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#ifdef __CUDACC__
#include <cuda_runtime.h>
#endif

namespace eik {
#ifdef __CUDACC__
inline void checked(cudaError_t err, const char* op) {
    if (err != cudaSuccess) throw std::runtime_error(std::string(op) + ": " + cudaGetErrorString(err));
}
#define CUDA_OK(x) ::eik::checked((x), #x)
template <class F> __global__ void each(int n, F f) {
    int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i < n) f(i);
}
#endif
struct Device {
    bool cpu;
#if defined(__CUDACC__) && CUDART_VERSION >= 11020
    bool pool = false;
#endif
    size_t reserved = 0, peak = 0, budget = std::numeric_limits<size_t>::max();
    explicit Device(bool host) : cpu(host) {
        if (!cpu) {
#ifdef __CUDACC__
            CUDA_OK(cudaFree(nullptr));
            size_t free, total;
            CUDA_OK(cudaMemGetInfo(&free, &total));
            budget = free * 4 / 5;
#if CUDART_VERSION >= 11020
            // Recycle work arrays between incidence batches. The default
            // stream orders both allocation and use. Fall back on older GPUs.
            int id, supported = 0;
            CUDA_OK(cudaGetDevice(&id));
            CUDA_OK(cudaDeviceGetAttribute(&supported, cudaDevAttrMemoryPoolsSupported, id));
            if (supported) {
                cudaMemPool_t handle;
                CUDA_OK(cudaDeviceGetDefaultMemPool(&handle, id));
                uint64_t limit = std::min<size_t>(budget / 2, size_t(6) << 30);
                CUDA_OK(cudaMemPoolSetAttribute(handle, cudaMemPoolAttrReleaseThreshold, &limit));
                pool = true;
            }
#endif
#else
            throw std::runtime_error("CUDA unavailable in this binary, build with make cuda");
#endif
        } else {
            std::ifstream sys("/proc/meminfo");
            std::string label;
            size_t kib;
            while (sys >> label >> kib) {
                if (label == "MemAvailable:") {
                    budget = kib * 1024 * 3 / 5;
                    break;
                }
                sys.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            }
        }
    }
    template <class F> void run(int n, F f) const {
        if (n <= 0) return;
#ifdef __CUDACC__
        if (!cpu) {
            each<<<(unsigned(n) + 127) / 128, 128>>>(n, f);
            CUDA_OK(cudaGetLastError());
            return;
        }
#endif
        for (int i = 0; i < n; ++i) f(i);
    }
    void sync() const {
#ifdef __CUDACC__
        if (!cpu) CUDA_OK(cudaDeviceSynchronize());
#endif
    }
};
template <class T> struct Buffer {
    static_assert(std::is_trivially_copyable<T>::value);
    Device& dev;
    T* p = nullptr;
    int size = 0;
    explicit Buffer(Device& d, size_t n = 0) : dev(d) { resize(n); }
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    ~Buffer() { release(); }
    void release() {
        if (!p) return;
#ifdef __CUDACC__
        if (!dev.cpu) {
#if CUDART_VERSION >= 11020
            if (dev.pool)
                cudaFreeAsync(p, 0);
            else
#endif
                cudaFree(p);
        } else
#endif
            std::free(p);
        dev.reserved -= size * sizeof(T);
        size = 0;
        p = nullptr;
    }
    void resize(size_t n) {
        if (n == size_t(size)) return;
        release();
        if (n > INT_MAX || n * sizeof(T) > dev.budget - dev.reserved)
            throw std::runtime_error("memory limit reached, reduce --batch or raise --trace-cutoff-jones");
        if (!n) return;
#ifdef __CUDACC__
        if (!dev.cpu) {
#if CUDART_VERSION >= 11020
            if (dev.pool)
                CUDA_OK(cudaMallocAsync(reinterpret_cast<void**>(&p), n * sizeof(T), 0));
            else
#endif
                CUDA_OK(cudaMalloc(reinterpret_cast<void**>(&p), n * sizeof(T)));
        } else
#endif
        {
            p = static_cast<T*>(std::malloc(n * sizeof(T)));
            if (!p) throw std::bad_alloc();
        }
        dev.reserved += n * sizeof(T);
        dev.peak = std::max(dev.peak, dev.reserved);
        size = int(n);
    }
    void grow(int need, int keep) {
        if (need <= size) return;
        if (keep < 0 || keep > size) throw std::logic_error("invalid buffer range");
        Buffer tmp(dev, std::min(size_t(INT_MAX), std::max(size_t(size) * 2, size_t(need) * 3 / 2)));
        // Dormant polygon vertices and padding must not be copied as
        // uninitialized bytes by a later cudaMemcpyDeviceToDevice.
        if (!dev.cpu) tmp.clear();
        if (keep) {
#ifdef __CUDACC__
            if (!dev.cpu) {
                CUDA_OK(cudaMemcpy(tmp.p, p, sizeof(T) * keep, cudaMemcpyDeviceToDevice));
            } else
#endif
                std::memcpy(tmp.p, p, sizeof(T) * keep);
        }
        std::swap(p, tmp.p);
        std::swap(size, tmp.size);
    }
    void clear() {
#ifdef __CUDACC__
        if (!dev.cpu) {
            CUDA_OK(cudaMemset(p, 0, size * sizeof(T)));
            return;
        }
#endif
        std::memset(p, 0, size * sizeof(T));
    }
    void set(const T* in) {
#ifdef __CUDACC__
        if (!dev.cpu) {
            CUDA_OK(cudaMemcpy(p, in, size * sizeof(T), cudaMemcpyHostToDevice));
            return;
        }
#endif
        std::memcpy(p, in, size * sizeof(T));
    }
    void get(T* out, int n) const {
        if (n < 0 || n > size) throw std::logic_error("invalid buffer range");
#ifdef __CUDACC__
        if (!dev.cpu) {
            CUDA_OK(cudaMemcpy(out, p, n * sizeof(T), cudaMemcpyDeviceToHost));
            return;
        }
#endif
        std::memcpy(out, p, n * sizeof(T));
    }
    T one() const {
        T a;
        get(&a, 1);
        return a;
    }
};
} // namespace eik

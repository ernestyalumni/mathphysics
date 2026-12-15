#pragma once
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using std::vector;
struct Entry {
    u32 src, dst;
    int32_t num;
    u32 den;
};
static_assert(sizeof(Entry)==16, "canonical file requires 16-byte rows");
static void check(bool ok, const char* where) {
    if (!ok) {
        std::fprintf(stderr,"failure at %s\n",where);
        std::exit(1);
    }
}
static void cuda_check(cudaError_t err, int line) {
    if (err!=cudaSuccess) {
        std::fprintf(stderr,"CUDA failure on line %d: %s\n",line,cudaGetErrorString(err));
        std::exit(2);
    }
}
#define CUDA(x) cuda_check((x),__LINE__)
static void select_card(const char* requested) {
    int devices;
    CUDA(cudaGetDeviceCount(&devices));
    u32 one=1;
    check(*(unsigned char*)&one==1,"little endian host");
    for (int i=0;i<devices;++i) {
        cudaDeviceProp dev;
        CUDA(cudaGetDeviceProperties(&dev,i));
        if (std::strstr(dev.name,requested)) {
            CUDA(cudaSetDevice(i));
            std::fprintf(stderr,"CUDA device %d, %s\n",i,dev.name);
            return;
        }
    }
    check(false,"expected CUDA device not found");
}
template<typename T> static T* reserve_device(size_t n) {
    T* p=nullptr;
    CUDA(cudaMalloc(&p,n*sizeof(T)));
    return p;
}
template<typename T> static T* send_device(const vector<T>& a) {
    T* p=reserve_device<T>(a.size());
    CUDA(cudaMemcpy(p,a.data(),a.size()*sizeof(T),cudaMemcpyHostToDevice));
    return p;
}
template<typename T> static void fetch(vector<T>& dest,const T* p) {
    CUDA(cudaMemcpy(dest.data(),p,dest.size()*sizeof(T),cudaMemcpyDeviceToHost));
}
__host__ __device__ inline int label(u64 w,int e) { return (w>>(4*e))&15; }
__host__ __device__ inline int edge(int v,int a) {
    return 4*a+((v>>((a+1)%3))&1)+2*((v>>((a+2)%3))&1);
}
__host__ __device__ inline int energy2(u64 w) {
    int s=0;
    for (int e=0;e<12;e++) {
        int i=label(w,e);
        s+=i*(i+2);
    }
    return s;
}
__host__ __device__ inline int degree(u64 w) {
    int s=0;
    for (int e=0;e<12;e++) s+=label(w,e);
    return s;
}
__host__ __device__ inline int gcd_int(int a,int b) {
    if(a<0) a=-a;
    while(b) { int t=a%b; a=b; b=t; }
    return a;
}
static u64 faceword(int f) {
    u64 word=0;
    for(int v=0;v<8;v++) if (((v>>(f/2))&1)==(f&1))
        for(int a=0;a<3;a++) if(a!=f/2)
            word|=u64(1)<<(4*edge(v,a));
    return word;
}

// YM-R428c C1. Exhaustive two-color electric supports and magnetic boundaries.
// nvcc -O3 -arch=sm_86 -std=c++17 inventory.cu -o inventory
#include <cuda_runtime.h>
#include <array>
#include <cstdio>
#include <fstream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using U = unsigned;
using Count = unsigned long long;
constexpr int N = 1 << 24, R = 1 << 14, W = 25;
struct Geometry {
    U vertex[8], seam[2][3], code[24];
};
void demand(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}
void check(cudaError_t e) {
    demand(e == cudaSuccess, cudaGetErrorString(e));
}

__global__ void electric(Geometry g, Count *weight, Count *supports,
                         U *bad, int fault) {
    U mask = blockIdx.x * blockDim.x + threadIdx.x;
    if (mask >= N || (fault == 1 && (mask & 1u))) return;
    Count w = 1;
    for (int v=0; v<8; ++v) {
        int k = __popc(mask & g.vertex[v]);
        if (k & 1) return;
        w *= k == 6 ? 5 : (k == 4 ? (fault == 3 ? 1 : 2) : 1);
    }
    U flux = 0;
    for (int a=0; a<3; ++a) {
        U x = __popc(g.seam[1][a] & mask) & 1;
        U y = __popc(g.seam[0][a] & mask) & 1;
        if (x != y) atomicAdd(bad, 1u);
        flux |= (fault == 2 && a == 0 ? x^y : x) << a;
    }
    U pos = W*flux + __popc(mask);
    atomicAdd(weight+pos, w);
    atomicAdd(supports+pos, 1ull);
}

__global__ void magnetic(Geometry g, Count *out) {
    U bits = blockIdx.x * blockDim.x + threadIdx.x;
    if (bits >= N) return;
    U b = 0;
    for (U p=bits; p; p &= p-1)
        b ^= g.code[__ffs(p)-1];
    atomicAdd(out+b*W+__popc(bits), 1ull);
}

int main(int argc, char **argv) try {
    demand(argc == 2, "pass an existing output directory");
    std::string dir = std::string(argv[1])+"/";
    Geometry g{};
    auto bit = [](U site, U axis) { return 1u << (3*site+axis); };
    std::array<U,24> faces{};
    int count = 0;
    for (U v=0; v<8; v++) {
        for (U a=0; a<3; a++) {
            U u = v^(1u<<a);
            g.vertex[v] |= bit(v,a);
            g.vertex[u] |= bit(v,a);
            g.seam[(v>>a)&1][a] |= bit(v,a);
            for (U b=a+1; b<3; b++) {
                U p = bit(v,a) ^ bit(u,b) ^ bit(v^(1u<<b),a) ^ bit(v,b);
                demand(__builtin_popcount(p)==4, "face size");
                faces[count++] = p;
            }
        }
    }
    demand(count==24, "face count");
    // Index each boundary by coordinates in a basis of actual face masks.
    std::map<U,U> index{{0u,0u}};
    for (int i=0; i<24; ++i) {
        U p = faces[i];
        if (!index.count(p)) {
            U next = index.size();
            auto old = index;
            for (const auto &kv:old)
                index.emplace(kv.first ^ p, kv.second ^ next);
        }
        g.code[i] = index.at(p);
    }
    demand(index.size()==R, "rank");
    auto shape = [&](U m, U wanted) {
        for (U v:g.vertex) if (__builtin_popcount(m&v)%2) return false;
        U f=0;
        for (U a=0; a<3; ++a)
            f |= (__builtin_popcount(m&g.seam[1][a])&1)<<a;
        return f==wanted;
    };
    demand(!shape(1u,0) && shape(0,0), "single and empty");
    for (U v=0; v<8; ++v) for (U a=0; a<3; ++a)
        demand(shape(bit(v,a)|bit(v^(1u<<a),a),1u<<a), "winding");
    for (U f:faces) demand(shape(f,0), "square");
    for (auto kv:index) demand(shape(kv.first,0), "closed boundary");

    Count *weights, *raw;
    U *error;
    check(cudaMalloc(&weights, R*W*sizeof(Count)));
    check(cudaMalloc(&raw, 8*W*sizeof(Count)));
    check(cudaMalloc(&error, sizeof(U)));
    auto write = [&](std::string name, const auto &labels, Count *ptr) {
        std::vector<Count> host(labels.size()*W);
        check(cudaMemcpy(host.data(),ptr,host.size()*sizeof(Count),cudaMemcpyDeviceToHost));
        std::ofstream out(dir+name);
        for (auto kv:labels) {
            out<<kv.first;
            for (int i=0; i<W; ++i) out<<" "<<host.at(kv.second*W+i);
            out<<"\n";
        }
        out.close();
        demand(bool(out),"write histogram");
        return host;
    };
    std::map<U,U> flux;
    for (U f=0; f<8; ++f) flux[f]=f;
    std::string names[] = {"electric.txt","dropped.txt","seam.txt","vertex.txt"};
    for (int fault=0; fault<4; ++fault) {
        check(cudaMemset(weights,0,8*W*sizeof(Count)));
        check(cudaMemset(raw,0,8*W*sizeof(Count)));
        check(cudaMemset(error,0,sizeof(U)));
        electric<<<N/256,256>>>(g,weights,raw,error,fault);
        check(cudaGetLastError());
        U bad=0;
        check(cudaMemcpy(&bad,error,sizeof(U),cudaMemcpyDeviceToHost));
        demand(bad==0,"seams disagree");
        auto h=write(names[fault],flux,weights);
        if (!fault) {
            auto sup=write("supports.txt",flux,raw);
            for (int f=0; f<8; ++f) {
                auto off=f*W;
                demand(std::accumulate(sup.begin()+off,sup.begin()+off+W,0ull)==R,"support count");
                for (int k=1;k<W;k+=2) demand(h[off+k]==0,"odd size");
                std::printf("flux %d total %llu k0/2/4/22/24 %llu %llu %llu %llu %llu\n",
                    f,std::accumulate(h.begin()+off,h.begin()+off+W,0ull),
                    h[off],h[off+2],h[off+4],h[off+22],h[off+24]);
            }
        } else {
            std::printf("fault %d flux1 k2 %llu flux3 k4 %llu\n",fault,h[W+2],h[3*W+4]);
        }
    }
    check(cudaMemset(weights,0,R*W*sizeof(Count)));
    magnetic<<<N/256,256>>>(g,weights);
    check(cudaGetLastError());
    auto all=write("faces.txt",index,weights);
    for (int i=0; i<R; ++i)
        demand(std::accumulate(all.begin()+i*W,all.begin()+(i+1)*W,0ull)==1024,"preimages");
    std::printf("boundary rank 14, closed counts");
    for (int i=0; i<W; ++i) std::printf(" %llu",all[i]);
    std::puts("");
    check(cudaFree(weights));
    check(cudaFree(raw));
    check(cudaFree(error));
    return 0;
} catch (const std::exception &e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
}

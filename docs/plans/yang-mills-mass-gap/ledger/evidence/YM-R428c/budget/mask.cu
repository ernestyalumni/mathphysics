// L6g. Symmetry-preserving contractions of the integer budget counter.
// Coefficients count the full (n+1)^2 magnetic multiplicity, with Z2 grading.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <chrono>

using U = uint32_t;
using W = unsigned long long;
struct Group { U m, dim, even[96], odd[96]; };
struct Lane { U group, prime; };
struct Pair { U even, odd; };
static_assert(sizeof(Group)==194*4 && sizeof(Lane)==8 && sizeof(Pair)==8);

#define CHECK(cond) do { if (!(cond)) { fprintf(stderr,"failed %s line %d\n",#cond,__LINE__); std::exit(2); } } while (0)
#define CUDA(cmd) do { auto status=(cmd); if(status!=cudaSuccess){fprintf(stderr,"%s: %s\n",#cmd,cudaGetErrorString(status));std::exit(3);} } while(0)

__global__ void contract(const Group *groups, const Lane *lanes, Pair *result) {
    const U i=blockIdx.x, k=threadIdx.x;
    const Lane lane=lanes[i];
    const Group *g=groups+lane.group;
    const U m=g->m, d=g->dim, p=lane.prime;
    __shared__ U ce[96], co[96], e[2][96], o[2][96];
    if(k<d) {
        ce[k]=g->even[k]; co[k]=g->odd[k];
        e[0][k]=(k==0); o[0][k]=0;
    }
    __syncthreads();
    for(U j=0;j<m;++j) {
        const U a=j&1, b=1-a;
        if(k<d) {
            W x=0,y=0;
            // Each sum < 2^31 * total one-site rank < 2^61.
            for(U l=0;l<=k;++l){
                const W A=ce[l], B=co[l];
                const U f=e[a][k-l], h=o[a][k-l];
                x+=A*f+B*h;
                y+=B*f+A*h;
            }
            e[b][k]=x%p; o[b][k]=y%p;
        }
        __syncthreads();
    }
    if(!k) {
        W x=0,y=0;
        for(U l=0;l<d;++l) {x+=e[m&1][l]; y+=o[m&1][l];}
        result[i]=Pair{U(x%p),U(y%p)};
    }
}

int main(int argc, char **argv) {
    CHECK(argc==5);
    FILE *in=fopen(argv[1],"rb"); CHECK(in);
    char magic[8]; U ng,n;
    CHECK(fread(magic,1,8,in)==8 && !memcmp(magic,"R428BUD1",8));
    CHECK(fread(&ng,4,1,in)==1 && fread(&n,4,1,in)==1);
    CHECK(ng && ng<100000 && n && n<10000000);
    std::vector<Group> gs(ng);
    std::vector<Lane> ls(n);
    std::vector<Pair> out(n);
    CHECK(fread(gs.data(),sizeof(Group),ng,in)==ng);
    CHECK(fread(ls.data(),sizeof(Lane),n,in)==n);
    CHECK(fgetc(in)==EOF); fclose(in);
    for(auto &g:gs){
        CHECK(g.m>=1 && g.m<=128 && (g.dim==32 || g.dim==64 || g.dim==96));
        W total=0;
        for(U k=0;k<96;k++) {
            total+=W(g.even[k])+g.odd[k];
            if(k>=g.dim) CHECK(!g.even[k] && !g.odd[k]);
        }
        CHECK(total>0 && total<(1ULL<<30));
    }
    for(auto &l:ls) CHECK(l.group<ng && l.prime>(1U<<30) && l.prime<(1U<<31));
    const int idx=std::atoi(argv[3]);
    cudaDeviceProp prop;
    CUDA(cudaGetDeviceProperties(&prop,idx));
    CHECK(std::string(prop.name).find(argv[4])!=std::string::npos);
    CUDA(cudaSetDevice(idx));
    Group *g; Lane *l; Pair *r;
    CUDA(cudaMalloc(&g,sizeof(Group)*ng));
    CUDA(cudaMalloc(&l,sizeof(Lane)*n));
    CUDA(cudaMalloc(&r,sizeof(Pair)*n));
    CUDA(cudaMemcpy(g,gs.data(),sizeof(Group)*ng,cudaMemcpyHostToDevice));
    CUDA(cudaMemcpy(l,ls.data(),sizeof(Lane)*n,cudaMemcpyHostToDevice));
    const auto start=std::chrono::steady_clock::now();
    contract<<<n,96>>>(g,l,r);
    CUDA(cudaGetLastError()); CUDA(cudaDeviceSynchronize());
    double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    CUDA(cudaMemcpy(out.data(),r,sizeof(Pair)*n,cudaMemcpyDeviceToHost));
    CUDA(cudaFree(g)); CUDA(cudaFree(l)); CUDA(cudaFree(r));
    FILE *fp=fopen(argv[2],"wb"); CHECK(fp);
    CHECK(fwrite(out.data(),sizeof(Pair),n,fp)==n && fclose(fp)==0);
    fprintf(stderr,"%s groups=%u channels=%u seconds=%.6f\n",prop.name,ng,n,seconds);
    return 0;
}

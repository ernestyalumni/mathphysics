// Exact SU(2) electric traces on the periodic two-cube, modulo small primes.
// Each cube edge represents two distinct physical links.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
constexpr int CAP = 9, BATCH = 32, TILE = 16;
struct Input {
    int id,k; u32 p, w[3][CAP+1];
    bool isotropic() const {
        for(int a=1;a<3;a++)for(int i=0;i<=k;i++) if(w[0][i]!=w[a][i])return false;
        return true;
    }
};
struct Task {
    Input in;
    int mask, fault, pos;
};
static void check(cudaError_t code) {
    if(code!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(code));
}
template<typename T> struct Buffer {
    T* p;
    explicit Buffer(size_t n){check(cudaMalloc(&p,n*sizeof(T)));}
    Buffer(const Buffer&)=delete;
    ~Buffer(){cudaFree(p);}
};
__device__ inline bool triangle(int a,int b,int c) {
    return ((a+b+c)&1)==0 && a<=b+c && b<=a+c && c<=a+b;
}

// M_ab = sum_{ij} w_i w_j sign(j) N_ij^a N_ij^b.
// The two endpoint couplings need not have the same resulting spin.
__global__ void pair_matrix(const Task* jobs,int d,u32* M) {
    int job=blockIdx.y, i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=3*d*d)return;
    const Task& t=jobs[job];
    int axis=i/(d*d),a=i/d%d,b=i%d;
    u32 p=t.in.p;
    bool twist=(t.mask>>axis)&1;
    u64 z=0;
    if(!(t.fault==2 && (a==d-1 || b==d-1))) {
        for(int u=0;u<=t.in.k;u++)for(int v=0;v<=t.in.k;v++){
            if(!triangle(u,v,a)||!triangle(u,v,b))continue;
            u32 x=t.in.w[axis][u],y=t.in.w[axis][v];
            if(twist && ((v+(t.fault==1?u:0))&1) && y)y=p-y;
            z+=u64(x)*y;
        }
    }
    M[job*3*d*d+i]=z%p;
}

__global__ void corners(const Task* jobs,int d,const u32* M,u32* X) {
    int job=blockIdx.y,t=blockIdx.x*blockDim.x+threadIdx.x;
    int n=d*d;
    if(t>=2*n*d)return;
    int a=t/(n*d),v=t/n%d,i=t/d%d,j=t%d;
    const u32* m=M+(job*3+a)*n;
    u64 z=0;
    for(int k=0;k<d;k++)if(triangle(v,i,k))z+=m[k*d+j];
    X[2*job*d*n+t]=z%jobs[job].in.p;
}

__global__ void path2(const Task* jobs,int d,const u32* X,u32* P) {
    int job=blockIdx.y,t=blockIdx.x*blockDim.x+threadIdx.x;
    int n=d*d;
    if(t>=n*n)return;
    int a=t/(n*d),b=t/n%d,i=t/d%d,j=t%d;
    const u32* x=X+(2*job*d+a)*n;
    const u32* y=X+((2*job+1)*d+b)*n;
    u64 z=0;
    for(int k=0;k<d;k++)z+=u64(x[i*d+k])*y[k*d+j];
    P[job*n*n+t]=z%jobs[job].in.p;
}

// Close two length-two paths to a square with four vertical labels.
// At most 19^2 summands each below 2^52 in one unsigned 64-bit sum.
__global__ void square(const Task* jobs,int d,const u32* P,u32* H) {
    int n=d*d,job=blockIdx.z,x=threadIdx.x,y=threadIdx.y;
    int a=blockIdx.y*TILE+y,b=blockIdx.x*TILE+x;
    const u32* p=P+job*n*n;
    __shared__ u32 left[TILE][TILE+1], right[TILE][TILE+1];
    u64 value=0;
    for(int first=0;first<n;first+=TILE) {
        int index=first+x,cc=blockIdx.x*TILE+y;
        left[y][x]=(a<n && index<n)?p[a*n+index]:0;
        right[y][x]=(cc<n && index<n)?p[cc*n+(index%d)*d+index/d]:0;
        __syncthreads();
        #pragma unroll
        for(int j=0;j<TILE;j++)value+=u64(left[y][j])*right[x][j];
        __syncthreads();
    }
    if(a<n && b<n)H[(job*n+a)*n+b]=value%jobs[job].in.p;
}

// (a,b,c,d) -> (b,c,d,e) by contracting a with a vertical edge matrix.
__global__ void vertical(const Task* jobs,int d,const u32* M,const u32* H,u32* out) {
    int job=blockIdx.y,t=blockIdx.x*blockDim.x+threadIdx.x;
    int n=d*d*d;
    if(t>=n*d)return;
    int rest=t/d, e=t%d;
    const u32* m=M+(3*job+2)*d*d;
    const u32* h=H+job*n*d;
    u64 z=0;
    for(int a=0;a<d;a++)z+=u64(m[a*d+e])*h[a*n+rest];
    out[job*n*d+t]=z%jobs[job].in.p;
}

__global__ void finish(const Task* jobs,int d,const u32* H,const u32* Z,u32* result) {
    int job=blockIdx.x,id=threadIdx.x,n=d*d*d*d;
    u32 p=jobs[job].in.p;
    // At most ceil(19^4/256)=510 terms before the first reduction.
    u64 part=0;
    for(int x=id;x<n;x+=256)part+=u64(H[job*n+x])*Z[job*n+x];
    __shared__ u64 sums[256];
    sums[id]=part%p;
    __syncthreads();
    for(int i=128;i>0;i>>=1) {
        if(id<i)sums[id]+=sums[id+i];
        __syncthreads();
    }
    if(id==0)result[job]=sums[0]%p;
}

static int blocks(int n){return (n+255)/256;}
using Record = std::array<u32,8>;

static void group(const std::vector<Input>& cases,int k,int fault,
                  std::vector<Record>& answers) {
    std::vector<Task> work;
    for(int j=0;j<int(cases.size());j++)if(cases[j].k==k){
        for(int m=0;m<8;m++){
            if(cases[j].isotropic() && (m&(m+1)))continue;
            work.push_back({cases[j],m,fault,j});
        }
    }
    if(work.empty())return;
    int d=2*k+1,n=d*d,u=(n+TILE-1)/TILE;
    Buffer<Task> tasks(BATCH);
    Buffer<u32> M(BATCH*3*n), X(BATCH*2*d*n), P(BATCH*n*n), H(BATCH*n*n);
    Buffer<u32> W(BATCH*n*n), out(BATCH);
    for(int start=0;start<int(work.size());start+=BATCH){
        int b=std::min(BATCH,int(work.size())-start);
        check(cudaMemcpy(tasks.p,work.data()+start,b*sizeof(Task),cudaMemcpyHostToDevice));
        pair_matrix<<<dim3(blocks(3*n),b),256>>>(tasks.p,d,M.p);
        check(cudaGetLastError());
        corners<<<dim3(blocks(2*d*n),b),256>>>(tasks.p,d,M.p,X.p);
        check(cudaGetLastError());
        path2<<<dim3(blocks(n*n),b),256>>>(tasks.p,d,X.p,P.p);
        check(cudaGetLastError());
        square<<<dim3(u,u,b),dim3(TILE,TILE)>>>(tasks.p,d,P.p,H.p);
        check(cudaGetLastError());
        const u32* source=H.p;
        for(int pass=0;pass<4;pass++){
            u32* target=pass%2?W.p:P.p;
            vertical<<<dim3(blocks(n*n),b),256>>>(tasks.p,d,M.p,source,target);
            check(cudaGetLastError());
            source=target;
        }
        finish<<<b,256>>>(tasks.p,d,H.p,W.p,out.p);
        check(cudaGetLastError());
        u32 values[BATCH];
        check(cudaMemcpy(values,out.p,b*sizeof(u32),cudaMemcpyDeviceToHost));
        for(int j=0;j<b;j++){
            const auto& task=work[start+j];
            answers[task.pos][task.mask]=values[j];
        }
    }
}

int main(int argc,char** argv) try {
    int fault=0;
    if(argc==2 && std::string(argv[1])=="--both-seams")fault=1;
    else if(argc==2 && std::string(argv[1])=="--short-fusion")fault=2;
    else if(argc!=1)throw std::runtime_error("unexpected arguments");
    cudaDeviceProp prop{};
    check(cudaGetDeviceProperties(&prop,0));
    std::cerr<<prop.name<<" fault "<<fault<<"\n";
    std::vector<Input> cases;
    for(;;){
        Input entry{};
        if(!(std::cin>>entry.id))break;
        if(!(std::cin>>entry.k>>entry.p)||entry.k<0||entry.k>CAP||
            entry.p<=2||entry.p>=(1u<<26))throw std::runtime_error("header");
        for(int a=0;a<3;a++)for(int i=0;i<=entry.k;i++){
            if(!(std::cin>>entry.w[a][i])||entry.w[a][i]>=entry.p)
                throw std::runtime_error("coefficient");
        }
        cases.push_back(entry);
    }
    if(cases.empty())throw std::runtime_error("empty input");
    std::vector<Record> ans(cases.size());
    for(int k=0;k<=CAP;k++)group(cases,k,fault,ans);
    for(size_t i=0;i<cases.size();i++){
        const auto& entry=cases[i];
        std::cout<<entry.id<<" "<<entry.p;
        for(int m=0;m<8;m++){
            int mask=entry.isotropic()?((1<<__builtin_popcount(unsigned(m)))-1):m;
            std::cout<<" "<<ans[i][mask];
        }
        std::cout<<"\n";
    }
    std::cerr<<"records "<<cases.size()<<"\n";
    return 0;
} catch(const std::exception& e) {
    std::cerr<<"ERROR "<<e.what()<<"\n";
    return 1;
}

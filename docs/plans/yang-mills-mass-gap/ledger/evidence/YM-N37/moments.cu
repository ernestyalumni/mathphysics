// Exact degree-seven quaternion cubature over modular fields.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

constexpr int nodes = 48, triples = nodes*nodes*nodes, features = 8;
constexpr int threads = 256;
constexpr uint64_t denominator = 192ULL*192*192;
struct Q { uint32_t a,b,c,d; };
struct Tuple { int i,j,k,l; };
struct Coupling { int A,B; const char* label; };
constexpr std::array<Coupling,3> grid{{{1,0,"0"},{21,1,"1/10"},{5,1,"1/2"}}};

__host__ __device__ uint32_t mul(uint32_t a,uint32_t b,uint32_t p) {
    return uint64_t(a)*b%p;
}
__host__ __device__ uint32_t add(uint32_t a,uint32_t b,uint32_t p) {
    const uint32_t s=a+b;
    return s>=p ? s-p : s;
}
__host__ __device__ uint32_t neg(uint32_t a,uint32_t p) {
    return a ? p-a : 0;
}
uint32_t power(uint32_t a,uint32_t b,uint32_t p) {
    uint32_t z=1;
    for (; b; b>>=1,a=mul(a,a,p)) if (b&1) z=mul(z,a,p);
    return z;
}
bool prime(uint32_t p) {
    if (p<2 || p%2==0) return p==2;
    for (uint32_t d=3; uint64_t(d)*d<=p; d+=2) if (p%d==0) return false;
    return true;
}
__device__ Q conjugate(Q q,uint32_t p) {
    return {q.a,neg(q.b,p),neg(q.c,p),neg(q.d,p)};
}
__device__ Q product(Q q,Q r,uint32_t p) {
    auto plus=[=](uint32_t a,uint32_t b){return add(a,b,p);};
    auto minus=[=](uint32_t a,uint32_t b){return add(a,neg(b,p),p);};
    auto times=[=](uint32_t a,uint32_t b){return mul(a,b,p);};
    return {
        minus(minus(minus(times(q.a,r.a),times(q.b,r.b)),times(q.c,r.c)),times(q.d,r.d)),
        plus(plus(times(q.a,r.b),times(q.b,r.a)),minus(times(q.c,r.d),times(q.d,r.c))),
        plus(plus(times(q.a,r.c),times(q.c,r.a)),minus(times(q.d,r.b),times(q.b,r.d))),
        plus(plus(times(q.a,r.d),times(q.d,r.a)),minus(times(q.b,r.c),times(q.c,r.b)))
    };
}
__device__ Q point(int i,uint32_t half,uint32_t root,uint32_t p) {
    uint32_t v[4]={0,0,0,0};
    if (i<8) {
        v[i/2]=(i%2==0)?1:p-1;
    } else if (i<32) {
        int pair=(i-8)/4, sign=(i-8)%4, count=0;
        for (int a=0;a<4;++a) for (int b=a+1;b<4;++b) {
            if (count++==pair) {
                v[a]=(sign&1)?root:neg(root,p);
                v[b]=(sign&2)?root:neg(root,p);
            }
        }
    } else {
        for (int k=0;k<4;++k) v[k]=((i-32)&(1<<k))?half:neg(half,p);
    }
    return {v[0],v[1],v[2],v[3]};
}
struct Row { uint32_t f[features], weight; };
__global__ void evaluate(Row* rows,int A,int B,uint32_t half,uint32_t root,uint32_t p) {
    int index=blockIdx.x*blockDim.x+threadIdx.x;
    if (index>=triples) return;
    Q q1=point(index/(nodes*nodes),half,root,p);
    Q q2=point(index/nodes%nodes,half,root,p);
    Q q3=point(index%nodes,half,root,p);
    Q c1=conjugate(q1,p), c2=conjugate(q2,p), c3=conjugate(q3,p);
    Q q13=product(c1,c3,p);
    Row row{{1,mul(2,q1.a,p),mul(2,q2.a,p),
             mul(2,product(q1,c2,p).a,p),mul(2,q3.a,p),
             mul(2,q13.a,p),mul(2,product(c2,q3,p).a,p),
             mul(2,product(q13,q2,p).a,p)},1};
    const uint32_t real_parts[3]={q1.a,q2.a,q3.a};
    for (uint32_t real : real_parts) {
        uint32_t x=add(A,mul(B,real,p),p);
        row.weight=mul(row.weight,mul(x,x,p),p);
    }
    rows[index]=row;
}
__global__ void contract(const Row* rows,const Tuple* tuples,uint32_t scale,
                         uint32_t p,uint32_t* output) {
    Tuple t=tuples[blockIdx.x];
    uint32_t sum=0;
    for (int n=threadIdx.x;n<triples;n+=blockDim.x) {
        const Row& row=rows[n];
        uint32_t left=mul(row.f[t.i],row.f[t.j],p);
        uint32_t right=mul(row.f[t.k],row.f[t.l],p);
        sum=add(sum,mul(row.weight,mul(left,right,p),p),p);
    }
    __shared__ uint32_t s[threads];
    s[threadIdx.x]=sum;
    __syncthreads();
    for (int n=threads/2;n>0;n/=2) {
        if (threadIdx.x<n) s[threadIdx.x]=add(s[threadIdx.x],s[threadIdx.x+n],p);
        __syncthreads();
    }
    if (threadIdx.x==0) output[blockIdx.x]=mul(scale,s[0],p);
}
void check(cudaError_t code,const char* action) {
    if (code!=cudaSuccess) {
        std::fprintf(stderr,"%s: %s\n",action,cudaGetErrorString(code));
        std::exit(1);
    }
}
int main() {
    std::array<uint32_t,2> primes{};
    int found=0;
    for (uint32_t p=2147483647; p>(1U<<30)&&found<2; p-=8)
        if (prime(p)) primes[found++]=p;
    if (found!=2) return 1;
    uint64_t bound=16*denominator;
    for (int j=0;j<6;++j) bound*=22;
    if (uint64_t(primes[0])*primes[1]<=2*bound) return 1;
    std::vector<Tuple> tuples;
    for (int i=0;i<features;++i) for (int j=i;j<features;++j)
        for (int k=j;k<features;++k) for (int l=k;l<features;++l)
            tuples.push_back({i,j,k,l});
    Row* rows=nullptr;
    Tuple* dt=nullptr;
    uint32_t* dout=nullptr;
    check(cudaMalloc(&rows,triples*sizeof(Row)),"feature allocation");
    check(cudaMalloc(&dt,tuples.size()*sizeof(Tuple)),"index allocation");
    check(cudaMalloc(&dout,tuples.size()*sizeof(uint32_t)),"result allocation");
    check(cudaMemcpy(dt,tuples.data(),tuples.size()*sizeof(Tuple),cudaMemcpyHostToDevice),"indices");
    std::vector<uint32_t> out(tuples.size());
    std::puts("beta,i,j,k,l,prime,residue");
    for (const auto& beta:grid) for (uint32_t p:primes) {
        uint32_t half=(p+1)/2, root=mul(half,power(2,(p+1)/4,p),p);
        if (mul(root,root,p)!=half) return 1;
        uint32_t scale=mul(denominator%p,power(triples,p-2,p),p);
        evaluate<<<(triples+threads-1)/threads,threads>>>(rows,beta.A,beta.B,half,root,p);
        check(cudaGetLastError(),"feature launch");
        contract<<<tuples.size(),threads>>>(rows,dt,scale,p,dout);
        check(cudaGetLastError(),"moment launch");
        check(cudaMemcpy(out.data(),dout,out.size()*sizeof(uint32_t),cudaMemcpyDeviceToHost),"read moments");
        for (size_t n=0;n<tuples.size();++n) {
            auto t=tuples[n];
            std::printf("%s,%d,%d,%d,%d,%u,%u\n",beta.label,t.i,t.j,t.k,t.l,p,out[n]);
        }
    }
    check(cudaFree(rows),"free rows");
    check(cudaFree(dt),"free indices");
    check(cudaFree(dout),"free results");
}

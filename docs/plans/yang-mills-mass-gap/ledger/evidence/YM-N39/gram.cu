// Exact modular Gram of sparse chord polynomials on the N37 cubature.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

constexpr int Nodes=48, Triples=Nodes*Nodes*Nodes, Monos=15, Threads=256;
struct Term { int a,b,c; uint32_t real,imag; };
struct Value { uint32_t real,imag; };
struct Pair { int i,j; };
struct Coupling { uint32_t A,B; const char* label; };
constexpr std::array<Coupling,3> Grid{{{1,0,"0"},{21,1,"1/10"},{5,1,"1/2"}}};

__host__ __device__ uint32_t mul(uint32_t a,uint32_t b,uint32_t p) {
    return uint64_t(a)*b%p;
}
__host__ __device__ uint32_t add(uint32_t a,uint32_t b,uint32_t p) {
    uint32_t s=a+b;
    return s>=p ? s-p : s;
}
__host__ __device__ uint32_t neg(uint32_t a,uint32_t p) {
    return a ? p-a : 0;
}
using Point=std::array<uint32_t,4>;
Point point(int i,uint32_t half,uint32_t root,uint32_t p) {
    Point q{0,0,0,0};
    if (i<8) {
        q[i/2]=(i%2==0)?1:p-1;
    } else if (i<32) {
        int pair=(i-8)/4, sign=(i-8)%4, count=0;
        for (int a=0;a<4;++a) for (int b=a+1;b<4;++b) {
            if (count++==pair) {
                q[a]=(sign&1)?root:neg(root,p);
                q[b]=(sign&2)?root:neg(root,p);
            }
        }
    } else {
        for (int k=0;k<4;++k) q[k]=((i-32)&(1<<k))?half:neg(half,p);
    }
    return q;
}
std::vector<uint32_t> local_table(uint32_t p,uint32_t root) {
    std::vector<uint32_t> values;
    for (int n=0;n<Nodes;++n) {
        Point q=point(n,(p+1)/2,root,p);
        for (int a=0;a<=2;++a) for (int b=0;b<=2;++b)
            for (int c=0;c<=2;++c) for (int d=0;d<=2;++d) {
                if (a+b+c+d>2) continue;
                uint32_t value=1;
                std::array<int,4> exp{a,b,c,d};
                for (int k=0;k<4;++k) for (int j=0;j<exp[k];++j)
                    value=mul(value,q[k],p);
                values.push_back(value);
            }
    }
    if (values.size()!=Nodes*Monos) std::exit(1);
    return values;
}

// State-major layout allows each Gram block to read two coalesced columns.
__global__ void evaluate(const int* offsets,const Term* terms,const uint32_t* local,
                         int states,uint32_t p,Value* features) {
    size_t index=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (index>=size_t(states)*Triples) return;
    int state=index/Triples;
    int n=index%Triples;
    const uint32_t* x=local+(n/(Nodes*Nodes))*Monos;
    const uint32_t* y=local+(n/Nodes%Nodes)*Monos;
    const uint32_t* z=local+(n%Nodes)*Monos;
    Value out{0,0};
    for (int k=offsets[state];k<offsets[state+1];++k) {
        Term t=terms[k];
        uint32_t prod=mul(mul(x[t.a],y[t.b],p),z[t.c],p);
        if (t.real) out.real=add(out.real,mul(prod,t.real,p),p);
        if (t.imag) out.imag=add(out.imag,mul(prod,t.imag,p),p);
    }
    features[index]=out;
}

__global__ void weights(const uint32_t* scalar,uint32_t A,uint32_t B,uint32_t p,
                        uint32_t* output) {
    int n=blockIdx.x*blockDim.x+threadIdx.x;
    if (n>=Triples) return;
    uint32_t a=add(A,mul(B,scalar[n/(Nodes*Nodes)],p),p);
    uint32_t b=add(A,mul(B,scalar[n/Nodes%Nodes],p),p);
    uint32_t c=add(A,mul(B,scalar[n%Nodes],p),p);
    uint32_t w=mul(mul(a,b,p),c,p);
    output[n]=mul(w,w,p);
}

__global__ void gram(const Pair* pairs,const Value* features,const uint32_t* w,
                     uint32_t p,Value* output) {
    Pair pair=pairs[blockIdx.x];
    const Value* fi=features+size_t(pair.i)*Triples;
    const Value* fj=features+size_t(pair.j)*Triples;
    Value sum{0,0};
    for (int n=threadIdx.x;n<Triples;n+=blockDim.x) {
        Value a=fi[n],b=fj[n];
        uint32_t real=mul(a.real,b.real,p);
        uint32_t imag=0;
        if (a.imag && b.imag) real=add(real,mul(a.imag,b.imag,p),p);
        if (a.real && b.imag) imag=mul(a.real,b.imag,p);
        if (a.imag && b.real) imag=add(imag,neg(mul(a.imag,b.real,p),p),p);
        sum.real=add(sum.real,mul(w[n],real,p),p);
        if (imag) sum.imag=add(sum.imag,mul(w[n],imag,p),p);
    }
    __shared__ Value partial[Threads];
    partial[threadIdx.x]=sum;
    __syncthreads();
    for (int step=Threads/2;step;step/=2) {
        if (threadIdx.x<step) {
            partial[threadIdx.x].real=add(partial[threadIdx.x].real,partial[threadIdx.x+step].real,p);
            partial[threadIdx.x].imag=add(partial[threadIdx.x].imag,partial[threadIdx.x+step].imag,p);
        }
        __syncthreads();
    }
    // 192^3/48^3=64 exactly.
    if (threadIdx.x==0)
        output[blockIdx.x]={mul(64,partial[0].real,p),mul(64,partial[0].imag,p)};
}

void check(cudaError_t code,const char* action) {
    if (code!=cudaSuccess) {
        std::fprintf(stderr,"%s: %s\n",action,cudaGetErrorString(code));
        std::exit(1);
    }
}
void require(bool condition,const char* action) {
    if (!condition) {
        std::fprintf(stderr,"invalid input: %s\n",action);
        std::exit(1);
    }
}
template <typename T> T* allocate(size_t n) {
    T* result=nullptr;
    check(cudaMalloc(&result,n*sizeof(T)),"allocate");
    return result;
}
template <typename T> void copy(T* dest,const std::vector<T>& source) {
    check(cudaMemcpy(dest,source.data(),source.size()*sizeof(T),cudaMemcpyHostToDevice),"copy");
}

int main(int argc,char** argv) {
    require(argc==2,"usage: gram prepared.txt");
    std::ifstream in(argv[1]);
    std::string tag;
    int states=0,term_count=0,prime_count=0;
    in >> tag >> states >> term_count >> prime_count;
    require(bool(in)&&tag=="N39"&&states>0&&states<=64&&term_count>=states
            &&term_count<=100000&&prime_count>=2&&prime_count<=16,"header");
    // The registered state-count bound prevents a surprise large allocation.
    std::vector<int> offsets(states+1);
    for (auto& x:offsets) in>>x;
    require(bool(in)&&offsets.front()==0&&offsets.back()==term_count,"offset bounds");
    for (int i=0;i<states;++i) require(offsets[i+1]>offsets[i],"empty state");
    std::vector<Pair> pairs;
    for (int i=0;i<states;++i) for (int j=i;j<states;++j) pairs.push_back({i,j});
    auto doff=allocate<int>(offsets.size());
    auto dterms=allocate<Term>(term_count);
    auto dlocal=allocate<uint32_t>(Nodes*Monos);
    auto dscalar=allocate<uint32_t>(Nodes);
    auto dfeatures=allocate<Value>(size_t(states)*Triples);
    auto dw=allocate<uint32_t>(Triples);
    auto dpairs=allocate<Pair>(pairs.size());
    auto dout=allocate<Value>(pairs.size());
    copy(doff,offsets);
    copy(dpairs,pairs);
    std::vector<Term> terms(term_count);
    std::vector<Value> out(pairs.size());
    std::vector<uint32_t> used;
    std::puts("beta,i,j,prime,real_residue,imag_residue");
    for (int pi=0;pi<prime_count;++pi) {
        uint32_t p=0,root=0;
        in>>p>>root;
        require(bool(in)&&p>(1U<<30)&&p<(1U<<31)&&p%8==1&&root<p
                &&mul(root,root,p)==(p+1)/2,"modulus or root");
        for (auto old:used) require(old!=p,"duplicate modulus");
        used.push_back(p);
        for (auto& t:terms) {
            in>>t.a>>t.b>>t.c>>t.real>>t.imag;
            require(bool(in)&&t.a>=0&&t.a<Monos&&t.b>=0&&t.b<Monos
                    &&t.c>=0&&t.c<Monos&&t.real<p&&t.imag<p,"term");
        }
        copy(dterms,terms);
        copy(dlocal,local_table(p,root));
        std::vector<uint32_t> scalar;
        for (int n=0;n<Nodes;++n) scalar.push_back(point(n,(p+1)/2,root,p)[0]);
        copy(dscalar,scalar);
        evaluate<<<(size_t(states)*Triples+Threads-1)/Threads,Threads>>>(
                  doff,dterms,dlocal,states,p,dfeatures);
        check(cudaGetLastError(),"evaluate");
        for (const auto& beta:Grid) {
            weights<<<(Triples+Threads-1)/Threads,Threads>>>(dscalar,beta.A,beta.B,p,dw);
            check(cudaGetLastError(),"weights");
            gram<<<pairs.size(),Threads>>>(dpairs,dfeatures,dw,p,dout);
            check(cudaGetLastError(),"gram");
            check(cudaMemcpy(out.data(),dout,out.size()*sizeof(Value),cudaMemcpyDeviceToHost),"read");
            for (size_t n=0;n<pairs.size();++n) {
                auto q=pairs[n];
                std::printf("%s,%d,%d,%u,%u,%u\n",beta.label,q.i,q.j,p,out[n].real,out[n].imag);
            }
        }
    }
    std::string trailing;
    require(!(in>>trailing),"trailing file content");
    check(cudaFree(dout),"free results");
    check(cudaFree(dpairs),"free pairs");
    check(cudaFree(dw),"free weights");
    check(cudaFree(dfeatures),"free feature table");
    check(cudaFree(dscalar),"free scalars");
    check(cudaFree(dlocal),"free local table");
    check(cudaFree(dterms),"free terms");
    check(cudaFree(doff),"free offsets");
}

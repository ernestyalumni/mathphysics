// Directed exact modular Gram endpoints from product moment intervals.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

constexpr int Degree2Count=15,Degree4Count=70,Threads=256;
constexpr std::array<const char*,5> Labels{{"0","3/10","1","2","11949/5000"}};
struct Term { int a,b,c; uint32_t magnitude; int sign; };
struct Interval { uint32_t lo,hi; };
struct Pair { int i,j; };

__device__ uint32_t mul(uint32_t a,uint32_t b,uint32_t p) {
    return uint64_t(a)*b%p;
}
__device__ uint32_t add(uint32_t a,uint32_t b,uint32_t p) {
    const uint32_t s=a+b;
    return s>=p?s-p:s;
}
__device__ uint32_t neg(uint32_t a,uint32_t p) {return a?p-a:0;}

__global__ void contract(const int* offsets,const Term* terms,const Pair* pairs,
                         const int* index,const Interval* moments,uint32_t p,
                         Interval* result) {
    Pair pair=pairs[blockIdx.x];
    int first=offsets[pair.i],second=offsets[pair.j];
    int ni=offsets[pair.i+1]-first,nj=offsets[pair.j+1]-second;
    Interval sum{0,0};
    for (int n=threadIdx.x;n<ni*nj;n+=blockDim.x) {
        Term u=terms[first+n/nj],v=terms[second+n%nj];
        Interval a=moments[index[u.a*Degree2Count+v.a]];
        Interval b=moments[index[u.b*Degree2Count+v.b]];
        Interval c=moments[index[u.c*Degree2Count+v.c]];
        uint32_t coeff=mul(u.magnitude,v.magnitude,p);
        uint32_t lo=mul(coeff,mul(mul(a.lo,b.lo,p),c.lo,p),p);
        uint32_t hi=mul(coeff,mul(mul(a.hi,b.hi,p),c.hi,p),p);
        if (u.sign==v.sign) {
            sum.lo=add(sum.lo,lo,p);
            sum.hi=add(sum.hi,hi,p);
        } else {
            sum.lo=add(sum.lo,neg(hi,p),p);
            sum.hi=add(sum.hi,neg(lo,p),p);
        }
    }
    __shared__ Interval partial[Threads];
    partial[threadIdx.x]=sum;
    __syncthreads();
    for (int step=Threads/2;step;step/=2) {
        if (threadIdx.x<step) {
            partial[threadIdx.x].lo=add(partial[threadIdx.x].lo,partial[threadIdx.x+step].lo,p);
            partial[threadIdx.x].hi=add(partial[threadIdx.x].hi,partial[threadIdx.x+step].hi,p);
        }
        __syncthreads();
    }
    if (threadIdx.x==0) result[blockIdx.x]=partial[0];
}

using Exponents=std::array<int,4>;
std::vector<Exponents> exponent_list(int degree) {
    std::vector<Exponents> out;
    for (int a=0;a<=degree;++a) for (int b=0;b<=degree;++b)
        for (int c=0;c<=degree;++c) for (int d=0;d<=degree;++d)
            if (a+b+c+d<=degree) out.push_back({a,b,c,d});
    return out;
}
void require(bool condition,const char* action) {
    if (!condition) {
        std::fprintf(stderr,"invalid input: %s\n",action);
        std::exit(1);
    }
}
std::vector<int> index_table() {
    auto small=exponent_list(2),large=exponent_list(4);
    require(small.size()==Degree2Count&&large.size()==Degree4Count,"monomial counts");
    std::vector<int> result;
    for (const auto& u:small) for (const auto& v:small) {
        Exponents sum{u[0]+v[0],u[1]+v[1],u[2]+v[2],u[3]+v[3]};
        int k=0;
        while (k<Degree4Count&&large[k]!=sum) ++k;
        require(k<Degree4Count,"monomial index");
        result.push_back(k);
    }
    return result;
}
void check(cudaError_t code,const char* action) {
    if (code!=cudaSuccess) {
        std::fprintf(stderr,"%s: %s\n",action,cudaGetErrorString(code));
        std::exit(1);
    }
}
template <typename T> T* allocate(size_t n) {
    T* ptr=nullptr;
    check(cudaMalloc(&ptr,n*sizeof(T)),"allocate");
    return ptr;
}
template <typename T> void copy(T* target,const std::vector<T>& source) {
    check(cudaMemcpy(target,source.data(),source.size()*sizeof(T),cudaMemcpyHostToDevice),"copy");
}

int main(int argc,char** argv) {
    require(argc==2,"usage: gram prepared.txt");
    std::ifstream in(argv[1]);
    std::string tag;
    int n=0,term_count=0,prime_count=0;
    in>>tag>>n>>term_count>>prime_count;
    require(bool(in)&&tag=="N39d"&&n>0&&n<=64&&term_count>=n&&term_count<=100000
            &&prime_count>=2&&prime_count<=16,"header");
    std::vector<int> offsets(n+1);
    for (auto& x:offsets) in>>x;
    require(bool(in)&&offsets.front()==0&&offsets.back()==term_count,"offset bounds");
    for (int i=0;i<n;++i)
        require(offsets[i+1]>offsets[i]&&offsets[i+1]-offsets[i]<=10000,"state sizes");
    std::vector<Pair> pairs;
    for (int i=0;i<n;++i) for (int j=i;j<n;++j) pairs.push_back({i,j});
    auto index=index_table();
    auto doff=allocate<int>(offsets.size());
    auto dterm=allocate<Term>(term_count);
    auto dpair=allocate<Pair>(pairs.size());
    auto didx=allocate<int>(index.size());
    auto dmom=allocate<Interval>(Degree4Count);
    auto dout=allocate<Interval>(pairs.size());
    copy(doff,offsets);
    copy(dpair,pairs);
    copy(didx,index);
    std::vector<Term> terms(term_count);
    std::vector<Interval> moments(Degree4Count),output(pairs.size());
    std::vector<uint32_t> used;
    std::puts("s,i,j,prime,lo_residue,hi_residue");
    for (int m=0;m<prime_count;++m) {
        uint32_t p=0;
        in>>p;
        require(bool(in)&&p>(1U<<30)&&p<(1U<<31)&&p%2==1,"modulus");
        for (auto q:used) require(p!=q,"duplicate modulus");
        used.push_back(p);
        for (auto& t:terms) {
            in>>t.a>>t.b>>t.c>>t.magnitude>>t.sign;
            require(bool(in)&&t.a>=0&&t.a<Degree2Count&&t.b>=0&&t.b<Degree2Count
                    &&t.c>=0&&t.c<Degree2Count&&t.magnitude<p&&(t.sign==1||t.sign==-1),"term");
        }
        copy(dterm,terms);
        for (auto label:Labels) {
            for (auto& v:moments) {
                in>>v.lo>>v.hi;
                require(bool(in)&&v.lo<p&&v.hi<p,"interval residue");
            }
            copy(dmom,moments);
            contract<<<pairs.size(),Threads>>>(doff,dterm,dpair,didx,dmom,p,dout);
            check(cudaGetLastError(),"contract");
            check(cudaMemcpy(output.data(),dout,output.size()*sizeof(Interval),cudaMemcpyDeviceToHost),"read");
            for (size_t k=0;k<pairs.size();++k) {
                auto pair=pairs[k]; auto value=output[k];
                std::printf("%s,%d,%d,%u,%u,%u\n",label,pair.i,pair.j,p,value.lo,value.hi);
            }
        }
    }
    std::string trailing;
    require(!(in>>trailing),"trailing data");
    check(cudaFree(dout),"free output");
    check(cudaFree(dmom),"free moments");
    check(cudaFree(didx),"free index");
    check(cudaFree(dpair),"free pairs");
    check(cudaFree(dterm),"free terms");
    check(cudaFree(doff),"free offsets");
}

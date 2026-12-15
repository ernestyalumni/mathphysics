// L2b. Deterministic cube powers. Exact two-limb accumulators, 60 fractional bits.
#include "cube.cuh"

namespace {
using s64=long long;
using limb=unsigned long long;
constexpr s64 Q=1LL<<60;
constexpr int block=128, K=81, nb=10;
struct Wide {limb lo,hi;};
struct Summary {Wide f,o;};
static_assert(sizeof(Wide)==16 && sizeof(Summary)==32,"output layout");
static_assert(sizeof(s64)==8,"host words");

__device__ inline Wide add(Wide a,Wide b) {
    limb lo=a.lo+b.lo;
    return {lo,a.hi+b.hi+(lo<a.lo)};
}
__device__ inline Wide multiply(s64 x,s64 y) {
    return {limb(x)*limb(y),limb(__mul64hi(x,y))};
}
__device__ inline Wide square(limb x) {
    return {x*x,__umul64hi(x,x)};
}
__device__ inline Wide scale(Wide x,limb h) {
    return {x.lo*h,x.hi*h+__umul64hi(x.lo,h)};
}
__device__ inline s64 rounded(Wide v) {
    // Add the half unit, minus one for negative inputs. Then take the
    // low 64 bits after a 60-bit right shift. Ties go away from zero.
    v=add(v,{(limb(1)<<59)-(v.hi>>63),0});
    return s64((v.hi<<4)|(v.lo>>60));
}
__device__ inline limb magnitude(s64 x) {
    return x<0?limb(-x):limb(x);
}
struct Data {
    u32 n,m,count,a,h,l;
    const u32 *offset,*src,*reps,*rows,*groups,*boundary;
    const s64 *C,*weights;
};
__global__ void seed(Data d,s64* v) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t<d.count) v[d.reps[t]*d.count+t]=Q;
}
__global__ void step(Data d,const s64* v,s64* z) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=d.n*d.count) return;
    int i=t/d.count, b=t%d.count;
    Wide sum={};
    for(int p=d.offset[i];p<d.offset[i+1];++p)
        sum=add(sum,multiply(d.C[p],v[d.src[p]*d.count+b]));
    z[t]=rounded(sum);
}
__global__ void record(Data d,int k,const s64* v,Summary* output) {
    int col=blockIdx.x;
    Wide f={},o={};
    for(int h=threadIdx.x;h<d.h;h+=blockDim.x) {
        int a=d.groups[h],b=d.groups[h+1];
        limb sum=0;
        for(int i=a;i<b;++i) {
            limb x=magnitude(v[d.boundary[i]*d.count+col]);
            f=add(f,square(x));
            sum+=x;
        }
        o=add(o,scale(square(sum),48/(b-a)));
    }
    __shared__ Summary s[block];
    int i=threadIdx.x;
    s[i]={f,o};
    __syncthreads();
    for(int m=block/2;m;m/=2) {
        if(i<m) {
            s[i].f=add(s[i].f,s[i+m].f);
            s[i].o=add(s[i].o,s[i+m].o);
        }
        __syncthreads();
    }
    if(i==0) output[col*(K+1)+k]=s[0];
}
__global__ void collect(Data d,int k,const s64* v,s64* Z) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=d.count*d.a) return;
    int i=t%d.a, b=t/d.a;
    s64 z=v[d.rows[i]*d.count+b];
    for(int r=0;r<nb;++r) {
        s64 w=d.weights[r*(K+1)+k];
        if(w) Z[(b*nb+r)*d.a+i]+=rounded(multiply(z,w));
    }
}
template<class T> vector<T> read_vector(FILE* f,size_t n) {
    vector<T> v(n);
    check(std::fread(v.data(),sizeof(T),n,f)==n,"read vector");
    return v;
}
static Data input(const char* p,int num) {
    FILE* f=std::fopen(p,"rb");
    check(f,"open data");
    auto head=read_vector<u32>(f,8);
    auto n=head[0],m=head[1],g=head[2],a=head[3],h=head[4],l=head[5];
    check((n==99784 || n==294741 || n==798849) && m<27000000 &&
          (a==8168 || a==30388) && n>=a+l && h<=l && g<=1024 &&
          head[6]==K && head[7]==nb && num>=0 && u32(num)<=g,"dimensions");
    auto offset=read_vector<u32>(f,n+1);
    auto src=read_vector<u32>(f,m);
    auto C=read_vector<s64>(f,m);
    auto reps=read_vector<u32>(f,g);
    auto rows=read_vector<u32>(f,a);
    auto groups=read_vector<u32>(f,h+1);
    auto boundary=read_vector<u32>(f,l);
    auto weights=read_vector<s64>(f,nb*(K+1));
    check(std::fgetc(f)==EOF && !std::ferror(f) && !std::fclose(f),"input end");
    check(offset[0]==0 && offset[n]==m && groups[0]==0 && groups[h]==l,"offset endpoints");
    for(u32 i=0;i<n;++i) check(offset[i+1]-offset[i]<=96,"CSR offsets");
    for(u32 i=0;i<h;++i) {
        u32 d=groups[i+1]-groups[i];
        check(d && 48%d==0,"group");
    }
    for(u32 j=0;j<m;++j) check(src[j]<n && -Q<=C[j] && C[j]<=Q,"matrix index");
    for(auto j:reps) check(j<n,"column");
    for(auto j:rows) check(j<n,"row");
    for(auto j:boundary) check(j<n,"shell");
    for(auto x:weights) check(x>=0 && x<=Q,"weights");
    return {n,m,num?u32(num):g,a,h,l,send_device(offset),send_device(src),send_device(reps),
            send_device(rows),send_device(groups),send_device(boundary),send_device(C),
            send_device(weights)};
}
static void batch(Data d,FILE* f) {
    size_t cols=d.count;
    s64 *v=reserve_device<s64>(d.n*cols), *y=reserve_device<s64>(d.n*cols);
    auto S=reserve_device<Summary>(cols*(K+1));
    auto Z=reserve_device<s64>(cols*nb*d.a);
    CUDA(cudaMemset(v,0,d.n*cols*sizeof(s64)));
    CUDA(cudaMemset(Z,0,cols*nb*d.a*sizeof(s64)));
    seed<<<(cols+block-1)/block,block>>>(d,v);
    for(int k=0;k<=K;k++) {
        record<<<cols,block>>>(d,k,v,S);
        collect<<<(cols*d.a+block-1)/block,block>>>(d,k,v,Z);
        if(k<K) {
            step<<<(cols*d.n+block-1)/block,block>>>(d,v,y);
            std::swap(v,y);
        }
        CUDA(cudaGetLastError());
    }
    CUDA(cudaDeviceSynchronize());
    vector<Summary> h(K+1);
    vector<s64> z(nb*d.a);
    for(size_t b=0;b<cols;b++) {
        fetch(h,S+b*(K+1));
        fetch(z,Z+b*nb*d.a);
        check(std::fwrite(h.data(),sizeof(Summary),h.size(),f)==h.size(),"write squares");
        check(std::fwrite(z.data(),sizeof(s64),z.size(),f)==z.size(),"write columns");
    }
    CUDA(cudaFree(v)); CUDA(cudaFree(y)); CUDA(cudaFree(S)); CUDA(cudaFree(Z));
}
static void act(const char* in,const char* out,int ncol) {
    auto d=input(in,ncol);
    std::fprintf(stderr,"columns %u rows %u exit orbits %u\n",d.count,d.a,d.h);
    FILE* f=std::fopen(out,"wbx");
    check(f,"output");
    constexpr u32 limit=96;
    for(u32 first=0;first<d.count;first+=limit) {
        Data shard=d;
        shard.count=std::min(d.count-first,limit);
        shard.reps+=first;
        batch(shard,f);
    }
    check(std::fclose(f)==0,"output end");
}
}
int main(int argc,char** argv) {
    check(argc==5,"evolve input output count GPU");
    select_card(argv[4]);
    act(argv[1],argv[2],std::atoi(argv[3]));
    CUDA(cudaDeviceReset());
}

// Connected SU(2) electric ranks through total twice-spin twelve.
// Enumerate cyclic walks on CUDA, deduplicate bond lists on the host,
// and evaluate each tuple of local Clebsch-Gordan recursions on CUDA.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

using u8=uint8_t;
using u16=uint16_t;
using u32=uint32_t;
using u64=uint64_t;
constexpr int K=12;
constexpr int batch=1<<21;
constexpr size_t cap=16'000'000;

static void check(cudaError_t e){
    if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));
}
static void demand(bool ok,const char *s){
    if(!ok)throw std::runtime_error(s);
}
template<class T> struct Device{
    T *p=nullptr;
    explicit Device(int n){check(cudaMalloc(&p,n*sizeof(T)));}
    Device(const Device&)=delete;
    ~Device(){if(p)cudaFree(p);}
};

struct Key {
    u16 e[K];
    bool operator<(const Key& y) const{
        return std::lexicographical_compare(e,e+K,y.e,y.e+K);
    }
    bool operator==(const Key& y) const{
        return std::equal(e,e+K,y.e);
    }
};
struct Data { u64 profile; u32 rank; u8 flux,v; };
static_assert(sizeof(Key)==2*K,"unexpected padding");

__global__ void generate(int L,int n,u32 offset,u32 count,Key *out,u32 *freq){
    u32 h=blockIdx.x*blockDim.x+threadIdx.x;
    if(h>=count)return;
    u32 code=h+offset;
    int first=code%6;
    code/=6;
    int last=first;
    int x[3]={};
    x[first>>1]=(first&1) ? -1:1;
    u64 moves=first;
    for(int j=1;j<n;j++){
        last=((last^1)+1+code%5)%6;
        code/=5;
        x[last>>1]+=(last&1) ? -1:1;
        moves|=u64(last)<<(3*j);
    }
    if(first==(last^1) || x[0]%L || x[1]%L || x[2]%L)return;
    // Flux by the displacement of the lifted walk, before reducing mod L.
    int flux=0;
    for(int a=0;a<3;a++)flux|=(abs(x[a]/L)&1)<<a;
    atomicAdd(freq+1+flux,1u);
    u32 r=atomicAdd(freq,1u); // never exceeds the candidate batch
    Key k{};
    x[0]=x[1]=x[2]=0;
    for(int j=0;j<n;j++){
        int dir=moves&7;
        moves>>=3;
        int a=dir>>1;
        if(dir&1)x[a]=(x[a]==0 ? L-1:x[a]-1);
        int e=3*(x[0]+L*(x[1]+L*x[2]))+a;
        if(!(dir&1))x[a]=(x[a]+1==L ? 0:x[a]+1);
        int l=j;
        while(l && k.e[l-1]>e){
            k.e[l]=k.e[l-1];
            l--;
        }
        k.e[l]=u16(e);
    }
    out[r]=k;
}

__device__ bool insert_vertex(int *v,int &nv,int x){
    for(int i=0;i<nv;i++)if(v[i]==x)return true;
    if(nv>=K)return false;
    v[nv++]=x;
    return true;
}

__global__ void fuse(int L,int n,u32 count,const Key *keys,Data *out){
    u32 h=blockIdx.x*blockDim.x+threadIdx.x;
    if(h>=count)return;
    // A zero row denotes any failed guard. Every admissible row is positive.
    out[h]=Data{};
    Key k=keys[h];
    int from[K],to[K],label[K],vs[K],nv=0,ne=0;
    u64 p=0;
    int f=0;
    for(int j=0;j<n;){
        int end=j+1;
        while(end<n && k.e[end]==k.e[j])end++;
        int i=end-j;
        int e=k.e[j],a=e%3,v=e/3,step=(a==0 ? 1:a==1 ? L:L*L);
        bool seam=(v/step)%L==L-1;
        int w=v+(seam ? 1-L:1)*step;
        if(seam && i%2)f^=1<<a;
        if(!insert_vertex(vs,nv,v) || !insert_vertex(vs,nv,w))return;
        from[ne]=v;
        to[ne]=w;
        label[ne++]=i;
        p+=u64(1)<<(4*(i-1));
        j=end;
    }
    u64 total=1;
    for(int z=0;z<nv;z++){
        u32 ways[K+1]={};
        ways[0]=1;
        int order=0;
        for(int j=0;j<ne;j++)if(from[j]==vs[z] || to[j]==vs[z]){
            int i=label[j];
            if(order+i>n)return;
            u32 next[K+1]={};
            for(int a=order%2;a<=order;a+=2)if(ways[a]){
                for(int b=abs(a-i);b<=a+i;b+=2)next[b]+=ways[a];
            }
            order+=i;
            for(int a=0;a<=order;a++)ways[a]=next[a];
        }
        if(!ways[0] || order%2 || order<2)return;
        total*=ways[0];
        if(total>(1u<<(2*n)))return;
    }
    out[h]=Data{p,u32(total),u8(f),u8(nv)};
}

static void write_record(std::ofstream& raw,int L,int n,const Key& k,Data a){
    unsigned char buf[8+2*K]={u8(L),u8(n),a.flux,a.v};
    for(int i=0;i<n;i++){
        buf[4+2*i]=k.e[i]&255;
        buf[5+2*i]=k.e[i]>>8;
    }
    for(int i=0;i<4;i++)buf[4+2*n+i]=(a.rank>>(8*i))&255;
    raw.write(reinterpret_cast<const char*>(buf),8+2*n);
}

static void process(int L,int n,std::ofstream& raw,
                    Key *device,Data *values,u32 *freq){
    std::array<u64,8> walks{};
    u32 limit=6;
    for(int i=1;i<n;i++)limit*=5;
    std::vector<Key> keys;
    keys.reserve(std::min<size_t>(cap,limit));
    for(u32 i=0;i<limit;i+=batch){
        u32 m=std::min<u32>(batch,limit-i);
        check(cudaMemset(freq,0,9*sizeof(u32)));
        generate<<<(m+255)/256,256>>>(L,n,i,m,device,freq);
        check(cudaGetLastError());
        u32 cnt[9];
        check(cudaMemcpy(cnt,freq,sizeof(cnt),cudaMemcpyDeviceToHost));
        u64 s=0;
        for(int j=0;j<8;j++){
            walks[j]+=cnt[1+j];
            s+=cnt[1+j];
        }
        size_t start=keys.size();
        demand(s==cnt[0] && s<=m && start+s<=cap,"count or memory guard");
        keys.resize(start+s);
        if(s)check(cudaMemcpy(keys.data()+start,device,s*sizeof(Key),cudaMemcpyDeviceToHost));
    }
    for(int f=0;f<8;f++)std::cout<<"w "<<L<<" "<<n<<" "<<f<<" "<<walks[f]<<"\n";
    size_t all=keys.size();
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    std::cerr<<"side "<<L<<" degree "<<n<<" rooted walks "<<all<<" keys "<<keys.size()<<"\n";
    demand(!keys.empty(),"empty set");
    using Group=std::tuple<int,int,u64>;
    std::map<Group,std::pair<u64,u64>> groups;
    std::vector<Data> rows(keys.size());
    for(size_t i=0;i<keys.size();i+=batch){
        u32 m=std::min<size_t>(batch,keys.size()-i);
        check(cudaMemcpy(device,keys.data()+i,m*sizeof(Key),cudaMemcpyHostToDevice));
        fuse<<<(m+127)/128,128>>>(L,n,m,device,values);
        check(cudaGetLastError());
        check(cudaMemcpy(rows.data()+i,values,m*sizeof(Data),cudaMemcpyDeviceToHost));
    }
    for(size_t j=0;j<keys.size();j++){
        Data a=rows[j];
        demand(a.rank>0 && a.flux<8 && a.v>=4 && a.v<=n && a.profile,"vertex fusion");
        auto& bin=groups[Group{int(a.flux),int(a.v),a.profile}];
        bin.first++;
        bin.second+=a.rank;
        write_record(raw,L,n,keys[j],a);
    }
    demand(raw.good(),"binary output");
    for(auto const& x:groups){
        auto [f,v,p]=x.first;
        std::cout<<"r "<<L<<" "<<n<<" "<<f<<" "<<v<<" "<<p<<" "
                 <<x.second.first<<" "<<x.second.second<<"\n";
    }
    if(n<=8){
        for(size_t j=0;j<keys.size();j++){
            auto a=rows[j];
            std::cout<<"k "<<L<<" "<<n<<" "<<int(a.flux)<<" "<<int(a.v)<<" "
                     <<a.profile<<" "<<a.rank;
            for(int b=0;b<n;b++)std::cout<<" "<<keys[j].e[b];
            std::cout<<"\n";
        }
    }
    demand(std::cout.good(),"text output");
}

int main(int argc,char **argv){
    try{
        demand(argc==3,"usage: circuits binary-output expected-GPU-substring");
        int count=0,dev=-1;
        check(cudaGetDeviceCount(&count));
        for(int q=0;q<count;q++){
            cudaDeviceProp prop{};
            check(cudaGetDeviceProperties(&prop,q));
            if(std::string(prop.name).find(argv[2])!=std::string::npos){
                demand(dev==-1,"ambiguous GPU");
                std::cerr<<prop.name<<"\n";
                dev=q;
            }
        }
        demand(dev>=0,"registered GPU not found");
        check(cudaSetDevice(dev));
        std::ofstream raw(argv[1],std::ios::binary);
        demand(raw.good(),"binary output open");
        Device<Key> keys(batch);
        Device<Data> values(batch);
        Device<u32> freq(9);
        for(int L:{4,6,8,10,12,14})for(int n:{4,6,8,10,12})
            process(L,n,raw,keys.p,values.p,freq.p);
        raw.close();
        std::cout.flush();
        demand(raw.good() && std::cout.good(),"stream close");
        return 0;
    }catch(const std::exception& e){
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}

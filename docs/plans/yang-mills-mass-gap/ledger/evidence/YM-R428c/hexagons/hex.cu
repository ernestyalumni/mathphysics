// C7d-1. Exact SU(2) face powers in 14 prime fields using the K5c1 graph.
#include "cube.cuh"

namespace {
constexpr int columns=7, rows=23, depth=10, threads=128;
constexpr u64 D=420ULL*420*420*420;
struct Move { int from, num; unsigned den; };
struct Field { u64 reciprocal; u32 p, step; u32 inverse[2402]; };
__constant__ Field F;
__constant__ int boundary[rows];

__device__ inline u32 modfield(u64 x) {
    u64 q=__umul64hi(static_cast<unsigned long long>(x),
                     static_cast<unsigned long long>(F.reciprocal));
    u64 r=x-q*F.p;
    return u32(r>=F.p?r-F.p:r);
}
__global__ void weights(const Move* links,int m,u32* w) {
    int e=blockIdx.x*blockDim.x+threadIdx.x;
    if(e>=m) return;
    Move a=links[e];
    u32 x=modfield(u64(F.step)*F.inverse[a.den]);
    u32 val=modfield(u64(x)*(a.num<0?u64(-static_cast<long long>(a.num)):u64(a.num)));
    w[e]=(a.num<0 && val)?F.p-val:val;
}
__global__ void next_vector(int n,const int* ptr,const Move* links,const u32* w,
                            const u32* z,u32* ans) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    int start=blockIdx.y*n;
    u64 sum=0;
    for(int e=ptr[i];e<ptr[i+1];++e) {
        sum+=modfield(u64(w[e])*z[start+links[e].from]);
    }
    ans[start+i]=modfield(sum);
}
__global__ void record(int n,int step,const u32* z,u32* series) {
    int a=threadIdx.x, b=blockIdx.x;
    if(a<rows) series[(step*columns+b)*rows+a]=z[b*n+boundary[a]];
}
static bool prime(u32 p) {
    for(u32 i=2;i<=p/i;++i) if(p%i==0) return false;
    return true;
}
static void select_prime(u32 p) {
    Field a={};
    a.p=p; a.reciprocal=~u64(0)/p; a.step=D%p;
    a.inverse[1]=1;
    for(u32 j=2;j<=2401;++j) a.inverse[j]=p-u32(u64(p/j)*a.inverse[p%j]%p);
    CUDA(cudaMemcpyToSymbol(F,&a,sizeof(a)));
}
static vector<int> select_rows(const vector<u64>& states) {
    vector<u64> list{0};
    for(int f=0;f<6;++f) list.push_back(faceword(f));
    for(int f=0;f<6;++f) for(int g=f+1;g<6;++g)
        if(f/2!=g/2) list.push_back(faceword(f)^faceword(g));
    for(int g:{2,3}) for(int h:{4,5})
        list.push_back(faceword(0)^faceword(g)^faceword(h));
    check(list.size()==rows,"number of boundaries");
    vector<int> ids;
    for(auto w:list) {
        auto it=std::find(states.begin(),states.end(),w);
        check(it!=states.end(),"unknown boundary");
        check(degree(w)==(ids.empty()?0:(ids.size()<columns?4:6)),"degree");
        int j=it-states.begin();
        check(std::find(ids.begin(),ids.end(),j)==ids.end(),"repeated boundary");
        ids.push_back(j);
    }
    CUDA(cudaMemcpyToSymbol(boundary,ids.data(),rows*sizeof(int)));
    return ids;
}
static void run(const char* path) {
    FILE* f=std::fopen(path,"rb");
    check(f,"graph");
    u64 n;
    check(std::fread(&n,8,1,f)==1 && n==30388,"number of words");
    vector<u64> labels(n);
    check(std::fread(labels.data(),8,n,f)==n,"label data");
    vector<Entry> records(687912);
    check(std::fread(records.data(),sizeof(Entry),records.size(),f)==records.size(),"edges");
    check(std::fgetc(f)==EOF && !std::ferror(f) && std::fclose(f)==0,"graph EOF");
    std::sort(records.begin(),records.end(),[](Entry a,Entry b){
        return a.dst<b.dst || (a.dst==b.dst && a.src<b.src);
    });
    auto marks=select_rows(labels);
    vector<int> ptr(n+1);
    vector<Move> links;
    for(auto a:records) {
        check(a.src<n && a.dst<n && a.den && a.den<=2401 && D%a.den==0,"move");
        ptr[a.dst+1]++;
        links.push_back({int(a.src),a.num,a.den});
    }
    for(unsigned i=1;i<ptr.size();++i) {
        check(ptr[i]<=96,"maximum neighbors");
        ptr[i]+=ptr[i-1];
    }
    vector<u32> seed(columns*n);
    for(int i=0;i<columns;++i) seed[i*n+marks[i]]=1;
    auto adj=send_device(links);
    auto offsets=send_device(ptr);
    int m=links.size();
    u32* w=reserve_device<u32>(m);
    u32* z=reserve_device<u32>(n*columns);
    u32* next=reserve_device<u32>(n*columns);
    vector<u32> out((depth+1)*columns*rows);
    auto results=reserve_device<u32>(out.size());
    int count=0;
    for(u32 p=1000000007;count<14;p+=2) if(prime(p)) {
        ++count;
        check(p<1100000000,"prime range");
        select_prime(p);
        weights<<<(m+threads-1)/threads,threads>>>(adj,m,w);
        CUDA(cudaGetLastError());
        CUDA(cudaMemcpy(z,seed.data(),n*columns*sizeof(u32),cudaMemcpyHostToDevice));
        for(int l=0;l<=depth;++l) {
            record<<<columns,32>>>(n,l,z,results);
            if(l<depth) {
                next_vector<<<dim3((n+threads-1)/threads,columns),threads>>>
                    (n,offsets,adj,w,z,next);
                std::swap(z,next);
            }
            CUDA(cudaGetLastError());
        }
        fetch(out,results);
        int at=0;
        for(int l=0;l<=depth;++l) for(int b=0;b<columns;++b) for(int a=0;a<rows;++a)
            std::printf("%u %d %d %d %u\n",p,l,b,a,out[at++]);
        check(std::fflush(stdout)==0,"output");
    }
}
}
int main(int argc,char** argv) {
    check(argc==3,"hex graph device");
    select_card(argv[2]);
    run(argv[1]);
    CUDA(cudaDeviceReset());
}

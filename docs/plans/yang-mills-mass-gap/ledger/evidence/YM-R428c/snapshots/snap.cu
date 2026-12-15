// K5c6a. Exact symmetry-projected snapshot forms in 36 prime fields.
// The device field, graph metric and shared-memory reduction adapt K5c4a.
#include "cube.cuh"

namespace {
constexpr int block=128, cols=80, pairs=1240;
struct Word { u32 limb[8]; };
static_assert(sizeof(Word)==32,"signed coefficient words");
struct State { int K,cap; };
struct Move { int source,num,den; };
struct Matrix {
    int n,m,d;
    const State* state;
    const int* offset;
    const Move* edge;
    const u64* words;
    const Word* columns;
    u32* weight;
    u32* metric;
};
struct Field {
    u64 reciprocal;
    u32 p,R0,D;
    u32 inv[2402];
};
__constant__ Field F;
__constant__ int2 ips[pairs];

__device__ inline u32 remp(u64 x) {
    // floor(2^64/p) is exact since p is odd. Quotient underestimates by at most one.
    u64 q=__umul64hi(static_cast<unsigned long long>(x),
                     static_cast<unsigned long long>(F.reciprocal));
    u64 r=x-q*F.p;
    return u32(r>=F.p?r-F.p:r);
}
__device__ inline u32 prod(u32 x,u32 y) { return remp(u64(x)*y); }
__device__ inline u32 reduce_signed(long long x) {
    if (x>=0) return remp(u64(x));
    u32 v=remp(u64(-x));
    return v?F.p-v:0;
}
__global__ void update_field(Matrix A) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<A.m) {
        Move e=A.edge[i];
        A.weight[i]=prod(F.D,prod(reduce_signed(e.num),F.inv[e.den]));
    }
    if(i>=A.n) return;
    u64 w=A.words[i];
    u32 ratio=1;
    for(int e=0;e<12;e++) ratio=prod(ratio,1+label(w,e));
    for(int v=0;v<8;v++) {
        int d[3]={label(w,edge(v,0)),label(w,edge(v,1)),label(w,edge(v,2))};
        int h=(d[0]+d[1]+d[2])/2;
        for(int j=2;j<=h+1;j++) ratio=prod(ratio,F.inv[j]);
        for(int a=0;a<3;a++)
            for(int j=2;j<=h-d[a];j++) ratio=prod(ratio,F.inv[j]);
    }
    A.metric[i]=prod(F.R0,ratio);
}

__global__ void unpack(Matrix A,u32* X) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=A.n*cols) return;
    Word w=A.columns[i];
    // Horner in base 2^32 with the initial sign extension.
    u32 value=(w.limb[7]>>31)?F.p-1:0;
    for(int j=7;j>=0;j--) value=remp((u64(value)<<32)+w.limb[j]);
    X[i]=value;
}

__global__ void apply(Matrix A,const u32* X,u32* SX,int cap) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=A.n) return;
    int off=blockIdx.y*A.n;
    u64 sum=0;
    if(A.state[i].cap<=cap) {
        for(int e=A.offset[i];e<A.offset[i+1];e++) {
            int j=A.edge[e].source;
            if(A.state[j].cap<=cap) sum+=prod(A.weight[e],X[off+j]);
        }
    }
    SX[off+i]=remp(sum);
}

__global__ void forms(Matrix A,const u32* X,const u32* SX,uint3* ans,int cap) {
    int b=blockIdx.x;
    int2 ij=ips[b];
    u64 g=0,k=0,s=0;
    for(int t=threadIdx.x;t<A.n;t+=block) {
        if(A.state[t].cap>cap) continue;
        u32 x=X[ij.x*A.n+t];
        if(!x) continue;
        u32 w=prod(A.metric[t],x);
        u32 dot=prod(w,X[ij.y*A.n+t]);
        g+=dot; k+=u64(A.state[t].K)*dot;
        s+=prod(w,SX[ij.y*A.n+t]);
    }
    __shared__ u64 G[block],K[block],S[block];
    int i=threadIdx.x;
    G[i]=g; K[i]=k; S[i]=s;
    __syncthreads();
    for(int step=block/2;step;step/=2) {
        if(i<step) { G[i]+=G[i+step]; K[i]+=K[i+step]; S[i]+=S[i+step]; }
        __syncthreads();
    }
    if(!i) ans[b]=make_uint3(remp(G[0]),remp(K[0]),remp(S[0]));
}

static bool prime(u32 p) {
    for(u32 i=2;i<=p/i;i++) if(p%i==0) return false;
    return true;
}
static void select_field(u32 p) {
    Field a={};
    a.p=p; a.reciprocal=~u64(0)/p;
    a.inv[1]=1;
    for(u32 i=2;i<=2401;i++) a.inv[i]=p-u32(u64(p/i)*a.inv[p%i]%p);
    a.D=1;
    for(int r=0;r<4;r++) a.D=u32(u64(a.D)*420%p);
    a.R0=1;
    for(int v=0;v<8;v++)
        for(int h:{10,6,6,6})
            for(int i=2;i<=h;i++) a.R0=u32(u64(a.R0)*i%p);
    CUDA(cudaMemcpyToSymbol(F,&a,sizeof(a)));
}

static vector<Matrix> graphs(const char* graph,const char* columns) {
    FILE* f=std::fopen(graph,"rb");
    check(f,"graph");
    u64 n;
    check(std::fread(&n,8,1,f)==1 && n==30388,"number of words");
    vector<u64> labels(n);
    check(std::fread(labels.data(),8,n,f)==n,"label data");
    vector<Entry> rows(687912);
    check(std::fread(rows.data(),sizeof(Entry),rows.size(),f)==rows.size(),"edges");
    check(std::fgetc(f)==EOF && !std::ferror(f) && std::fclose(f)==0,"graph EOF");
    std::sort(rows.begin(),rows.end(),[](Entry a,Entry b){
        return a.dst<b.dst || (a.dst==b.dst && a.src<b.src);
    });
    vector<Matrix> out;
    FILE* t=std::fopen(columns,"rb");
    check(t,"input");
    for(int d:{12,16,20}) {
        vector<int> ix(n,-1);
        vector<State> states;
        vector<u64> words;
        for(unsigned j=0;j<n;j++) if(degree(labels[j])<=d) {
            ix[j]=int(words.size());
            u64 w=labels[j];
            int cap=0,h=energy2(w);
            for(int i=0;i<12;i++) cap=std::max(cap,label(w,i));
            check(4*cap<=d && !(h%2) && h<=192,"word bounds");
            states.push_back({h/2,cap});
            words.push_back(w);
        }
        u32 head[2];
        check(std::fread(head,4,2,t)==2 && head[0]==u32(d) && head[1]==words.size(),"cut header");
        vector<Word> values(cols*words.size());
        check(std::fread(values.data(),sizeof(Word),values.size(),t)==values.size(),"columns");
        vector<int> ptr(words.size()+1);
        vector<Move> links;
        for(auto e:rows) {
            check(e.src<n && e.dst<n && e.den && e.den<=2401,"entry");
            if(ix[e.src]<0 || ix[e.dst]<0) continue;
            links.push_back({ix[e.src],int(e.num),int(e.den)});
            ptr[1+ix[e.dst]]++;
        }
        for(size_t j=1;j<ptr.size();j++) {
            check(ptr[j]<=96,"maximum neighbors");
            ptr[j]+=ptr[j-1];
        }
        out.push_back({int(words.size()),int(links.size()),d,send_device(states),
                       send_device(ptr),send_device(links),send_device(words),send_device(values),
                       reserve_device<u32>(links.size()),reserve_device<u32>(words.size())});
    }
    check(std::fgetc(t)==EOF && !std::ferror(t) && std::fclose(t)==0,"input EOF");
    return out;
}
static void run(const char* path,const char* file,int count) {
    vector<int2> keys;
    for(int i=0;i<cols;i++) for(int j=i;j<cols;j++)
        if(i%4==j%4 || (i%4<2 && j%4<2)) keys.push_back(make_int2(i,j));
    check(keys.size()==pairs,"form keys");
    CUDA(cudaMemcpyToSymbol(ips,keys.data(),keys.size()*sizeof(int2)));
    auto data=graphs(path,file);
    int n=data.back().n;
    check(n==8168,"largest graph");
    u32 *X=reserve_device<u32>(n*cols), *SX=reserve_device<u32>(n*cols);
    uint3* out=reserve_device<uint3>(5*pairs);
    vector<uint3> host(5*pairs);
    int used=0;
    for(u32 p=1000000007;used<count;p+=2) if(prime(p)) {
        ++used;
        check(p<1100000000,"modular bounds");
        select_field(p);
        for(auto A:data) {
            check(A.n<=n && A.n<A.m,"size");
            update_field<<<(A.m+block-1)/block,block>>>(A);
            unpack<<<(A.n*cols+block-1)/block,block>>>(A,X);
            CUDA(cudaGetLastError());
            for(int cap=1;cap<=5;cap++) {
                apply<<<dim3((A.n+block-1)/block,cols),block>>>(A,X,SX,cap);
                forms<<<pairs,block>>>(A,X,SX,out+pairs*(cap-1),cap);
                CUDA(cudaGetLastError());
            }
            fetch(host,out);
            for(int cap=1;cap<=5;cap++) for(int j=0;j<pairs;j++) {
                uint3 v=host[(cap-1)*pairs+j];
                std::printf("%u %d %d %d %d %u %u %u\n",p,A.d,cap,keys[j].x,keys[j].y,
                            v.x,v.y,v.z);
            }
        }
        check(std::fflush(stdout)==0,"stream write");
        if(used==1 || !(used%12)) std::fprintf(stderr,"fields %d/%d\n",used,count);
    }
    CUDA(cudaFree(X)); CUDA(cudaFree(SX)); CUDA(cudaFree(out));
    for(auto A:data) {
        CUDA(cudaFree(A.weight)); CUDA(cudaFree(A.metric));
        CUDA(cudaFree(const_cast<u64*>(A.words)));
        CUDA(cudaFree(const_cast<Word*>(A.columns)));
        CUDA(cudaFree(const_cast<State*>(A.state)));
        CUDA(cudaFree(const_cast<int*>(A.offset)));
        CUDA(cudaFree(const_cast<Move*>(A.edge)));
    }
}
}
int main(int argc,char** argv) {
    check(argc==5,"snap GRAPH PACKED DEVICE N");
    select_card(argv[3]);
    int count=std::atoi(argv[4]);
    check(count==1 || count==36,"pilot or complete");
    run(argv[1],argv[2],count);
}

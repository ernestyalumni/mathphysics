// K5c4a. Exact modular open-cube trial forms from local recurrences.
#include "cube.cuh"
#include <climits>
#include <string>

namespace {
constexpr int block=128, orders=6, sectors=4;
constexpr int cols=orders*sectors, pairs=120;
constexpr int pathden=11232;
struct State { int K,degree,cap,seed; };
struct Move { int source,face,num,den; };
struct Matrix {
    int n;
    const State* state;
    const int* offset;
    const Move* edge;
    u32* weight;
    u32* metric;
};
struct Field {
    u64 reciprocal;
    u32 p,inv1152,inv11232;
    u32 inv[2402];
};
__constant__ Field F;
__constant__ int marks[7];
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
__device__ inline int sign(int s,int f) {
    if (s==0) return f==6;
    if (f<0 || f>5) return 0;
    if (s==1) return 1;
    if (s==2) return (f<2)-(f==2 || f==3);
    return (f==0)-(f==1);
}
__device__ inline int length2(int s) { return s==0?1:(s==1?6:(s==2?4:2)); }

__global__ void update_field(Matrix A,const u64* words,int m) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<m) {
        Move e=A.edge[i];
        A.weight[i]=prod(reduce_signed(e.num),F.inv[e.den]);
    }
    if(i>=A.n) return;
    u64 w=words[i];
    u32 ratio=1;
    for(int e=0;e<12;e++) ratio=prod(ratio,1+label(w,e));
    for(int v=0;v<8;v++) {
        int d[3]={label(w,edge(v,0)),label(w,edge(v,1)),label(w,edge(v,2))};
        int h=(d[0]+d[1]+d[2])/2;
        for(int j=2;j<=h+1;j++) ratio=prod(ratio,F.inv[j]);
        for(int a=0;a<3;a++)
            for(int j=2;j<=h-d[a];j++) ratio=prod(ratio,F.inv[j]);
    }
    A.metric[i]=ratio;
}

__global__ void seeds(Matrix A,u32* X,u32* individual) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=A.n) return;
    int seed=A.state[i].seed;
    for(int s=0;s<4;s++) X[s*A.n+i]=reduce_signed(sign(s,seed));
    if(individual) for(int k=0;k<7;k++)
        individual[k*A.n+i]=(seed==(k?k-1:6));
}

// Return S on columns, optionally projected on both sides.
__global__ void apply_s(Matrix A,const u32* X,u32* Y,int cap,int source_degree) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=A.n) return;
    int col=blockIdx.y, off=col*A.n;
    int deg=source_degree>=0?source_degree:4*(col/4+1);
    u64 result=0;
    if(A.state[k].cap<=cap && A.state[k].degree<=deg+4) {
        for(int e=A.offset[k];e<A.offset[k+1];e++) {
            int j=A.edge[e].source;
            if(A.state[j].cap<=cap) result+=prod(A.weight[e],X[off+j]);
        }
    }
    Y[off+k]=remp(result);
}

__global__ void low_block(int n,const u32* SX,u32* PMX,int count) {
    int s=threadIdx.x%4,t=threadIdx.x/4;
    if(s>=count || t>=count) return;
    long long dot=0;
    for(int j=0;j<7;j++)
        dot+=static_cast<long long>(sign(t,j))*SX[s*n+marks[j]];
    PMX[t*4+s]=prod(reduce_signed(dot),F.inv[2*length2(t)]);
}

// One of the global graph or vacuum-only Sylvester recursions.
__global__ void sylvester(Matrix A,u32* X,const u32* SX,const u32* PMX,
                          int order,bool vacuum) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=A.n) return;
    int s=blockIdx.y;
    int k=A.state[i].K,energy=s?6:0, count=vacuum?1:4;
    u32 val=0;
    if(k>(vacuum?0:6)) {
        long long sum=prod(F.inv[2],SX[s*A.n+i]);
        for(int l=1;l<order;l++) for(int t=0;t<count;t++) {
            if((t>=2 || s>=2) && t!=s) continue;
            sum-=prod(X[(4*l+t)*A.n+i],PMX[16*(order-1-l)+4*t+s]);
        }
        val=prod(reduce_signed(sum),F.inv[k-energy]);
    }
    X[(4*order+s)*A.n+i]=val;
}
__global__ void mark_vacuum(Matrix A,u32* V) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=A.n) return;
    int s=1+blockIdx.y;
    long long sum=0;
    for(int e=A.offset[i];e<A.offset[i+1];e++) {
        Move p=A.edge[e];
        sum+=static_cast<long long>(sign(s,p.face))*prod(A.weight[e],V[p.source]);
    }
    V[s*A.n+i]=reduce_signed(sum);
}

// For an ordered path i->j->k through distinct adjacent faces, the coefficient
// of g2 is [1+4(2K_j-K_i-K_k)]/11232, after summing both orders.
// For repeated faces use (I-X_f^2)/1152 with a common sign on the difference.
__global__ void exponential(Matrix A,const u32* prev,const u32* older,u32* out,
                            int order,bool reverse) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=A.n) return;
    int s=blockIdx.y, m=s*A.n;
    bool touch=(reverse && s>0);
    int opposite=(s-1)^1, limit=4*(order+(s!=0));
    out[m+k]=0;
    if(A.state[k].degree>limit) return;
    long long g1=0,repeat=0,adj=0;
    if(order>=2) repeat=static_cast<long long>(touch?-4:6)*older[m+k];
    for(int e=A.offset[k];e<A.offset[k+1];e++) {
        Move w=A.edge[e];
        int j=w.source;
        if(A.state[j].degree>limit-4) continue;
        int first=touch && w.face!=opposite?-1:1;
        g1+=static_cast<long long>(first)*prod(A.weight[e],prev[m+j]);
        if(order<2) continue;
        // All summands outside the polynomial support vanish.
        for(int h=A.offset[j];h<A.offset[j+1];h++) {
            Move v=A.edge[h];
            int i=v.source;
            u32 z=older[m+i];
            if(!z) continue;
            if(w.face==v.face) {
                repeat-=static_cast<long long>(first)*prod(A.weight[e],prod(A.weight[h],z));
            } else if(w.face/2!=v.face/2) {
                int coeff=1+4*(2*A.state[j].K-A.state[i].K-A.state[k].K);
                adj+=static_cast<long long>(coeff)*prod(A.weight[e],prod(A.weight[h],z));
            }
        }
    }
    // At most 96^2 terms, coefficient magnitude at most 769.
    u64 value=prod(reduce_signed(g1),F.inv[12]);
    value+=2ull*prod(reduce_signed(repeat),F.inv1152);
    value+=2ull*prod(reduce_signed(touch?-adj:adj),F.inv11232);
    out[m+k]=prod(remp(value),F.inv[order]);
}

__global__ void combine(int n,const u32* separate,u32* out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    int s=blockIdx.y;
    if(!s) { out[i]=separate[i]; return; }
    long long z=0;
    for(int f=0;f<6;f++)
        z+=static_cast<long long>(sign(s,f))*separate[(1+f)*n+i];
    out[s*n+i]=reduce_signed(z);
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
static u32 inverse_power(u32 x,u32 p) {
    u64 z=1;
    for(u32 k=p-2;k;k/=2) {
        if(k&1) z=z*x%p;
        x=u32(u64(x)*x%p);
    }
    return u32(z);
}
static void select_field(u32 p) {
    Field t={};
    t.p=p; t.reciprocal=~u64(0)/p;
    t.inv[1]=1;
    for(u32 i=2;i<=2401;i++) t.inv[i]=p-u32(u64(p/i)*t.inv[p%i]%p);
    t.inv1152=t.inv[1152];
    t.inv11232=inverse_power(pathden,p);
    check(u64(pathden)*t.inv11232%p==1,"path denominator");
    CUDA(cudaMemcpyToSymbol(F,&t,sizeof(t)));
}
static Matrix read_graph(const char* path,u64*& words,int& m) {
    FILE* f=std::fopen(path,"rb");
    check(f,"graph file");
    u64 n;
    check(std::fread(&n,8,1,f)==1 && n==30388,"K5c1 vertices");
    vector<u64> W(n);
    check(std::fread(W.data(),8,n,f)==n,"labels");
    vector<State> states;
    int ids[7]={-1,-1,-1,-1,-1,-1,0};
    for(unsigned i=0;i<n;i++) {
        int seed=i==0?6:-1,cap=0;
        for(int j=0;j<6;j++) if(W[i]==faceword(j)) { seed=j; ids[j]=i; }
        for(int e=0;e<12;e++) cap=std::max(cap,label(W[i],e));
        int k=energy2(W[i])/2;
        check(2*k==energy2(W[i]) && k<=96 && (seed>=0 || k>=9),"energy");
        states.push_back({k,degree(W[i]),cap,seed});
    }
    check(*std::min_element(ids,ids+7)==0,"low indices");
    CUDA(cudaMemcpyToSymbol(marks,ids,sizeof(ids)));
    vector<Entry> rows(687912);
    check(std::fread(rows.data(),sizeof(Entry),rows.size(),f)==rows.size(),"graph rows");
    check(std::fgetc(f)==EOF && !std::ferror(f) && std::fclose(f)==0,"graph length");
    std::sort(rows.begin(),rows.end(),[](Entry a,Entry b){
        return a.dst<b.dst || (a.dst==b.dst && a.src<b.src);
    });
    vector<Move> edges;
    vector<int> ptr(n+1);
    for(auto row:rows) {
        check(row.src<n && row.dst<n && row.den && row.den<=2401,"move");
        u64 diff=(W[row.src]^W[row.dst])&0x111111111111ull;
        int which=-1;
        for(int j=0;j<6;j++) if(faceword(j)==diff) which=j;
        check(which>=0,"face detector");
        edges.push_back({int(row.src),which,row.num,int(row.den)});
        ptr[row.dst+1]++;
    }
    for(size_t i=0;i<n;i++) {
        check(ptr[i+1]<=96,"neighbor count");
        ptr[i+1]+=ptr[i];
    }
    words=send_device(W); m=int(edges.size());
    return {int(n),send_device(states),send_device(ptr),send_device(edges),
            reserve_device<u32>(m),reserve_device<u32>(n)};
}

static void run(const char* path,int count) {
    vector<int2> keys;
    for(int i=0;i<cols;i++) for(int j=i;j<cols;j++)
        if(i%4==j%4 || (i%4<2 && j%4<2)) keys.push_back(make_int2(i,j));
    check(keys.size()==pairs,"form keys");
    CUDA(cudaMemcpyToSymbol(ips,keys.data(),keys.size()*sizeof(int2)));
    int m;
    u64* words;
    Matrix A=read_graph(path,words,m);
    int n=A.n, grid=(n+block-1)/block;
    u32 *X=reserve_device<u32>(n*cols), *SX=reserve_device<u32>(n*cols);
    u32 *pmx=reserve_device<u32>(16*orders), *temp=reserve_device<u32>(21*n);
    uint3* out=reserve_device<uint3>(6*pairs);
    vector<uint3> host(6*pairs);
    int used=0;
    for(u32 p=1000000007;used<count;p+=2) if(prime(p)) {
        ++used;
        select_field(p);
        update_field<<<(m+block-1)/block,block>>>(A,words,m);
        CUDA(cudaGetLastError());
        for(char method:std::string("BVUC")) {
            seeds<<<grid,block>>>(A,X,temp);
            CUDA(cudaGetLastError());
            if(method=='B' || method=='V') {
                bool vacuum=(method=='V');
                int width=vacuum?1:4;
                for(int r=1;r<orders;r++) {
                    apply_s<<<dim3(grid,width),block>>>(A,X+4*(r-1)*n,SX,6,4*r);
                    low_block<<<1,16>>>(n,SX,pmx+16*(r-1),width);
                    sylvester<<<dim3(grid,width),block>>>(A,X,SX,pmx,r,vacuum);
                    if(vacuum) mark_vacuum<<<dim3(grid,3),block>>>(A,X+4*r*n);
                    CUDA(cudaGetLastError());
                }
            } else {
                for(int r=1;r<orders;r++) {
                    u32* older=temp+7*n*((r+1)%3);
                    u32* prev=temp+7*n*((r+2)%3);
                    u32* curr=temp+7*n*(r%3);
                    exponential<<<dim3(grid,7),block>>>(A,prev,older,curr,r,method=='C');
                    combine<<<dim3(grid,4),block>>>(n,curr,X+4*r*n);
                    CUDA(cudaGetLastError());
                }
            }
            for(int cap=1;cap<=6;cap++) {
                apply_s<<<dim3(grid,cols),block>>>(A,X,SX,cap,-1);
                forms<<<pairs,block>>>(A,X,SX,out+pairs*(cap-1),cap);
                CUDA(cudaGetLastError());
            }
            fetch(host,out);
            for(int cap=1;cap<=6;cap++) for(int j=0;j<pairs;j++) {
                uint3 val=host[(cap-1)*pairs+j];
                std::printf("%u %c %d %d %d %u %u %u\n",p,method,cap,keys[j].x,keys[j].y,
                            val.x,val.y,val.z);
            }
        }
        check(std::fflush(stdout)==0,"stream write");
        if(used==1 || used%12==0) std::fprintf(stderr,"fields %d/%d\n",used,count);
    }
    CUDA(cudaFree(X)); CUDA(cudaFree(SX)); CUDA(cudaFree(pmx)); CUDA(cudaFree(temp));
    CUDA(cudaFree(words)); CUDA(cudaFree(out));
    CUDA(cudaFree(A.weight)); CUDA(cudaFree(A.metric));
    CUDA(cudaFree(const_cast<State*>(A.state)));
    CUDA(cudaFree(const_cast<int*>(A.offset)));
    CUDA(cudaFree(const_cast<Move*>(A.edge)));
}
}
int main(int argc,char** argv) {
    check(argc==4,"seven GRAPH CARD PRIME_COUNT");
    select_card(argv[2]);
    int count=std::atoi(argv[3]);
    check(count==1 || count==84,"pilot or complete");
    run(argv[1],count);
}

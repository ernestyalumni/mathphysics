// Exact periodic traces and open moments of the degree-one O(3) network.
// Each GPU lane works modulo one prime. All device operations are integer.
#include <cuda_runtime.h>
#include <array>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using Row = std::vector<u32>;
using Col = std::vector<u64>;
constexpr int TILE=16, BATCH=20, NW=5, NF=34;
constexpr int widths[NW]={4,8,16,32,64};
constexpr int MAXSIDE=1024;
constexpr int mask[4]={0,1,2,4};
void demand(bool ok,const char* msg) {
    if(!ok) throw std::runtime_error(msg);
}
void check(cudaError_t rc) {
    if(rc!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(rc));
}

struct Mem {
    u32* p=nullptr;
    explicit Mem(size_t n){
        demand(n>0 && n<(1ULL<<28),"buffer size");
        check(cudaMalloc(&p,n*sizeof(u32)));
    }
    Mem(const Mem&)=delete;
    ~Mem(){if(p)cudaFree(p);}
    void push(const Row& x){check(cudaMemcpy(p,x.data(),x.size()*sizeof(u32),cudaMemcpyHostToDevice));}
    void pull(Row& x){check(cudaMemcpy(x.data(),p,x.size()*sizeof(u32),cudaMemcpyDeviceToHost));}
};

// Row-major u32 residue matrices, batched in the outer index.
// Every dot contains at most 1024 products of two numbers below 2^20.
__global__ void times(const u32* a,const u32* b,u32* d,int m,int k,int n,const u32* mod){
    __shared__ u32 x[TILE][TILE],y[TILE][TILE];
    int i=threadIdx.y, j=threadIdx.x;
    int row=blockIdx.y*TILE+i, col=blockIdx.x*TILE+j, p=blockIdx.z;
    a+=p*m*k; b+=p*k*n; d+=p*m*n;
    u64 z=0;
    for(int t=0;t<k;t+=TILE){
        x[i][j]=(row<m && t+j<k) ? a[row*k+t+j] : 0;
        y[i][j]=(t+i<k && col<n) ? b[(t+i)*n+col] : 0;
        __syncthreads();
#pragma unroll
        for(int h=0;h<TILE;h++) z+=u64(x[i][h])*y[h][j];
        __syncthreads();
    }
    if(row<m && col<n)d[row*n+col]=z%mod[p];
}

__global__ void eye(u32* a,int n){
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n*n)a[blockIdx.y*n*n+i]=u32(i%n==i/n);
}

// Tr(AB), or Tr(A) for B=null. At most 2^20 entries, total below 2^60.
// Every launch writes one distinct destination per prime. Default stream.
__global__ void trace_add(const u32* a,const u32* b,int m,int n,
                          const u32* mod,u32* out,int pos){
    __shared__ u64 buf[256];
    int p=blockIdx.x, t=threadIdx.x;
    a+=p*m*n;
    u64 z=0;
    if(b){
        b+=p*m*n;
        for(int i=t;i<m*n;i+=256)z+=u64(a[i])*b[(i%n)*m+i/n];
    } else {
        for(int i=t;i<n;i+=256)z+=a[i*n+i];
    }
    buf[t]=z;
    __syncthreads();
    for(int k=128;k;k>>=1){
        if(t<k)buf[t]+=buf[t+k];
        __syncthreads();
    }
    if(t==0){
        int idx=p*NW*NF+pos;
        out[idx]=(buf[0]+out[idx])%mod[p];
    }
}

struct Engine {
    Row primes;
    int cnt;
    Mem mods,ans;
    explicit Engine(const Row& v):primes(v),cnt(v.size()),mods(cnt),ans(cnt*NW*NF){
        mods.push(primes);
        check(cudaMemset(ans.p,0,cnt*NW*NF*sizeof(u32)));
    }
    void load(u32* t,const Col& src){
        Row x(cnt*src.size());
        for(int p=0;p<cnt;p++)
            for(size_t i=0;i<src.size();i++)x[p*src.size()+i]=src[i]%primes[p];
        check(cudaMemcpy(t,x.data(),x.size()*sizeof(u32),cudaMemcpyHostToDevice));
    }
    void mul(const u32* a,const u32* b,u32* c,int m,int k,int n){
        demand(a!=c && b!=c && m>0 && k>0 && n>0,"product dimensions");
        dim3 grid((n+TILE-1)/TILE,(m+TILE-1)/TILE,cnt);
        times<<<grid,dim3(TILE,TILE)>>>(a,b,c,m,k,n,mods.p);
        check(cudaGetLastError());
    }
    void trace(const u32* a,const u32* b,int m,int n,int w,int d){
        demand(w>=0 && w<NW && d>=0 && d<NF,"trace slot");
        trace_add<<<cnt,256>>>(a,b,m,n,mods.p,ans.p,w*NF+d);
        check(cudaGetLastError());
    }
    // Each strip uses P and Q=P xor 1. D fixes nonempty endpoints
    // at the same column. B and C place them in distinct columns.
    void sweep(int m,int n,const Col& A,const Col& D,const Col& AQ,
               const Col& B,const Col& C,bool periodic){
        int mm=m*m*cnt;
        Mem a0(mm),a1(mm),b0(mm),b1(mm),d(mm),orig(mm);
        load(orig.p,A);
        u32 *cur=a0.p,*next=a1.p,*prev=b0.p,*nextprev=b1.p;
        check(cudaMemcpy(cur,orig.p,mm*sizeof(u32),cudaMemcpyDeviceToDevice));
        if(!periodic){
            eye<<<dim3((m*m+255)/256,cnt),256>>>(prev,m);
            check(cudaGetLastError());
            load(d.p,D);
        }
        for(int h=2,w=-1;h<=64;h*=2,++w){
            // cur=A^(h/2), prev=A^(h/2-1).
            mul(cur,cur,next,m,m,m);
            if(!periodic)mul(cur,prev,nextprev,m,m,m);
            std::swap(cur,next);
            std::swap(prev,nextprev);
            if(w>=0){
                demand(h==widths[w],"width");
                trace(cur,nullptr,m,m,w,0);
                if(!periodic)trace(d.p,prev,m,m,w,1);
            }
        }
        if(periodic || n==0)return;
        int mn=m*n*cnt;
        Mem right(cnt*n*n),cache(63*mn),p0(mn),p1(mn);
        load(right.p,AQ);
        load(cache.p,C);
        load(p0.p,B);
        for(int i=1;i<=62;i++)
            mul(cache.p+(i-1)*mn,orig.p,cache.p+i*mn,n,m,m);
        u32 *x=p0.p,*y=p1.p;
        for(int gap=1;gap<=32;gap++){
            for(int w=0;w<NW;w++){
                if(2*gap>widths[w])continue;
                int j=widths[w]-gap-1;
                trace(x,cache.p+j*mn,m,n,w,gap+1);
            }
            if(gap!=32){
                mul(x,right.p,y,m,n,n);
                std::swap(x,y);
            }
        }
    }
    void emit(int q,int h){
        Row vals(cnt*NW*NF);
        ans.pull(vals);
        for(int i=0;i<cnt;i++)for(int j=0;j<NW;j++){
            std::cout<<q<<' '<<primes[i]<<' '<<h<<' '<<widths[j];
            int k=h<0?1:2+widths[j]/2;
            for(int l=0;l<k;l++)std::cout<<' '<<vals[i*NW*NF+j*NF+l];
            std::cout<<'\n';
        }
    }
};

struct Vertex {
    int next[4][4][4]={}, weight[4][4][4]={};
    explicit Vertex(int q){
        for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){
            for(int d=0;d<4;d++){
                if(mask[a]^mask[b]^mask[c]^mask[d])continue;
                int s=(a!=0)+(b!=0)+(c!=0)+(d!=0);
                next[a][b][c]=d;
                weight[a][b][c]=!s?5*q*q:(s==2?5*q:(a==b&&b==c?9:3));
            }
        }
    }
    u64 path(int n,int a,int b,int i,int j)const{
        u64 v=1;
        for(int k=0;k<n;k++,a>>=2,b>>=2){
            v*=weight[a&3][b&3][i];
            if(!v)return 0;
            i=next[a&3][b&3][i];
        }
        return i==j?v:0;
    }
    Col block(const Row& a,const Row& b,int n,int i,int j)const{
        Col out;
        out.reserve(a.size()*b.size());
        for(int x:a)for(int y:b){
            u64 v=0;
            if(i<0)for(int r=0;r<4;r++)v+=path(n,x,y,r,r);
            else v=path(n,x,y,i,j);
            out.push_back(v);
        }
        return out;
    }
};

struct Band{
    int m=0,n=0;
    Col A,B,C,D;
};
void solve(int q,int h,const Row& mods){
    int n=std::abs(h);
    Vertex v(q);
    std::array<Row,8> words;
    for(int w=0;w<(1<<(2*n));w++){
        int p=0;
        for(int k=0;k<n;k++)p^=mask[(w>>(2*k))&3];
        words[p].push_back(w);
    }
    std::array<Band,8> bands;
    for(int k=0;k<8;k++){
        Band& b=bands[k];
        const Row &x=words[k],&y=words[k^1];
        b.m=x.size();
        b.n=y.size();
        demand(b.m<=MAXSIDE && b.n<=MAXSIDE,"large parity block");
        if(h>0)demand(b.m<=200 && b.n<=200,"open allocation");
        if(!b.m)continue;
        if(h<0)b.A=v.block(x,x,n,-1,-1);
        else {
            b.A=v.block(x,x,n,0,0);
            b.D=v.block(x,x,n,1,1);
            b.B=v.block(x,y,n,1,0);
            b.C=v.block(y,x,n,0,1);
        }
    }
    for(size_t first=0;first<mods.size();first+=BATCH){
        size_t last=std::min(first+BATCH,mods.size());
        Engine e(Row(mods.begin()+first,mods.begin()+last));
        for(int k=0;k<8;k++){
            const Band& b=bands[k];
            if(!b.m)continue;
            e.sweep(b.m,b.n,b.A,b.D,bands[k^1].A,b.B,b.C,h<0);
        }
        e.emit(q,h);
        std::cout.flush();
    }
    std::cerr<<"completed "<<q<<" "<<h<<" moduli "<<mods.size()<<"\n";
}

int main(){
    try {
        cudaDeviceProp device{};
        check(cudaGetDeviceProperties(&device,0));
        std::cerr<<device.name<<"\n";
        demand(device.major==8 && device.minor==6,"expected sm86");
        int q,n;
        u32 p;
        std::map<std::pair<int,int>,Row> tasks;
        while(std::cin>>q>>n>>p){
            demand(q==10 || q==4 || q==3 || q==2,"bad q");
            demand((n>0&&n<=5)||n==-2||n==-4||n==-6,"bad height");
            demand(p>2 && p<(1U<<20),"bad modulus");
            tasks[{q,n}].push_back(p);
        }
        demand(std::cin.eof()&&!tasks.empty(),"input");
        for(const auto& job:tasks)solve(job.first.first,job.first.second,job.second);
        check(cudaDeviceSynchronize());
    } catch(const std::exception& x){
        std::cerr<<x.what()<<"\n";return 2;
    }
    return 0;
}

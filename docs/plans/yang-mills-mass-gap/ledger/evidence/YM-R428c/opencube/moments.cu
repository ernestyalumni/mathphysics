// K5c1. Sparse powers and weighted forms in 17 prime fields.
#include "cube.cuh"
using Row=std::array<u32,2>;
constexpr int ncol=43,npair=ncol*(ncol+1)/2,block=128;
__constant__ u32 inverse[2402];
__constant__ int2 pair_id[npair];

__device__ __host__ inline u32 mul(u32 a,u32 b,u32 p) {
    return u32((u64(a)*b)%p);
}
__global__ void load_metric(const u64* words,u32* metric,u32* energy,int n,u32 p) {
    int t=blockIdx.x*blockDim.x+threadIdx.x;
    if(t>=n) return;
    u64 w=words[t];
    u32 val=1;
    for(int e=0;e<12;e++) val=mul(val,1+label(w,e),p);
    for(int v=0;v<8;v++) {
        int d[3]={label(w,edge(v,0)),label(w,edge(v,1)),label(w,edge(v,2))};
        int h=(d[0]+d[1]+d[2])/2;
        for(int i=2;i<=h+1;i++) val=mul(val,inverse[i],p);
        for(int a=0;a<3;a++) for(int i=2;i<=h-d[a];i++) val=mul(val,inverse[i],p);
    }
    metric[t]=val;
    energy[t]=energy2(w);
}
__global__ void coeffs(const Entry* rows,u32* data,int m,u32 p,bool positive) {
    int e=blockIdx.x*blockDim.x+threadIdx.x;
    if(e>=m) return;
    int a=rows[e].num;
    u32 x=mul(u32(abs(a)),inverse[rows[e].den],p);
    data[e]=(!positive && a<0)?p-x:x;
}
__global__ void advance(const Entry* rows,const u32* data,const u32* ptr,
                        const u32* from,u32* to,int n,u32 p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    int off=blockIdx.y*n;
    u64 a=0;
    for(int j=ptr[i];j<ptr[i+1];j++) a+=mul(data[j],from[off+rows[j].src],p);
    to[off+i]=u32(a%p);
}
__global__ void moments(const u32* X,const u32* R,const u32* E,
                        uint2* out,int n,u32 p,bool bare) {
    int b=blockIdx.x;
    int2 ij=pair_id[b];
    u64 g=0,h=0;
    for(int k=threadIdx.x;k<n;k+=block) {
        u32 v=mul(X[ij.x*n+k],X[ij.y*n+k],p);
        if(!bare) v=mul(v,R[k],p);
        g+=v;
        h+=u64(E[k])*v;
    }
    __shared__ u64 G[block],H[block];
    int i=threadIdx.x;
    G[i]=g; H[i]=h;
    __syncthreads();
    for(int step=block/2;step;step/=2) {
        if(i<step) { G[i]+=G[i+step]; H[i]+=H[i+step]; }
        __syncthreads();
    }
    if(!i) out[b]=make_uint2(G[0]%p,H[0]%p);
}
static bool prime(u32 p) {
    for(u32 i=2;i<=p/i;i++) if(p%i==0) return false;
    return p>=2;
}
static void print_mutant(FILE* f,u32 p,const char* name,const vector<int2>& key,
                         const vector<uint2>& clean,const vector<uint2>& changed) {
    int count=0;
    for(int i=0;i<npair;i++)
        if(clean[i].x!=changed[i].x || clean[i].y!=changed[i].y) {
            if(!count) std::fprintf(f,"%s %u %d %d %u %u %u %u ",name,p,key[i].x,key[i].y,
                                  clean[i].x,clean[i].y,changed[i].x,changed[i].y);
            ++count;
        }
    check(count>0,"mutation undetected");
    std::fprintf(f,"%d\n",count);
}
int main(int argc,char** argv) {
    check(argc==4,"moments GRAPH CARD NEW_MUTANTS");
    select_card(argv[2]);
    FILE* graph=std::fopen(argv[1],"rb");
    check(graph,"open graph");
    u64 n64;
    check(std::fread(&n64,8,1,graph)==1 && n64>7 && n64<200000,"state size");
    int n=int(n64);
    vector<u64> W(n);
    check(std::fread(W.data(),8,n,graph)==size_t(n),"read labels");
    check(W[0]==0 && std::is_sorted(W.begin(),W.end()),"label order");
    vector<Entry> rows;
    Entry tmp;
    vector<u32> offsets(n+1);
    while(std::fread(&tmp,sizeof(tmp),1,graph)==1) {
        check(tmp.dst<u32(n) && tmp.src<u32(n) && tmp.den>=1 && tmp.den<=2401,"valid transition");
        check(tmp.num && tmp.num>-40000000 && tmp.num<40000000,"numerator range");
        rows.push_back(tmp); ++offsets[tmp.dst+1];
    }
    check(!std::ferror(graph) && std::fclose(graph)==0,"read rows");
    std::sort(rows.begin(),rows.end(),[](Entry a,Entry b){
        return a.dst<b.dst || (a.dst==b.dst && a.src<b.src);
    });
    for(int i=0;i<n;i++) {
        check(offsets[i+1]<=96,"row degree");
        offsets[i+1]+=offsets[i];
        check(energy2(W[i])<=192,"kinetic norm bound");
    }
    int m=int(rows.size());
    vector<int2> key;
    for(int i=0;i<ncol;i++) for(int j=i;j<ncol;j++) key.push_back(make_int2(i,j));
    CUDA(cudaMemcpyToSymbol(pair_id,key.data(),key.size()*sizeof(int2)));
    vector<u32> initial(7*n);
    initial[0]=1;
    for(int f=0;f<6;f++) {
        u64 mark=faceword(f);
        auto p=std::lower_bound(W.begin(),W.end(),mark);
        check(p!=W.end() && *p==mark,"face seed");
        initial[(1+f)*n+(p-W.begin())]=1;
    }
    u64* words=send_device(W);
    Entry* graph_rows=send_device(rows);
    u32* ptr=send_device(offsets);
    u32* X=reserve_device<u32>(ncol*n);
    CUDA(cudaMemcpy(X,initial.data(),7*n*sizeof(u32),cudaMemcpyHostToDevice));
    u32 *R=reserve_device<u32>(n),*E=reserve_device<u32>(n),*a=reserve_device<u32>(m);
    uint2* out=reserve_device<uint2>(npair);
    vector<uint2> clean(npair),changed(npair);
    FILE* ctrl=std::fopen(argv[3],"wx");
    check(ctrl,"new mutant record");
    int used=0;
    for(u32 p=1000000007;used<17;p+=2) if(prime(p)) {
        ++used;
        u32 inv[2402]={0,1};
        for(u32 i=2;i<=2401;i++) inv[i]=p-mul(p/i,inv[p%i],p);
        CUDA(cudaMemcpyToSymbol(inverse,inv,sizeof(inv)));
        load_metric<<<(n+block-1)/block,block>>>(words,R,E,n,p);
        CUDA(cudaGetLastError());
        for(int k=0;k<=(used==1?1:0);k++) {
            coeffs<<<(m+block-1)/block,block>>>(graph_rows,a,m,p,k==1);
            CUDA(cudaGetLastError());
            for(int l=0;l<6;l++) {
                dim3 grid((n+block-1)/block,(l==5)?1:7);
                advance<<<grid,block>>>(graph_rows,a,ptr,X+7*l*n,X+7*(l+1)*n,n,p);
                CUDA(cudaGetLastError());
            }
            moments<<<npair,block>>>(X,R,E,out,n,p,false);
            CUDA(cudaGetLastError());
            if(!k) {
                fetch(clean,out);
                for(int i=0;i<npair;i++)
                    std::printf("%u %d %d %u %u\n",p,key[i].x,key[i].y,clean[i].x,clean[i].y);
                if(used==1) {
                    moments<<<npair,block>>>(X,R,E,out,n,p,true);
                    CUDA(cudaGetLastError());
                    fetch(changed,out);
                    print_mutant(ctrl,p,"unweighted",key,clean,changed);
                }
            } else {
                fetch(changed,out);
                print_mutant(ctrl,p,"positive",key,clean,changed);
            }
        }
    }
    check(std::fclose(ctrl)==0 && std::fflush(stdout)==0,"write moments");
    CUDA(cudaFree(words)); CUDA(cudaFree(graph_rows)); CUDA(cudaFree(ptr));
    CUDA(cudaFree(X)); CUDA(cudaFree(R)); CUDA(cudaFree(E)); CUDA(cudaFree(a));
    CUDA(cudaFree(out));
}

// One fundamental face at two times on the spatial 2^3 multigraph.
// Reuse C2 for the intact upper square and the four vertical pairs.
#define main c2_reference_entry
#include "../cube/fusion.cu"
#undef main

constexpr int K3=5, H3=2*K3+1, N3=H3*(K3+1), W3=H3*H3, B3=16;

struct Extra {
    int d;
    u32 a[H3];
};
struct Case {
    Input in;
    Extra ex;
};
static int rep(int x){ return (x+1)/2; }
static int shift(int x){return (x&1)?-1:1;}
static int cas(int i){return i*(i+2);}
static bool fusion(int i,int l,int a){
    return i+l>=a && std::abs(i-l)<=a && ((i+l+a)%2==0);
}
static int vertex(int i,int e,int l,int g,int a){
    int value=2*(i+1+e)*(l+1+g)-e*g*(cas(a)-cas(i)-cas(l));
    if(value<0 || (!fusion(i+e,l+g,a) && value))
        throw std::runtime_error("forbidden vertex");
    return value;
}
static void local_test(){
    for(int x=0;x<H3;x++)for(int y=0;y<H3;y++){
        int i=rep(x),l=rep(y),e=shift(x),g=shift(y);
        for(int a=std::abs(i-l);a<=i+l;a+=2)
            std::cout<<i<<" "<<l<<" "<<e<<" "<<g<<" "<<a<<" "
                     <<vertex(i,e,l,g,a)<<"\n";
    }
}

// At the lower corner, t and u are the spectator parallel bonds.
// Couple their total j with the vertical total v to form a.
static std::vector<u32> local_table(bool identity,int n){
    std::vector<u32> values(H3*n*n);
    for(int v=0;v<H3;v++)for(int x=0;x<n;x++)for(int y=0;y<n;y++){
        int h=x/6,k=y/6,t=x%6,u=y%6;
        int i=identity?h:rep(h),l=identity?k:rep(k);
        int z=0;
        for(int a=std::abs(i-l);a<=i+l;a+=2){
            int r=identity?1:vertex(i,shift(h),l,shift(k),a);
            for(int j=std::abs(t-u);j<=t+u;j+=2)if(fusion(j,v,a))z+=r;
        }
        if(z>100000)throw std::runtime_error("unexpected local factor");
        values[(v*n+x)*n+y]=z;
    }
    return values;
}

// The active positive bond originates at axis coordinate zero. Only
// its parallel spectator receives the in-plane twist.
__global__ void at_corner(const Task* jobs,const Extra* ex,int n,
                          const u32* table,u32* X){
    int r=blockIdx.y,z=blockIdx.x*blockDim.x+threadIdx.x;
    int nn=H3*n*n;
    if(z>=2*nn)return;
    int axis=z/nn,y=z%n,j=y/6,t=y%6;
    u32 p=jobs[r].in.p;
    u32 w=jobs[r].in.w[0][t];
    if((jobs[r].mask>>axis&1) && (t&1) && w)w=p-w;
    u32 a=ex[r].d<0?jobs[r].in.w[0][j]:ex[r].a[j];
    if(jobs[r].fault==3 && j==10 && ex[r].d>=0)a=0;
    u32 val=(u64(w)*a)%p;
    X[r*2*nn+z]=u64(val)*table[z%nn]%p;
}

// Two successive corner tensors, matrix product over their internal edge.
__global__ void marked_path(const Task* jobs,int n,const u32* X,u32* out){
    __shared__ u32 left[TILE][TILE],right[TILE][TILE];
    int r=blockIdx.z, i=threadIdx.y,j=threadIdx.x;
    int a=blockIdx.y*TILE+i,b=blockIdx.x*TILE+j;
    int h=H3*n;
    X+=r*2*h*n;
    u64 s=0;
    for(int t=0;t<n;t+=TILE){
        left[i][j]=(a<h && t+j<n)?X[a*n+t+j]:0;
        right[i][j]=(b<h && t+i<n)?X[h*n+((b/n)*n+t+i)*n+b%n]:0;
        __syncthreads();
#pragma unroll
        for(int l=0;l<TILE;l++)s+=u64(left[i][l])*right[l][j];
        __syncthreads();
    }
    if(a<h && b<h){
        int pos=(((r*H3+a/n)*H3+b/n)*n+a%n)*n+b%n;
        out[pos]=s%jobs[r].in.p;
    }
}

// Tr(P_ab P_cd). Inner dimension <=4356 and operands below 2^25.
__global__ void marked_close(const Task* jobs,int n,const u32* P,u32* out){
    __shared__ u32 x[TILE][TILE+1],y[TILE][TILE+1];
    int r=blockIdx.z, i=threadIdx.y,j=threadIdx.x;
    int ab=blockIdx.y*TILE+i,cd=blockIdx.x*TILE+j,yy=blockIdx.x*TILE+i;
    int nn=n*n;
    P+=r*W3*nn;
    u64 s=0;
    for(int t=0;t<nn;t+=TILE){
        int k=t+j;
        x[i][j]=(ab<W3 && k<nn)?P[ab*nn+k]:0;
        y[i][j]=(yy<W3 && k<nn)?P[yy*nn+(k%n)*n+k/n]:0;
        __syncthreads();
#pragma unroll
        for(int l=0;l<TILE;l++)s+=u64(x[i][l])*y[j][l];
        __syncthreads();
    }
    if(ab<W3 && cd<W3)out[(r*W3+ab)*W3+cd]=s%jobs[r].in.p;
}

static void run_cases(const std::vector<Case>& cases,bool identity,int fault,
                      std::vector<Record>& answers){
    std::vector<Task> list;
    std::vector<Extra> extras;
    for(int i=0;i<int(cases.size());i++)if((cases[i].ex.d<0)==identity){
        for(int m=0;m<8;m++){
            list.push_back({cases[i].in,m,fault,i});
            extras.push_back(cases[i].ex);
        }
    }
    if(list.empty())return;
    int n=identity?36:N3;
    auto host=local_table(identity,n);
    Buffer<u32> tab(host.size());
    check(cudaMemcpy(tab.p,host.data(),host.size()*sizeof(u32),cudaMemcpyHostToDevice));
    Buffer<Task> tasks(B3);
    Buffer<Extra> ex(B3);
    Buffer<u32> M(B3*3*W3), X(B3*2*H3*n*n), P(B3*W3*n*n);
    Buffer<u32> H(B3*W3*W3), W(B3*W3*W3), lower(B3*W3*W3), out(B3);
    int su=(W3+TILE-1)/TILE,lu=(n*H3+TILE-1)/TILE;
    dim3 tile(TILE,TILE);
    for(size_t start=0;start<list.size();start+=B3){
        int b=std::min(list.size()-start,size_t(B3));
        check(cudaMemcpy(tasks.p,list.data()+start,b*sizeof(Task),cudaMemcpyHostToDevice));
        check(cudaMemcpy(ex.p,extras.data()+start,b*sizeof(Extra),cudaMemcpyHostToDevice));
        pair_matrix<<<dim3(blocks(3*W3),b),256>>>(tasks.p,H3,M.p);
        check(cudaGetLastError());
        corners<<<dim3(blocks(2*H3*W3),b),256>>>(tasks.p,H3,M.p,X.p);
        check(cudaGetLastError());
        path2<<<dim3(blocks(W3*W3),b),256>>>(tasks.p,H3,X.p,P.p);
        check(cudaGetLastError());
        square<<<dim3(su,su,b),tile>>>(tasks.p,H3,P.p,H.p);
        check(cudaGetLastError());
        // The first two vertical transforms target scratch storage.
        // The fourth puts the joined upper square back into H.
        for(int a=0;a<4;a++){
            const u32* src=a%2?W.p:H.p;
            u32* dst=a%2?H.p:W.p;
            vertical<<<dim3(blocks(W3*W3),b),256>>>(tasks.p,H3,M.p,src,dst);
            check(cudaGetLastError());
        }
        at_corner<<<dim3(blocks(2*H3*n*n),b),256>>>(tasks.p,ex.p,n,tab.p,X.p);
        check(cudaGetLastError());
        marked_path<<<dim3(lu,lu,b),tile>>>(tasks.p,n,X.p,P.p);
        check(cudaGetLastError());
        marked_close<<<dim3(su,su,b),tile>>>(tasks.p,n,P.p,lower.p);
        check(cudaGetLastError());
        finish<<<b,256>>>(tasks.p,H3,lower.p,H.p,out.p);
        check(cudaGetLastError());
        u32 ans[B3];
        check(cudaMemcpy(ans,out.p,b*sizeof(u32),cudaMemcpyDeviceToHost));
        for(int i=0;i<b;i++){
            auto& job=list[start+i];
            answers[job.pos][job.mask]=ans[i];
        }
    }
}

int main(int argc,char** argv) try {
    int fault=0;
    if(argc==2 && std::string(argv[1])=="--local"){local_test();return 0;}
    if(argc==2 && std::string(argv[1])=="--both")fault=1;
    else if(argc==2 && std::string(argv[1])=="--no-six")fault=3;
    else if(argc!=1)throw std::runtime_error("arguments");
    cudaDeviceProp prop{};
    check(cudaGetDeviceProperties(&prop,0));
    std::cerr<<prop.name<<" fault "<<fault<<"\n";
    if(prop.major!=8 || prop.minor!=6)throw std::runtime_error("expected sm86");
    std::vector<Case> cases;
    for(;;){
        Case x{};
        if(!(std::cin>>x.in.id))break;
        x.in.k=K3;
        if(!(std::cin>>x.in.p>>x.ex.d) || x.in.p>=1u<<25 || x.in.p<3)
            throw std::runtime_error("header");
        for(int i=0;i<=K3;i++){
            u32 v;
            if(!(std::cin>>v)||v>=x.in.p)throw std::runtime_error("ordinary weight");
            for(int j=0;j<3;j++)x.in.w[j][i]=v;
        }
        for(auto& a:x.ex.a)
            if(!(std::cin>>a)||a>=x.in.p)throw std::runtime_error("active weight");
        cases.push_back(x);
    }
    if(cases.empty() || !std::cin.eof())throw std::runtime_error("input");
    std::vector<Record> result(cases.size());
    run_cases(cases,true,fault,result);
    run_cases(cases,false,fault,result);
    for(size_t i=0;i<cases.size();i++){
        std::cout<<cases[i].in.id<<" "<<cases[i].in.p;
        for(auto v:result[i])std::cout<<" "<<v;
        std::cout<<"\n";
    }
    std::cerr<<"records "<<cases.size()<<"\n";
    return 0;
} catch(const std::exception& e){
    std::cerr<<"ERROR "<<e.what()<<"\n";
    return 1;
}

// L2a expands the K5c1 graph to degree 36 and streams the move batches.
// K5c1. Cartesian generation along one axis, canonical stream in row order.
#include "cube.cuh"

constexpr int nprefix=100000000;  // 10^8
__global__ void slices(u64* words,unsigned long long* n) {
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=nprefix) return;
    u64 w=0;
    int s=0;
    for(int e=0;e<8;e++) {
        int j=k%10; k/=10;
        s+=j;
        w|=u64(j)<<(4*e);
    }
    if(s>36) return;
    int lo[4],hi[4];
    int min_s=s;
    for(int v=0;v<4;v++) {
        int x0=label(w,edge(v,0)), y0=label(w,edge(v,1));
        int x1=label(w,edge(v+4,0)),y1=label(w,edge(v+4,1));
        if((x0+x1+y0+y1)&1) return;
        lo[v]=max(abs(x0-y0),abs(x1-y1));
        hi[v]=min(min(x0+y0,x1+y1),9);
        if(lo[v]>hi[v]) return;
        min_s+=lo[v];
    }
    if(min_s>36) return;
    for(int a=lo[0];a<=hi[0];a+=2)
    for(int b=lo[1];b<=hi[1];b+=2)
    for(int c=lo[2];c<=hi[2];c+=2)
    for(int d=lo[3];d<=hi[3] && s+a+b+c+d<=36;d+=2) {
        auto dst=atomicAdd(n,1ULL);
        if(words) words[dst]=w|(u64(a+16*b+256*c+4096*d)<<32);
    }
}

struct Face {
    int edges[4],vertex[4],loc[4][2];
};
__constant__ Face chart[6];
static void upload_faces() {
    Face F[6]={};
    for(int f=0;f<6;f++) {
        int eindex=0,q=0;
        for(int e=0;e<12;e++) if(label(faceword(f),e)) F[f].edges[eindex++]=e;
        check(eindex==4,"face width");
        for(int v=0;v<8;v++) if(((v>>(f/2))&1)==(f&1)) {
            F[f].vertex[q]=v;
            for(int j=0;j<2;j++) {
                int e=edge(v,(f/2+j+1)%3);
                auto p=std::find(F[f].edges,F[f].edges+4,e);
                check(p!=F[f].edges+4,"corner in face");
                F[f].loc[q][j]=int(p-F[f].edges);
            }
            ++q;
        }
    }
    CUDA(cudaMemcpyToSymbol(chart,F,sizeof(F)));
}

__global__ void moves(const u64* words,int n,int first,int extent,Entry* out) {
    int task=blockIdx.x*blockDim.x+threadIdx.x;
    if(task>=96*extent) return;
    int src=first+task/96,f=(task/16)%6,mask=task&15,a=f/2;
    out[task]={0,0,0,0};
    const Face& face=chart[f];
    u64 w=words[src],t=w;
    int den=1,num=1;
    for(int j=0;j<4;j++) {
        int e=face.edges[j],dy=((mask>>j)&1)*2-1;
        int k=label(w,e)+dy;
        if(k<0 || k>9) return;
        den*=k+1;
        t+=u64(dy)<<(4*e);
    }
    if(degree(t)>36) return;
    for(int v=0;v<4;v++) {
        int j=face.loc[v][0],k=face.loc[v][1];
        int A=label(w,face.edges[j]),B=label(w,face.edges[k]),C=label(w,edge(face.vertex[v],a));
        int h=(A+B+C)/2,x=h-C,y=h-A,z=h-B;
        bool raiseA=(mask>>j)&1,raiseB=(mask>>k)&1;
        if(raiseA && raiseB) num*=(x+1)*(h+2);
        else if(raiseA) { if(!y) return; num*=-(z+1); }
        else if(raiseB) { if(!z) return; num*=y+1; }
        else if(!x) return;
    }
    int l=0,r=n;
    while(l<r) {
        int m=(l+r)/2;
        if(words[m]<t) l=m+1;
        else r=m;
    }
    if(l==n || words[l]!=t) { out[task].num=1; return; }
    int g=gcd_int(num,den);
    out[task]={u32(src),u32(l),num/g,u32(den/g)};
}

int main(int argc,char** argv) {
    check(argc==3,"graph NEW.bin 'card name'");
    select_card(argv[2]);
    upload_faces();
    auto count=reserve_device<unsigned long long>(1);
    CUDA(cudaMemset(count,0,sizeof(*count)));
    slices<<<(nprefix+127)/128,128>>>(nullptr,count);
    CUDA(cudaGetLastError());
    unsigned long long measured=0;
    CUDA(cudaMemcpy(&measured,count,sizeof(measured),cudaMemcpyDeviceToHost));
    std::fprintf(stderr,"graph size %llu\n",measured);
    check(measured>0 && measured<4000000,"state memory limit");
    const int n=int(measured);
    auto w=reserve_device<u64>(n);
    CUDA(cudaMemset(count,0,sizeof(*count)));
    slices<<<(nprefix+127)/128,128>>>(w,count);
    CUDA(cudaGetLastError());
    unsigned long long n2=0;
    CUDA(cudaMemcpy(&n2,count,sizeof(n2),cudaMemcpyDeviceToHost));
    check(n2==measured,"second-pass count");
    vector<u64> states(n);
    fetch(states,w);
    std::sort(states.begin(),states.end());
    check(std::adjacent_find(states.begin(),states.end())==states.end(),"unique words");
    int deg[37]={};
    for(u64 word:states) {
        int s=degree(word);
        check(s<=36 && !(s&1),"even degree");
        for(int e=0;e<12;e++) check(4*label(word,e)<=s,"label bound");
        for(int v=0;v<8;v++) {
            int l=label(word,edge(v,0)),m=label(word,edge(v,1)),k=label(word,edge(v,2));
            check(!((l+m+k)&1) && std::abs(l-m)<=k && k<=l+m,"admissibility");
        }
        deg[s]++;
    }
    for(int i=0;i<=36;i++) std::printf("COUNT %d %d\n",i,deg[i]);
    CUDA(cudaMemcpy(w,states.data(),n*sizeof(u64),cudaMemcpyHostToDevice));
    constexpr int batch=32768;
    auto rows=reserve_device<Entry>(96*batch);
    vector<Entry> v;
    v.reserve(96*batch);
    u64 total=n,good=0,neg=0;
    FILE* out=std::fopen(argv[1],"wbx");
    check(out!=nullptr,"new binary");
    check(std::fwrite(&total,sizeof(total),1,out)==1,"header");
    check(std::fwrite(states.data(),sizeof(u64),n,out)==size_t(n),"states");
    for(int first=0;first<n;first+=batch) {
        int extent=std::min(batch,n-first);
        v.resize(96*extent);
        moves<<<(extent*96+127)/128,128>>>(w,n,first,extent,rows);
        CUDA(cudaGetLastError());
        fetch(v,rows);
        size_t b=0;
        for(Entry e:v) if(e.num) {
            check(e.den>0,"transition target");
            v[b++]=e;
            neg+=(e.num<0);
        }
        good+=b;
        check(std::fwrite(v.data(),sizeof(Entry),b,out)==b,"rows");
    }
    check(std::fclose(out)==0,"close");
    std::printf("EDGES %llu %llu\n",(unsigned long long)good,(unsigned long long)neg);
    CUDA(cudaFree(w)); CUDA(cudaFree(rows)); CUDA(cudaFree(count));
}

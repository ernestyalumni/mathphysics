// YM-R428c B. Row-major FP64, one internal horizontal channel at a time.
// Build with nvcc -O3 -std=c++17 -arch=sm_86 -shared -Xcompiler -fPIC
//   contract.cu -lcublas -o contract.so
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cstdio>
#include <stdexcept>
#include <algorithm>

namespace {
void check(int rc,int line){
    if(rc){
        std::fprintf(stderr,"CUDA or cuBLAS status %d at source line %d\n",rc,line);
        throw std::runtime_error("device operation failed");
    }
}
#define CHECK(expr) check(int(expr),__LINE__)
using R=double;
struct Device {
    R *x=nullptr;
    explicit Device(size_t n){CHECK(cudaMalloc(&x,n*sizeof(R)));}
    Device(const Device&)=delete;
    ~Device(){if(x)cudaFree(x);}
    void push(const R *a,size_t n){CHECK(cudaMemcpy(x,a,n*sizeof(R),cudaMemcpyHostToDevice));}
    void pull(R *a,size_t n){CHECK(cudaMemcpy(a,x,n*sizeof(R),cudaMemcpyDeviceToHost));}
};
struct Blas{
    cublasHandle_t h;
    Blas(){CHECK(cublasCreate(&h));}
    ~Blas(){cublasDestroy(h);}
    // C[m,n]=op(A)[m,k] op(B)[k,n]+beta*C
    void mul(const R *a,const R *b,R *c,int m,int n,int k,bool ta=false,bool tb=false,R beta=0){
        R alpha=1;
        CHECK(cublasDgemm(h,tb?CUBLAS_OP_T:CUBLAS_OP_N,ta?CUBLAS_OP_T:CUBLAS_OP_N,
                          n,m,k,&alpha,b,tb?k:n,a,ta?m:k,&beta,c,n));
    }
};
int blocks(int n){return (n+255)/256;}
#define EACH(N) int i=blockIdx.x*blockDim.x+threadIdx.x; if(i>=(N))return
__global__ void swaplegs(const R *a,R *out,int d,int p){
    EACH(d*d*p);
    int lr=i/p;
    out[i]=a[(lr%d*d+lr/d)*p+i%p];
}
// map two adjacent pairs (w,x),(y,z) to (w,y),(x,z)
__global__ void cross(const R *a,R *out,int w,int x,int y,int z){
    EACH(w*x*y*z);
    int b=i/z;
    out[i]=a[(((b/(x*y))*x + b%x)*y + b/x%y)*z+i%z];
}
// For each end of the doubled spatial tensor compute the single-site
// contraction on the exterior horizontal and output temporal legs.
__global__ void forgram(const R *a,R *out,int d,int s,int side){
    EACH(d*d*s*s);
    int k=i/s/d/s, u=i/s/d%s, l=i/s%d, v=i%s;
    int row=side ? k*d+l:l*d+k;
    out[i]=a[(row*s+u)*s+v];
}
__global__ void gramshape(const R *a,R *out,int d,int s){
    EACH(d*d*s*s);
    int m=i/s/s/d,n=i/s/s%d,u=i/s%s,v=i%s;
    out[i]=a[((m*s+u)*d+n)*s+v];
}
__global__ void prepface(const R *u,R *left,R *right,int s,int o){
    EACH(s*o*s);
    int b=i/o/s, j=i/s%o,a=i%s;
    left[i]=u[(a*s+b)*o+j];
    right[i]=u[(b*s+a)*o+j];
}
__global__ void cut(const R *a,R *slice,int d,int s,int k,int side){
    EACH(d*s*s);
    int t=i/s/d,edge=i/s%d,u=i%s;
    slice[i]=side?a[((k*d+edge)*s+u)*s+t]:a[((edge*d+k)*s+t)*s+u];
}
__global__ void arrange(const R *tmp,R *out,int d,int s,int o,int side){
    EACH(d*o*s*s);
    if(!side){
        int l=i/s/s/o,j=i/s/s%o,b=i/s%s,c=i%s;
        out[i]=tmp[((b*o+j)*d+l)*s+c];
    }else{
        int b=i/o/d/s,c=i/o/d%s,r=i/o%d,j=i%o;
        out[i]=tmp[((c*o+j)*d+r)*s+b];
    }
}
} // namespace

// action=0 contracts a two-block ring. action=1 returns the Gram matrix
// of the combined upper face before projecting the open horizontal legs.
extern "C" int pair_matrix(int action,int d,int s,const R *input,R *out) try {
    if(d<1 || d>25 || s<1 || s>96 || action<0 || action>1)return 2;
    int p=s*s,h=d*d,n=h*p;
    Blas blas;
    Device a(n),b(n),flat(p*p),result(p*p);
    a.push(input,n);
    if(action==0){
        swaplegs<<<blocks(n),256>>>(a.x,b.x,d,p);
        CHECK(cudaGetLastError());
        blas.mul(a.x,b.x,flat.x,p,p,h,true);
    }else{
        Device t(n),prod(n),left(n);
        for(int side=0;side<2;side++){
            forgram<<<blocks(n),256>>>(a.x,t.x,d,s,side);
            CHECK(cudaGetLastError());
            blas.mul(t.x,t.x,prod.x,d*s,d*s,d*s,false,true);
            gramshape<<<blocks(n),256>>>(prod.x,side?b.x:left.x,d,s);
            CHECK(cudaGetLastError());
        }
        blas.mul(left.x,b.x,flat.x,p,p,h,true);
    }
    cross<<<blocks(p*p),256>>>(flat.x,result.x,s,s,s,s);
    CHECK(cudaGetLastError());
    result.pull(out,p*p);
    return 0;
}catch(...){return 1;}

extern "C" int project_face(int d,int s,int o,const R *input,const R *u,R *out) try {
    if(d<1 || d>25 || s<1 || s>96 || o<1 || o>96)return 2;
    int p=s*s, n=d*o*p, m=d*d*o*o;
    Blas blas;
    Device a(d*d*p),face(p*o),ul(p*o),ur(p*o),slice(d*p),tmp(n),l(n),r(n),dest(m),result(m);
    a.push(input,d*d*p);
    face.push(u,p*o);
    prepface<<<blocks(p*o),256>>>(face.x,ul.x,ur.x,s,o);
    CHECK(cudaGetLastError());
    for(int k=0;k<d;k++){
        for(int side=0;side<2;side++){
            cut<<<blocks(d*p),256>>>(a.x,slice.x,d,s,k,side);
            CHECK(cudaGetLastError());
            blas.mul(side?ur.x:ul.x,slice.x,tmp.x,s*o,d*s,s);
            arrange<<<blocks(n),256>>>(tmp.x,side?r.x:l.x,d,s,o,side);
            CHECK(cudaGetLastError());
        }
        blas.mul(l.x,r.x,dest.x,d*o,d*o,p,false,false,k?1:0);
    }
    cross<<<blocks(m),256>>>(dest.x,result.x,d,o,d,o);
    CHECK(cudaGetLastError());
    result.pull(out,m);
    return 0;
}catch(...){return 1;}

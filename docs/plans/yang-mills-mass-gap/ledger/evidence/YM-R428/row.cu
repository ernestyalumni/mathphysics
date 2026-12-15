// YM-R428. One periodic row, with no truncation of intermediate bonds.
// Compile with nvcc -O3 -std=c++17 -lcublas or c++ -x c++ -O3 -std=c++17.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <string>
#include <utility>
#ifdef __CUDACC__
#include <cublas_v2.h>
#define BOTH __host__ __device__
#define CHECK(x) do {int status=(int)(x); if(status){fprintf(stderr,"error %d at %d\n",status,__LINE__); exit(2);}}while(0)
cublasHandle_t h;
#else
#define BOTH
#endif
using Real=double;
struct Spin { Real x,y,z,w; int mx,mz; };
BOTH Real dot(Spin a,Spin b){return a.x*b.x+a.y*b.y+a.z*b.z;}
std::vector<Spin> sphere(int n){
    std::vector<Spin> s;
    Real pi=acos(-1.);
    for(int i=0;i<n;i++){
        Real z=cos(pi*(i+.75)/(n+.5)), d=0;
        for(int t=0;t<15;t++){
            Real u=1,v=z;
            for(int k=2;k<=n;k++){
                Real p=((2*k-1)*z*v-(k-1)*u)/k;
                u=v; v=p;
            }
            d=n*(u-z*v)/(1-z*z);
            z-=v/d;
        }
        Real r=sqrt(1-z*z), w=2/((1-z*z)*d*d)/(4*n);
        for(int j=0;j<2*n;j++){
            s.push_back({r*cos(pi*j/n),r*sin(pi*j/n),z,w,
                        i*2*n+(3*n-j)%(2*n),(n-1-i)*2*n+j});
        }
    }
    return s;
}
#ifdef __CUDACC__
#define ARRAY(T,p,m) T *p=nullptr; CHECK(cudaMalloc(&p,(m)*sizeof(T)))
#define COPY(dst,src,bytes) CHECK(cudaMemcpy(dst,src,bytes,cudaMemcpyHostToDevice))
#define FREE(p) CHECK(cudaFree(p))
#define KERNEL __global__
#define INDEX int i=blockIdx.x*blockDim.x+threadIdx.x; if(i<m)
#define RUN(f,...) f<<<(m+255)/256,256>>>(m,__VA_ARGS__); CHECK(cudaGetLastError())
#else
#define ARRAY(T,p,m) T *p=new T[m]
#define COPY(dst,src,bytes) std::copy_n(src,bytes/sizeof(*(dst)),dst)
#define FREE(p) delete[] p
#define KERNEL
#define INDEX for(int i=0;i<m;i++)
#define RUN(f,...) f(m,__VA_ARGS__)
#endif
KERNEL void start(int m,int q,int L,int c,Real b,const Spin *s,Real *D,Real *v,int *mirror){
    INDEX {
        int ix=i, ref=0, unit=1;
        Spin prev=s[i%q];
        Real sum=0, w=1, obs=0;
        for(int l=0;l<L;l++){
            Spin a=s[ix%q]; ix/=q;
            if(l)sum+=dot(prev,a);
            w*=a.w; obs+=c==1?a.x:a.z;
            ref+=unit*(c==1?a.mx:a.mz); unit*=q;
            prev=a;
        }
        sum+=dot(prev,s[i%q]);
        D[i]=exp(.5*b*sum);
        mirror[i]=ref;
        v[i]=D[i]*sqrt(w)*(c?obs:1.);
    }
}
KERNEL void multiply(int m,const Real *D,const Real *v,Real *y){
    INDEX {y[i]=D[i]*v[i];}
}
KERNEL void normalize(int m,const Real *u,Real *v,Real norm){
    INDEX {v[i]=u[i]/norm;}
}
KERNEL void project(int m,const Real *y,const Real *v,const int *mirror,
                    Real *u,Real *diff,Real ev,int c){
    INDEX {
        diff[i]=y[i]-ev*v[i];
        u[i]=c?.5*(y[i]-y[mirror[i]]):y[i];
    }
}
Real inner(int m,const Real *u,const Real *v){
    Real r=0;
#ifdef __CUDACC__
    CHECK(cublasDdot(h,m,u,1,v,1,&r));
#else
    for(int i=0;i<m;i++)r+=u[i]*v[i];
#endif
    return r;
}
// Contract the first index and rotate the new index to the last position.
// L rotations restore the original site order.
void mode(int q,int r,const Real *K,const Real *a,Real *out){
#ifdef __CUDACC__
    Real one=1,zero=0;
    CHECK(cublasDgemm(h,CUBLAS_OP_T,CUBLAS_OP_N,r,q,q,&one,a,q,K,q,&zero,out,r));
#else
    for(int j=0;j<q;j++)for(int i=0;i<r;i++){
        Real val=0;
        for(int t=0;t<q;t++)val+=a[i*q+t]*K[j*q+t];
        out[j*r+i]=val;
    }
#endif
}
void cell(Real beta,int L,int n){
    auto grid=sphere(n);
    int q=grid.size(),m=1;
    for(int l=0;l<L;l++)m*=q;
    std::vector<Real> kernel;
    for(auto a:grid)for(auto b:grid)kernel.push_back(sqrt(a.w*b.w)*exp(beta*dot(a,b)));
    ARRAY(Spin,s,q); ARRAY(Real,K,q*q); ARRAY(Real,D,m); ARRAY(int,mirror,m);
    ARRAY(Real,v,m); ARRAY(Real,a,m); ARRAY(Real,b,m); ARRAY(Real,u,m);
    COPY(s,grid.data(),q*sizeof(Spin)); COPY(K,kernel.data(),q*q*sizeof(Real));
    Real ev[3]={},err[3]={};
    for(int c=0;c<3;c++){
        RUN(start,q,L,c,beta,s,D,u,mirror);
        for(int it=1;it<=600;it++){
            Real norm=sqrt(inner(m,u,u));
            RUN(normalize,u,v,norm);
            RUN(multiply,D,v,a);
            for(int l=0;l<L;l++){mode(q,m/q,K,a,b); std::swap(a,b);}
            RUN(multiply,D,a,b);
            ev[c]=inner(m,v,b);
            RUN(project,b,v,mirror,u,a,ev[c],c);
            err[c]=sqrt(inner(m,a,a))/ev[c];
            if(err[c]<=1e-8 || it==600){
                fprintf(stderr,"beta %.1f L %d n %d channel %d iterations %d residual %.3g\n",
                        beta,L,n,c,it,err[c]);
                break;
            }
        }
    }
    printf("%.1f,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
           beta,L,n,ev[0],ev[1],ev[2],err[0],err[1],err[2]); fflush(stdout);
    FREE(s); FREE(K); FREE(D); FREE(mirror); FREE(v); FREE(a); FREE(b); FREE(u);
}
int main(int argc,char **argv){
    if(argc!=2)return 1;
    std::string task=argv[1];
#ifdef __CUDACC__
    CHECK(cublasCreate(&h));
#endif
    puts("beta,L,n,e,x,z,re,rx,rz");
    for(int b:{1,3,6,10,12,14,16,18,20}){
        if(task=="extension" && (b==1||b==12||b==20))cell(b/10.,6,3);
        for(int L=2;L<=6;L++)for(int n=2;n<=(L<=3?6:8-L);n++){
            if((task=="A"&&L<=3)||(task=="B"&&L>=4)||
               (task=="arm"&&L==2&&n<=3)||(task=="cpu"&&L==3&&n<=3))
                cell(b/10.,L,n);
        }
    }
#ifdef __CUDACC__
    CHECK(cublasDestroy(h));
#endif
}


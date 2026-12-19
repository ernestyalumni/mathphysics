// SU2 open cube disk convolution and conditional variance pilot.
#include <cuda_runtime.h>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <algorithm>

struct Triple {
    double value;
    double first;
    double second;
};

struct Coeff {
    Triple two;
    Triple three;
    double four;
};

struct Result {
    double d2, d3, norm2, norm3, a2, a3;
};

static void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

static Triple a_coefficient(int n, double beta) {
    if (beta==0.) {
        return {n==0 ? 1. : 0., n==1 ? .25 : 0.,
                n==0 ? .25 : (n==2 ? 1./12 : 0.)};
    }
    int v=n+1;
    auto bessel=[beta](int k){ return std::cyl_bessel_i(std::abs(k),beta); };
    double i=bessel(v), ip=(bessel(v-1)+bessel(v+1))/2;
    double ipp=(bessel(v-2)+2*i+bessel(v+2))/4;
    return {2*i/beta, 2*ip/beta-2*i/(beta*beta),
            2*ipp/beta-4*ip/(beta*beta)+4*i/(beta*beta*beta)};
}

static Triple power_coefficient(const Triple& a, int m, int dim) {
    double val=std::pow(a.value,m);
    double p=std::pow(a.value,m-1);
    double pp=std::pow(a.value,m-2);
    return {dim*val, dim*m*p*a.first,
            dim*(m*(m-1)*pp*a.first*a.first+m*p*a.second)};
}

__global__ void integrate(const Coeff* table, int cap, int order, Result* out) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j>=order) return;
    double theta=3.14159265358979323846*(j+1)/(order+1);
    double x=cos(theta), sn=sin(theta);
    double wt=2.*sn*sn/(order+1);
    Triple two={0.,0.,0.}, three={0.,0.,0.};
    double four=0.;
    double prev=0., curr=1.;
    for (int n=0;n<=cap;++n) {
        Coeff c=table[n];
        two.value+=c.two.value*curr;
        two.first+=c.two.first*curr;
        two.second+=c.two.second*curr;
        three.value+=c.three.value*curr;
        three.first+=c.three.first*curr;
        three.second+=c.three.second*curr;
        four+=c.four*curr;
        double next=2*x*curr-prev;
        prev=curr;
        curr=next;
    }
    out[j]={wt*four*(two.second-two.first*two.first/two.value),
            wt*three.value*(three.second-three.first*three.first/three.value),
            wt*two.value*four,wt*three.value*three.value,two.value,three.value};
}

int main() {
    try {
        std::cout << "beta,cap,order,Z,var,D2,D3,R,norm2,norm3,minA2,minA3\n"
                  << std::setprecision(17);
        for (double beta : {0.,.01,.05,.1,.5,1.,2.3898,3.,4.}) {
            for (int cap : {8,16,32}) {
                std::vector<Coeff> table;
                long double z=0,zp=0,zpp=0;
                for (int n=0;n<=cap;++n) {
                    Triple a=a_coefficient(n,beta);
                    int dim=n+1;
                    Triple zc=power_coefficient(a,6,dim*dim);
                    z+=zc.value;
                    zp+=zc.first;
                    zpp+=zc.second;
                    table.push_back({power_coefficient(a,2,dim),
                                     power_coefficient(a,3,dim),
                                     power_coefficient(a,4,dim).value});
                }
                long double var=zpp/z-(zp/z)*(zp/z);
                Coeff* device;
                check(cudaMalloc(&device,table.size()*sizeof(Coeff)));
                check(cudaMemcpy(device,table.data(),table.size()*sizeof(Coeff),
                                 cudaMemcpyHostToDevice));
                for (int order : {32,64,128}) {
                    Result* d_result;
                    check(cudaMalloc(&d_result,order*sizeof(Result)));
                    integrate<<<(order+127)/128,128>>>(device,cap,order,d_result);
                    check(cudaGetLastError());
                    std::vector<Result> values(order);
                    check(cudaMemcpy(values.data(),d_result,order*sizeof(Result),
                                     cudaMemcpyDeviceToHost));
                    check(cudaFree(d_result));
                    long double d2=0,d3=0,n2=0,n3=0;
                    double mina2=std::numeric_limits<double>::infinity();
                    double mina3=mina2;
                    for (auto v : values) {
                        d2+=v.d2; d3+=v.d3; n2+=v.norm2; n3+=v.norm3;
                        mina2=std::min(mina2,v.a2); mina3=std::min(mina3,v.a3);
                    }
                    d2/=z; d3/=z;
                    if (mina2<=0 || mina3<=0 || var<=0)
                        throw std::runtime_error("nonpositive conditional or global partition variance");
                    long double ratio=(3*d2+4*d3)/var;
                    std::cout << beta << ',' << cap << ',' << order << ',' << z << ','
                              << var << ',' << d2 << ',' << d3 << ',' << ratio << ','
                              << std::abs(n2/z-1) << ',' << std::abs(n3/z-1) << ','
                              << mina2 << ',' << mina3 << '\n';
                }
                check(cudaFree(device));
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

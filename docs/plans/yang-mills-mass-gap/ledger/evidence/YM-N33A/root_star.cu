// Positive three-angle quadrature for the two SU2 pinned root stars.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

struct Node {
    double value;
    double deficit;
    double weight;
};

static void check(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}

static void append_legendre(std::vector<Node>& nodes, int n, double lo, double hi,
                            bool pair_angle) {
    const double pi = std::acos(-1.);
    for (int i = 0; i < n; ++i) {
        double x = std::cos(pi * (i + 0.75) / (n + 0.5));
        double derivative = 0.;
        for (int it = 0; it < 100; ++it) {
            double previous = 1., current = x;
            for (int k = 2; k <= n; ++k) {
                double next = ((2*k-1)*x*current-(k-1)*previous)/k;
                previous = current;
                current = next;
            }
            derivative = n*(x*current-previous)/(x*x-1);
            double dx = current/derivative;
            x -= dx;
            if (std::abs(dx) < 2e-16) break;
        }
        double angle = (hi+lo)/2 + (hi-lo)/2*x;
        double weight = (hi-lo)/((1-x*x)*derivative*derivative)
                        * 2/pi * std::pow(std::sin(angle),2);
        if (pair_angle) {
            double delta = 4*std::pow(std::sin(angle/4),2);
            nodes.push_back({2-delta, delta, weight});
        } else {
            nodes.push_back({0., 2*std::pow(std::sin(angle/2),2), weight});
        }
    }
}

static std::vector<Node> make_nodes(int n, double beta, double power, bool pair) {
    const double pi = std::acos(-1.);
    double split = beta > 0 ? std::min(pi,8*std::pow(beta,-power)) : pi;
    std::vector<Node> nodes;
    append_legendre(nodes,n,0,split,pair);
    if (split < pi) append_legendre(nodes,n,split,pi,pair);
    return nodes;
}

__global__ void contract(const Node* a, int na, const Node* b, int nb,
                         const Node* phi, int np, double beta, bool bad,
                         double* partial) {
    int idx = blockDim.x*blockIdx.x + threadIdx.x;
    int total = na*nb*np;
    double value = 0;
    if (idx < total) {
        int k=idx%np, j=(idx/np)%nb, i=idx/(nb*np);
        Node x=a[i], y=b[j], z=phi[k];
        double cost;
        if (bad) {
            double distance=x.deficit-y.deficit;
            cost=y.deficit*(2+y.value)+0.5*distance*distance;
        } else {
            cost=0.5*(x.deficit+y.deficit)*(4+x.value+y.value);
        }
        cost += x.value*y.value*z.deficit;
        value=x.weight*y.weight*z.weight*exp(-beta*cost);
    }
    __shared__ double work[256];
    work[threadIdx.x]=value;
    __syncthreads();
    for (int stride=128;stride>0;stride/=2) {
        if (threadIdx.x<stride) work[threadIdx.x]+=work[threadIdx.x+stride];
        __syncthreads();
    }
    if (!threadIdx.x) partial[blockIdx.x]=work[0];
}

static Node* transfer(const std::vector<Node>& nodes) {
    Node* address;
    check(cudaMalloc(&address,nodes.size()*sizeof(Node)));
    check(cudaMemcpy(address,nodes.data(),nodes.size()*sizeof(Node),cudaMemcpyHostToDevice));
    return address;
}

int main() {
    try {
        std::cout << "pin,beta,order,partition\n" << std::setprecision(17);
        for (bool bad : {false,true}) {
            for (double beta : {0.,0.0625,1.,4.,16.,64.,256.,1024.,4096.}) {
                for (int n : {24,48,96}) {
                    auto a=make_nodes(n,beta,bad ? 0.25 : 0.5,true);
                    auto b=make_nodes(n,beta,0.5,true);
                    auto p=make_nodes(n,beta,0.5,false);
                    Node* da=transfer(a);
                    Node* db=transfer(b);
                    Node* dp=transfer(p);
                    int count=int(a.size()*b.size()*p.size());
                    int blocks=(count+255)/256;
                    double* result;
                    check(cudaMalloc(&result,blocks*sizeof(double)));
                    contract<<<blocks,256>>>(da,int(a.size()),db,int(b.size()),dp,int(p.size()),
                                             beta,bad,result);
                    check(cudaGetLastError());
                    std::vector<double> host(blocks);
                    check(cudaMemcpy(host.data(),result,blocks*sizeof(double),cudaMemcpyDeviceToHost));
                    long double total=0;
                    for (double v : host) total += v;
                    check(cudaFree(da));
                    check(cudaFree(db));
                    check(cudaFree(dp));
                    check(cudaFree(result));
                    std::cout << (bad ? "bad" : "good") << ',' << beta << ',' << n << ',' << total << '\n';
                }
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

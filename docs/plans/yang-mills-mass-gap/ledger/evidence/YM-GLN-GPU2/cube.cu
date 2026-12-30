#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <utility>
#include <vector>

static void checked(cudaError_t status) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(status));
        std::exit(2);
    }
}

static void checked(cublasStatus_t status) {
    if (status != CUBLAS_STATUS_SUCCESS) {
        std::fprintf(stderr, "cuBLAS error %d\n", int(status));
        std::exit(2);
    }
}

__global__ void layer(const double* x, const double* y, const double* w,
                      double* tensor, int n, int size) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= size) return;
    const int a = t % n, b = (t/n) % n;
    const int c = (t/(n*n)) % n, d = t/(n*n*n);
    tensor[t] = w[a]*w[b]*w[c]*w[d] * x[a+n*b]*y[b+n*c]*x[c+n*d]*y[d+n*a];
}

__global__ void rotate(const double* from, double* to, int n, int size) {
    const int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= size) return;
    to[t/n + (size/n)*(t % n)] = from[t];
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    int device;
    cudaDeviceProp prop{};
    checked(cudaGetDevice(&device));
    checked(cudaGetDeviceProperties(&prop, device));
    std::fprintf(stderr, "CUDA device: %s, sm_%d%d\n", prop.name, prop.major, prop.minor);
    if (std::strstr(prop.name, "RTX 3060") == nullptr) return 3;

    std::FILE* file = std::fopen(argv[1], "rb");
    if (!file) return 2;
    uint32_t n, jobs;
    if (std::fread(&n,sizeof(n),1,file) != 1 || n != 37 ||
        std::fread(&jobs,sizeof(jobs),1,file) != 1 || jobs != 64) return 2;
    const int size = n*n*n*n;
    const std::size_t bytes = sizeof(double)*size;
    const std::size_t weights = 3*n*n+n;
    std::vector<double> host(weights);
    double *parameters, *initial, *left, *right;
    checked(cudaMalloc(&parameters, weights*sizeof(double)));
    checked(cudaMalloc(&initial, bytes));
    checked(cudaMalloc(&left, bytes));
    checked(cudaMalloc(&right, bytes));
    cublasHandle_t blas;
    checked(cublasCreate(&blas));
    constexpr int block = 256;
    const int grid = (size+block-1)/block;
    const double one = 1, zero = 0;
    for (unsigned job=0; job<jobs; ++job) {
        if (std::fread(host.data(),sizeof(double),weights,file) != weights) return 2;
        checked(cudaMemcpy(parameters,host.data(),weights*sizeof(double),cudaMemcpyHostToDevice));
        double *x=parameters, *y=x+n*n, *z=y+n*n, *w=z+n*n;
        layer<<<grid,block>>>(x,y,w,initial,n,size);
        checked(cudaGetLastError());
        checked(cudaMemcpy(left,initial,bytes,cudaMemcpyDeviceToDevice));
        for (int axis=0; axis<4; ++axis) {
            checked(cublasDgemm(blas,CUBLAS_OP_N,CUBLAS_OP_N,n,size/n,n,
                                &one,z,n,left,n,&zero,right,n));
            rotate<<<grid,block>>>(right,left,n,size);
            checked(cudaGetLastError());
        }
        double trace;
        checked(cublasDdot(blas,size,initial,1,left,1,&trace));
        std::printf("%.17g\n", trace);
    }
    if (std::fgetc(file) != EOF || std::fclose(file) != 0) return 2;
    checked(cublasDestroy(blas));
    checked(cudaFree(parameters));
    checked(cudaFree(initial));
    checked(cudaFree(left));
    checked(cudaFree(right));
}

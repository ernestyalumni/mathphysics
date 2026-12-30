#include <cuda_runtime.h>
#include <cuComplex.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <utility>
#include <vector>

using Complex = cuDoubleComplex;

static void checked(cudaError_t error) {
    if (error != cudaSuccess) {
        std::fprintf(stderr, "%s\n", cudaGetErrorString(error));
        std::exit(2);
    }
}

__constant__ Complex generators[24];

__global__ void lift(const Complex* before, Complex* after, int n, int stride) {
    const int width = n + 1;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= 6 * width * width) return;
    const int g = index / (width * width);
    const int j = (index / width) % width;
    const int k = index % width;
    const int base = g * stride * stride;
    if (n == 0) {
        after[base] = make_cuDoubleComplex(1, 0);
        return;
    }
    Complex value = make_cuDoubleComplex(0, 0);
    for (int a = 0; a < 2; ++a) {
        if (j - a < 0 || j - a >= n) continue;
        const double weight_j = sqrt((a == 0 ? n-j : j) / double(n));
        for (int b = 0; b < 2; ++b) {
            if (k - b < 0 || k - b >= n) continue;
            const double weight_k = sqrt((b == 0 ? n-k : k) / double(n));
            const Complex old = before[base + (j-a)*stride + k-b];
            const Complex product = cuCmul(generators[4*g+2*a+b], old);
            value = cuCadd(value, make_cuDoubleComplex(
                cuCreal(product)*weight_j*weight_k,
                cuCimag(product)*weight_j*weight_k));
        }
    }
    after[base + j*stride + k] = value;
}

__global__ void average(const Complex* matrices, Complex* output, int n, int stride) {
    const int width = n + 1;
    const int size = width * width;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= size) return;
    const int offset = (index / width)*stride + index % width;
    Complex sum = make_cuDoubleComplex(0, 0);
    for (int g = 0; g < 6; ++g) {
        sum = cuCadd(sum, matrices[g*stride*stride+offset]);
    }
    output[index] = make_cuDoubleComplex(cuCreal(sum)/6, cuCimag(sum)/6);
    const double parity = (n % 2 == 0) ? 1.0 : -1.0;
    const Complex partner = make_cuDoubleComplex(parity*cuCreal(sum), parity*cuCimag(sum));
    const Complex lifted = cuCadd(sum, partner);
    output[size+index] = make_cuDoubleComplex(cuCreal(lifted)/12, cuCimag(lifted)/12);
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const std::uint32_t max_degree = 128;
    const int stride = max_degree + 1;
    const std::size_t size = stride * stride;

    int device;
    cudaDeviceProp prop{};
    checked(cudaGetDevice(&device));
    checked(cudaGetDeviceProperties(&prop, device));
    std::fprintf(stderr, "CUDA device: %s, sm_%d%d\n", prop.name, prop.major, prop.minor);
    if (std::strstr(prop.name, "RTX 3060") == nullptr) return 3;

    const double scale = 1.0/std::sqrt(5.0);
    Complex host_generators[24];
    for (int axis = 0; axis < 3; ++axis) {
        for (int sign = 0; sign < 2; ++sign) {
            double v[3]{};
            v[axis] = (sign == 0 ? 2.0 : -2.0)*scale;
            const int g = 2*axis+sign;
            host_generators[4*g] = make_cuDoubleComplex(scale, v[0]);
            host_generators[4*g+1] = make_cuDoubleComplex(v[1], v[2]);
            host_generators[4*g+2] = make_cuDoubleComplex(-v[1], v[2]);
            host_generators[4*g+3] = make_cuDoubleComplex(scale, -v[0]);
        }
    }
    checked(cudaMemcpyToSymbol(generators, host_generators, sizeof(host_generators)));
    Complex *previous, *current, *output;
    checked(cudaMalloc(&previous, 6*size*sizeof(Complex)));
    checked(cudaMalloc(&current, 6*size*sizeof(Complex)));
    checked(cudaMalloc(&output, 2*size*sizeof(Complex)));

    std::FILE* file = std::fopen(argv[1], "wb");
    if (!file) return 2;
    static_assert(sizeof(Complex) == 2*sizeof(double));
    if (std::fwrite(&max_degree, sizeof(max_degree), 1, file) != 1) return 2;

    std::vector<Complex> host_output(2*size);
    constexpr int block = 128;
    for (int n = 0; n <= int(max_degree); ++n) {
        const int count = (n+1)*(n+1);
        lift<<<(6*count+block-1)/block,block>>>(previous, current, n, stride);
        checked(cudaGetLastError());
        average<<<(count+block-1)/block,block>>>(current, output, n, stride);
        checked(cudaGetLastError());
        checked(cudaMemcpy(host_output.data(), output, 2*count*sizeof(Complex),
                           cudaMemcpyDeviceToHost));
        if (std::fwrite(host_output.data(), sizeof(Complex), 2*count, file)
                != std::size_t(2*count)) return 2;
        std::swap(previous, current);
    }
    if (std::fclose(file) != 0) return 2;
    checked(cudaFree(previous));
    checked(cudaFree(current));
    checked(cudaFree(output));
}

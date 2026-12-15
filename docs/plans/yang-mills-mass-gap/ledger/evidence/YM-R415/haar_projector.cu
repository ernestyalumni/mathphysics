// Exact integer SU(2) Haar projector control for YM-R415.
#include <cuda_runtime.h>

#include <cstdlib>
#include <iostream>
#include <string_view>
#include <vector>

constexpr int maximum_dimension = 64;
constexpr int threads = 128;

struct GaussianInteger {
    int real;
    int imaginary;
};

void cuda_check(cudaError_t status) {
    if (status != cudaSuccess) {
        std::cerr << cudaGetErrorString(status) << '\n';
        std::exit(2);
    }
}

__device__ int moment_numerator(const int powers[4]) {
    int result = 1;
    for (int i = 0; i < 4; ++i) {
        if (powers[i] & 1) return 0;
        for (int factor = powers[i] - 1; factor > 1; factor -= 2) result *= factor;
    }
    return result;
}

__global__ void haar_projector(GaussianInteger *output, int legs, int conjugate_first) {
    const int dimension = 1 << legs;
    const int entry = blockIdx.x * blockDim.x + threadIdx.x;
    if (entry >= dimension * dimension) return;
    const int row = entry / dimension, column = entry % dimension;
    // Each matrix element has one real and one imaginary term.
    constexpr int real_coordinates[4] = {0, 2, 2, 0};
    constexpr int imaginary_coordinates[4] = {3, 1, 1, 3};
    constexpr int real_phases[4] = {0, 0, 2, 0};
    constexpr int imaginary_phases[4] = {1, 1, 1, 3};
    GaussianInteger total{0, 0};
    for (int choices = 0; choices < dimension; ++choices) {
        int powers[4] = {};
        int phase = 0;
        for (int leg = 0; leg < legs; ++leg) {
            const int index = 2 * ((row >> leg) & 1) + ((column >> leg) & 1);
            const bool imaginary_term = (choices >> leg) & 1;
            if (imaginary_term) {
                ++powers[imaginary_coordinates[index]];
                phase += leg >= conjugate_first ? -imaginary_phases[index] : imaginary_phases[index];
            } else {
                ++powers[real_coordinates[index]];
                phase += real_phases[index];
            }
        }
        const int moment = moment_numerator(powers);
        switch ((phase + 4 * maximum_dimension) % 4) {
            case 0: total.real += moment; break;
            case 1: total.imaginary += moment; break;
            case 2: total.real -= moment; break;
            default: total.imaginary -= moment;
        }
    }
    output[entry] = total;
}

int main(int argc, char **argv) {
    const bool mutated = argc == 2 && std::string_view(argv[1]) == "--orientation-mutant";
    if (argc > 1 && !mutated) return 2;
    GaussianInteger *device = nullptr;
    cuda_check(cudaMalloc(&device, maximum_dimension * maximum_dimension * sizeof(*device)));
    for (int mode = 0; mode < 3; ++mode) {
        const int legs = mode == 2 ? 5 : 6;
        const int conj = mode == 1 ? (mutated ? 4 : 3) : legs;
        const int dimension = 1 << legs;
        const int count = dimension * dimension;
        std::vector<GaussianInteger> host(count);
        haar_projector<<<(count + threads - 1) / threads, threads>>>(device, legs, conj);
        cuda_check(cudaGetLastError());
        cuda_check(cudaMemcpy(host.data(), device, count * sizeof(*device), cudaMemcpyDeviceToHost));
        for (int k = 0; k < count; ++k)
            std::cout << mode << ',' << k / dimension << ',' << k % dimension << ','
                      << host[k].real << ',' << host[k].imaginary << '\n';
    }
    cuda_check(cudaFree(device));
}

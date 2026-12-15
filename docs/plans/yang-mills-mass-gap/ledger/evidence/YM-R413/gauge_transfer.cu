// Exact modular gauge-transfer oracle for the registered YM-R413 device fixture.
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr int sectors = 8;
constexpr int dimension = 64;
constexpr int sector_area = dimension * dimension;
constexpr int matrix_size = sectors * sector_area;
constexpr int links = 12;

__constant__ Word gpu_gauge[sectors];
__constant__ Word gpu_center[sectors];
__constant__ Word gpu_representative[dimension];
__constant__ Word gpu_plaquette[links];

void check(cudaError_t status) {
    if (status != cudaSuccess) {
        std::cerr << cudaGetErrorString(status) << '\n';
        std::exit(2);
    }
}

__device__ Word weight(int negative, Word a, Word b, Word modulus) {
    Wide result = 1;
    for (int j = 0; j < negative; ++j) result *= a;
    for (int j = negative; j < links; ++j) result *= b;
    return static_cast<Word>(result % modulus);
}

__global__ void build(Word *matrix, Word as, Word bs, Word at, Word bt, Word modulus) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= matrix_size) return;
    int sector = index / sector_area;
    int row = index / dimension % dimension;
    int column = index % dimension;
    Word left = gpu_representative[row], right = gpu_representative[column];
    int negative = 0;
    for (Word mask : gpu_plaquette) negative += __popc(left & mask) & 1;
    Wide electric = 0;
    for (int h = 0; h < sectors; ++h) {
        const bool odd = __popc(static_cast<Word>(h & sector)) & 1;
        for (int g = 0; g < sectors; ++g) {
            const int difference = __popc(left ^ right ^ gpu_center[h] ^ gpu_gauge[g]);
            const Word term = weight(difference, at, bt, modulus);
            electric += odd ? modulus - term : term;
        }
    }
    matrix[index] = (electric % modulus) * weight(negative, as, bs, modulus) % modulus;
}

__global__ void square(const Word *matrix, Word *result, Word modulus) {
    int index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= matrix_size) return;
    int base = index / sector_area * sector_area;
    int row = index / dimension % dimension, column = index % dimension;
    Wide sum = 0;
    for (int k = 0; k < dimension; ++k) {
        sum = (sum + static_cast<Wide>(matrix[base + row * dimension + k])
                           * matrix[base + k * dimension + column]) % modulus;
    }
    result[index] = static_cast<Word>(sum);
}

int next_site(int site, int axis) {
    constexpr std::array<int, 3> shift{0, 1, 2};
    return site ^ shift[axis];
}

Word link(int site, int axis) { return Word{1} << (3 * site + axis); }

std::array<Word, sectors> span(const std::array<Word, 3> &generators) {
    std::array<Word, sectors> masks{};
    for (int i = 0; i < sectors; ++i)
        for (int a = 0; a < 3; ++a)
            if (i & (1 << a)) masks[i] ^= generators[a];
    return masks;
}

void upload_geometry() {
    std::array<Word, 3> gauge{}, center{};
    std::array<Word, links> plaquettes{};
    int n = 0;
    for (int site = 0; site < 4; ++site) {
        for (int a = 0; a < 3; ++a) {
            int end = next_site(site, a);
            if (site) gauge[site - 1] ^= link(site, a);
            if (end) gauge[end - 1] ^= link(site, a);
            if (a == 0 || (site & (1 << (a - 1)))) center[a] ^= link(site, a);
            for (int b = a + 1; b < 3; ++b) {
                plaquettes[n++] = link(site, a) ^ link(next_site(site, a), b)
                                 ^ link(next_site(site, b), a) ^ link(site, b);
            }
        }
    }
    const auto g = span(gauge), h = span(center);
    std::set<Word> action;
    for (Word x : g) for (Word y : h) action.insert(x ^ y);
    if (n != links || action.size() != 64) std::exit(3);
    std::vector<Word> representatives;
    for (Word x = 0; x < (Word{1} << links); ++x) {
        if (std::none_of(action.begin(), action.end(), [x](Word mask) { return (x ^ mask) < x; }))
            representatives.push_back(x);
    }
    if (representatives.size() != dimension) std::exit(3);
    check(cudaMemcpyToSymbol(gpu_gauge, g.data(), sizeof(Word) * sectors));
    check(cudaMemcpyToSymbol(gpu_center, h.data(), sizeof(Word) * sectors));
    check(cudaMemcpyToSymbol(gpu_representative, representatives.data(), sizeof(Word) * dimension));
    check(cudaMemcpyToSymbol(gpu_plaquette, plaquettes.data(), sizeof(Word) * links));
}

std::array<Word, sectors> traces(const Word *gpu, Word modulus) {
    std::vector<Word> host(matrix_size);
    check(cudaMemcpy(host.data(), gpu, sizeof(Word) * matrix_size, cudaMemcpyDeviceToHost));
    std::array<Word, sectors> result{};
    for (int s = 0; s < sectors; ++s) {
        Wide trace = 0;
        for (int i = 0; i < dimension; ++i) trace += host[s * sector_area + i * (dimension + 1)];
        result[s] = static_cast<Word>(trace % modulus);
    }
    return result;
}

int main() {
    constexpr std::array<std::array<Word, 4>, 7> fixtures{{
        {1, 1, 1, 1}, {1, 1, 1, 2}, {3, 4, 0, 1}, {1, 2, 1, 4},
        {1, 4, 3, 4}, {3, 4, 1, 2}, {1, 2, 1, 1},
    }};
    constexpr std::array<Word, 9> primes{
        167772161, 469762049, 754974721, 998244353, 1000000007,
        1000000009, 1004535809, 1224736769, 2013265921,
    };
    upload_geometry();
    Word *matrix = nullptr, *second = nullptr, *fourth = nullptr;
    check(cudaMalloc(&matrix, matrix_size * sizeof(Word)));
    check(cudaMalloc(&second, matrix_size * sizeof(Word)));
    check(cudaMalloc(&fourth, matrix_size * sizeof(Word)));
    constexpr int threads = 128, blocks = (matrix_size + threads - 1) / threads;
    for (std::size_t i = 0; i < fixtures.size(); ++i) {
        const auto [as, bs, at, bt] = fixtures[i];
        for (Word p : primes) {
            build<<<blocks, threads>>>(matrix, as, bs, at, bt, p);
            check(cudaGetLastError());
            square<<<blocks, threads>>>(matrix, second, p);
            check(cudaGetLastError());
            square<<<blocks, threads>>>(second, fourth, p);
            check(cudaGetLastError());
            const auto z1 = traces(matrix, p), z2 = traces(second, p), z4 = traces(fourth, p);
            for (int j = 0; j < sectors; ++j)
                std::cout << i << ',' << p << ',' << j << ',' << z1[j] << ',' << z2[j] << ',' << z4[j] << '\n';
        }
    }
    check(cudaFree(fourth));
    check(cudaFree(second));
    check(cudaFree(matrix));
}

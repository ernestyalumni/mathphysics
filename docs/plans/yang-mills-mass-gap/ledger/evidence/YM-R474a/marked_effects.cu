#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Matrix = std::vector<Word>;

constexpr std::array<Word, 4> primes{{1'000'000'007, 1'000'000'009, 998'244'353, 1'004'535'809}};
constexpr int max_n = 16;
constexpr int max_dim = 32;
constexpr int tile = 16;
constexpr unsigned trace_threads = 128;
constexpr int dot_chunk = 8;
constexpr Wide maximum_product = static_cast<Wide>(primes.back() - 1) * (primes.back() - 1);
static_assert(maximum_product <= std::numeric_limits<Wide>::max() / dot_chunk);
static_assert(maximum_product <=
              std::numeric_limits<Wide>::max() / (max_dim * max_dim / trace_threads));
static_assert(primes.back() <= std::numeric_limits<Word>::max() / 2);

struct Ratio {
    const char* label;
    Word same_numerator;
    Word flip_numerator;
    int denominator_power;
};

constexpr std::array<Ratio, 3> ratios{{
    {"1", 1, 0, 0},
    {"1/2", 3, 1, 2},
    {"3/4", 7, 1, 3},
}};

struct Placement {
    int d;
    int g;
};

constexpr std::array<Placement, 2> placements{{{1, 1}, {2, 3}}};
constexpr std::array<int, 4> counts{{1, 4, 8, 16}};

__host__ __device__ Word add_mod(Word a, Word b, Word prime)
{
    const Word sum = a + b;
    return sum >= prime ? sum - prime : sum;
}

__host__ __device__ Word multiply_mod(Word a, Word b, Word prime)
{
    return static_cast<Word>(static_cast<Wide>(a) * b % prime);
}

Word subtract_mod(Word a, Word b, Word prime)
{
    return a >= b ? a - b : a + prime - b;
}

Word power_mod(Word value, int exponent, Word prime)
{
    Word result = 1;
    while (exponent > 0) {
        if ((exponent & 1) != 0) {
            result = multiply_mod(result, value, prime);
        }
        exponent >>= 1;
        if (exponent > 0) {
            value = multiply_mod(value, value, prime);
        }
    }
    return result;
}

__host__ __device__ Word choose(int n, int k)
{
    k = k < n - k ? k : n - k;
    Word answer = 1;
    for (int j = 1; j <= k; ++j) {
        answer = answer * static_cast<Word>(n + 1 - j) / static_cast<Word>(j);
    }
    return answer;
}

std::size_t elements(int dim)
{
    return static_cast<std::size_t>(dim * dim);
}

Matrix identity(int dim)
{
    Matrix result(elements(dim), 0);
    for (int state = 0; state < dim; ++state) {
        result[state * dim + state] = 1;
    }
    return result;
}

Matrix transfer(int m, Ratio q, Word prime)
{
    const int dim = 1 << m;
    const Word inverse_two = (prime + 1) / 2;
    const Word denominator = power_mod(inverse_two, q.denominator_power, prime);
    const Word same = multiply_mod(q.same_numerator, denominator, prime);
    const Word flip = multiply_mod(q.flip_numerator, denominator, prime);
    std::vector<Word> roots(static_cast<std::size_t>(dim));
    for (int state = 0; state < dim; ++state) {
        const auto bits = static_cast<unsigned>(state);
        const int half_boundary = 2 * __builtin_popcount(bits) -
                                  __builtin_popcount(bits & (bits >> 1));
        roots[state] = power_mod(inverse_two, half_boundary, prime);
    }

    Matrix result(elements(dim));
    for (int row = 0; row < dim; ++row) {
        for (int col = 0; col < dim; ++col) {
            const int changed = __builtin_popcount(static_cast<unsigned>(row ^ col));
            const Word magnetic = multiply_mod(power_mod(same, m - changed, prime),
                                               power_mod(flip, changed, prime), prime);
            const Word electric = multiply_mod(roots[row], roots[col], prime);
            result[row * dim + col] = multiply_mod(electric, magnetic, prime);
        }
    }
    return result;
}

Matrix insertion(int m)
{
    const int dim = 1 << m;
    const int high_bit = 1 << (m - 1);
    Matrix result(elements(dim), 0);
    for (int col = 0; col < dim; ++col) {
        result[col * dim + col] = 1;
        result[(col ^ 1) * dim + col] = 1;
        result[(col ^ high_bit) * dim + col] = 2;
    }
    return result;
}

void check_cuda(cudaError_t result, const char* action)
{
    if (result != cudaSuccess) {
        throw std::runtime_error(std::string(action) + " failed: " + cudaGetErrorString(result));
    }
}

class DeviceWords {
public:
    explicit DeviceWords(std::size_t count)
    {
        check_cuda(cudaMalloc(reinterpret_cast<void**>(&data_), count * sizeof(Word)),
                   "cudaMalloc");
    }

    ~DeviceWords()
    {
        cudaFree(data_);
    }

    DeviceWords(const DeviceWords&) = delete;
    DeviceWords& operator=(const DeviceWords&) = delete;

    Word* data() const
    {
        return data_;
    }

private:
    Word* data_ = nullptr;
};

__global__ void matrix_product(const Word* left, const Word* right, Word* result, int dim,
                               Word prime, int left_stride, int right_stride, bool transpose_left)
{
    const int row = static_cast<int>(blockIdx.y * blockDim.y + threadIdx.y);
    const int col = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (row >= dim || col >= dim) {
        return;
    }
    const int batch = static_cast<int>(blockIdx.z);
    const Word* a = left + batch * left_stride;
    const Word* b = right + batch * right_stride;
    Wide sum = 0;
    for (int k = 0; k < dim; ++k) {
        const int a_index = transpose_left ? k * dim + row : row * dim + k;
        sum += static_cast<Wide>(a[a_index]) * b[k * dim + col];
        if ((k + 1) % dot_chunk == 0) {
            sum %= prime;
        }
    }
    result[(batch * dim + row) * dim + col] = static_cast<Word>(sum % prime);
}

__global__ void trace_effects(const Word* effects, const Word* conjugates, Word* result,
                              int dim, int n, Word prime)
{
    const int i = static_cast<int>(blockIdx.x);
    const int j = static_cast<int>(blockIdx.y);
    const int size = dim * dim;
    const Word* effect_i = effects + i * size;
    const Word* conjugate_j = conjugates + j * size;
    const unsigned lane = threadIdx.x;
    Wide sum = 0;
    for (unsigned index = lane; index < static_cast<unsigned>(size); index += trace_threads) {
        const int row = static_cast<int>(index) / dim;
        const int col = static_cast<int>(index) % dim;
        sum += static_cast<Wide>(conjugate_j[index]) * effect_i[col * dim + row];
    }
    __shared__ Word partial[trace_threads];
    partial[lane] = static_cast<Word>(sum % prime);
    __syncthreads();
    for (unsigned step = trace_threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            partial[lane] = add_mod(partial[lane], partial[lane + step], prime);
        }
        __syncthreads();
    }
    if (lane == 0) {
        const Word weight = multiply_mod(choose(n, i), choose(n, j), prime);
        result[i * (n + 1) + j] = multiply_mod(partial[0], weight, prime);
    }
}

void upload(Word* destination, const Matrix& entries)
{
    check_cuda(cudaMemcpy(destination, entries.data(), entries.size() * sizeof(Word),
                          cudaMemcpyHostToDevice),
               "upload modular matrix");
}

Matrix download(const Word* source, std::size_t count)
{
    Matrix entries(count);
    check_cuda(cudaMemcpy(entries.data(), source, count * sizeof(Word), cudaMemcpyDeviceToHost),
               "download modular matrix");
    return entries;
}

class GpuContraction {
public:
    GpuContraction(int m, Ratio q, Word prime)
        : dim_(1 << m), size_(dim_ * dim_), prime_(prime),
          transfer_powers_(4 * elements(dim_)), w_powers_((max_n + 1) * elements(dim_)),
          complement_powers_((max_n + 1) * elements(dim_)), insertion_(elements(dim_)),
          intermediate_(elements(dim_)), marked_(elements(dim_)), effects_((max_n + 1) * elements(dim_)),
          right_products_((max_n + 1) * elements(dim_)),
          conjugates_((max_n + 1) * elements(dim_)), results_((max_n + 1) * (max_n + 1))
    {
        const Matrix s = transfer(m, q, prime_);
        const Matrix unit = identity(dim_);
        Matrix w(s.size());
        Matrix complement(s.size());
        const Word inverse_four = power_mod((prime_ + 1) / 2, 2, prime_);
        for (std::size_t k = 0; k < s.size(); ++k) {
            const Word twice = add_mod(s[k], s[k], prime_);
            w[k] = multiply_mod(add_mod(unit[k], twice, prime_), inverse_four, prime_);
            complement[k] = subtract_mod(unit[k], w[k], prime_);
        }
        initialize_powers(transfer_powers_, unit, s, 3);
        initialize_powers(w_powers_, unit, w, max_n);
        initialize_powers(complement_powers_, unit, complement, max_n);
        upload(insertion_.data(), insertion(m));
    }

    Word prepare(Placement heat)
    {
        product(slot(transfer_powers_, heat.d), insertion_.data(), intermediate_.data());
        product(intermediate_.data(), slot(transfer_powers_, heat.g), marked_.data());
        const auto marked = download(marked_.data(), elements(dim_));
        Word norm = 0;
        for (Word value : marked) {
            norm = add_mod(norm, multiply_mod(value, value, prime_), prime_);
        }
        return norm;
    }

    Matrix contract(int n)
    {
        // All effects are direct products of the two positive matrix powers.
        const int width = n + 1;
        product(w_powers_.data(), slot(complement_powers_, n), effects_.data(),
                width, size_, -size_);
        product(effects_.data(), marked_.data(), right_products_.data(), width, size_, 0);
        product(marked_.data(), right_products_.data(), conjugates_.data(), width, 0, size_, true);
        const auto axis = static_cast<unsigned>(width);
        trace_effects<<<dim3(axis, axis), trace_threads>>>(effects_.data(), conjugates_.data(),
                                                           results_.data(), dim_, n, prime_);
        check_cuda(cudaGetLastError(), "launch marked trace contraction");
        return download(results_.data(), elements(width));
    }

private:
    Word* slot(const DeviceWords& matrix_array, int power) const
    {
        return matrix_array.data() + power * size_;
    }

    void product(const Word* a, const Word* b, Word* result, int batch = 1,
                 int a_stride = 0, int b_stride = 0, bool transpose_left = false) const
    {
        const auto blocks = static_cast<unsigned>((dim_ + tile - 1) / tile);
        matrix_product<<<dim3(blocks, blocks, static_cast<unsigned>(batch)), dim3(tile, tile)>>>(
            a, b, result, dim_, prime_, a_stride, b_stride, transpose_left);
        check_cuda(cudaGetLastError(), "launch modular matrix product");
    }

    void initialize_powers(const DeviceWords& storage, const Matrix& unit, const Matrix& base,
                           int max_power)
    {
        upload(storage.data(), unit);
        upload(slot(storage, 1), base);
        for (int power = 2; power <= max_power; ++power) {
            product(slot(storage, power - 1), slot(storage, 1), slot(storage, power));
        }
    }

    int dim_;
    int size_;
    Word prime_;
    DeviceWords transfer_powers_;
    DeviceWords w_powers_;
    DeviceWords complement_powers_;
    DeviceWords insertion_;
    DeviceWords intermediate_;
    DeviceWords marked_;
    DeviceWords effects_;
    DeviceWords right_products_;
    DeviceWords conjugates_;
    DeviceWords results_;
};

// A separate scalar q=1 calculation uses indexed physical edges and bit flips.
Matrix diagonal_control(int m, Placement heat, int n, Word prime)
{
    const int dim = 1 << m;
    const int width = n + 1;
    const Word inverse_two = (prime + 1) / 2;
    const Word inverse_four = multiply_mod(inverse_two, inverse_two, prime);
    std::vector<Word> electric(static_cast<std::size_t>(dim));
    Matrix effect(static_cast<std::size_t>(width * dim));
    for (int state = 0; state < dim; ++state) {
        unsigned boundary = 0;
        for (int square = 0; square < m; ++square) {
            if ((state & (1 << square)) != 0) {
                // Vertical edges use indices 0..m, then top and bottom edges.
                boundary ^= (1u << square) | (1u << (square + 1)) |
                            (1u << (m + 1 + square)) | (1u << (2 * m + 1 + square));
            }
        }
        electric[state] = power_mod(inverse_two, __builtin_popcount(boundary), prime);
        const Word w = multiply_mod(add_mod(1, add_mod(electric[state], electric[state], prime),
                                            prime),
                                    inverse_four, prime);
        const Word rest = subtract_mod(1, w, prime);
        for (int i = 0; i <= n; ++i) {
            const Word left = power_mod(w, i, prime);
            const Word right = power_mod(rest, n - i, prime);
            effect[i * dim + state] =
                multiply_mod(choose(n, i), multiply_mod(left, right, prime), prime);
        }
    }

    Matrix result(elements(width), 0);
    constexpr std::array<Word, 3> amplitudes{{1, 1, 2}};
    for (int input = 0; input < dim; ++input) {
        const std::array<int, 3> outputs{{input, input ^ 1, input ^ (1 << (m - 1))}};
        const Word input_factor = power_mod(electric[input], heat.g, prime);
        for (std::size_t k = 0; k < outputs.size(); ++k) {
            const int output = outputs[k];
            const Word output_factor = power_mod(electric[output], heat.d, prime);
            const Word entry = multiply_mod(
                amplitudes[k], multiply_mod(output_factor, input_factor, prime), prime);
            const Word square = multiply_mod(entry, entry, prime);
            for (int i = 0; i <= n; ++i) {
                const Word weighted_input = multiply_mod(square, effect[i * dim + input], prime);
                for (int j = 0; j <= n; ++j) {
                    Word& dst = result[i * width + j];
                    const Word term = multiply_mod(weighted_input, effect[j * dim + output], prime);
                    dst = add_mod(dst, term, prime);
                }
            }
        }
    }
    return result;
}

std::string fixture_name(int m, Ratio q, Placement heat, int n)
{
    std::ostringstream name;
    name << m << ' ' << q.label << ' ' << heat.d << ' ' << heat.g << ' ' << n;
    return name.str();
}

using FourResidues = std::array<Word, primes.size()>;
using FixtureRows = std::vector<FourResidues>;

std::size_t emit_fixtures(std::ostream& output, int m, Ratio q)
{
    std::array<std::array<FixtureRows, counts.size()>, placements.size()> fixtures;
    for (auto& heated : fixtures) {
        for (std::size_t k = 0; k < counts.size(); ++k) {
            heated[k].resize(elements(counts[k] + 1));
        }
    }

    for (std::size_t p = 0; p < primes.size(); ++p) {
        const Word prime = primes[p];
        GpuContraction direct(m, q, prime);
        for (std::size_t h = 0; h < placements.size(); ++h) {
            const Placement heat = placements[h];
            const Word norm = direct.prepare(heat);
            for (std::size_t k = 0; k < counts.size(); ++k) {
                const int n = counts[k];
                const auto weights = direct.contract(n);
                Word sum = 0;
                for (Word weight : weights) {
                    sum = add_mod(sum, weight, prime);
                }
                if (sum != norm) {
                    throw std::runtime_error("binomial sum failed for " + fixture_name(m, q, heat, n)
                                             + " modulo " + std::to_string(prime));
                }
                if (q.denominator_power == 0) {
                    const auto control = diagonal_control(m, heat, n, prime);
                    const auto mismatch = std::mismatch(weights.begin(), weights.end(), control.begin());
                    if (mismatch.first != weights.end()) {
                        const auto index = mismatch.first - weights.begin();
                        throw std::runtime_error("diagonal-electric check failed for "
                                                 + fixture_name(m, q, heat, n) + " modulo "
                                                 + std::to_string(prime) + " at i,j "
                                                 + std::to_string(index / (n + 1)) + ','
                                                 + std::to_string(index % (n + 1)));
                    }
                }
                for (std::size_t index = 0; index < weights.size(); ++index) {
                    fixtures[h][k][index][p] = weights[index];
                }
            }
        }
    }

    std::size_t rows = 0;
    for (std::size_t h = 0; h < placements.size(); ++h) {
        const Placement heat = placements[h];
        for (std::size_t k = 0; k < counts.size(); ++k) {
            const int n = counts[k];
            const int width = n + 1;
            const FixtureRows& weights = fixtures[h][k];
            const std::string fixture = fixture_name(m, q, heat, n);
            bool asymmetric = false;
            for (int i = 0; i <= n; ++i) {
                for (int j = i + 1; j <= n; ++j) {
                    asymmetric = asymmetric || weights[i * width + j] != weights[j * width + i];
                }
            }
            if (heat.d == heat.g && asymmetric) {
                throw std::runtime_error("equal heat placements lost symmetry for " + fixture);
            }
            if (heat.d != heat.g && !asymmetric) {
                std::cerr << "asymmetric heat placement prediction missed for " << fixture << '\n';
            }
            for (int i = 0; i <= n; ++i) {
                for (int j = 0; j <= n; ++j) {
                    const auto& residues = weights[i * width + j];
                    output << "MARK " << fixture << ' ' << i << ' ' << j;
                    for (Word residue : residues) {
                        output << ' ' << residue;
                    }
                    output << '\n';
                    ++rows;
                }
            }
        }
    }
    return rows;
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r474a-marked-effects\n";
        return 2;
    }
    try {
        std::ostringstream canonical;
        std::size_t rows = 0;
        for (int m = 2; m <= 5; ++m) {
            for (const Ratio q : ratios) {
                rows += emit_fixtures(canonical, m, q);
            }
        }
        if (rows != 9576) {
            throw std::logic_error("canonical row count differs from the registered size");
        }
        std::cout << canonical.str();
        std::cout.flush();
        if (!std::cout) {
            throw std::runtime_error("canonical stream write failed");
        }
    } catch (const std::exception& error) {
        std::cerr << "r474a-marked-effects: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

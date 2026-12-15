// Original quotient-coordinate single-omission fourth trace for R444.
// Adapted from R437b patch_fourth.cu at eab63e55 (blob 7cf9bb5c01e4dd11b959a9879e987e255b6b3f50).
#include <cuda_runtime.h>

#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word = std::uint32_t;
using Wide = std::uint64_t;

constexpr int dimension = 8192;
constexpr int sectors = 8;
constexpr int channels = 3;
constexpr int threads = 256;
constexpr int batch_size = 128;
constexpr Word fitted_scale = 7141888;

constexpr std::array<Word, 14> primes{
    998244353, 1004535809, 469762049, 167772161, 754974721,
    1224736769, 2013265921, 1811939329, 2113929217, 1000000007,
    1000000009, 1000000033, 1000000087, 1000000093,
};
constexpr std::array<int, 8> tilts{15, 11, 11, 0, 11, 0, 0, -11};

enum class Projection { Empty, Even, Fit };
constexpr std::array<Projection, 3> projections{
    Projection::Empty, Projection::Even, Projection::Fit,
};

const char *name(Projection projection) {
    switch (projection) {
        case Projection::Empty: return "empty";
        case Projection::Even: return "even";
        case Projection::Fit: return "fit";
    }
    throw std::logic_error("unknown projection");
}

void check(cudaError_t status, const char *operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
    }
}

template <class T>
class DeviceArray {
public:
    explicit DeviceArray(std::size_t count) {
        check(cudaMalloc(reinterpret_cast<void **>(&data_), count * sizeof(T)), "cudaMalloc");
    }

    DeviceArray(const DeviceArray &) = delete;
    DeviceArray &operator=(const DeviceArray &) = delete;

    ~DeviceArray() { cudaFree(data_); }

    T *data() const { return data_; }

    void upload(const std::vector<T> &source) const {
        check(cudaMemcpy(data_, source.data(), source.size() * sizeof(T), cudaMemcpyHostToDevice),
              "upload");
    }

    void download(std::vector<T> &target) const {
        check(cudaMemcpy(target.data(), data_, target.size() * sizeof(T), cudaMemcpyDeviceToHost),
              "download");
    }

private:
    T *data_ = nullptr;
};

struct Modulus {
    Word p;
    Wide reciprocal;

    explicit Modulus(Word prime) : p(prime), reciprocal(0) {
        if (p < 3 || !(p & 1) || p >= (Word{1} << 31)) {
            throw std::invalid_argument("invalid modulus");
        }
        reciprocal = std::numeric_limits<Wide>::max() / p;
    }

    __host__ __device__ Word add(Word a, Word b) const {
        const Word sum = a + b;
        return sum >= p ? sum - p : sum;
    }

    __host__ __device__ Word subtract(Word a, Word b) const {
        return a >= b ? a - b : a + p - b;
    }

    __host__ __device__ Word multiply(Word a, Word b) const {
        const Wide product = static_cast<Wide>(a) * b;
#ifdef __CUDA_ARCH__
        // Inputs are canonical residues. The product fits in 62 bits, and
        // the Barrett quotient is exact or one below the true quotient.
        const Wide quotient = __umul64hi(product, reciprocal);
        const Wide remainder = product - quotient * p;
        return static_cast<Word>(remainder >= p ? remainder - p : remainder);
#else
        return static_cast<Word>(product % p);
#endif
    }

    Word inverse(Word a) const {
        Word result = 1;
        for (Word factor = a, n = p - 2; n != 0; n >>= 1) {
            if (n & 1) {
                result = multiply(result, factor);
            }
            factor = multiply(factor, factor);
        }
        if (multiply(a, result) != 1) {
            throw std::runtime_error("failed to invert the transform normalization");
        }
        return result;
    }
};

template <class T>
T little_endian(std::istream &stream) {
    std::array<unsigned char, sizeof(T)> bytes{};
    if (!stream.read(reinterpret_cast<char *>(bytes.data()), bytes.size())) {
        throw std::runtime_error("truncated primary input");
    }
    T result = 0;
    for (std::size_t i = 0; i < bytes.size(); ++i) {
        result |= static_cast<T>(bytes[i]) << (8 * i);
    }
    return result;
}

struct Input {
    std::vector<Wide> magnetic;
    std::vector<Word> roots;
    std::vector<Word> patterns;
};

bool valid_root(Word value) {
    return value != 0 && value <= (Word{1} << 12) && (value & (value - 1)) == 0;
}

Input read_input(const std::string &path) {
    constexpr std::streamoff expected_bytes =
        8 + 2 * sizeof(Word) + 2 * dimension * sizeof(Wide)
        + 3 * sectors * dimension * sizeof(Word);
    std::ifstream stream(path, std::ios::binary | std::ios::ate);
    if (!stream || stream.tellg() != expected_bytes) {
        throw std::runtime_error("wrong primary input byte count");
    }
    stream.seekg(0);
    std::array<char, 8> magic{};
    if (!stream.read(magic.data(), magic.size()) || std::string(magic.data(), magic.size()) !=
        "YR437BP1" || little_endian<Word>(stream) != dimension ||
        little_endian<Word>(stream) != sectors) {
        throw std::runtime_error("wrong primary input header");
    }

    Input input{
        std::vector<Wide>(2 * dimension),
        std::vector<Word>(2 * sectors * dimension),
        std::vector<Word>(sectors * dimension),
    };
    constexpr Wide magnetic_scale = Wide{1} << 48;
    Wide total = 0;
    for (Wide &coefficient : input.magnetic) {
        coefficient = little_endian<Wide>(stream);
        if (coefficient > magnetic_scale - total) {
            throw std::runtime_error("magnetic coefficients exceed the registered scale");
        }
        total += coefficient;
    }
    if (total != magnetic_scale) {
        throw std::runtime_error("wrong magnetic normalization");
    }
    for (int sector = 0; sector < sectors; ++sector) {
        const int begin = sector * dimension;
        for (int a = 0; a < 2; ++a) {
            for (int i = 0; i < dimension; ++i) {
                const Word root = little_endian<Word>(stream);
                if (!valid_root(root)) {
                    throw std::runtime_error("invalid integral electric root");
                }
                input.roots[2 * begin + a * dimension + i] = root;
            }
        }
        std::array<int, 8> counts{};
        for (int i = 0; i < dimension; ++i) {
            const Word pattern = little_endian<Word>(stream);
            if (pattern >= 16 || (pattern & 1)) {
                throw std::runtime_error("patch pattern does not have pivot zero");
            }
            ++counts[pattern / 2];
            input.patterns[begin + i] = pattern;
        }
        for (int count : counts) {
            if (count != dimension / static_cast<int>(counts.size())) {
                throw std::runtime_error("unequal quotient pattern multiplicity");
            }
        }
    }
    return input;
}

struct PatchData {
    std::vector<Word> f;
    std::vector<Word> e;
};

PatchData patch_data(const Input &input, Projection projection) {
    PatchData patch{std::vector<Word>(2 * sectors * dimension),
                    std::vector<Word>(sectors * dimension)};
    for (int sector = 0; sector < sectors; ++sector) {
        const int begin = sector * dimension;
        for (int i = 0; i < dimension; ++i) {
            const Word pattern = input.patterns[begin + i];
            Word left = 1;
            Word right = 1;
            Word scale = 2;
            if (projection == Projection::Empty) {
                left = (pattern == 0);
                right = 0;
                scale = 1;
            } else if (projection == Projection::Fit) {
                left = static_cast<Word>(16 + tilts[pattern / 2]);
                right = static_cast<Word>(16 - tilts[pattern / 2]);
                scale = fitted_scale;
            }
            const Word squared_norm = left * left + right * right;
            const Word norm = squared_norm == 0 ? 1 : squared_norm;
            if (scale % norm != 0) {
                throw std::logic_error("projector norm does not divide the fixed scale");
            }
            patch.f[2 * begin + i] = left * input.roots[2 * begin + i];
            patch.f[2 * begin + dimension + i] =
                right * input.roots[2 * begin + dimension + i];
            patch.e[begin + i] = scale / norm;
        }
    }
    return patch;
}

__device__ void butterfly(Word *row, int low, int high, Modulus mod) {
    const Word a = row[low];
    const Word b = row[high];
    row[low] = mod.add(a, b);
    row[high] = mod.subtract(a, b);
}

template <bool paired>
__device__ void transform(Word *first, Word *second, Modulus mod) {
    for (int half = 1; half < dimension; half *= 2) {
        for (int i = threadIdx.x; i < dimension / 2; i += blockDim.x) {
            const int low = ((i & ~(half - 1)) << 1) | (i & (half - 1));
            butterfly(first, low, low + half, mod);
            if constexpr (paired) {
                butterfly(second, low, low + half, mod);
            }
        }
        __syncthreads();
    }
}

__device__ Word sum_block(Word value, Word *partial, Modulus mod) {
    partial[threadIdx.x] = value;
    __syncthreads();
    for (int stride = threads / 2; stride > 0; stride /= 2) {
        if (threadIdx.x < stride) {
            partial[threadIdx.x] = mod.add(partial[threadIdx.x], partial[threadIdx.x + stride]);
        }
        __syncthreads();
    }
    return partial[0];
}

// The channels are the transforms of G00+G11, G00-G11 and 2*G01.
// For the full middle slice the amplitudes are the electric roots;
// its G00 and G11 are their squares and the mixed channel is zero.
__global__ void prepare_spectra(const Word *amplitudes, const Word *e, Word *spectra,
                                Modulus mod) {
    extern __shared__ Word values[];
    const int sector = blockIdx.x / channels;
    const int channel = blockIdx.x % channels;
    const Word *left = amplitudes + 2 * sector * dimension;
    const Word *right = left + dimension;
    Word *dest = spectra + (sector * channels + channel) * dimension;

    if (e == nullptr && channel == 2) {
        for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
            dest[i] = 0;
        }
        return;
    }

    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        Word value = 0;
        if (channel == 2) {
            const Word product = mod.multiply(left[i], right[i]);
            value = mod.add(product, product);
        } else {
            const Word a = mod.multiply(left[i], left[i]);
            const Word b = mod.multiply(right[i], right[i]);
            value = channel == 0 ? mod.add(a, b) : mod.subtract(a, b);
        }
        values[i] = e == nullptr ? value : mod.multiply(e[sector * dimension + i], value);
    }
    __syncthreads();
    transform<false>(values, nullptr, mod);

    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        dest[i] = values[i];
    }
}

template <bool difference>
__device__ void magnetic_channels(Word *parallel, Word *cross, const Word *m0,
                                  const Word *m1, int v, Modulus mod) {
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        const Word a = m0[i];
        const Word b = m1[i];
        const Word c = m0[i ^ v];
        const Word d = m1[i ^ v];
        const Word h00 = mod.multiply(a, c);
        const Word h11 = mod.multiply(b, d);
        const Word h01 = mod.multiply(a, d);
        const Word h10 = mod.multiply(b, c);
        if constexpr (difference) {
            parallel[i] = mod.subtract(h00, h11);
            cross[i] = mod.subtract(h01, h10);
        } else {
            parallel[i] = mod.add(h00, h11);
            cross[i] = mod.add(h01, h10);
        }
    }
    __syncthreads();
    transform<true>(parallel, cross, mod);
}

template <bool difference>
__device__ Word endpoint_sum(const Word *f0, const Word *f1, int x, int z,
                             Word parallel, Word cross, Modulus mod) {
    const Word w00 = mod.multiply(f0[x], f0[z]);
    const Word w11 = mod.multiply(f1[x], f1[z]);
    const Word w01 = mod.multiply(f0[x], f1[z]);
    const Word w10 = mod.multiply(f1[x], f0[z]);
    const Word p = difference ? mod.subtract(w00, w11) : mod.add(w00, w11);
    const Word c = difference ? mod.subtract(w01, w10) : mod.add(w01, w10);
    return mod.add(mod.multiply(p, parallel), mod.multiply(c, cross));
}

__device__ void accumulate_band(Word *workspace, const Word *m0, const Word *f0,
                                const Word *spectra, int v, Modulus mod) {
    Word *parallel = workspace;
    Word *cross = workspace + dimension;
    Word *accumulator = workspace + 2 * dimension;
    const Word *m1 = m0 + dimension;
    const Word *f1 = f0 + dimension;
    const Word *sum_spectrum = spectra;
    const Word *diff_spectrum = spectra + dimension;
    const Word *mixed_spectrum = spectra + 2 * dimension;

    // H_P=h00+h11 and H_R=h01+h10. G+=G00+G11 and Gx=2*G01.
    // The sums of the diagonal and off-diagonal endpoint channels are
    // H_P*G+ + H_R*Gx and H_R*G+ + H_P*Gx, with XOR convolutions.
    magnetic_channels<false>(parallel, cross, m0, m1, v, mod);
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        const Word hp = parallel[i];
        const Word hr = cross[i];
        const Word gp = sum_spectrum[i];
        const Word gx = mixed_spectrum[i];
        parallel[i] = mod.add(mod.multiply(hp, gp), mod.multiply(hr, gx));
        cross[i] = mod.add(mod.multiply(hr, gp), mod.multiply(hp, gx));
    }
    __syncthreads();
    transform<true>(parallel, cross, mod);
    for (int x = threadIdx.x; x < dimension; x += blockDim.x) {
        accumulator[x] = endpoint_sum<false>(f0, f1, x, x ^ v, parallel[x], cross[x], mod);
    }
    __syncthreads();

    // The two channel differences are (h00-h11)*G- and (h01-h10)*G-.
    // Both inverse transforms omit their divisor. The completed accumulator
    // therefore equals 2*N*B_v for either choice of middle slice.
    magnetic_channels<true>(parallel, cross, m0, m1, v, mod);
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        parallel[i] = mod.multiply(parallel[i], diff_spectrum[i]);
        cross[i] = mod.multiply(cross[i], diff_spectrum[i]);
    }
    __syncthreads();
    transform<true>(parallel, cross, mod);

    for (int x = threadIdx.x; x < dimension; x += blockDim.x) {
        const Word tail = endpoint_sum<true>(f0, f1, x, x ^ v, parallel[x], cross[x], mod);
        accumulator[x] = mod.add(accumulator[x], tail);
    }
    __syncthreads();
}

__global__ void marked_differences(const Word *magnetic, const Word *f, const Word *e,
                                    const Word *retained_spectra, const Word *full_spectra,
                                    Word *scratch, Word *result, int begin, Modulus mod) {
    extern __shared__ Word values[];
    __shared__ Word partial[threads];
    const int sector = blockIdx.x / batch_size;
    const int v = begin + blockIdx.x % batch_size;
    const int spectrum_offset = sector * channels * dimension;
    const Word *amplitudes = f + 2 * sector * dimension;
    const Word *scales = e + sector * dimension;
    const Word *accumulator = values + 2 * dimension;
    Word *retained_band = scratch + blockIdx.x * dimension;

    // Preserve the first row in private global scratch for this block.
    // The second accumulation can then reuse all three shared-memory rows.
    accumulate_band(values, magnetic, amplitudes, retained_spectra + spectrum_offset, v, mod);
    for (int x = threadIdx.x; x < dimension; x += blockDim.x) {
        retained_band[x] = accumulator[x];
    }
    __syncthreads();
    accumulate_band(values, magnetic, amplitudes, full_spectra + spectrum_offset, v, mod);

    Word term = 0;
    for (int x = threadIdx.x; x < dimension; x += blockDim.x) {
        const Word scale = mod.multiply(scales[x], scales[x ^ v]);
        const Word product = mod.multiply(retained_band[x], accumulator[x]);
        term = mod.add(term, mod.multiply(scale, product));
    }
    const Word sum = sum_block(term, partial, mod);
    if (threadIdx.x == 0) {
        result[blockIdx.x] = sum;
    }
}

constexpr int short_shared_bytes = dimension * sizeof(Word);
constexpr int patch_shared_bytes = 3 * short_shared_bytes;
constexpr std::size_t scratch_size = std::size_t{sectors} * batch_size * dimension;
constexpr std::size_t global_bytes = sizeof(Word) * (
    (2 + 5 * sectors + 2 * channels * sectors) * dimension + sectors * batch_size
    + scratch_size
);
static_assert(dimension % batch_size == 0);
static_assert(global_bytes < (std::size_t{1} << 30));

void configure_device() {
    int device = 0;
    int limit = 0;
    check(cudaGetDevice(&device), "cudaGetDevice");
    check(cudaDeviceGetAttribute(&limit, cudaDevAttrMaxSharedMemoryPerBlockOptin, device),
          "query opt-in CUDA shared memory");
    if (patch_shared_bytes + threads * static_cast<int>(sizeof(Word)) > limit) {
        throw std::runtime_error("device cannot hold the three Walsh rows in one block");
    }
    check(cudaFuncSetAttribute(marked_differences, cudaFuncAttributeMaxDynamicSharedMemorySize,
                               patch_shared_bytes),
          "configure marked trace shared memory");
}

struct Workspace {
    DeviceArray<Word> magnetic{2 * dimension};
    DeviceArray<Word> roots{2 * sectors * dimension};
    DeviceArray<Word> f{2 * sectors * dimension};
    DeviceArray<Word> e{sectors * dimension};
    DeviceArray<Word> retained_spectra{channels * sectors * dimension};
    DeviceArray<Word> full_spectra{channels * sectors * dimension};
    DeviceArray<Word> scratch{scratch_size};
    DeviceArray<Word> differences{sectors * batch_size};
};

std::array<Word, sectors> compute(const Input &input, const Workspace &gpu, Modulus mod) {
    std::vector<Word> magnetic(input.magnetic.size());
    for (std::size_t i = 0; i < magnetic.size(); ++i) {
        magnetic[i] = static_cast<Word>(input.magnetic[i] % mod.p);
    }
    gpu.magnetic.upload(magnetic);

    prepare_spectra<<<sectors * channels, threads, short_shared_bytes>>>(
        gpu.f.data(), gpu.e.data(), gpu.retained_spectra.data(), mod);
    check(cudaGetLastError(), "launch the retained middle spectrum transform");
    prepare_spectra<<<sectors * channels, threads, short_shared_bytes>>>(
        gpu.roots.data(), nullptr, gpu.full_spectra.data(), mod);
    check(cudaGetLastError(), "launch the full middle spectrum transform");

    std::vector<Word> contributions(sectors * batch_size);
    std::array<Word, sectors> result{};
    for (int begin = 0; begin < dimension; begin += batch_size) {
        marked_differences<<<sectors * batch_size, threads, patch_shared_bytes>>>(
            gpu.magnetic.data(), gpu.f.data(), gpu.e.data(), gpu.retained_spectra.data(),
            gpu.full_spectra.data(), gpu.scratch.data(), gpu.differences.data(), begin, mod);
        check(cudaGetLastError(), "launch marked trace batch");
        gpu.differences.download(contributions);
        for (int sector = 0; sector < sectors; ++sector) {
            for (int i = 0; i < batch_size; ++i) {
                result[sector] = mod.add(result[sector], contributions[sector * batch_size + i]);
            }
        }
    }

    const Word inverse = mod.inverse(2 * dimension);
    const Word normalization = mod.multiply(inverse, inverse);
    for (Word &value : result) {
        value = mod.multiply(value, normalization);
    }
    return result;
}

void run(const Input &input, bool pilot) {
    configure_device();
    const Workspace gpu;
    gpu.roots.upload(input.roots);
    const int first_projection = pilot ? 0 : 1;
    const std::size_t prime_count = pilot ? 1 : primes.size();
    std::array<std::array<std::array<Word, sectors>, primes.size()>, projections.size()> records{};

    for (int j = first_projection; j < static_cast<int>(projections.size()); ++j) {
        const auto projection = projections[j];
        const auto patch = patch_data(input, projection);
        gpu.f.upload(patch.f);
        gpu.e.upload(patch.e);
        for (std::size_t i = 0; i < prime_count; ++i) {
            const auto start = std::chrono::steady_clock::now();
            records[j][i] = compute(input, gpu, Modulus(primes[i]));
            const double seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            std::cerr << "MARK4 " << name(projection) << " prime " << primes[i]
                      << " seconds " << seconds << " global-bytes " << global_bytes
                      << " dynamic-shared-bytes " << patch_shared_bytes << '\n';
        }
    }

    for (int sector = 0; sector < sectors; ++sector) {
        for (int j = first_projection; j < static_cast<int>(projections.size()); ++j) {
            for (std::size_t i = 0; i < prime_count; ++i) {
                std::cout << "MARK4 " << sector << ' ' << name(projections[j])
                          << ' ' << primes[i] << ' ' << records[j][i][sector] << '\n';
            }
        }
    }
}
}  // namespace

int main(int argc, char **argv) {
    try {
        if (argc == 3) {
            const std::string option(argv[1]);
            if (option == "--pilot" || option == "--production") {
                run(read_input(argv[2]), option == "--pilot");
                return 0;
            }
        }
        std::cerr << "usage: trace_tangent [--pilot|--production] INPUT\n";
        return 2;
    } catch (const std::exception &error) {
        std::cerr << "trace_tangent: " << error.what() << '\n';
        return 1;
    }
}

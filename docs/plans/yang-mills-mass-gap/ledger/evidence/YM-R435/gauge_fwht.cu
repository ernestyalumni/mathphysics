// Exact modular gauge-transfer and local-insertion controls for YM-R435.
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using Word = std::uint32_t;
using Wide = std::uint64_t;

constexpr int sectors = 8;
constexpr int threads = 128;
constexpr int rows_per_sector = 2;
constexpr int max_links = 24;
constexpr std::array<Word, 11> primes{
    998244353, 1004535809, 469762049, 167772161, 754974721,
    1224736769, 2013265921, 1811939329, 2113929217, 1000000007, 1000000009,
};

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
        // For odd p, this is floor(2^64 / p). All inputs are canonical
        // residues and p < 2^31, so additions fit in a Word.
        if (p < 3 || !(p & 1) || p >= (Word{1} << 31)) {
            throw std::invalid_argument("invalid modulus for modular kernels");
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
        // product < p^2 < 2^62. The Barrett quotient is exact or one
        // below the true quotient, and a single correction suffices.
        const Wide quotient = __umul64hi(product, reciprocal);
        const Wide remainder = product - quotient * p;
        return static_cast<Word>(remainder >= p ? remainder - p : remainder);
#else
        return static_cast<Word>(product % p);
#endif
    }

    Word power(Word a, Word n) const {
        Word result = 1;
        while (n != 0) {
            if (n & 1) {
                result = multiply(result, a);
            }
            a = multiply(a, a);
            n >>= 1;
        }
        return result;
    }

    Word inverse_size(int n) const {
        // The dimension is a power of two and the registered moduli are prime.
        const Word inverse = power(static_cast<Word>(n), p - 2);
        if (multiply(static_cast<Word>(n), inverse) != 1) {
            throw std::runtime_error("transform dimension has no computed modular inverse");
        }
        return inverse;
    }
};

struct Geometry {
    const char *label;
    std::array<int, 3> lengths;
    std::array<int, 3> strides;
    int vertices;
    int link_count;
    Word patch;
    std::vector<int> faces;
    std::vector<int> sample_differences;
    std::vector<Word> neutral;
    std::array<Word, sectors> representatives{};

    int coordinate(int site, int axis) const {
        return (site / strides[axis]) % lengths[axis];
    }

    int next(int site, int axis) const {
        if (coordinate(site, axis) + 1 == lengths[axis]) {
            return site - (lengths[axis] - 1) * strides[axis];
        }
        return site + strides[axis];
    }

    static Word link(int site, int axis) {
        return Word{1} << (3 * site + axis);
    }

    Word plaquette(int site, int a, int b) const {
        return link(site, a) ^ link(next(site, a), b)
                             ^ link(next(site, b), a) ^ link(site, b);
    }

    Word divergence(Word mask) const {
        Word result = 0;
        for (int site = 0; site < vertices; ++site) {
            for (int a = 0; a < 3; ++a) {
                if (mask & link(site, a)) {
                    result ^= (Word{1} << site) ^ (Word{1} << next(site, a));
                }
            }
        }
        return result;
    }

    int flux(Word mask) const {
        int result = 0;
        for (int site = 0; site < vertices; ++site) {
            for (int a = 0; a < 3; ++a) {
                if ((mask & link(site, a)) && coordinate(site, a) + 1 == lengths[a]) {
                    result ^= 1 << a;
                }
            }
        }
        return result;
    }

    int dimension() const { return static_cast<int>(neutral.size()); }
    int patch_index() const { return sample_differences.at(1); }
};

std::vector<Word> enumerate_neutral(const std::vector<Word> &faces, int links) {
    // Row-echelon generators make a linear coordinate system: neutral[i ^ j]
    // is neutral[i] ^ neutral[j]. Preserve the original indexed faces as well.
    std::array<Word, max_links> pivots{};
    for (Word candidate : faces) {
        for (int k = links - 1; k >= 0; --k) {
            if (!(candidate & (Word{1} << k))) {
                continue;
            }
            if (pivots[k] == 0) {
                pivots[k] = candidate;
                break;
            }
            candidate ^= pivots[k];
        }
    }

    std::vector<Word> masks{0};
    for (Word pivot : pivots) {
        if (pivot != 0) {
            const auto count = masks.size();
            for (std::size_t i = 0; i < count; ++i) {
                masks.push_back(masks[i] ^ pivot);
            }
        }
    }
    return masks;
}

Geometry make_geometry(const char *label, const std::array<int, 3> &lengths,
                       bool drop_plaquette) {
    const std::array<int, 3> strides{1, lengths[0], lengths[0] * lengths[1]};
    const int vertices = strides[2] * lengths[2];
    Geometry geometry{label, lengths, strides, vertices, 3 * vertices, 0, {}, {}, {}};

    std::vector<Word> face_masks;
    for (int site = 0; site < vertices; ++site) {
        for (int a = 0; a < 3; ++a) {
            for (int b = a + 1; b < 3; ++b) {
                const Word face = geometry.plaquette(site, a, b);
                if (geometry.divergence(face) != 0 || geometry.flux(face) != 0) {
                    throw std::runtime_error("plaquette has nonzero divergence or flux");
                }
                face_masks.push_back(face);
            }
        }
    }
    if (drop_plaquette) {
        face_masks.pop_back();
    }
    if (static_cast<int>(face_masks.size()) != geometry.link_count) {
        throw std::runtime_error("indexed spatial plaquette count mismatch");
    }

    geometry.neutral = enumerate_neutral(face_masks, geometry.link_count);
    const int expected_dimension = 1 << (geometry.link_count - vertices - 2);
    if (geometry.dimension() != expected_dimension) {
        throw std::runtime_error("neutral-mask dimension mismatch");
    }
    std::unordered_map<Word, int> coordinate;
    for (int i = 0; i < expected_dimension; ++i) {
        if (!coordinate.emplace(geometry.neutral[i], i).second) {
            throw std::runtime_error("duplicate neutral mask");
        }
    }
    for (Word face : face_masks) {
        geometry.faces.push_back(coordinate.at(face));
    }

    std::array<Word, 3> winding{};
    for (int a = 0; a < 3; ++a) {
        for (int j = 0; j < lengths[a]; ++j) {
            winding[a] ^= Geometry::link(j * strides[a], a);
        }
    }
    for (int sector = 0; sector < sectors; ++sector) {
        Word representative = 0;
        for (int a = 0; a < 3; ++a) {
            if (sector & (1 << a)) {
                representative ^= winding[a];
            }
        }
        if (geometry.divergence(representative) != 0 || geometry.flux(representative) != sector) {
            throw std::runtime_error("charged representative mismatch");
        }
        geometry.representatives[sector] = representative;
    }

    const bool cube = vertices == 8;
    geometry.patch = geometry.plaquette(0, 0, cube ? 1 : 2);
    if (geometry.patch == 0) {
        throw std::runtime_error("patch must have nonzero boundary");
    }
    geometry.sample_differences = {0, coordinate.at(geometry.patch)};
    if (cube) {
        const Word translated = geometry.plaquette(geometry.next(0, 2), 0, 1);
        geometry.sample_differences.push_back(coordinate.at(geometry.patch ^ translated));
    }
    return geometry;
}

int population(Word mask) {
    int count = 0;
    for (; mask != 0; mask &= mask - 1) {
        ++count;
    }
    return count;
}

struct ElectricData {
    std::vector<Word> diagonal;
    std::vector<Word> marked;
    std::array<Wide, sectors> sums{};
};

ElectricData electric_rows(const Geometry &geometry) {
    const int dimension = geometry.dimension();
    ElectricData data{
        std::vector<Word>(sectors * rows_per_sector * dimension),
        std::vector<Word>(sectors * dimension),
    };
    for (int sector = 0; sector < sectors; ++sector) {
        for (int i = 0; i < dimension; ++i) {
            const Word mask = geometry.neutral[i] ^ geometry.representatives[sector];
            const int weight = population(mask);
            const int paired_weight = population(mask ^ geometry.patch);
            if ((weight + paired_weight) & 1) {
                throw std::runtime_error("patch gives a noninteger square-root weight");
            }
            const Word diagonal = Word{1} << (geometry.link_count - weight);
            const int row = rows_per_sector * sector;
            data.diagonal[row * dimension + i] = diagonal;
            data.diagonal[(row + 1) * dimension + i] = (mask & geometry.patch) == 0 ? diagonal : 0;
            data.marked[sector * dimension + i] =
                Word{1} << (geometry.link_count - (weight + paired_weight) / 2);
            data.sums[sector] += diagonal;
        }
    }
    return data;
}

std::vector<Word> magnetic_coefficients(const Geometry &geometry, bool interacting,
                                       const Modulus &mod) {
    std::vector<Word> coefficients(geometry.dimension());
    if (!interacting) {
        coefficients[0] = mod.power(4, geometry.link_count);
        return coefficients;
    }

    coefficients[0] = 1;
    std::vector<Word> next(coefficients.size());
    for (int face : geometry.faces) {
        for (int i = 0; i < geometry.dimension(); ++i) {
            next[i] = mod.add(mod.add(coefficients[i], coefficients[i]),
                              mod.add(coefficients[i], coefficients[i ^ face]));
        }
        coefficients.swap(next);
    }
    return coefficients;
}

__device__ void transform_in_place(Word *values, int dimension, Modulus mod) {
    for (int half = 1; half < dimension; half *= 2) {
        for (int i = threadIdx.x; i < dimension / 2; i += blockDim.x) {
            const int low = ((i & ~(half - 1)) << 1) | (i & (half - 1));
            const int high = low + half;
            const Word a = values[low];
            const Word b = values[high];
            values[low] = mod.add(a, b);
            values[high] = mod.subtract(a, b);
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
    const Word sum = partial[0];
    __syncthreads();
    return sum;
}

__global__ void transform_electric(const Word *electric, Word *spectrum, int dimension,
                                   Modulus mod) {
    extern __shared__ Word values[];
    const int offset = blockIdx.x * dimension;
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        values[i] = electric[offset + i];
    }
    __syncthreads();
    transform_in_place(values, dimension, mod);
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        spectrum[offset + i] = values[i];
    }
}

__device__ void magnetic_convolution(Word *values, int dimension, const Word *magnetic,
                                     int difference, const Word *electric_spectrum,
                                     Modulus mod) {
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        values[i] = mod.multiply(magnetic[i], magnetic[i ^ difference]);
    }
    __syncthreads();
    transform_in_place(values, dimension, mod);
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        values[i] = mod.multiply(values[i], electric_spectrum[i]);
    }
    __syncthreads();
    // Walsh–Hadamard is its own inverse up to the dimension factor.
    transform_in_place(values, dimension, mod);
}

struct TracePair {
    Word value;
    Word rejected;
};

__global__ void stage_i(const Word *electric, const Word *spectrum, const Word *marked,
                        const Word *magnetic, TracePair *results, int dimension,
                        int patch, Word inverse, Modulus mod) {
    extern __shared__ Word values[];
    __shared__ Word partial[threads];

    constexpr int cases = 3;
    const int sector = blockIdx.x / cases;
    const int kind = blockIdx.x % cases;
    const int original_row = rows_per_sector * sector;
    const int row = original_row + (kind == 1);
    const Word *diagonal = electric + row * dimension;
    const Word *retained = electric + (original_row + 1) * dimension;

    magnetic_convolution(values, dimension, magnetic, kind == 2 ? patch : 0,
                         spectrum + row * dimension, mod);

    Word total = 0;
    Word rejected = 0;
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        const Word weight = kind == 2 ? marked[sector * dimension + i] : diagonal[i];
        const Word term = mod.multiply(weight, mod.multiply(inverse, values[i]));
        total = mod.add(total, term);
        if (kind == 0 && retained[i] == 0) {
            rejected = mod.add(rejected, term);
        }
    }

    const Word sum = sum_block(total, partial, mod);
    const Word loss = sum_block(rejected, partial, mod);
    if (threadIdx.x == 0) {
        results[blockIdx.x] = {sum, loss};
    }
}

__global__ void stage_ii(const Word *electric, const Word *spectrum, const Word *magnetic,
                         const int *sample_indices, Word *results, int dimension,
                         int first, int count, Word inverse, Modulus mod) {
    extern __shared__ Word values[];
    __shared__ Word partial[threads];

    const int row = blockIdx.x / count;
    const int slot = blockIdx.x % count;
    const int difference = sample_indices == nullptr ? first + slot : sample_indices[first + slot];
    const Word *diagonal = electric + row * dimension;
    magnetic_convolution(values, dimension, magnetic, difference,
                         spectrum + row * dimension, mod);

    Word total = 0;
    for (int i = threadIdx.x; i < dimension; i += blockDim.x) {
        const Word convolution = mod.multiply(inverse, values[i]);
        const Word square = mod.multiply(convolution, convolution);
        const Word weight = mod.multiply(diagonal[i], diagonal[i ^ difference]);
        total = mod.add(total, mod.multiply(square, weight));
    }

    const Word sum = sum_block(total, partial, mod);
    if (threadIdx.x == 0) {
        results[blockIdx.x] = sum;
    }
}

void configure_shared_memory(int dimension) {
    const int bytes = dimension * sizeof(Word);
    int device = 0;
    check(cudaGetDevice(&device), "cudaGetDevice");
    int limit = 0;
    check(cudaDeviceGetAttribute(&limit, cudaDevAttrMaxSharedMemoryPerBlock, device),
          "query default CUDA shared memory");
    if (bytes + threads * static_cast<int>(sizeof(Word)) > limit) {
        check(cudaDeviceGetAttribute(&limit, cudaDevAttrMaxSharedMemoryPerBlockOptin, device),
              "query opt-in CUDA shared memory");
        if (bytes + threads * static_cast<int>(sizeof(Word)) > limit) {
            throw std::runtime_error("device cannot fit one Walsh row in shared memory");
        }
        check(cudaFuncSetAttribute(transform_electric, cudaFuncAttributeMaxDynamicSharedMemorySize,
                                   bytes),
              "configure electric transform shared memory");
        check(cudaFuncSetAttribute(stage_i, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes),
              "configure Stage I shared memory");
        check(cudaFuncSetAttribute(stage_ii, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes),
              "configure Stage II shared memory");
    }
}

struct StageIRecord {
    Word z1;
    Word z2;
    Word z2_p0;
    Word reject0;
    Word marked;
};

int record_index(int coupling, int sector, std::size_t prime_index) {
    return static_cast<int>((coupling * sectors + sector) * primes.size() + prime_index);
}

void run_stage_i(const Geometry &geometry) {
    constexpr int cases = 3;
    const int dimension = geometry.dimension();
    const int shared_bytes = dimension * sizeof(Word);
    const auto electric = electric_rows(geometry);
    configure_shared_memory(dimension);

    DeviceArray<Word> gpu_electric(electric.diagonal.size());
    DeviceArray<Word> gpu_spectrum(electric.diagonal.size());
    DeviceArray<Word> gpu_marked(electric.marked.size());
    DeviceArray<Word> gpu_magnetic(dimension);
    DeviceArray<TracePair> gpu_results(sectors * cases);
    gpu_electric.upload(electric.diagonal);
    gpu_marked.upload(electric.marked);

    std::vector<TracePair> results(sectors * cases);
    std::vector<StageIRecord> records(2 * sectors * primes.size());
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const Modulus mod(primes[i]);
        const Word inverse = mod.inverse_size(dimension);
        transform_electric<<<sectors * rows_per_sector, threads, shared_bytes>>>(
            gpu_electric.data(), gpu_spectrum.data(), dimension, mod);
        check(cudaGetLastError(), "launch electric transform");

        for (int coupling = 0; coupling < 2; ++coupling) {
            const auto magnetic = magnetic_coefficients(geometry, coupling == 1, mod);
            gpu_magnetic.upload(magnetic);
            stage_i<<<sectors * cases, threads, shared_bytes>>>(
                gpu_electric.data(), gpu_spectrum.data(), gpu_marked.data(), gpu_magnetic.data(),
                gpu_results.data(), dimension, geometry.patch_index(), inverse, mod);
            check(cudaGetLastError(), "launch Stage I");
            gpu_results.download(results);
            for (int sector = 0; sector < sectors; ++sector) {
                const int offset = sector * cases;
                records[record_index(coupling, sector, i)] = {
                    mod.multiply(magnetic[0], static_cast<Word>(electric.sums[sector] % mod.p)),
                    results[offset].value,
                    results[offset + 1].value,
                    results[offset].rejected,
                    results[offset + 2].value,
                };
            }
        }
    }

    for (int coupling = 0; coupling < 2; ++coupling) {
        const char *name = coupling == 0 ? "free" : "interacting";
        for (int sector = 0; sector < sectors; ++sector) {
            for (std::size_t i = 0; i < primes.size(); ++i) {
                const auto &record = records[record_index(coupling, sector, i)];
                std::cout << "sector " << geometry.label << ' ' << name << ' ' << sector << ' '
                          << primes[i] << ' ' << dimension << ' ' << record.z1 << ' ' << record.z2
                          << ' ' << record.z2_p0 << ' ' << record.reject0 << ' ' << record.marked
                          << '\n';
            }
        }
    }
}

constexpr int fourth_rows = sectors * rows_per_sector;

struct FourthResult {
    std::array<Word, fourth_rows> sums;
    std::vector<Word> samples;
    double seconds;
    std::size_t global_bytes;
    int shared_bytes;
};

FourthResult compute_fourth(const Geometry &geometry, bool full, const Modulus &mod) {
    constexpr int rows = fourth_rows;
    constexpr int batch_size = 128;
    const int dimension = geometry.dimension();
    const int shared_bytes = dimension * sizeof(Word);
    const int sample_size = static_cast<int>(geometry.sample_differences.size());
    const int differences = full ? dimension : sample_size;
    const auto electric = electric_rows(geometry);
    const auto magnetic = magnetic_coefficients(geometry, true, mod);
    const Word inverse = mod.inverse_size(dimension);
    configure_shared_memory(dimension);

    DeviceArray<Word> gpu_electric(electric.diagonal.size());
    DeviceArray<Word> gpu_spectrum(electric.diagonal.size());
    DeviceArray<Word> gpu_magnetic(dimension);
    DeviceArray<int> gpu_sample(sample_size);
    DeviceArray<Word> gpu_results(rows * std::min(batch_size, differences));

    gpu_electric.upload(electric.diagonal);
    gpu_magnetic.upload(magnetic);
    gpu_sample.upload(geometry.sample_differences);
    transform_electric<<<rows, threads, shared_bytes>>>(
        gpu_electric.data(), gpu_spectrum.data(), dimension, mod);
    check(cudaGetLastError(), "launch electric transform");
    check(cudaDeviceSynchronize(), "finish electric transform");

    std::array<Word, rows> sums{};
    std::vector<Word> results;
    const auto start = std::chrono::steady_clock::now();
    for (int first = 0; first < differences; first += batch_size) {
        const int count = std::min(batch_size, differences - first);
        stage_ii<<<rows * count, threads, shared_bytes>>>(
            gpu_electric.data(), gpu_spectrum.data(), gpu_magnetic.data(),
            full ? nullptr : gpu_sample.data(), gpu_results.data(),
            dimension, first, count, inverse, mod);
        check(cudaGetLastError(), "launch Stage II batch");
        results.resize(rows * count);
        gpu_results.download(results);
        if (full) {
            for (int row = 0; row < rows; ++row) {
                for (int j = 0; j < count; ++j) {
                    sums[row] = mod.add(sums[row], results[row * count + j]);
                }
            }
        }
    }

    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    const std::size_t global_bytes = sizeof(Word) * (
        2 * electric.diagonal.size() + magnetic.size() + rows * std::min(batch_size, differences)
    ) + sizeof(int) * sample_size;
    return {sums, full ? std::vector<Word>{} : std::move(results),
            seconds, global_bytes, shared_bytes};
}

void run_stage_ii(const Geometry &geometry, bool full) {
    const Modulus mod(primes.front());
    const auto result = compute_fourth(geometry, full, mod);
    const int sample_size = static_cast<int>(geometry.sample_differences.size());
    const int differences = full ? geometry.dimension() : sample_size;
    std::cerr << "stage-ii differences " << differences << " seconds " << result.seconds
              << " global-bytes " << result.global_bytes << " dynamic-shared-bytes "
              << result.shared_bytes << '\n';

    for (int sector = 0; sector < sectors; ++sector) {
        const int row = rows_per_sector * sector;
        if (full) {
            std::cout << "sample cube interacting " << sector << ' ' << mod.p << " all "
                      << result.sums[row] << ' ' << result.sums[row + 1] << '\n';
        } else {
            for (int j = 0; j < sample_size; ++j) {
                const Word mask = geometry.neutral[geometry.sample_differences[j]];
                std::cout << "sample cube interacting " << sector << ' ' << mod.p << ' ' << mask
                          << ' ' << result.samples[row * sample_size + j]
                          << ' ' << result.samples[(row + 1) * sample_size + j] << '\n';
            }
        }
    }
}

void run_full_fourth(const Geometry &geometry) {
    std::array<std::array<Word, fourth_rows>, primes.size()> sums{};
    for (std::size_t i = 0; i < primes.size(); ++i) {
        const auto result = compute_fourth(geometry, true, Modulus(primes[i]));
        sums[i] = result.sums;
        std::cerr << "fourth prime " << primes[i] << " seconds " << result.seconds
                  << " global-bytes " << result.global_bytes << " dynamic-shared-bytes "
                  << result.shared_bytes << '\n';
    }

    for (int sector = 0; sector < sectors; ++sector) {
        const int row = rows_per_sector * sector;
        for (std::size_t i = 0; i < primes.size(); ++i) {
            std::cout << "fourth cube interacting " << sector << ' ' << primes[i] << ' '
                      << sums[i][row] << ' ' << sums[i][row + 1] << '\n';
        }
    }
}
}  // namespace

int main(int argc, char **argv) {
    try {
        if (argc == 1) {
            run_stage_i(make_geometry("two-site", {1, 1, 2}, false));
            run_stage_i(make_geometry("cube", {2, 2, 2}, false));
            return 0;
        }
        if (argc == 2) {
            const std::string option(argv[1]);
            if (option == "--stage-ii-sample" || option == "--stage-ii-full") {
                run_stage_ii(make_geometry("cube", {2, 2, 2}, false),
                             option == "--stage-ii-full");
                return 0;
            }
            if (option == "--full-fourth") {
                run_full_fourth(make_geometry("cube", {2, 2, 2}, false));
                return 0;
            }
            if (option == "--drop-plaquette") {
                run_stage_i(make_geometry("cube", {2, 2, 2}, true));
                return 0;
            }
        }
        std::cerr << "usage: gauge_fwht "
                     "[--stage-ii-sample|--stage-ii-full|--full-fourth|--drop-plaquette]\n";
        return 2;
    } catch (const std::exception &error) {
        std::cerr << "gauge_fwht: " << error.what() << '\n';
        return 1;
    }
}

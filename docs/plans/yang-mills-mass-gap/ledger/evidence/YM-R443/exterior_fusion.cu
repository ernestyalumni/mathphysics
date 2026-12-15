// Exact SU(2) electric traces for the R443 full cube and plaquette exterior.
// Adapted from YM-R428c C2 fusion.cu at 4ac059ee (blob 88512606e43b7defd391a4ae6820a7f4d8c244ce).
#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using Word = std::uint32_t;
using Wide = std::uint64_t;

constexpr int max_cap = 8;
constexpr int batch_size = 32;
constexpr int twists = 8;
constexpr int axes = 3;
constexpr int horizontal_axes = 2;
constexpr int tile = 16;
constexpr int threads = 256;
constexpr int max_dimension = 2 * max_cap + 1;
constexpr int max_square = max_dimension * max_dimension;

enum class Fault { None, DropLowerPairs, LoseLowerSeams };

struct Task {
    Word prime;
    int cap;
    int twist;
    Word weights[max_cap + 1];
};

struct Case {
    std::string id;
    Task input;
};

struct WorkItem {
    std::size_t position;
    int twist;
};

using Record = std::array<Word, twists>;

void check(cudaError_t status, const char *operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
    }
}

template <class T>
class Buffer {
public:
    explicit Buffer(std::size_t count) {
        check(cudaMalloc(reinterpret_cast<void **>(&data_), count * sizeof(T)), "cudaMalloc");
    }

    Buffer(const Buffer &) = delete;
    Buffer &operator=(const Buffer &) = delete;

    ~Buffer() { cudaFree(data_); }

    T *data() const { return data_; }

private:
    T *data_ = nullptr;
};

__device__ bool triangle(int a, int b, int c) {
    return ((a + b + c) & 1) == 0 && a <= b + c && b <= a + c && c <= a + b;
}

// Full simple-cube edge: fuse its two distinct parallel physical links.
// The second label is on the seam and the two endpoint labels may differ.
__global__ void full_pairs(const Task *tasks, int d, Word *matrix) {
    const int job = blockIdx.y;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    const int n = d * d;
    if (index >= axes * n) {
        return;
    }
    const Task &task = tasks[job];
    const int axis = index / n;
    const int a = index / d % d;
    const int b = index % d;
    const bool twist = (task.twist >> axis) & 1;

    Wide sum = 0;
    for (int i = 0; i <= task.cap; ++i) {
        for (int j = 0; j <= task.cap; ++j) {
            if (!triangle(i, j, a) || !triangle(i, j, b)) {
                continue;
            }
            Word seam = task.weights[j];
            if (twist && (j & 1) && seam != 0) {
                seam = task.prime - seam;
            }
            sum += static_cast<Wide>(task.weights[i]) * seam;
        }
    }
    matrix[job * axes * n + index] = static_cast<Word>(sum % task.prime);
}

// The exterior has only the seam member on each of its lower horizontal
// pairs. A deleted link contributes unity, including when W0 != 1.
__global__ void exterior_pairs(const Task *tasks, int d, Fault fault, Word *matrix) {
    const int job = blockIdx.y;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    const int n = d * d;
    if (index >= horizontal_axes * n) {
        return;
    }
    const Task &task = tasks[job];
    const int axis = index / n;
    const int a = index / d % d;
    const int b = index % d;

    Word value = 0;
    if (fault == Fault::DropLowerPairs) {
        value = a == 0 && b == 0 ? 1 : 0;
    } else if (a == b && a <= task.cap) {
        value = task.weights[a];
        const bool twist = fault != Fault::LoseLowerSeams && ((task.twist >> axis) & 1);
        if (twist && (a & 1) && value != 0) {
            value = task.prime - value;
        }
    }
    matrix[job * horizontal_axes * n + index] = value;
}

__global__ void corners(const Task *tasks, int d, int pair_stride,
                        const Word *matrix, Word *corner) {
    const int job = blockIdx.y;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    const int n = d * d;
    if (index >= horizontal_axes * n * d) {
        return;
    }
    const int axis = index / (n * d);
    const int v = index / n % d;
    const int i = index / d % d;
    const int j = index % d;
    const Word *m = matrix + (job * pair_stride + axis) * n;
    Wide sum = 0;
    for (int k = 0; k < d; ++k) {
        if (triangle(v, i, k)) {
            sum += m[k * d + j];
        }
    }
    corner[horizontal_axes * job * d * n + index] = static_cast<Word>(sum % tasks[job].prime);
}

__global__ void path2(const Task *tasks, int d, const Word *corner, Word *path) {
    const int job = blockIdx.y;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    const int n = d * d;
    if (index >= n * n) {
        return;
    }
    const int a = index / (n * d);
    const int b = index / n % d;
    const int i = index / d % d;
    const int j = index % d;
    const Word *x = corner + (horizontal_axes * job * d + a) * n;
    const Word *y = corner + ((horizontal_axes * job + 1) * d + b) * n;
    Wide sum = 0;
    for (int k = 0; k < d; ++k) {
        sum += static_cast<Wide>(x[i * d + k]) * y[k * d + j];
    }
    path[job * n * n + index] = static_cast<Word>(sum % tasks[job].prime);
}

// Close two length-two paths to a horizontal square. The same contraction
// has full or exterior x/y weights, but emits the same vertical label order.
__global__ void square(const Task *tasks, int d, const Word *path, Word *tensor) {
    const int n = d * d;
    const int job = blockIdx.z;
    const int x = threadIdx.x;
    const int y = threadIdx.y;
    const int a = blockIdx.y * tile + y;
    const int b = blockIdx.x * tile + x;
    const Word *p = path + job * n * n;
    __shared__ Word left[tile][tile + 1];
    __shared__ Word right[tile][tile + 1];

    Wide sum = 0;
    for (int first = 0; first < n; first += tile) {
        const int index = first + x;
        const int c = blockIdx.x * tile + y;
        left[y][x] = a < n && index < n ? p[a * n + index] : 0;
        right[y][x] = c < n && index < n ? p[c * n + (index % d) * d + index / d] : 0;
        __syncthreads();
        #pragma unroll
        for (int j = 0; j < tile; ++j) {
            sum += static_cast<Wide>(left[y][j]) * right[x][j];
        }
        __syncthreads();
    }
    if (a < n && b < n) {
        tensor[(job * n + a) * n + b] = static_cast<Word>(sum % tasks[job].prime);
    }
}

// Map (a,b,c,d) to (b,c,d,e) by contracting a against the full vertical pair.
__global__ void vertical(const Task *tasks, int d, const Word *matrix,
                         const Word *tensor, Word *output) {
    const int job = blockIdx.y;
    const int index = blockIdx.x * blockDim.x + threadIdx.x;
    const int n = d * d * d;
    if (index >= n * d) {
        return;
    }
    const int rest = index / d;
    const int e = index % d;
    const Word *m = matrix + (axes * job + 2) * d * d;
    const Word *h = tensor + job * n * d;
    Wide sum = 0;
    for (int a = 0; a < d; ++a) {
        sum += static_cast<Wide>(m[a * d + e]) * h[a * n + rest];
    }
    output[job * n * d + index] = static_cast<Word>(sum % tasks[job].prime);
}

__global__ void finish(const Task *tasks, int d, const Word *x, const Word *y,
                       Word *result) {
    const int job = blockIdx.x;
    const int id = threadIdx.x;
    const int n = d * d * d * d;
    const Word prime = tasks[job].prime;
    Wide part = 0;
    // For d <= 17 there are at most 327 terms before the first reduction.
    for (int i = id; i < n; i += threads) {
        part += static_cast<Wide>(x[job * n + i]) * y[job * n + i];
    }
    __shared__ Wide sums[threads];
    sums[id] = part % prime;
    __syncthreads();
    for (int stride = threads / 2; stride > 0; stride /= 2) {
        if (id < stride) {
            sums[id] += sums[id + stride];
        }
        __syncthreads();
    }
    if (id == 0) {
        result[job] = static_cast<Word>(sums[0] % prime);
    }
}

int blocks(int n) {
    return (n + threads - 1) / threads;
}

void horizontal_square(const Task *tasks, int d, int count, const Word *pairs,
                       int pair_stride, Word *corner, Word *path, Word *tensor) {
    const int n = d * d;
    const int tiles = (n + tile - 1) / tile;
    corners<<<dim3(blocks(horizontal_axes * d * n), count), threads>>>(
        tasks, d, pair_stride, pairs, corner);
    check(cudaGetLastError(), "launch corners");
    path2<<<dim3(blocks(n * n), count), threads>>>(tasks, d, corner, path);
    check(cudaGetLastError(), "launch length-two paths");
    square<<<dim3(tiles, tiles, count), dim3(tile, tile)>>>(tasks, d, path, tensor);
    check(cudaGetLastError(), "launch horizontal square");
}

void group(const std::vector<Case> &cases, int cap, Fault fault,
           std::vector<Record> &full, std::vector<Record> &exterior) {
    std::vector<WorkItem> work;
    for (std::size_t i = 0; i < cases.size(); ++i) {
        if (cases[i].input.cap == cap) {
            // In particular there is no axis-permutation shortcut for the exterior.
            for (int twist = 0; twist < twists; ++twist) {
                work.push_back({i, twist});
            }
        }
    }
    if (work.empty()) {
        return;
    }

    const int d = 2 * cap + 1;
    const int n = d * d;
    Buffer<Task> gpu_tasks(batch_size);
    Buffer<Word> pairs(batch_size * axes * n);
    Buffer<Word> lower_pairs(batch_size * horizontal_axes * n);
    Buffer<Word> corner(batch_size * horizontal_axes * d * n);
    Buffer<Word> path(batch_size * n * n);
    Buffer<Word> tensor(batch_size * n * n);
    Buffer<Word> transformed(batch_size * n * n);
    Buffer<Word> full_results(batch_size);
    Buffer<Word> exterior_results(batch_size);

    for (std::size_t start = 0; start < work.size(); start += batch_size) {
        const int count = static_cast<int>(
            std::min(work.size() - start, static_cast<std::size_t>(batch_size)));
        std::array<Task, batch_size> batch{};
        for (int j = 0; j < count; ++j) {
            const WorkItem &item = work[start + j];
            batch[j] = cases[item.position].input;
            batch[j].twist = item.twist;
        }
        check(cudaMemcpy(gpu_tasks.data(), batch.data(), count * sizeof(Task),
                         cudaMemcpyHostToDevice),
              "upload batched twist inputs");

        full_pairs<<<dim3(blocks(axes * n), count), threads>>>(gpu_tasks.data(), d, pairs.data());
        check(cudaGetLastError(), "launch full edge pairs");
        horizontal_square(gpu_tasks.data(), d, count, pairs.data(), axes, corner.data(),
                          path.data(), tensor.data());

        // Transform the full upper tensor once. The vertical pair matrices
        // are symmetric, so the two traces differ only in the lower tensor.
        const Word *source = tensor.data();
        for (int a = 0; a < 4; ++a) {
            Word *target = a % 2 == 0 ? path.data() : transformed.data();
            vertical<<<dim3(blocks(n * n), count), threads>>>(
                gpu_tasks.data(), d, pairs.data(), source, target);
            check(cudaGetLastError(), "launch vertical contraction");
            source = target;
        }
        finish<<<count, threads>>>(gpu_tasks.data(), d, tensor.data(),
                                   transformed.data(), full_results.data());
        check(cudaGetLastError(), "launch full trace reduction");

        // The upper tensor is now saved in transformed. Reuse the other
        // two dense buffers to build the distinct lower tensor.
        exterior_pairs<<<dim3(blocks(horizontal_axes * n), count), threads>>>(
            gpu_tasks.data(), d, fault, lower_pairs.data());
        check(cudaGetLastError(), "launch exterior edge matrices");
        horizontal_square(gpu_tasks.data(), d, count, lower_pairs.data(), horizontal_axes,
                          corner.data(), path.data(), tensor.data());
        finish<<<count, threads>>>(gpu_tasks.data(), d, tensor.data(),
                                   transformed.data(), exterior_results.data());
        check(cudaGetLastError(), "launch exterior trace reduction");

        std::array<Word, batch_size> full_values{};
        std::array<Word, batch_size> exterior_values{};
        check(cudaMemcpy(full_values.data(), full_results.data(), count * sizeof(Word),
                         cudaMemcpyDeviceToHost),
              "download full traces");
        check(cudaMemcpy(exterior_values.data(), exterior_results.data(), count * sizeof(Word),
                         cudaMemcpyDeviceToHost),
              "download exterior traces");
        for (int j = 0; j < count; ++j) {
            const WorkItem &item = work[start + j];
            full[item.position][item.twist] = full_values[j];
            exterior[item.position][item.twist] = exterior_values[j];
        }
    }
}

bool is_prime(Word value) {
    if (value <= 2 || !(value & 1)) {
        return false;
    }
    for (Word factor = 3; factor <= value / factor; factor += 2) {
        if (value % factor == 0) {
            return false;
        }
    }
    return true;
}

Word reduce_decimal(const std::string &decimal, Word prime) {
    Word value = 0;
    for (char digit : decimal) {
        if (digit < '0' || digit > '9') {
            throw std::runtime_error("electric weights must be nonnegative decimal integers");
        }
        // The prime is below 2^26, so this Horner step fits in a Word.
        value = (10 * value + static_cast<Word>(digit - '0')) % prime;
    }
    return value;
}

std::vector<Case> read_cases(std::istream &input) {
    std::vector<Case> cases;
    std::set<std::pair<std::string, Word>> records;
    std::set<Word> checked_primes;
    for (std::string line; std::getline(input, line);) {
        std::istringstream row(line);
        Case entry{};
        if (!(row >> entry.id)) {
            continue;
        }
        Task &task = entry.input;
        if (!(row >> task.cap >> task.prime) || task.cap < 0 || task.cap > max_cap ||
            task.prime <= 2 || task.prime >= (Word{1} << 26)) {
            throw std::runtime_error("bad cap or modulus for case " + entry.id);
        }
        const Word order = static_cast<Word>(2 * (3 * task.cap + 2));
        if ((task.prime - 1) % order != 0) {
            throw std::runtime_error("modulus does not support the registered quadrature order");
        }
        if (checked_primes.insert(task.prime).second && !is_prime(task.prime)) {
            throw std::runtime_error("nonprime input modulus");
        }
        if (!records.emplace(entry.id, task.prime).second) {
            throw std::runtime_error("duplicate case and modulus");
        }
        for (int i = 0; i <= task.cap; ++i) {
            std::string weight;
            if (!(row >> weight)) {
                throw std::runtime_error("missing weight for case " + entry.id);
            }
            task.weights[i] = reduce_decimal(weight, task.prime);
        }
        std::string extra;
        if (row >> extra) {
            throw std::runtime_error("extra fields for case " + entry.id);
        }
        cases.push_back(std::move(entry));
    }
    if (!input.eof() || cases.empty()) {
        throw std::runtime_error("missing or unreadable case input");
    }
    return cases;
}

void print(const char *geometry, const Case &input, const Record &record) {
    std::cout << geometry << ' ' << input.id << ' ' << input.input.prime;
    for (Word residue : record) {
        std::cout << ' ' << residue;
    }
    std::cout << '\n';
}

constexpr std::size_t max_allocation = batch_size * (
    sizeof(Task) + sizeof(Word) * ((axes + horizontal_axes) * max_square
                                   + horizontal_axes * max_dimension * max_square
                                   + 3 * max_square * max_square + 2)
);
static_assert(max_allocation < (std::size_t{1} << 30));
}  // namespace

int main(int argc, char **argv) {
    try {
        Fault fault = Fault::None;
        if (argc == 2 && std::string(argv[1]) == "--drop-lower-pairs") {
            fault = Fault::DropLowerPairs;
        } else if (argc == 2 && std::string(argv[1]) == "--lose-lower-seams") {
            fault = Fault::LoseLowerSeams;
        } else if (argc != 1) {
            throw std::runtime_error(
                "usage: exterior_fusion [--drop-lower-pairs|--lose-lower-seams] < INPUT");
        }

        const auto cases = read_cases(std::cin);
        std::vector<Record> full(cases.size());
        std::vector<Record> exterior(cases.size());
        for (int cap = 0; cap <= max_cap; ++cap) {
            group(cases, cap, fault, full, exterior);
        }
        for (std::size_t i = 0; i < cases.size(); ++i) {
            print("full", cases[i], full[i]);
            print("ext", cases[i], exterior[i]);
        }
        std::cerr << "cases " << cases.size() << " maximum-allocation-bytes "
                  << max_allocation << '\n';
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "exterior_fusion: " << error.what() << '\n';
        return 1;
    }
}

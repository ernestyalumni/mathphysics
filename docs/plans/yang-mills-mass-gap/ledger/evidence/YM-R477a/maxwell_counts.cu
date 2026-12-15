#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Count = unsigned int;
using Wide = std::uint64_t;
static_assert(sizeof(Count) == 4);

constexpr std::array<unsigned, 4> radii{{8, 16, 32, 64}};
constexpr unsigned first_threshold = 4 * radii.front();
constexpr unsigned last_threshold = 8 * radii.back();
constexpr unsigned last_shell = last_threshold * last_threshold;
constexpr unsigned threshold_count = last_threshold - first_threshold + 1;
constexpr unsigned shell_extent = last_shell + 1;
constexpr unsigned shell_tile = 16;
constexpr unsigned pair_threads = 256;
constexpr unsigned pair_parts = 32;
constexpr Wide enclosing_side = 2 * last_threshold + 1;
constexpr Wide enclosing_box = enclosing_side * enclosing_side * enclosing_side;
static_assert(enclosing_box <= std::numeric_limits<Count>::max());
static_assert(enclosing_box <= std::numeric_limits<Wide>::max() / enclosing_box);

void check_cuda(cudaError_t result, const char* action)
{
    if (result != cudaSuccess) {
        throw std::runtime_error(std::string(action) + " failed: " + cudaGetErrorString(result));
    }
}

template <class Value>
class DeviceBuffer {
public:
    explicit DeviceBuffer(std::size_t count)
    {
        check_cuda(cudaMalloc(reinterpret_cast<void**>(&data_), count * sizeof(Value)),
                   "cudaMalloc");
    }

    ~DeviceBuffer()
    {
        cudaFree(data_);
    }

    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    Value* data() const
    {
        return data_;
    }

private:
    Value* data_ = nullptr;
};

__device__ unsigned integer_root(Wide value)
{
    unsigned root = static_cast<unsigned>(sqrt(static_cast<double>(value)));
    while (static_cast<Wide>(root) * root > value) {
        --root;
    }
    while (static_cast<Wide>(root + 1) * (root + 1) <= value) {
        ++root;
    }
    return root;
}

__global__ void count_shells(Count* shells)
{
    const unsigned x = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned y = blockIdx.y * blockDim.y + threadIdx.y;
    if (x > last_threshold || y > last_threshold) {
        return;
    }
    const unsigned two_squares = x * x + y * y;
    if (two_squares > last_shell) {
        return;
    }
    const unsigned last_z = integer_root(last_shell - two_squares);
    const Count xy_multiplicity = (x == 0 ? 1u : 2u) * (y == 0 ? 1u : 2u);
    for (unsigned z = 0; z <= last_z; ++z) {
        const unsigned squared_norm = two_squares + z * z;
        const Count multiplicity = xy_multiplicity * (z == 0 ? 1u : 2u);
        atomicAdd(shells + squared_norm, multiplicity);
    }
}

__global__ void count_strict_pairs(const Count* shells, const Count* prefix, Wide* parts)
{
    const unsigned threshold = first_threshold + blockIdx.y;
    const unsigned threshold_square = threshold * threshold;
    const unsigned lane = threadIdx.x;
    const unsigned first_n = blockIdx.x * pair_threads + lane + 1;
    constexpr unsigned stride = pair_threads * pair_parts;
    Wide total = 0;
    for (unsigned n = first_n; n < threshold_square; n += stride) {
        const Count multiplicity = shells[n];
        if (multiplicity != 0) {
            const unsigned floor_cross = integer_root(Wide{4} * threshold_square * n);
            // ceil((T - sqrt(n))^2) - 1 is the largest m below the strict cut.
            const unsigned last_m = threshold_square + n - floor_cross - 1;
            total += static_cast<Wide>(multiplicity) * prefix[last_m];
        }
    }

    __shared__ Wide partial[pair_threads];
    partial[lane] = total;
    __syncthreads();
    for (unsigned step = pair_threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            partial[lane] += partial[lane + step];
        }
        __syncthreads();
    }
    if (lane == 0) {
        parts[blockIdx.y * pair_parts + blockIdx.x] = partial[0];
    }
}

struct ExactCounts {
    std::vector<Count> shells;
    std::array<Wide, threshold_count> strict_pairs;
};

std::vector<Count> positive_prefix(const std::vector<Count>& shells)
{
    constexpr std::array<Count, 8> first_eight{{1, 6, 12, 8, 6, 24, 24, 0}};
    if (!std::equal(first_eight.begin(), first_eight.end(), shells.begin())) {
        throw std::runtime_error("first eight shell counts disagree with the registration");
    }

    std::vector<Count> prefix(shell_extent, 0);
    Wide total = 0;
    for (unsigned n = 1; n <= last_shell; ++n) {
        total += shells[n];
        if (total > enclosing_box) {
            throw std::runtime_error("shell count exceeds the enclosing integer box");
        }
        prefix[n] = static_cast<Count>(total);
    }
    return prefix;
}

ExactCounts compute()
{
    ExactCounts result{std::vector<Count>(shell_extent), {}};
    DeviceBuffer<Count> shells(shell_extent);
    DeviceBuffer<Count> prefix(shell_extent);
    constexpr std::size_t partial_count = pair_parts * threshold_count;
    DeviceBuffer<Wide> partial(partial_count);

    constexpr std::size_t shell_bytes = shell_extent * sizeof(Count);
    check_cuda(cudaMemset(shells.data(), 0, shell_bytes), "clear shell histogram");
    constexpr unsigned shell_blocks = (last_threshold + shell_tile) / shell_tile;
    count_shells<<<dim3(shell_blocks, shell_blocks), dim3(shell_tile, shell_tile)>>>(shells.data());
    check_cuda(cudaGetLastError(), "launch shell histogram");
    check_cuda(cudaMemcpy(result.shells.data(), shells.data(), shell_bytes, cudaMemcpyDeviceToHost),
               "download shell counts");

    const auto host_prefix = positive_prefix(result.shells);
    check_cuda(cudaMemcpy(prefix.data(), host_prefix.data(), shell_bytes, cudaMemcpyHostToDevice),
               "upload positive shell prefix");
    count_strict_pairs<<<dim3(pair_parts, threshold_count), pair_threads>>>(
        shells.data(), prefix.data(), partial.data());
    check_cuda(cudaGetLastError(), "launch strict pair cumulatives");
    std::vector<Wide> host_partial(partial_count);
    check_cuda(cudaMemcpy(host_partial.data(), partial.data(), partial_count * sizeof(Wide),
                          cudaMemcpyDeviceToHost),
               "download pair cumulatives");

    for (unsigned index = 0; index < threshold_count; ++index) {
        Wide total = 0;
        for (unsigned part = 0; part < pair_parts; ++part) {
            total += host_partial[index * pair_parts + part];
        }
        result.strict_pairs[index] = total;
        if (index > 0 && total < result.strict_pairs[index - 1]) {
            throw std::runtime_error("strict pair cumulative counts decreased");
        }
    }
    return result;
}

void write_rows(std::ostream& output, const ExactCounts& result)
{
    for (unsigned n = 0; n <= last_shell; ++n) {
        output << "SHELL " << n << ' ' << result.shells[n] << '\n';
    }
    for (const unsigned radius : radii) {
        for (unsigned k = 4 * radius; k < 8 * radius; ++k) {
            const unsigned index = k - first_threshold;
            const Wide lower = result.strict_pairs[index];
            const Wide upper = result.strict_pairs[index + 1];
            output << "PAIR " << radius << ' ' << k << ' ' << upper - lower << '\n';
        }
    }
    output.flush();
    if (!output) {
        throw std::runtime_error("canonical stream write failed");
    }
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r477a-maxwell-counts\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    try {
        write_rows(std::cout, compute());
    } catch (const std::exception& error) {
        std::cerr << "r477a-maxwell-counts: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

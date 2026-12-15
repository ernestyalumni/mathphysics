#include "direct_geometry.hpp"

#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using r473a::Shape;
using Bits = unsigned long long;
using Count = unsigned int;
static_assert(sizeof(Bits) == 8);
static_assert(sizeof(Count) == 4);

constexpr std::size_t components = 3;
constexpr std::array<std::array<std::size_t, 2>, components> planes{{
    {{0, 1}}, {{0, 2}}, {{1, 2}},
}};
constexpr unsigned threads = 128;
constexpr unsigned indices_per_thread = 64;
constexpr std::size_t maximum_tile_bins = std::size_t{1} << 22;

struct CubeBoundary {
    Bits once;
    Bits twice;
};

struct Incidence {
    std::vector<Bits> image_basis;
    std::vector<CubeBoundary> cubes;
};

Bits bit(std::size_t index)
{
    return Bits{1} << index;
}

std::size_t first_bit(Bits value)
{
    return static_cast<std::size_t>(__builtin_ctzll(value));
}

std::size_t last_bit(Bits value)
{
    return static_cast<std::size_t>(63 - __builtin_clzll(value));
}

std::size_t indexed(std::size_t site, std::size_t component)
{
    return components * site + component;
}

std::vector<Bits> coboundary_rows(const Shape& shape)
{
    std::vector<Bits> rows(components * shape.volume());
    for (std::size_t site = 0; site < shape.volume(); ++site) {
        const auto x = shape.coordinate(site);
        for (std::size_t p = 0; p < planes.size(); ++p) {
            const auto [i, j] = planes[p];
            rows[indexed(site, p)] =
                bit(indexed(site, i)) ^ bit(indexed(shape.forward(x, i), j)) ^
                bit(indexed(shape.forward(x, j), i)) ^ bit(indexed(site, j));
        }
    }
    return rows;
}

std::vector<Bits> image_basis(const std::vector<Bits>& face_rows, std::size_t expected_rank)
{
    std::vector<Bits> columns(face_rows.size(), 0);
    for (std::size_t face = 0; face < face_rows.size(); ++face) {
        Bits boundary = face_rows[face];
        while (boundary != 0) {
            columns[first_bit(boundary)] |= bit(face);
            boundary &= boundary - 1;
        }
    }
    std::vector<Bits> pivots(face_rows.size(), 0);
    std::vector<Bits> basis;
    for (Bits column : columns) {
        while (column != 0) {
            const auto pivot = last_bit(column);
            if (pivots[pivot] == 0) {
                pivots[pivot] = column;
                basis.push_back(column);
                break;
            }
            column ^= pivots[pivot];
        }
    }
    if (basis.size() != expected_rank) {
        throw std::logic_error("curvature image rank differs from the registration");
    }
    Bits complement = bit(face_rows.size()) - 1;
    while (complement != 0) {
        const Bits pivot = pivots[last_bit(complement)];
        if (pivot == 0) {
            throw std::logic_error("the all-negative curvature is outside the image");
        }
        complement ^= pivot;
    }
    return basis;
}

std::vector<CubeBoundary> cube_boundaries(const Shape& shape, const std::vector<Bits>& face_rows)
{
    std::vector<CubeBoundary> cubes;
    cubes.reserve(shape.volume());
    for (std::size_t site = 0; site < shape.volume(); ++site) {
        const auto x = shape.coordinate(site);
        CubeBoundary boundary{};
        Bits bianchi = 0;
        for (std::size_t p = 0; p < planes.size(); ++p) {
            const auto [i, j] = planes[p];
            const std::size_t normal = 3 - i - j;
            const auto low = indexed(site, p);
            const auto high = indexed(shape.forward(x, normal), p);
            bianchi ^= face_rows[low] ^ face_rows[high];
            if (low == high) {
                boundary.twice |= bit(low);
            } else {
                boundary.once |= bit(low) | bit(high);
            }
        }
        if (bianchi != 0) {
            throw std::logic_error("cube boundary violates the indexed Bianchi identity");
        }
        cubes.push_back(boundary);
    }
    return cubes;
}

Incidence incidence(const Shape& shape)
{
    const auto rows = coboundary_rows(shape);
    return {image_basis(rows, shape.rank), cube_boundaries(shape, rows)};
}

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

__global__ void gray_histogram(const Bits* basis, const CubeBoundary* cubes, unsigned volume,
                               unsigned image_size, unsigned first_bin, unsigned tile_bins,
                               Count* histogram, Count* invalid)
{
    const unsigned first = (blockIdx.x * blockDim.x + threadIdx.x) * indices_per_thread;
    if (first >= image_size) {
        return;
    }
    const unsigned stop = first + indices_per_thread < image_size ? first + indices_per_thread
                                                                  : image_size;
    Bits curvature = 0;
    unsigned gray = first ^ (first >> 1);
    while (gray != 0) {
        curvature ^= basis[__ffs(static_cast<int>(gray)) - 1];
        gray &= gray - 1;
    }
    for (unsigned n = first; n < stop; ++n) {
        unsigned key = 0;
        for (unsigned c = 0; c < volume; ++c) {
            const CubeBoundary boundary = cubes[c];
            const int bad = __popcll(curvature & boundary.once) +
                            2 * __popcll(curvature & boundary.twice);
            if ((bad & 1) != 0 || bad > 6) {
                atomicOr(invalid, 1u);
                return;
            }
            key |= static_cast<unsigned>(bad / 2) << (2 * c);
        }
        if (key >= first_bin && key - first_bin < tile_bins) {
            atomicAdd(histogram + (key - first_bin), 1u);
        }
        if (n + 1 < stop) {
            curvature ^= basis[__ffs(static_cast<int>(n + 1)) - 1];
        }
    }
}

std::vector<Count> run_histogram(const Shape& shape)
{
    const auto geometry = incidence(shape);
    const auto rank = geometry.image_basis.size();
    const auto volume = geometry.cubes.size();
    const auto image_size = 1u << rank;
    const auto bins = shape.bins();
    const auto tile_bins = std::min(bins, maximum_tile_bins);
    DeviceBuffer<Bits> basis(rank);
    DeviceBuffer<CubeBoundary> cubes(volume);
    DeviceBuffer<Count> counts(tile_bins);
    DeviceBuffer<Count> invalid(1);
    check_cuda(cudaMemcpy(basis.data(), geometry.image_basis.data(), rank * sizeof(Bits),
                          cudaMemcpyHostToDevice),
               "upload curvature image basis");
    check_cuda(cudaMemcpy(cubes.data(), geometry.cubes.data(), volume * sizeof(CubeBoundary),
                          cudaMemcpyHostToDevice),
               "upload cube boundaries");
    check_cuda(cudaMemset(invalid.data(), 0, sizeof(Count)), "clear cube parity flag");

    const unsigned width = threads * indices_per_thread;
    const unsigned blocks = (image_size + width - 1) / width;
    std::vector<Count> histogram(bins);
    for (std::size_t first_bin = 0; first_bin < bins; first_bin += tile_bins) {
        const auto extent = std::min(bins - first_bin, tile_bins);
        const auto bytes = extent * sizeof(Count);
        check_cuda(cudaMemset(counts.data(), 0, bytes), "clear histogram tile");
        gray_histogram<<<blocks, threads>>>(
            basis.data(), cubes.data(), static_cast<unsigned>(volume), image_size,
            static_cast<unsigned>(first_bin), static_cast<unsigned>(extent), counts.data(),
            invalid.data());
        check_cuda(cudaGetLastError(), "launch Gray histogram tile");
        check_cuda(cudaMemcpy(histogram.data() + first_bin, counts.data(), bytes,
                              cudaMemcpyDeviceToHost),
                   "download cube histogram tile");
    }

    Count bad_cube = 0;
    check_cuda(cudaMemcpy(&bad_cube, invalid.data(), sizeof(Count), cudaMemcpyDeviceToHost),
               "download cube parity flag");
    if (bad_cube != 0) {
        throw std::runtime_error("enumerated a non-even cube face count");
    }
    std::uint64_t total = 0;
    for (std::size_t key = 0; key < bins; ++key) {
        total += histogram[key];
        if (histogram[key] != histogram[(bins - 1) ^ key]) {
            throw std::runtime_error("cube histogram is not invariant under curvature complement");
        }
    }
    if (total != image_size || histogram.front() != 1 || histogram.back() != 1) {
        throw std::runtime_error("histogram fails the curvature multiplicity checks");
    }
    const auto field_bits = components * volume;
    const auto fields_per_curvature = std::uint64_t{1} << (field_bits - rank);
    std::cerr << "shape " << shape.sides[0] << ',' << shape.sides[1] << ',' << shape.sides[2]
              << " rank " << rank << " curvatures " << total << " fields_per_curvature "
              << fields_per_curvature << " link_fields " << total * fields_per_curvature << '\n';
    return histogram;
}

void write_histograms(std::ostream& output)
{
    if (!r473a::little_endian()) {
        throw std::runtime_error("the histogram transport requires a little-endian host");
    }
    output << r473a::histogram_magic << '\n';
    for (const Shape& shape : r473a::shapes) {
        const auto histogram = run_histogram(shape);
        output << "HIST " << shape.sides[0] << ' ' << shape.sides[1] << ' ' << shape.sides[2] << ' '
               << shape.rank << ' ' << histogram.size() << '\n';
        output.write(reinterpret_cast<const char*>(histogram.data()),
                     static_cast<std::streamsize>(histogram.size() * sizeof(Count)));
    }
    output << "DONE\n";
    output.flush();
    if (!output) {
        throw std::runtime_error("histogram stream write failed");
    }
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r473a-cube-histogram\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    try {
        write_histograms(std::cout);
    } catch (const std::exception& error) {
        std::cerr << "r473a-cube-histogram: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

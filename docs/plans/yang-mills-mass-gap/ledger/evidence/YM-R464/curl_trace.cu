#include <cuda_runtime.h>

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

constexpr int dimensions = 3;
constexpr int face_types = 3;
constexpr int incidences = 4;
constexpr int powers = 10;
constexpr int threads = 128;
constexpr int warp_size = 32;
constexpr std::uint32_t prime1 = 1'000'000'007;
constexpr std::uint32_t prime2 = 1'000'000'009;
static_assert(4ULL * (prime2 - 1) <= std::numeric_limits<std::uint32_t>::max());

struct Shape {
    std::array<int, dimensions> length;

    int volume() const
    {
        return length[0] * length[1] * length[2];
    }

    int site(const std::array<int, dimensions>& x) const
    {
        return (x[0] * length[1] + x[1]) * length[2] + x[2];
    }
};

constexpr std::array<Shape, 5> shapes{{
    {{2, 2, 2}},
    {{2, 3, 4}},
    {{4, 4, 4}},
    {{4, 6, 8}},
    {{8, 8, 8}},
}};

struct Step {
    int site;
    int sign;
};

Step forward(const Shape& shape, std::array<int, dimensions> x, int axis, int mask)
{
    const bool seam = ++x[axis] == shape.length[axis];
    if (seam) {
        x[axis] = 0;
    }
    const int sign = seam && (mask & (1 << axis)) != 0 ? -1 : 1;
    return {shape.site(x), sign};
}

int edge(int site, int component)
{
    return dimensions * site + component;
}

struct Term {
    int coordinate;
    int sign;
};

struct Row {
    Term terms[incidences];
};

struct Residues {
    std::uint32_t first;
    std::uint32_t second;
};

static_assert(sizeof(Residues) == 8);
static_assert(sizeof(Row) == 32);

struct IncidenceTables {
    std::vector<Row> curl;
    std::vector<Row> transpose;
};

IncidenceTables build_incidence(const Shape& shape, int mask)
{
    const int link_count = dimensions * shape.volume();
    const int face_count = face_types * shape.volume();
    IncidenceTables tables{
        std::vector<Row>(static_cast<std::size_t>(face_count)),
        std::vector<Row>(static_cast<std::size_t>(link_count)),
    };
    std::vector<int> transpose_degree(static_cast<std::size_t>(link_count), 0);
    for (int x0 = 0; x0 < shape.length[0]; ++x0) {
        for (int x1 = 0; x1 < shape.length[1]; ++x1) {
            for (int x2 = 0; x2 < shape.length[2]; ++x2) {
                const std::array<int, dimensions> x{x0, x1, x2};
                const int site = shape.site(x);
                int face = face_types * site;
                for (int i = 0; i < dimensions; ++i) {
                    for (int j = i + 1; j < dimensions; ++j, ++face) {
                        const Step along_i = forward(shape, x, i, mask);
                        const Step along_j = forward(shape, x, j, mask);
                        // C(X)_ij = d_i X_j - d_j X_i at the same base site.
                        const Row row{{
                            {edge(along_i.site, j), along_i.sign},
                            {edge(site, j), -1},
                            {edge(along_j.site, i), -along_j.sign},
                            {edge(site, i), 1},
                        }};
                        tables.curl[face] = row;
                        for (const Term& term : row.terms) {
                            int& degree = transpose_degree[term.coordinate];
                            if (degree == incidences) {
                                throw std::logic_error("too many incidences for an indexed edge");
                            }
                            tables.transpose[term.coordinate].terms[degree++] = {face, term.sign};
                        }
                    }
                }
            }
        }
    }
    for (const int degree : transpose_degree) {
        if (degree != incidences) {
            throw std::logic_error("too few incidences for an indexed edge");
        }
    }
    return tables;
}

void check_cuda(cudaError_t error, const char* operation)
{
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(error));
    }
}

template <class T>
class DeviceBuffer {
public:
    explicit DeviceBuffer(std::size_t count)
    {
        check_cuda(cudaMalloc(reinterpret_cast<void**>(&data_), count * sizeof(T)),
                   "cudaMalloc");
    }

    ~DeviceBuffer()
    {
        cudaFree(data_);
    }

    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;

    T* data() const
    {
        return data_;
    }

private:
    T* data_ = nullptr;
};

__global__ void initialize_basis(Residues* edges, int n, int pitch)
{
    const int basis = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int coordinate = static_cast<int>(blockIdx.y);
    if (basis < n) {
        const std::uint32_t value = coordinate == basis ? 1 : 0;
        edges[coordinate * pitch + basis] = {value, value};
    }
}

__device__ __forceinline__ std::uint32_t signed_term(std::uint32_t value, int sign,
                                                     std::uint32_t prime)
{
    if (sign > 0 || value == 0) {
        return value;
    }
    return prime - value;
}

__device__ __forceinline__ std::uint32_t reduce_four(std::uint32_t sum, std::uint32_t prime)
{
    if (sum >= 2 * prime) {
        sum -= 2 * prime;
    }
    return sum >= prime ? sum - prime : sum;
}

__global__ void apply_incidence(const Row* __restrict__ rows,
                                const Residues* __restrict__ input,
                                Residues* __restrict__ output, int n, int pitch)
{
    const int basis = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    const int coordinate = static_cast<int>(blockIdx.y);
    if (basis >= n) {
        return;
    }

    Residues sum{};
    // Four nonnegative signed residues fit in 32 bits for either prime.
#pragma unroll
    for (int i = 0; i < incidences; ++i) {
        const Term term = rows[coordinate].terms[i];
        const Residues value = input[term.coordinate * pitch + basis];
        sum.first += signed_term(value.first, term.sign, prime1);
        sum.second += signed_term(value.second, term.sign, prime2);
    }
    output[coordinate * pitch + basis] = {
        reduce_four(sum.first, prime1),
        reduce_four(sum.second, prime2),
    };
}

__global__ void record_diagonal(const Residues* edges, Residues* diagonal, int n, int pitch,
                                int power)
{
    const int basis = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
    if (basis < n) {
        diagonal[power * n + basis] = edges[basis * pitch + basis];
    }
}

Residues power_trace(const std::vector<Residues>& diagonal, int n, int power)
{
    std::uint64_t sum_first = 0;
    std::uint64_t sum_second = 0;
    const int start = power * n;
    for (int basis = 0; basis < n; ++basis) {
        sum_first += diagonal[start + basis].first;
        sum_second += diagonal[start + basis].second;
    }
    return {
        static_cast<std::uint32_t>(sum_first % prime1),
        static_cast<std::uint32_t>(sum_second % prime2),
    };
}

void trace_shape(const Shape& shape, std::ostream& output)
{
    const int n = dimensions * shape.volume();
    const int pitch = ((n + warp_size - 1) / warp_size) * warp_size;
    const auto field_size = static_cast<std::size_t>(n) * static_cast<std::size_t>(pitch);
    const auto diagonal_size = static_cast<std::size_t>(powers + 1) * static_cast<std::size_t>(n);
    const auto row_count = static_cast<std::size_t>(n);
    DeviceBuffer<Row> curl(row_count);
    DeviceBuffer<Row> transpose(row_count);
    DeviceBuffer<Residues> edges(field_size);
    DeviceBuffer<Residues> faces(field_size);
    DeviceBuffer<Residues> diagonal_device(diagonal_size);
    std::vector<Residues> diagonal(diagonal_size);

    const auto chunks = static_cast<unsigned>((n + threads - 1) / threads);
    const dim3 grid(chunks, static_cast<unsigned>(n));
    const auto& length = shape.length;
    for (int mask = 0; mask < (1 << dimensions); ++mask) {
        const auto tables = build_incidence(shape, mask);
        check_cuda(cudaMemcpy(curl.data(), tables.curl.data(), row_count * sizeof(Row),
                              cudaMemcpyHostToDevice),
                   "upload curl incidence");
        check_cuda(cudaMemcpy(transpose.data(), tables.transpose.data(), row_count * sizeof(Row),
                              cudaMemcpyHostToDevice),
                   "upload transposed incidence");
        initialize_basis<<<grid, threads>>>(edges.data(), n, pitch);
        check_cuda(cudaGetLastError(), "initialize indexed edge basis");
        record_diagonal<<<chunks, threads>>>(edges.data(), diagonal_device.data(), n, pitch, 0);
        check_cuda(cudaGetLastError(), "record identity diagonal");
        for (int power = 1; power <= powers; ++power) {
            apply_incidence<<<grid, threads>>>(curl.data(), edges.data(), faces.data(), n, pitch);
            check_cuda(cudaGetLastError(), "apply curl");
            apply_incidence<<<grid, threads>>>(transpose.data(), faces.data(), edges.data(), n,
                                              pitch);
            check_cuda(cudaGetLastError(), "apply transposed curl");
            record_diagonal<<<chunks, threads>>>(edges.data(), diagonal_device.data(), n, pitch,
                                                power);
            check_cuda(cudaGetLastError(), "record power diagonal");
        }
        check_cuda(cudaMemcpy(diagonal.data(), diagonal_device.data(),
                              diagonal_size * sizeof(Residues), cudaMemcpyDeviceToHost),
                   "download power diagonals");

        const Residues identity = power_trace(diagonal, n, 0);
        if (identity.first != static_cast<std::uint32_t>(n) || identity.first != identity.second) {
            throw std::runtime_error("m=0 differs from the indexed edge dimension");
        }
        for (int power = 1; power <= powers; ++power) {
            const Residues trace = power_trace(diagonal, n, power);
            if (power == 1 && (trace.first != static_cast<std::uint32_t>(12 * shape.volume()) ||
                               trace.first != trace.second)) {
                throw std::runtime_error("m=1 differs from 12 times the site volume");
            }
            output << "CURL " << length[0] << ',' << length[1] << ',' << length[2] << ' ' << mask
                   << ' ' << power << ' ' << trace.first << ' ' << trace.second << '\n';
        }
    }
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: curl-trace\n";
        return 2;
    }
    try {
        std::ostringstream output;
        for (const Shape& shape : shapes) {
            trace_shape(shape, output);
        }
        std::cout << output.str();
        std::cout.flush();
        if (!std::cout) {
            throw std::runtime_error("canonical output write failed");
        }
    } catch (const std::exception& error) {
        std::cerr << "curl-trace: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

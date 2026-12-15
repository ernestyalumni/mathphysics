#include <cuda_runtime.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr long double pi = 3.141592653589793238462643383279502884L;
constexpr double tolerance = 2e-8;
constexpr unsigned threads = 256;
constexpr std::array<int, 5> registered_lengths{{2, 4, 8, 16, 32}};

struct Mode {
    long double laplacian;
    long double window;
    long double separation;
    int multiplicity;
};

struct Planar {
    double laplacian;
    double numerator;
};

struct Transverse {
    double laplacian;
    double weight;
    double average_weight;
};

struct Variances {
    double line;
    double average;
};

struct Tables {
    std::vector<Planar> planar;
    std::vector<Transverse> transverse;
};

Tables factor_tables(int length, int side)
{
    const int half = side / 2;
    constexpr std::array<int, 4> separations{{0, 2, 4, 2}};
    std::vector<Mode> modes;
    modes.reserve(static_cast<std::size_t>(half + 1));
    const long double length_squared = static_cast<long double>(length) * length;
    long double window_total = 0.0L;
    for (int k = 0; k <= half; ++k) {
        const long double sine = std::sin(pi * k / side);
        const long double laplacian = 4.0L * sine * sine;
        const long double separation = separations[k % 4];
        const long double window = k == 0 ? length_squared : separation / laplacian;
        const int multiplicity = k == 0 || k == half ? 1 : 2;
        modes.push_back({laplacian, window, separation, multiplicity});
        window_total += multiplicity * window;
    }
    const long double parseval = static_cast<long double>(side) * length;
    if (std::abs(window_total - parseval) > 2e-12L * parseval) {
        throw std::runtime_error("folded Dirichlet window failed discrete Parseval");
    }
    if (modes.front().laplacian != 0.0L || modes.front().separation != 0.0L ||
        modes.front().window != length_squared) {
        throw std::runtime_error("zero-mode factor table failed its exact entries");
    }

    Tables result;
    const auto count = modes.size() * modes.size();
    result.planar.reserve(count);
    result.transverse.reserve(count);
    for (const Mode& a : modes) {
        for (const Mode& b : modes) {
            const int weight = a.multiplicity * b.multiplicity;
            const auto laplacian = static_cast<double>(a.laplacian + b.laplacian);
            // Add the two oriented current components before dividing by the Laplacian.
            result.planar.push_back({
                laplacian, static_cast<double>(weight * (a.window * b.separation +
                                                         a.separation * b.window)),
            });
            const long double filter = (a.window / length_squared) * (b.window / length_squared);
            result.transverse.push_back({laplacian, static_cast<double>(weight),
                                         static_cast<double>(weight * filter)});
        }
    }
    return result;
}

__device__ Variances contribution(Planar planar, Transverse transverse)
{
    const double laplacian = planar.laplacian + transverse.laplacian;
    if (laplacian == 0.0) {
        return {0.0, 0.0};
    }
    const double common = planar.numerator / laplacian;
    return {common * transverse.weight, common * transverse.average_weight};
}

__device__ void compensate(double contribution, double& total, double& correction)
{
    const double adjusted = contribution - correction;
    const double next = total + adjusted;
    correction = (next - total) - adjusted;
    total = next;
}

__global__ void reduce_modes(const Planar* planar, const Transverse* transverse,
                             unsigned transverse_count, Variances* partial, Variances* zero)
{
    const unsigned lane = threadIdx.x;
    const Planar factor = planar[blockIdx.x];
    if (blockIdx.x == 0 && lane == 0) {
        *zero = contribution(factor, transverse[0]);
    }
    if (factor.numerator == 0.0) {
        if (lane == 0) {
            partial[blockIdx.x] = {0.0, 0.0};
        }
        return;
    }

    Variances sum{};
    Variances correction{};
    for (unsigned i = lane; i < transverse_count; i += threads) {
        const Variances value = contribution(factor, transverse[i]);
        compensate(value.line, sum.line, correction.line);
        compensate(value.average, sum.average, correction.average);
    }

    __shared__ Variances block[threads];
    block[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            block[lane].line += block[lane + step].line;
            block[lane].average += block[lane + step].average;
        }
        __syncthreads();
    }
    if (lane == 0) {
        partial[blockIdx.x] = block[0];
    }
}

void check_cuda(cudaError_t error, const char* operation)
{
    if (error != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + " failed: " + cudaGetErrorString(error));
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

    void upload(const std::vector<Value>& values) const
    {
        check_cuda(cudaMemcpy(data_, values.data(), values.size() * sizeof(Value),
                              cudaMemcpyHostToDevice),
                   "upload folded Fourier factors");
    }

private:
    Value* data_ = nullptr;
};

Variances calculate(int length)
{
    const int side = 4 * length;
    const Tables tables = factor_tables(length, side);
    DeviceBuffer<Planar> planar(tables.planar.size());
    DeviceBuffer<Transverse> transverse(tables.transverse.size());
    DeviceBuffer<Variances> partial(tables.planar.size());
    DeviceBuffer<Variances> zero(1);
    planar.upload(tables.planar);
    transverse.upload(tables.transverse);
    reduce_modes<<<static_cast<unsigned>(tables.planar.size()), threads>>>(
        planar.data(), transverse.data(), static_cast<unsigned>(tables.transverse.size()),
        partial.data(), zero.data());
    check_cuda(cudaGetLastError(), "launch folded Maxwell variance reduction");

    Variances zero_value{};
    check_cuda(cudaMemcpy(&zero_value, zero.data(), sizeof(Variances), cudaMemcpyDeviceToHost),
               "download zero momentum control");
    if (zero_value.line != 0.0 || zero_value.average != 0.0) {
        throw std::runtime_error("zero momentum contributed to the variance");
    }

    std::vector<Variances> blocks(tables.planar.size());
    check_cuda(cudaMemcpy(blocks.data(), partial.data(), blocks.size() * sizeof(Variances),
                          cudaMemcpyDeviceToHost),
               "download Maxwell variance partials");
    long double line = 0.0L;
    long double average = 0.0L;
    for (const auto& block : blocks) {
        line += block.line;
        average += block.average;
    }
    const long double side_squared = static_cast<long double>(side) * side;
    const long double volume = side_squared * side_squared;
    return {static_cast<double>(line / volume), static_cast<double>(average / volume)};
}

bool emit(int length)
{
    const Variances variance = calculate(length);
    if (!std::isfinite(variance.line) || !std::isfinite(variance.average)) {
        throw std::runtime_error("a Fourier variance is nonfinite");
    }
    std::cout << "VAR " << length << ' ' << 4 * length << ' '
              << variance.line << ' ' << variance.average << '\n';
    std::cerr << "L " << length << " zero momentum (0,0)" << '\n';
    if (variance.line < length / 4.0 - tolerance ||
        variance.average < -tolerance || variance.average > 2.0 + tolerance) {
        std::cerr << "registered variance bound failed for L " << length << '\n';
        return false;
    }
    return true;
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc != 1 && !(argc == 2 && std::string(argv[1]) == "--stretch")) {
        std::cerr << "usage: r496-maxwell [--stretch]\n";
        return 2;
    }
    try {
        std::cout << std::scientific << std::setprecision(17);
        bool valid = true;
        if (argc == 2) {
            valid = emit(64);
        } else {
            for (const int length : registered_lengths) {
                valid = emit(length) && valid;
            }
        }
        std::cout.flush();
        if (!std::cout) {
            throw std::runtime_error("canonical variance output failed");
        }
        return valid ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "r496-maxwell: " << error.what() << '\n';
        return 1;
    }
}

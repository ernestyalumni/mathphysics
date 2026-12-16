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
constexpr unsigned threads = 256;
constexpr int laws = 5;
constexpr std::array<const char*, laws> names{"line", "bias", "critical", "mild", "uniform"};

struct Mode {
    long double laplacian;
    long double window;
    long double separation;
    int multiplicity;
    std::array<long double, laws> characteristic;
};

struct Planar {
    double laplacian;
    double numerator;
};

struct Transverse {
    double laplacian;
    double weight[laws];
};

struct Values {
    double column[laws];
};

struct Tables {
    std::vector<Planar> planar;
    std::vector<Transverse> transverse;
};

std::array<long double, laws> digit_characteristics(int wave, int length, int side)
{
    const long double critical = (1.0L - std::sqrt(std::sqrt(2.0L) - 1.0L)) / 2.0L;
    const std::array<long double, laws> biases{0.0L, 0.125L, critical, 0.25L, 0.5L};
    std::array<long double, laws> weights{1.0L, 1.0L, 1.0L, 1.0L, 1.0L};
    if (wave == 0) {
        return weights;
    }
    for (int stride = 1; stride < length; stride *= 2) {
        const int angle_index = wave * stride % side;
        const long double cosine = angle_index == side / 2
            ? 0.0L : std::cos(pi * angle_index / side);
        for (int law = 1; law < laws; ++law) {
            const long double p = biases[law];
            const long double contrast = 1.0L - 2.0L * p;
            weights[law] *= contrast * contrast + 4.0L * p * (1.0L - p) * cosine * cosine;
        }
    }
    return weights;
}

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
        const auto character = digit_characteristics(k, length, side);
        if (character.front() != 1.0L ||
            std::abs(character.back() - window / length_squared) > 2e-13L) {
            throw std::runtime_error("one-dimensional digit endpoint failed");
        }
        modes.push_back({laplacian, window, separation, multiplicity, character});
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
            const int multiplicity = a.multiplicity * b.multiplicity;
            const auto laplacian = static_cast<double>(a.laplacian + b.laplacian);
            result.planar.push_back({
                laplacian, static_cast<double>(multiplicity * (a.window * b.separation +
                                                                a.separation * b.window)),
            });
            Transverse entry{};
            entry.laplacian = laplacian;
            for (int law = 0; law < laws; ++law) {
                entry.weight[law] = static_cast<double>(multiplicity * a.characteristic[law] *
                                                       b.characteristic[law]);
            }
            result.transverse.push_back(entry);
        }
    }
    return result;
}

__device__ void add_compensated(double contribution, double& total, double& correction)
{
    const double adjusted = contribution - correction;
    const double next = total + adjusted;
    correction = (next - total) - adjusted;
    total = next;
}

__global__ void reduce_modes(const Planar* planar, const Transverse* transverse,
                             unsigned transverse_count, Values* partial, Values* zero)
{
    const unsigned lane = threadIdx.x;
    const Planar factor = planar[blockIdx.x];
    if (blockIdx.x == 0 && lane == 0) {
        Values control{};
        const double denominator = factor.laplacian + transverse[0].laplacian;
        if (denominator != 0.0) {
            for (int law = 0; law < laws; ++law) {
                control.column[law] = factor.numerator * transverse[0].weight[law] / denominator;
            }
        }
        *zero = control;
    }
    if (factor.numerator == 0.0) {
        if (lane == 0) {
            partial[blockIdx.x] = Values{};
        }
        return;
    }

    Values sum{};
    Values correction{};
    for (unsigned i = lane; i < transverse_count; i += threads) {
        const auto entry = transverse[i];
        const double common = factor.numerator / (factor.laplacian + entry.laplacian);
        for (int law = 0; law < laws; ++law) {
            add_compensated(common * entry.weight[law], sum.column[law], correction.column[law]);
        }
    }

    __shared__ Values block[threads];
    block[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            for (int law = 0; law < laws; ++law) {
                block[lane].column[law] += block[lane + step].column[law];
            }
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

std::array<long double, laws> calculate(int length)
{
    const int side = 4 * length;
    const Tables tables = factor_tables(length, side);
    DeviceBuffer<Planar> planar(tables.planar.size());
    DeviceBuffer<Transverse> transverse(tables.transverse.size());
    DeviceBuffer<Values> partial(tables.planar.size());
    DeviceBuffer<Values> zero(1);
    planar.upload(tables.planar);
    transverse.upload(tables.transverse);
    reduce_modes<<<static_cast<unsigned>(tables.planar.size()), threads>>>(
        planar.data(), transverse.data(), static_cast<unsigned>(tables.transverse.size()),
        partial.data(), zero.data());
    check_cuda(cudaGetLastError(), "launch folded dyadic variance reduction");

    Values zero_value{};
    check_cuda(cudaMemcpy(&zero_value, zero.data(), sizeof(Values), cudaMemcpyDeviceToHost),
               "download zero momentum control");
    for (const double value : zero_value.column) {
        if (value != 0.0) {
            throw std::runtime_error("nonzero contribution from zero momentum");
        }
    }

    std::vector<Values> blocks(tables.planar.size());
    check_cuda(cudaMemcpy(blocks.data(), partial.data(), blocks.size() * sizeof(Values),
                          cudaMemcpyDeviceToHost),
               "download dyadic variance partials");
    std::array<long double, laws> total{};
    for (const auto& block : blocks) {
        for (int law = 0; law < laws; ++law) {
            total[law] += block.column[law];
        }
    }
    const long double side_squared = static_cast<long double>(side) * side;
    const long double volume = side_squared * side_squared;
    for (auto& entry : total) {
        entry /= volume;
        if (!std::isfinite(entry) || entry <= 0.0L) {
            throw std::runtime_error("nonpositive or nonfinite variance");
        }
    }
    return total;
}

std::vector<int> stages(const std::string& stage)
{
    if (stage == "pilot") {
        return {4, 8};
    }
    if (stage == "core") {
        return {16, 32};
    }
    if (stage == "held") {
        return {64};
    }
    if (stage == "stretch") {
        return {128};
    }
    throw std::runtime_error("stage must be pilot, core, held, or stretch");
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc != 2) {
        std::cerr << "usage: r526a-dyadic-gpu pilot|core|held|stretch\n";
        return 2;
    }
    try {
        std::cout << std::scientific << std::setprecision(17);
        for (const int length : stages(argv[1])) {
            const auto values = calculate(length);
            for (int law = 0; law < laws; ++law) {
                std::cout << "DIGIT " << length << ' ' << 4 * length << ' ' << names[law]
                          << ' ' << values[law] << '\n';
            }
            std::cerr << "L " << length << " five zero-mode controls passed\n";
        }
        std::cout.flush();
        if (!std::cout) {
            throw std::runtime_error("canonical variance output failed");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "r526a-dyadic-gpu: " << error.what() << '\n';
        return 1;
    }
}

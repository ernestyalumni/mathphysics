#include "packet.hpp"

#include <cuda_runtime.h>

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

constexpr int fixture_count = 9;
constexpr int mode_count = 3;
constexpr std::array<long double, fixture_count> temperatures = {
    0.25L, 1.0L, 2.0L, 11949.0L / 5000.0L, 2.5L, 3.0L, 4.0L, 8.0L, 64.0L
};

void cuda_check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": "
                                 + cudaGetErrorString(status));
    }
}

template <typename T>
class DeviceArray {
public:
    explicit DeviceArray(std::size_t count) : count_(count) {
        cuda_check(cudaMalloc(reinterpret_cast<void**>(&data_), count * sizeof(T)),
                   "cudaMalloc");
    }

    explicit DeviceArray(const std::vector<T>& source) : DeviceArray(source.size()) {
        cuda_check(cudaMemcpy(data_, source.data(), count_ * sizeof(T),
                              cudaMemcpyHostToDevice), "H2D copy");
    }

    ~DeviceArray() {
        if (data_ != nullptr) {
            cudaFree(data_);
        }
    }

    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;

    T* data() { return data_; }

    std::vector<T> download() const {
        std::vector<T> result(count_);
        cuda_check(cudaMemcpy(result.data(), data_, count_ * sizeof(T),
                              cudaMemcpyDeviceToHost), "D2H copy");
        return result;
    }

private:
    T* data_ = nullptr;
    std::size_t count_;
};

long double bessel_series(unsigned n, long double t) {
    long double term = 1.0L;
    for (unsigned j = 1; j <= n; ++j) {
        term *= (t / 2.0L) / j;
    }
    long double sum = term;
    const long double q = t * t / 4.0L;
    for (unsigned k = 1; k <= 4096; ++k) {
        term *= q / (static_cast<long double>(k) * (k + n));
        sum += term;
        if (k > t && term < 1.0e-22L * sum) {
            return sum;
        }
    }
    throw std::runtime_error("positive Bessel series did not terminate");
}

__device__ double integer_power(double base, std::uint32_t power) {
    double value = 1.0;
    for (std::uint32_t j = 0; j < power; ++j) {
        value *= base;
    }
    return value;
}

// Each thread computes a complete ordered matrix entry, including its own
// ordered scan of all signed physical intermediate rows. No atomics,
// symmetry projection, or post-hoc sign selection.
__global__ void band_gram(
    std::uint32_t rows, std::uint32_t columns,
    const std::uint64_t* rowptr, const std::uint32_t* colind,
    const double* amplitudes, const std::uint32_t* one,
    const std::uint32_t* two, const double* x, const double* w,
    unsigned long long count, double* output
) {
    const unsigned long long index =
        static_cast<unsigned long long>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (index >= count) {
        return;
    }
    const std::uint32_t band = columns - 1;
    const unsigned long long entry_count =
        static_cast<unsigned long long>(band) * band;
    const unsigned long long plane = index / entry_count;
    const int mode = static_cast<int>(plane % mode_count);
    const int fixture = static_cast<int>(plane / mode_count);
    const std::uint32_t i = static_cast<std::uint32_t>((index % entry_count) / band);
    const std::uint32_t j = static_cast<std::uint32_t>(index % band);
    const double a1 = x[fixture];
    const double a2 = x[fixture] * w[fixture];
    const double z = integer_power(a1, 4);

    double vacuum = 0.0;
    double band_value = 0.0;
    for (std::uint32_t row = 0; row < rows; ++row) {
        double m0 = 0.0;
        double mi = 0.0;
        double mj = 0.0;
        for (std::uint64_t slot = rowptr[row]; slot < rowptr[row + 1]; ++slot) {
            const std::uint32_t column = colind[slot];
            if (column == 0) {
                m0 = amplitudes[slot];
            }
            if (column == i + 1) {
                mi = amplitudes[slot];
            }
            if (column == j + 1) {
                mj = amplitudes[slot];
            }
        }
        if (m0 == 0.0 && (mi == 0.0 || mj == 0.0)) {
            continue;
        }
        const double d = integer_power(a1, one[row]) * integer_power(a2, two[row]);
        if (m0 != 0.0 && i == j) {
            vacuum += (0.5 + d / (1.0 - d)) * m0 * m0;
        }
        if (mi == 0.0 || mj == 0.0) {
            continue;
        }
        const bool retained = two[row] == 0;
        if (mode == 1 && !retained) {
            continue;
        }
        double weight = 0.5;
        if (mode == 0 || retained) {
            weight += d / (z - d);
        }
        band_value += weight * mi * mj;
    }
    output[index] = vacuum - band_value;
}

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: gram_cuda PACKET OUTPUT_TSV\n";
        return 2;
    }
    try {
        const Packet packet = load_packet(argv[1]);
        std::vector<double> x(fixture_count);
        std::vector<double> w(fixture_count);
        for (int k = 0; k < fixture_count; ++k) {
            const long double i1 = bessel_series(1, temperatures[k]);
            const long double i2 = bessel_series(2, temperatures[k]);
            const long double i3 = bessel_series(3, temperatures[k]);
            x[k] = static_cast<double>(i2 / i1);
            w[k] = static_cast<double>(i3 / i2);
            require_packet(0.0 < x[k] && x[k] < 1.0
                           && 0.0 < w[k] && w[k] < 1.0, "invalid Bessel ratio");
        }

        int device = 0;
        cuda_check(cudaGetDevice(&device), "get device");
        cudaDeviceProp properties{};
        cuda_check(cudaGetDeviceProperties(&properties, device), "get device properties");
        std::cerr << "CUDA device " << properties.name << " capability "
                  << properties.major << "." << properties.minor << "\n";

        DeviceArray<std::uint64_t> rowptr(packet.rowptr);
        DeviceArray<std::uint32_t> colind(packet.colind);
        DeviceArray<double> values(packet.values);
        DeviceArray<std::uint32_t> one(packet.one);
        DeviceArray<std::uint32_t> two(packet.two);
        DeviceArray<double> device_x(x);
        DeviceArray<double> device_w(w);
        const std::uint32_t band = packet.columns - 1;
        const std::size_t count =
            static_cast<std::size_t>(fixture_count) * mode_count * band * band;
        require_packet(count <= 10000000, "calibration output exceeds limit");
        DeviceArray<double> output(count);
        constexpr int threads = 128;
        const unsigned blocks = static_cast<unsigned>((count + threads - 1) / threads);
        band_gram<<<blocks, threads>>>(
            packet.rows, packet.columns, rowptr.data(), colind.data(), values.data(),
            one.data(), two.data(), device_x.data(), device_w.data(), count,
            output.data());
        cuda_check(cudaGetLastError(), "band Gram launch");
        cuda_check(cudaDeviceSynchronize(), "band Gram synchronize");
        const std::vector<double> result = output.download();

        std::ofstream file(argv[2]);
        require_packet(static_cast<bool>(file), "cannot create output");
        file << "fixture\tx\tw\tmode\ti\tj\tvalue\n";
        file << std::setprecision(17);
        const char* names[] = {"full", "mag", "elec"};
        std::size_t index = 0;
        for (int k = 0; k < fixture_count; ++k) {
            for (int mode = 0; mode < mode_count; ++mode) {
                for (std::uint32_t i = 0; i < band; ++i) {
                    for (std::uint32_t j = 0; j < band; ++j) {
                        const double value = result[index++];
                        require_packet(std::isfinite(value), "nonfinite Gram output");
                        file << k << '\t' << x[k] << '\t' << w[k] << '\t'
                             << names[mode] << '\t' << i << '\t' << j << '\t'
                             << value << '\n';
                    }
                }
            }
        }
        require_packet(static_cast<bool>(file), "output write failure");
        std::cout << "rows=" << packet.rows << " columns=" << packet.columns
                  << " entries=" << packet.entries << " scalars=" << count << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "ERROR " << error.what() << "\n";
        return 1;
    }
}

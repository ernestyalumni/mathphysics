#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using Vec = std::array<double, 4>;
using Mat = std::array<Vec, 4>;
struct Local { double a[16]; };
using Block = std::array<double, 64>;

__host__ __device__ int a_index(int l, int r, int u, int d) {
    return ((2*l + r)*2 + u)*2 + d;
}

int b_index(int l, int r, int u, int d) {
    return ((2*l + r)*4 + u)*4 + d;
}

__global__ void spatial_block(Local local, double* block) {
    const int i = threadIdx.x;
    const int l = i / 32, r = (i / 16) % 2, u = (i / 4) % 4, d = i % 4;
    double value = 0;
    for (int h = 0; h < 2; ++h) {
        value += local.a[a_index(l, h, u / 2, d / 2)] *
                 local.a[a_index(h, r, u % 2, d % 2)];
    }
    block[i] = value;
}

void cuda_check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
    }
}

Block contract(double kx, double kt) {
    const double x[] = {std::sqrt(std::cosh(kx)), std::sqrt(std::sinh(kx))};
    const double t[] = {std::sqrt(std::cosh(kt)), std::sqrt(std::sinh(kt))};
    Local local{};
    for (int l = 0; l < 2; ++l)
        for (int r = 0; r < 2; ++r)
            for (int u = 0; u < 2; ++u)
                for (int d = 0; d < 2; ++d)
                    if ((l+r+u+d) % 2 == 0)
                        local.a[a_index(l, r, u, d)] = 2*x[l]*x[r]*t[u]*t[d];

    struct DeviceBlock {
        double* data = nullptr;
        ~DeviceBlock() { if (data) cudaFree(data); }
    } device;
    Block out{};
    cuda_check(cudaMalloc(&device.data, out.size()*sizeof(double)), "allocate CUDA block");
    spatial_block<<<1, out.size()>>>(local, device.data);
    cuda_check(cudaGetLastError(), "launch spatial block");
    cuda_check(cudaMemcpy(out.data(), device.data, out.size()*sizeof(double), cudaMemcpyDeviceToHost),
               "read CUDA block");
    return out;
}

struct Eigenpair {
    double value;
    int parity;
    Vec vector;
};

void sort_spectrum(std::vector<Eigenpair>& values) {
    std::stable_sort(values.begin(), values.end(), [](const auto& a, const auto& b) {
        if (a.value != b.value) return a.value > b.value;
        return a.parity < b.parity;
    });
}

std::vector<Eigenpair> diagonalize(const Mat& m, const std::array<int, 4>& parity, int size) {
    std::vector<Eigenpair> result;
    for (int p = 0; p < 2; ++p) {
        int indices[2]{};
        int n = 0;
        for (int i = 0; i < size; ++i)
            if (parity[i] == p) indices[n++] = i;
        if (n == 0) continue;
        const int i = indices[0];
        Vec first{}, second{};
        first[i] = 1;
        if (n == 1) {
            result.push_back({m[i][i], p, first});
            continue;
        }
        const int j = indices[1];
        const double a = m[i][i], b = m[i][j], d = m[j][j];
        second[j] = 1;
        if (b == 0) {
            result.push_back({a, p, first});
            result.push_back({d, p, second});
            continue;
        }
        const double angle = 0.5*std::atan2(b, 0.5*(a-d));
        const double c = std::cos(angle), s = std::sin(angle);
        first[i] = c; first[j] = s;
        second[i] = -s; second[j] = c;
        const double hi = 0.5*(a+d) + std::hypot(0.5*(a-d), b);
        // Evaluate the lower root without subtracting nearly equal eigenvalue terms.
        const double lo = std::fma(a, d, -b*b)/hi;
        result.push_back({hi, p, first});
        result.push_back({lo, p, second});
    }
    double scale = 0;
    for (const auto& e : result) scale = std::max(scale, std::abs(e.value));
    for (auto& e : result) {
        if (e.value < -64*std::numeric_limits<double>::epsilon()*scale)
            throw std::runtime_error("expected a positive semidefinite parity block");
        e.value = std::max(0.0, e.value);
    }
    sort_spectrum(result);
    return result;
}

void print_sectors(const std::vector<Eigenpair>& spectrum) {
    std::cout << '[';
    for (int p = 0; p < 2; ++p) {
        if (p) std::cout << ',';
        std::cout << '[';
        bool comma = false;
        for (const auto& e : spectrum) {
            if (e.parity != p) continue;
            if (comma) std::cout << ',';
            std::cout << e.value;
            comma = true;
        }
        std::cout << ']';
    }
    std::cout << ']';
}

double trace_cube(const std::vector<Eigenpair>& spectrum) {
    double result = 0;
    for (const auto& e : spectrum) result += e.value*e.value*e.value;
    return result;
}

void experiment(double kx, double kt, int rank) {
    const auto block = contract(kx, kt);
    constexpr std::array<int, 4> parity{0, 1, 1, 0};
    Mat transfer{}, gram{};
    for (int u = 0; u < 4; ++u) {
        for (int v = u; v < 4; ++v) {
            for (int l = 0; l < 2; ++l) {
                transfer[u][v] += block[b_index(l, l, u, v)];
                for (int r = 0; r < 2; ++r)
                    for (int d = 0; d < 4; ++d)
                        gram[u][v] += block[b_index(l, r, u, d)]*block[b_index(l, r, v, d)];
            }
            transfer[v][u] = transfer[u][v];
            gram[v][u] = gram[u][v];
        }
    }
    const auto full = diagonalize(transfer, parity, 4);
    const auto basis = diagonalize(gram, parity, 4);
    double gram_total = 0, gram_discarded = 0;
    for (int i = 0; i < 4; ++i) {
        gram_total += basis[i].value;
        if (i >= rank) gram_discarded += basis[i].value;
    }
    Mat reduced{};
    std::array<int, 4> reduced_parity{};
    for (int i = 0; i < rank; ++i) {
        reduced_parity[i] = basis[i].parity;
        for (int j = i; j < rank; ++j) {
            for (int u = 0; u < 4; ++u)
                for (int v = 0; v < 4; ++v)
                    reduced[i][j] += basis[i].vector[u]*transfer[u][v]*basis[j].vector[v];
            reduced[j][i] = reduced[i][j];
        }
    }
    const auto retained = diagonalize(reduced, reduced_parity, rank);
    double residual_sq = 0, spectral_error = 0;
    for (int u = 0; u < 4; ++u) {
        const double padded = u < rank ? retained[u].value : 0;
        spectral_error = std::max(spectral_error, std::abs(full[u].value - padded));
        for (int v = 0; v < 4; ++v) {
            double reconstructed = 0;
            for (int i = 0; i < rank; ++i)
                for (int j = 0; j < rank; ++j)
                    reconstructed += basis[i].vector[u]*reduced[i][j]*basis[j].vector[v];
            const double error = transfer[u][v] - reconstructed;
            residual_sq += error*error;
        }
    }
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10) << "{\"full\":";
    print_sectors(full);
    std::cout << ",\"retained\":";
    print_sectors(retained);
    std::cout << ",\"top_parities\":[";
    for (int i = 0; i < std::min(rank, 2); ++i) {
        if (i) std::cout << ',';
        std::cout << (retained[i].parity == 0 ? "\"even\"" : "\"odd\"");
    }
    std::cout << "],\"gap\":";
    if (rank == 1 || retained[1].value == 0) {
        std::cout << "null";
    } else {
        const double hi = retained[0].value, lo = retained[1].value;
        const double gap = lo > 0.5*hi ? -std::log1p((lo-hi)/hi) : std::log(hi)-std::log(lo);
        std::cout << gap;
    }
    std::cout << ",\"z3\":" << trace_cube(full)
              << ",\"retained_z3\":" << trace_cube(retained)
              << ",\"discarded_gram_fraction\":" << gram_discarded/gram_total
              << ",\"relative_frobenius_residual\":" << std::sqrt(residual_sq)/full[0].value
              << ",\"relative_spectral_error\":" << spectral_error/full[0].value << "}\n";
}

bool coupling(const char* text, double& value) {
    char* end = nullptr;
    value = std::strtod(text, &end);
    return end != text && *end == '\0' && std::isfinite(value) && value >= 0 && value <= 2;
}

bool retained_rank(std::string_view text, int& rank) {
    const auto end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, rank);
    return result.ec == std::errc{} && result.ptr == end && rank >= 1 && rank <= 4;
}
} // namespace

int main(int argc, char** argv) {
    double kx = 0, kt = 0;
    int rank = 0;
    if (argc != 4 || !coupling(argv[1], kx) || !coupling(argv[2], kt) || !retained_rank(argv[3], rank)) {
        std::cerr << "usage: ym_trg Kx Kt rank (0 <= Kx,Kt <= 2, rank 1..4)\n";
        return 2;
    }
    try {
        experiment(kx, kt, rank);
    } catch (const std::exception& e) {
        std::cerr << "ym_trg: " << e.what() << '\n';
        return 1;
    }
    return 0;
}

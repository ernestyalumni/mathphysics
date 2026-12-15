#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <math_constants.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Complex = std::complex<double>;
using CudaComplex = cuDoubleComplex;
using Parity = std::array<int, 4>;

constexpr double pi = 3.141592653589793238462643383279502884;
constexpr double compare_tolerance = 3e-8;
constexpr double inverse_tolerance = 1e-9;
constexpr double saddle_tolerance = 1e-10;
constexpr int batch_capacity = 128;
constexpr int threads = 256;

struct LinkType {
    int free_index = -1;
    int prescribed_direction = -1;
};

struct FaceLink {
    LinkType type;
    int phase;
    int sign;
};

using Plaquette = std::array<FaceLink, 4>;

struct Term {
    int plaquette;
    int j;
    int k;
    int left_phase;
    int right_phase;
    int sign;
};

struct Geometry {
    int dimensions;
    int dim;
    std::vector<Plaquette> plaquettes;
    std::vector<int> offsets;
    std::vector<Term> terms;
};

Parity parity(int mask, int d)
{
    Parity result{};
    for (int mu = 0; mu < d; ++mu) {
        result[mu] = (mask >> mu) & 1;
    }
    return result;
}

FaceLink locate(const std::vector<LinkType>& links, const Parity& x, int d, int mu, int sign)
{
    int mask = 0;
    int phase = 0;
    for (int a = 0; a < d; ++a) {
        mask |= (x[a] & 1) << a;
        if (x[a] > 1) {
            if (phase != 0 || x[a] != 2) {
                throw std::logic_error("unregistered fine-link cell offset");
            }
            phase = a + 1;
        }
    }
    return {links[mask * d + mu], phase, sign};
}

Geometry make_geometry(int d)
{
    const int volume = 1 << d;
    std::vector<bool> forest(static_cast<std::size_t>(d * volume), false);
    for (int child = 1; child < volume; ++child) {
        const int axis = __builtin_ctz(static_cast<unsigned>(child));
        const int parent = child ^ (1 << axis);
        forest[parent * d + axis] = true;
    }

    Geometry result{d, 0, {}, {}, {}};
    std::vector<LinkType> links(forest.size());
    for (int mask = 0; mask < volume; ++mask) {
        for (int axis = 0; axis < d; ++axis) {
            const int index = mask * d + axis;
            if (mask == (1 << axis)) {
                if (forest[index]) {
                    throw std::logic_error("prescribed second half belongs to the forest");
                }
                links[index].prescribed_direction = axis;
            } else if (!forest[index]) {
                links[index].free_index = result.dim++;
            }
        }
    }
    if (result.dim != (d - 1) * (volume - 1)) {
        throw std::logic_error("wrong number of free Wilson link types");
    }

    for (int mask = 0; mask < volume; ++mask) {
        const Parity x = parity(mask, d);
        for (int mu = 0; mu < d; ++mu) {
            for (int nu = mu + 1; nu < d; ++nu) {
                Parity xmu = x;
                Parity xnu = x;
                ++xmu[mu];
                ++xnu[nu];
                result.plaquettes.push_back({{
                    locate(links, x, d, mu, 1),
                    locate(links, xmu, d, nu, 1),
                    locate(links, xnu, d, mu, -1),
                    locate(links, x, d, nu, -1),
                }});
            }
        }
    }

    const int dim = result.dim;
    std::vector<std::vector<Term>> entries(static_cast<std::size_t>(dim * dim));
    for (std::size_t p = 0; p < result.plaquettes.size(); ++p) {
        const auto& plaque = result.plaquettes[p];
        for (int j = 0; j < 4; ++j) {
            const auto& row = plaque[j];
            if (row.type.free_index < 0) {
                continue;
            }
            for (int k = 0; k < 4; ++k) {
                const auto& col = plaque[k];
                if (col.type.free_index >= 0) {
                    entries[col.type.free_index * dim + row.type.free_index].push_back({
                        static_cast<int>(p), j, k, row.phase, col.phase, row.sign * col.sign,
                    });
                }
            }
        }
    }
    result.offsets.reserve(entries.size() + 1);
    for (const auto& entry : entries) {
        result.offsets.push_back(static_cast<int>(result.terms.size()));
        result.terms.insert(result.terms.end(), entry.begin(), entry.end());
    }
    result.offsets.push_back(static_cast<int>(result.terms.size()));
    return result;
}

struct Question {
    const char* label;
    double q;
    int mu;
};

std::vector<Question> external_cases(int d, int n, bool stretch)
{
    if (d == 2) {
        if (stretch || (n != 2 && n != 4 && n != 8)) {
            throw std::runtime_error("registered d=2 core meshes are 2, 4, and 8");
        }
        std::vector<Question> result{{"pi", pi, 1}};
        if (n != 2) {
            result.push_back({"mode1", 2.0 * pi / n, 1});
        }
        result.push_back({"pi", pi, 0});
        return result;
    }
    if (d != 4) {
        throw std::runtime_error("dimension must be 2 or 4");
    }
    if (stretch) {
        if (n != 10 && n != 12 && n != 16) {
            throw std::runtime_error("registered d=4 stretch meshes are 10, 12, and 16");
        }
        return {{"zero", 0.0, 1}, {"1/8", 1.0 / 8.0, 1}, {"1/16", 1.0 / 16.0, 1}};
    }
    if (n != 2 && n != 4 && n != 6 && n != 8) {
        throw std::runtime_error("registered d=4 core meshes are 2, 4, 6, and 8");
    }
    return {{"zero", 0.0, 1}, {"pi", pi, 1}, {"1/8", 1.0 / 8.0, 1}, {"1/16", 1.0 / 16.0, 1},
            {"1/32", 1.0 / 32.0, 1}, {"1/64", 1.0 / 64.0, 1}, {"pi", pi, 0}};
}

Complex unit_phase(double x)
{
    if (x == 0.0) {
        return 1.0;
    }
    if (x == pi) {
        return -1.0;
    }
    return {std::cos(x), std::sin(x)};
}

CudaComplex device_complex(Complex x)
{
    return make_cuDoubleComplex(x.real(), x.imag());
}

std::vector<Complex> solve_positive(std::vector<Complex> a, std::vector<Complex> rhs, int dim)
{
    // Lower Cholesky in column-major storage for the single external saddle.
    for (int col = 0; col < dim; ++col) {
        double pivot = a[col * dim + col].real();
        for (int k = 0; k < col; ++k) {
            pivot -= std::norm(a[k * dim + col]);
        }
        if (!(pivot > 0.0) || !std::isfinite(pivot)) {
            throw std::runtime_error("external saddle curl matrix is not positive definite");
        }
        const double root = std::sqrt(pivot);
        a[col * dim + col] = root;
        for (int row = col + 1; row < dim; ++row) {
            Complex value = a[col * dim + row];
            for (int k = 0; k < col; ++k) {
                value -= a[k * dim + row] * std::conj(a[k * dim + col]);
            }
            a[col * dim + row] = value / root;
        }
    }
    for (int row = 0; row < dim; ++row) {
        for (int k = 0; k < row; ++k) {
            rhs[row] -= a[k * dim + row] * rhs[k];
        }
        rhs[row] /= a[row * dim + row];
    }
    for (int row = dim - 1; row >= 0; --row) {
        for (int k = row + 1; k < dim; ++k) {
            rhs[row] -= std::conj(a[row * dim + k]) * rhs[k];
        }
        rhs[row] /= std::conj(a[row * dim + row]);
    }
    return rhs;
}

struct TermResponse {
    CudaComplex first;
    double longitudinal;
    double transverse;
};

struct External {
    Question source;
    CudaComplex qphase;
    double classical;
    std::vector<TermResponse> terms;
};

External make_external(const Geometry& geometry, Question source)
{
    const int dim = geometry.dim;
    const Complex qphase = unit_phase(source.q);
    const auto attach_q = [&](int phase) { return phase == 1 ? qphase : Complex(1.0); };
    std::vector<Complex> matrix(static_cast<std::size_t>(dim * dim));
    for (std::size_t entry = 0; entry < matrix.size(); ++entry) {
        for (int l = geometry.offsets[entry]; l < geometry.offsets[entry + 1]; ++l) {
            const auto& term = geometry.terms[l];
            matrix[entry] += static_cast<double>(term.sign) * std::conj(attach_q(term.left_phase)) *
                             attach_q(term.right_phase);
        }
    }
    std::vector<Complex> rhs(static_cast<std::size_t>(dim));
    for (const auto& plaque : geometry.plaquettes) {
        Complex prescribed{};
        for (const auto& link : plaque) {
            if (link.type.prescribed_direction == source.mu) {
                prescribed += static_cast<double>(link.sign) * attach_q(link.phase);
            }
        }
        for (const auto& link : plaque) {
            if (link.type.free_index >= 0) {
                rhs[link.type.free_index] -= static_cast<double>(link.sign) *
                                             std::conj(attach_q(link.phase)) * prescribed;
            }
        }
    }
    const auto h = solve_positive(matrix, rhs, dim);

    struct Mark {
        double theta_norm;
        std::array<Complex, 4> alpha;
        Complex theta;
    };

    std::vector<Mark> marks;
    marks.reserve(geometry.plaquettes.size());
    std::vector<Complex> stationarity(static_cast<std::size_t>(dim));
    double classical = 0.0;
    for (const auto& plaque : geometry.plaquettes) {
        std::array<Complex, 4> alpha{};
        Complex prefix{};
        for (int j = 0; j < 4; ++j) {
            const auto& link = plaque[j];
            const Complex local = link.type.free_index >= 0 ? h[link.type.free_index] :
                                  Complex(link.type.prescribed_direction == source.mu ? 1.0 : 0.0);
            const Complex phased = local * attach_q(link.phase);
            alpha[j] = prefix - (link.sign < 0 ? phased : Complex{});
            prefix += static_cast<double>(link.sign) * phased;
        }
        const Complex theta = prefix;
        const double norm = std::norm(theta);
        classical += norm;
        marks.push_back({norm, alpha, theta});
        for (const auto& link : plaque) {
            if (link.type.free_index >= 0) {
                stationarity[link.type.free_index] += static_cast<double>(link.sign) *
                                                     std::conj(attach_q(link.phase)) * theta;
            }
        }
    }
    for (Complex residual : stationarity) {
        if (!(std::abs(residual) < saddle_tolerance)) {
            throw std::runtime_error("external continuation failed the free curl residual");
        }
    }

    External result{source, device_complex(qphase), classical, {}};
    result.terms.reserve(geometry.terms.size());
    for (const auto& term : geometry.terms) {
        const auto& mark = marks[term.plaquette];
        const double sign = term.sign;
        if (term.j == term.k) {
            result.terms.push_back({device_complex(0.0), -mark.theta_norm, -mark.theta_norm});
        } else {
            const int j = std::min(term.j, term.k);
            const int k = std::max(term.j, term.k);
            const Complex ell = 2.0 * (mark.alpha[k] - mark.alpha[j]) - mark.theta;
            const double orientation = term.j < term.k ? 1.0 : -1.0;
            // The source shift belongs to the output row of M(q,p).
            const Complex first = sign * orientation * ell * std::conj(attach_q(term.left_phase));
            result.terms.push_back({
                device_complex(first), -sign * mark.theta_norm, -sign * std::norm(ell),
            });
        }
    }
    return result;
}

struct Momentum {
    CudaComplex phase[5];
};

std::vector<Momentum> momentum_chunk(int dimensions, int n, int start, int count)
{
    std::vector<CudaComplex> roots(static_cast<std::size_t>(n));
    for (int j = 0; j < n; ++j) {
        roots[j] = device_complex(j == n / 2 ? Complex(-1.0) : unit_phase(2.0 * pi * j / n));
    }
    std::vector<Momentum> result(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) {
        int number = start + i;
        result[i].phase[0] = make_cuDoubleComplex(1.0, 0.0);
        for (int a = dimensions - 1; a >= 0; --a) {
            result[i].phase[a + 1] = roots[number % n];
            number /= n;
        }
    }
    return result;
}

__host__ __device__ CudaComplex scaled(CudaComplex z, double factor)
{
    return make_cuDoubleComplex(z.x * factor, z.y * factor);
}

__device__ void load_phases(CudaComplex* phase, const Momentum* momenta, int dimensions,
                            CudaComplex qphase)
{
    if (threadIdx.x <= static_cast<unsigned>(dimensions)) {
        const unsigned axis = threadIdx.x;
        const CudaComplex own = momenta[blockIdx.x].phase[axis];
        phase[axis] = axis == 1 ? cuCmul(own, qphase) : own;
    }
    __syncthreads();
}

__global__ void curl_square(int dim, int dimensions, const int* offsets, const Term* terms,
                            const Momentum* momenta, CudaComplex qphase, CudaComplex* result)
{
    __shared__ CudaComplex phase[5];
    load_phases(phase, momenta, dimensions, qphase);
    const int square = dim * dim;
    CudaComplex* matrix = result + blockIdx.x * square;
    for (int index = static_cast<int>(threadIdx.x); index < square; index += threads) {
        CudaComplex value = make_cuDoubleComplex(0.0, 0.0);
        for (int k = offsets[index]; k < offsets[index + 1]; ++k) {
            const Term term = terms[k];
            const CudaComplex hopping = cuCmul(cuConj(phase[term.left_phase]), phase[term.right_phase]);
            value = cuCadd(value, scaled(hopping, term.sign));
        }
        matrix[index] = value;
    }
}

struct BothTraces {
    CudaComplex longitudinal;
    CudaComplex transverse;
};

__global__ void first_and_second(int dim, int dimensions, const int* offsets, const Term* terms,
                                 const TermResponse* coefficients, const Momentum* momenta,
                                 const CudaComplex* inverse, CudaComplex* first, BothTraces* traces)
{
    __shared__ CudaComplex phase[5];
    load_phases(phase, momenta, dimensions, make_cuDoubleComplex(1.0, 0.0));
    const int square = dim * dim;
    const CudaComplex* g = inverse + blockIdx.x * square;
    CudaComplex* m = first + blockIdx.x * square;
    const unsigned lane = threadIdx.x;
    BothTraces sum{};
    for (int index = static_cast<int>(lane); index < square; index += threads) {
        CudaComplex entry{};
        const int col = index / dim;
        const int row = index % dim;
        const CudaComplex exchanged = g[row * dim + col];
        for (int k = offsets[index]; k < offsets[index + 1]; ++k) {
            const Term term = terms[k];
            const TermResponse response = coefficients[k];
            const auto hopping = cuCmul(cuConj(phase[term.left_phase]), phase[term.right_phase]);
            entry = cuCadd(entry, cuCmul(hopping, response.first));
            const auto trace = cuCmul(hopping, exchanged);
            sum.longitudinal = cuCadd(sum.longitudinal, scaled(trace, response.longitudinal));
            sum.transverse = cuCadd(sum.transverse, scaled(trace, response.transverse));
        }
        m[index] = entry;
    }

    __shared__ BothTraces partial[threads];
    partial[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            partial[lane].longitudinal = cuCadd(partial[lane].longitudinal,
                                               partial[lane + step].longitudinal);
            partial[lane].transverse = cuCadd(partial[lane].transverse,
                                             partial[lane + step].transverse);
        }
        __syncthreads();
    }
    if (lane == 0) {
        traces[blockIdx.x] = partial[0];
    }
}

__global__ void inverse_setup(int dim, CudaComplex* factor, CudaComplex* inverse,
                              CudaComplex** factor_pointers, CudaComplex** inverse_pointers)
{
    const int square = dim * dim;
    CudaComplex* local = inverse + blockIdx.x * square;
    if (threadIdx.x == 0) {
        factor_pointers[blockIdx.x] = factor + blockIdx.x * square;
        inverse_pointers[blockIdx.x] = local;
    }
    for (int index = static_cast<int>(threadIdx.x); index < square; index += threads) {
        local[index] = make_cuDoubleComplex(index / dim == index % dim ? 1.0 : 0.0, 0.0);
    }
}

__global__ void inverse_error(int dim, const CudaComplex* product, double* error)
{
    const int square = dim * dim;
    const CudaComplex* row = product + blockIdx.x * square;
    const unsigned lane = threadIdx.x;
    double maximum = 0.0;
    for (int index = static_cast<int>(lane); index < square; index += threads) {
        const double expected = index / dim == index % dim ? 1.0 : 0.0;
        const CudaComplex actual = row[index];
        if (!isfinite(actual.x) || !isfinite(actual.y)) {
            maximum = CUDART_INF;
        } else {
            maximum = fmax(maximum, fmax(fabs(actual.x - expected), fabs(actual.y)));
        }
    }
    __shared__ double partial[threads];
    partial[lane] = maximum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            partial[lane] = fmax(partial[lane], partial[lane + step]);
        }
        __syncthreads();
    }
    if (lane == 0) {
        error[blockIdx.x] = partial[0];
    }
}

__global__ void phase_trace(int square, const CudaComplex* left, const CudaComplex* right,
                            CudaComplex* result)
{
    const CudaComplex* a = left + blockIdx.x * square;
    const CudaComplex* b = right + blockIdx.x * square;
    const unsigned lane = threadIdx.x;
    CudaComplex sum{};
    for (int index = static_cast<int>(lane); index < square; index += threads) {
        sum = cuCadd(sum, cuCmul(a[index], cuConj(b[index])));
    }
    __shared__ CudaComplex partial[threads];
    partial[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            partial[lane] = cuCadd(partial[lane], partial[lane + step]);
        }
        __syncthreads();
    }
    if (lane == 0) {
        result[blockIdx.x] = partial[0];
    }
}

void check_cuda(cudaError_t result, const char* action)
{
    if (result != cudaSuccess) {
        throw std::runtime_error(std::string(action) + " failed: " + cudaGetErrorString(result));
    }
}

void check_blas(cublasStatus_t result, const char* action)
{
    if (result != CUBLAS_STATUS_SUCCESS) {
        throw std::runtime_error(std::string(action) + " failed with cuBLAS status "
                                 + std::to_string(result));
    }
}

void check_solver(cusolverStatus_t result, const char* action)
{
    if (result != CUSOLVER_STATUS_SUCCESS) {
        throw std::runtime_error(std::string(action) + " failed with cuSOLVER status "
                                 + std::to_string(result));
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
                   "upload device data");
    }

    std::vector<Value> download(std::size_t count) const
    {
        std::vector<Value> values(count);
        check_cuda(cudaMemcpy(values.data(), data_, count * sizeof(Value), cudaMemcpyDeviceToHost),
                   "download device data");
        return values;
    }

private:
    Value* data_ = nullptr;
};

class Libraries {
public:
    Libraries()
    {
        check_blas(cublasCreate(&blas), "create cuBLAS handle");
        const cusolverStatus_t status = cusolverDnCreate(&solver);
        if (status != CUSOLVER_STATUS_SUCCESS) {
            cublasDestroy(blas);
            check_solver(status, "create cuSOLVER handle");
        }
    }

    ~Libraries()
    {
        cusolverDnDestroy(solver);
        cublasDestroy(blas);
    }

    Libraries(const Libraries&) = delete;
    Libraries& operator=(const Libraries&) = delete;

    cublasHandle_t blas{};
    cusolverDnHandle_t solver{};
};

struct Sums {
    long double longitudinal = 0.0L;
    long double transverse = 0.0L;
    long double phase = 0.0L;
    double imaginary_max = 0.0;
};

class FourierGpu {
public:
    explicit FourierGpu(const Geometry& geometry)
        : dimensions_(geometry.dimensions), dim_(geometry.dim), square_(dim_ * dim_),
          entries_(static_cast<std::size_t>(batch_capacity * square_)),
          offsets_(geometry.offsets.size()), terms_(geometry.terms.size()),
          coefficients_(geometry.terms.size()), momenta_(batch_capacity),
          curvature_(entries_), factor_(entries_), inverse_(entries_), shifted_(entries_),
          first_(entries_), product_left_(entries_), product_right_(entries_),
          factor_array_(batch_capacity), inverse_array_(batch_capacity), info_(batch_capacity),
          residual_(batch_capacity), traces_(batch_capacity), phase_(batch_capacity)
    {
        offsets_.upload(geometry.offsets);
        terms_.upload(geometry.terms);
    }

    void start_batch(const std::vector<Momentum>& momenta)
    {
        count_ = static_cast<int>(momenta.size());
        if (count_ <= 0 || count_ > batch_capacity) {
            throw std::logic_error("invalid CUDA Fourier batch size");
        }
        momenta_.upload(momenta);
        invert(make_cuDoubleComplex(1.0, 0.0), inverse_.data());
    }

    void accumulate(const External& external, Sums& sums)
    {
        const CudaComplex* shifted = inverse_.data();
        if (external.source.q != 0.0) {
            invert(external.qphase, shifted_.data());
            shifted = shifted_.data();
        }
        coefficients_.upload(external.terms);
        first_and_second<<<count_, threads>>>(
            dim_, dimensions_, offsets_.data(), terms_.data(), coefficients_.data(), momenta_.data(),
            inverse_.data(), first_.data(), traces_.data());
        check_cuda(cudaGetLastError(), "launch first derivative and second traces");

        // The Frobenius product of G(p+q) M and M G(p) is the positive phase trace.
        multiply(shifted, first_.data(), product_left_.data());
        multiply(first_.data(), inverse_.data(), product_right_.data());
        phase_trace<<<count_, threads>>>(square_, product_left_.data(), product_right_.data(),
                                        phase_.data());
        check_cuda(cudaGetLastError(), "launch phase trace");
        const auto trace = traces_.download(static_cast<std::size_t>(count_));
        const auto phase = phase_.download(static_cast<std::size_t>(count_));
        for (int i = 0; i < count_; ++i) {
            const auto l = trace[i].longitudinal;
            const auto t = trace[i].transverse;
            const auto f = phase[i];
            if (!std::isfinite(l.x) || !std::isfinite(l.y) || !std::isfinite(t.x) ||
                !std::isfinite(t.y) || !std::isfinite(f.x) || !std::isfinite(f.y)) {
                throw std::runtime_error("nonfinite per-momentum Wilson trace");
            }
            sums.longitudinal += 0.5L * l.x;
            sums.transverse += t.x;
            sums.phase -= f.x;
            sums.imaginary_max = std::max({sums.imaginary_max, std::abs(l.y), std::abs(t.y),
                                           std::abs(f.y)});
        }
    }

    double worst_inverse_residual() const
    {
        return worst_inverse_residual_;
    }

private:
    void multiply(const CudaComplex* left, const CudaComplex* right, CudaComplex* product)
    {
        const CudaComplex one = make_cuDoubleComplex(1.0, 0.0);
        const CudaComplex zero = make_cuDoubleComplex(0.0, 0.0);
        check_blas(cublasZgemmStridedBatched(
                       libraries_.blas, CUBLAS_OP_N, CUBLAS_OP_N, dim_, dim_, dim_, &one,
                       left, dim_, square_, right, dim_, square_, &zero, product, dim_, square_,
                       count_),
                   "batched Wilson matrix product");
    }

    void invert(CudaComplex qphase, CudaComplex* result)
    {
        curl_square<<<count_, threads>>>(dim_, dimensions_, offsets_.data(), terms_.data(),
                                         momenta_.data(), qphase, curvature_.data());
        check_cuda(cudaGetLastError(), "launch fine curl square");
        const auto bytes = static_cast<std::size_t>(count_ * square_) * sizeof(CudaComplex);
        check_cuda(cudaMemcpyAsync(factor_.data(), curvature_.data(), bytes, cudaMemcpyDeviceToDevice),
                   "copy curvature to Cholesky storage");
        inverse_setup<<<count_, threads>>>(dim_, factor_.data(), result, factor_array_.data(),
                                           inverse_array_.data());
        check_cuda(cudaGetLastError(), "launch inverse setup");
        check_solver(cusolverDnZpotrfBatched(
                         libraries_.solver, CUBLAS_FILL_MODE_LOWER, dim_, factor_array_.data(),
                         dim_, info_.data(), count_),
                     "batched Wilson positive Cholesky");
        for (int info : info_.download(static_cast<std::size_t>(count_))) {
            if (info != 0) {
                throw std::runtime_error("Fourier curl square failed positive Cholesky at pivot "
                                         + std::to_string(info));
            }
        }

        const CudaComplex one = make_cuDoubleComplex(1.0, 0.0);
        for (const auto op : {CUBLAS_OP_N, CUBLAS_OP_C}) {
            check_blas(cublasZtrsmBatched(
                           libraries_.blas, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_LOWER, op,
                           CUBLAS_DIAG_NON_UNIT, dim_, dim_, &one, factor_array_.data(), dim_,
                           inverse_array_.data(), dim_, count_),
                       "batched triangular inverse solve");
        }
        multiply(curvature_.data(), result, product_left_.data());
        inverse_error<<<count_, threads>>>(dim_, product_left_.data(), residual_.data());
        check_cuda(cudaGetLastError(), "launch inverse residual");
        for (double residual : residual_.download(static_cast<std::size_t>(count_))) {
            if (!(residual <= inverse_tolerance)) {
                throw std::runtime_error("Fourier inverse residual exceeds tolerance");
            }
            worst_inverse_residual_ = std::max(worst_inverse_residual_, residual);
        }
    }

    int dimensions_;
    int dim_;
    int square_;
    std::size_t entries_;
    int count_ = 0;
    double worst_inverse_residual_ = 0.0;
    Libraries libraries_;
    DeviceBuffer<int> offsets_;
    DeviceBuffer<Term> terms_;
    DeviceBuffer<TermResponse> coefficients_;
    DeviceBuffer<Momentum> momenta_;
    DeviceBuffer<CudaComplex> curvature_;
    DeviceBuffer<CudaComplex> factor_;
    DeviceBuffer<CudaComplex> inverse_;
    DeviceBuffer<CudaComplex> shifted_;
    DeviceBuffer<CudaComplex> first_;
    DeviceBuffer<CudaComplex> product_left_;
    DeviceBuffer<CudaComplex> product_right_;
    DeviceBuffer<CudaComplex*> factor_array_;
    DeviceBuffer<CudaComplex*> inverse_array_;
    DeviceBuffer<int> info_;
    DeviceBuffer<double> residual_;
    DeviceBuffer<BothTraces> traces_;
    DeviceBuffer<CudaComplex> phase_;
};

bool run_mesh(std::ostream& output, int dimension, int n, bool stretch)
{
    const auto cases = external_cases(dimension, n, stretch);
    const auto geometry = make_geometry(dimension);
    std::vector<External> external;
    external.reserve(cases.size());
    for (const auto source : cases) {
        external.push_back(make_external(geometry, source));
    }

    int volume = 1;
    for (int a = 0; a < dimension; ++a) {
        volume *= n;
    }
    FourierGpu gpu(geometry);
    std::vector<Sums> accumulator(cases.size());
    for (int start = 0; start < volume; start += batch_capacity) {
        const int count = std::min(batch_capacity, volume - start);
        gpu.start_batch(momentum_chunk(dimension, n, start, count));
        for (std::size_t j = 0; j < external.size(); ++j) {
            gpu.accumulate(external[j], accumulator[j]);
        }
    }

    bool gate = true;
    double maximum_imaginary = 0.0;
    output << std::scientific << std::setprecision(17);
    for (std::size_t j = 0; j < external.size(); ++j) {
        const auto& e = external[j];
        const auto& sums = accumulator[j];
        const long double longitudinal = sums.longitudinal / volume;
        const long double transverse = sums.transverse / volume;
        const long double phase = sums.phase / volume;
        const long double total = longitudinal + transverse + phase;
        output << "SYM " << dimension << ' ' << n << ' ' << e.source.label << ' ' << e.source.mu
               << ' ' << e.classical << ' ' << longitudinal << ' ' << transverse
               << ' ' << phase << ' ' << total << '\n';
        maximum_imaginary = std::max(maximum_imaginary, sums.imaginary_max);
        if (longitudinal > compare_tolerance || phase > compare_tolerance ||
            sums.imaginary_max > compare_tolerance) {
            gate = false;
            std::cerr << "Wilson trace sign or imaginary residual gate failed at " << dimension
                      << ' ' << n << ' ' << e.source.label << ' ' << e.source.mu << '\n';
        }
        if (e.source.mu == 0) {
            if (std::abs(e.classical) > compare_tolerance || std::abs(total) > compare_tolerance) {
                gate = false;
                std::cerr << "longitudinal gauge control failed at " << dimension << ' ' << n << '\n';
            }
        } else if (dimension == 2) {
            const double sine = std::sin(e.source.q / 2.0);
            const double sine_squared = sine * sine;
            if (std::abs(e.classical - sine_squared) > compare_tolerance ||
                std::abs(total + 13.0L * sine_squared / 8.0L) > compare_tolerance) {
                gate = false;
                std::cerr << "closed two-dimensional control failed at " << n
                          << ' ' << e.source.label << '\n';
            }
        }
    }
    output.flush();
    if (!output) {
        throw std::runtime_error("canonical stream write failed");
    }
    std::cerr << std::scientific << std::setprecision(17)
              << "R485 dimension " << dimension << " mesh " << n
              << " largest_inverse_residual " << gpu.worst_inverse_residual()
              << " largest_trace_imaginary " << maximum_imaginary << '\n';
    return gate;
}

int integer_argument(const char* input)
{
    const std::string value(input);
    std::size_t consumed = 0;
    const int result = std::stoi(value, &consumed);
    if (consumed != value.size()) {
        throw std::runtime_error("dimension and mesh must be integer arguments");
    }
    return result;
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc != 4) {
        std::cerr << "usage: r485 d n core|stretch\n";
        return 2;
    }
    try {
        const int dimension = integer_argument(argv[1]);
        const int n = integer_argument(argv[2]);
        const std::string mode(argv[3]);
        if (mode != "core" && mode != "stretch") {
            throw std::runtime_error("mesh family must be core or stretch");
        }
        return run_mesh(std::cout, dimension, n, mode == "stretch") ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "r485: " << error.what() << '\n';
        return 1;
    }
}

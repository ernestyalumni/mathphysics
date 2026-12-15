#include <cuda_runtime.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr long double pi = 3.141592653589793238462643383279502884L;
constexpr unsigned threads = 256;
constexpr std::array<int, 2> dimensions{{2, 4}};
constexpr std::array<int, 2> orders{{96, 192}};
constexpr std::array<char, 3> channels{{'A', 'B', 'C'}};

struct Coupling {
    const char* label;
    double value;
};

constexpr std::array<Coupling, 8> couplings{{
    {"1/64", 1.0 / 64.0},
    {"1/16", 1.0 / 16.0},
    {"1/4", 1.0 / 4.0},
    {"1/2", 1.0 / 2.0},
    {"1", 1.0},
    {"2", 2.0},
    {"4", 4.0},
    {"8", 8.0},
}};

struct LegendrePoint {
    long double node;
    long double weight;
};

std::pair<long double, long double> legendre_and_derivative(int order, long double x)
{
    long double previous = 1.0L;
    long double current = x;
    for (int k = 2; k <= order; ++k) {
        const long double next = ((2 * k - 1) * x * current - (k - 1) * previous) / k;
        previous = current;
        current = next;
    }
    const long double derivative = order * (previous - x * current) / (1.0L - x * x);
    return {current, derivative};
}

std::vector<LegendrePoint> gauss_legendre(int order)
{
    std::vector<LegendrePoint> rule(static_cast<std::size_t>(order));
    constexpr long double epsilon = std::numeric_limits<long double>::epsilon();
    for (int i = 0; i < order / 2; ++i) {
        long double root = std::cos(pi * (i + 0.75L) / (order + 0.5L));
        bool converged = false;
        for (int iteration = 0; iteration < 64; ++iteration) {
            const auto [value, derivative] = legendre_and_derivative(order, root);
            const long double step = value / derivative;
            root -= step;
            if (std::abs(step) <= 8.0L * epsilon) {
                converged = true;
                break;
            }
        }
        if (!converged || !(root > 0.0L && root < 1.0L)) {
            throw std::runtime_error("Gauss-Legendre node failed to converge");
        }
        const long double derivative = legendre_and_derivative(order, root).second;
        const long double weight = 2.0L / ((1.0L - root * root) * derivative * derivative);
        if (!(weight > 0.0L) || !std::isfinite(weight)) {
            throw std::runtime_error("Gauss-Legendre node has invalid weight");
        }
        rule[i] = {-root, weight};
        rule[order - 1 - i] = {root, weight};
    }
    long double total = 0.0L;
    for (const auto& point : rule) {
        total += point.weight;
    }
    if (std::abs(total - 2.0L) > 4096.0L * epsilon) {
        throw std::runtime_error("Gauss-Legendre weights failed their normalization check");
    }
    return rule;
}

struct RadialPoint {
    double radius;
    double radius_squared;
    double difference_squared;
    double weight;
};

struct AngularPoint {
    double cosine;
    double sine_squared;
    double weight;
};

struct PairMoments {
    double mass;
    double axis_mean;
    double difference_parallel;
    double difference_perpendicular;
    double sum_perpendicular;
};

static_assert(sizeof(RadialPoint) == 4 * sizeof(double));
static_assert(sizeof(AngularPoint) == 3 * sizeof(double));
static_assert(sizeof(PairMoments) == 5 * sizeof(double));

std::vector<RadialPoint> radial_rule(const std::vector<LegendrePoint>& rule)
{
    std::vector<RadialPoint> radial;
    radial.reserve(rule.size());
    for (const auto& point : rule) {
        const long double t = pi * (1.0L + point.node) / 4.0L;
        const long double sine = std::sin(t);
        const long double cosine = std::cos(t);
        radial.push_back({
            static_cast<double>(2.0L * sine),
            static_cast<double>(4.0L * sine * sine),
            static_cast<double>(4.0L * cosine * cosine),
            static_cast<double>(4.0L * sine * sine * cosine * cosine * point.weight),
        });
    }
    return radial;
}

std::vector<AngularPoint> angular_half_rule(const std::vector<LegendrePoint>& rule)
{
    const auto half = rule.size() / 2;
    std::vector<AngularPoint> angular;
    angular.reserve(half);
    for (std::size_t i = 0; i < half; ++i) {
        const auto& point = rule[i];
        const long double s = pi * (1.0L + point.node) / 2.0L;
        const long double sine = std::sin(s);
        const long double sine_squared = sine * sine;
        angular.push_back({
            static_cast<double>(std::cos(s)),
            static_cast<double>(sine_squared),
            static_cast<double>(sine_squared * point.weight),
        });
    }
    return angular;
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

    void upload(const std::vector<Value>& values) const
    {
        check_cuda(cudaMemcpy(data_, values.data(), values.size() * sizeof(Value),
                              cudaMemcpyHostToDevice),
                   "upload quadrature points");
    }

private:
    Value* data_ = nullptr;
};

__device__ void add(PairMoments& left, const PairMoments& right)
{
    left.mass += right.mass;
    left.axis_mean += right.axis_mean;
    left.difference_parallel += right.difference_parallel;
    left.difference_perpendicular += right.difference_perpendicular;
    left.sum_perpendicular += right.sum_perpendicular;
}

__global__ void pair_moments(
    const RadialPoint* radial, const AngularPoint* angular, const double* gaussian_radii,
    PairMoments* moments, int order, double beta, double root_beta)
{
    const unsigned lane = threadIdx.x;
    const int half = order / 2;
    const int samples = order * half;
    const double h = root_beta * gaussian_radii[blockIdx.x];

    PairMoments sum{};
    for (int index = static_cast<int>(lane); index < samples; index += threads) {
        const RadialPoint r = radial[index / half];
        const AngularPoint s = angular[index % half];
        const double projection = r.radius * s.cosine;
        const double positive_angle = exp(-0.5 * beta * r.radius_squared + h * (projection - 2.0));
        const double measure = r.weight * s.weight * positive_angle;
        // Pair s with pi-s, retaining a positive first-moment integrand.
        const double odd = -expm1(-2.0 * h * projection);
        const double even_measure = measure * (2.0 - odd);
        const double parallel = r.difference_squared * s.sine_squared / 3.0;
        const double perpendicular = r.difference_squared * (2.0 + s.cosine * s.cosine) / 9.0;
        const double spin_perpendicular = r.radius_squared * s.sine_squared / 3.0;
        sum.mass += even_measure;
        sum.axis_mean += measure * projection * odd;
        sum.difference_parallel += even_measure * parallel;
        sum.difference_perpendicular += even_measure * perpendicular;
        sum.sum_perpendicular += even_measure * spin_perpendicular;
    }

    __shared__ PairMoments block[threads];
    block[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            add(block[lane], block[lane + step]);
        }
        __syncthreads();
    }
    if (lane == 0) {
        moments[blockIdx.x] = block[0];
    }
}

using Spectrum = std::array<long double, 3>;

class Quadrature {
public:
    explicit Quadrature(int order)
        : order_(order), rule_(gauss_legendre(order)),
          radial_(rule_.size()), angular_(rule_.size() / 2),
          gaussian_radii_(rule_.size()), pair_moments_(rule_.size())
    {
        radial_.upload(radial_rule(rule_));
        angular_.upload(angular_half_rule(rule_));
    }

    Spectrum spectrum(int dimension, Coupling coupling) const
    {
        const long double beta = coupling.value;
        const long double root_beta = std::sqrt(beta);
        const long double center = 2.0L * dimension * root_beta;
        const long double half_extent = (center + 18.0L) / 2.0L;
        std::vector<double> radii;
        radii.reserve(rule_.size());
        for (const auto& point : rule_) {
            radii.push_back(static_cast<double>(half_extent * (1.0L + point.node)));
        }

        gaussian_radii_.upload(radii);
        pair_moments<<<static_cast<unsigned>(order_), threads>>>(
            radial_.data(), angular_.data(), gaussian_radii_.data(), pair_moments_.data(),
            order_, coupling.value, static_cast<double>(root_beta));
        check_cuda(cudaGetLastError(), "launch tilted pair contraction");
        std::vector<PairMoments> conditional(radii.size());
        check_cuda(cudaMemcpy(conditional.data(), pair_moments_.data(),
                              conditional.size() * sizeof(PairMoments), cudaMemcpyDeviceToHost),
                   "download tilted pair moments");

        long double normalizer = 0.0L;
        long double mean_square_sum = 0.0L;
        long double spin_perpendicular_sum = 0.0L;
        long double difference_perpendicular_sum = 0.0L;
        long double difference_product_sum = 0.0L;
        for (std::size_t i = 0; i < radii.size(); ++i) {
            const PairMoments& pair = conditional[i];
            const long double pair_mass = pair.mass;
            if (!(pair_mass > 0.0L) || !std::isfinite(pair_mass)) {
                throw std::runtime_error("shifted pair mass is outside the positive finite range");
            }
            const long double g = radii[i];
            const long double difference = g - center;
            const long double pair_square = pair_mass * pair_mass;
            const long double pair_power = dimension == 2 ? pair_square : pair_square * pair_square;
            const long double weight = half_extent * rule_[i].weight * g * g * g *
                                       std::exp(-0.5L * difference * difference) * pair_power;

            const long double a = pair.axis_mean / pair_mass;
            const long double a_square = a * a;
            const long double mu_parallel = pair.difference_parallel / pair_mass;
            const long double mu_perp = pair.difference_perpendicular / pair_mass;
            const long double sigma_perp = pair.sum_perpendicular / pair_mass;
            normalizer += weight;
            mean_square_sum += weight * a_square;
            spin_perpendicular_sum += weight * a_square * sigma_perp;
            difference_perpendicular_sum += weight * a_square * mu_perp;
            difference_product_sum += weight * mu_perp * (mu_parallel + mu_perp);
        }
        if (!(normalizer > 0.0L) || !std::isfinite(normalizer)) {
            throw std::runtime_error("outer normalizer is outside the positive finite range");
        }
        const long double beta_squared = beta * beta;
        const long double scale = 0.25L / normalizer;
        const Spectrum result{{
            scale * beta_squared * dimension * spin_perpendicular_sum,
            scale * beta_squared * (dimension - 1) * difference_perpendicular_sum,
            scale * (beta * mean_square_sum - 2.0L * beta_squared * difference_product_sum),
        }};
        for (const long double value : result) {
            if (!std::isfinite(value)) {
                throw std::runtime_error("nonfinite stiffness in direct quadrature");
            }
        }
        return result;
    }

private:
    int order_;
    std::vector<LegendrePoint> rule_;
    DeviceBuffer<RadialPoint> radial_;
    DeviceBuffer<AngularPoint> angular_;
    DeviceBuffer<double> gaussian_radii_;
    DeviceBuffer<PairMoments> pair_moments_;
};

void write_rows(std::ostream& output)
{
    using CouplingResults = std::array<Spectrum, couplings.size()>;
    using DimensionResults = std::array<CouplingResults, dimensions.size()>;
    std::array<DimensionResults, orders.size()> results{};
    for (std::size_t o = 0; o < orders.size(); ++o) {
        const Quadrature quadrature(orders[o]);
        for (std::size_t d = 0; d < dimensions.size(); ++d) {
            for (std::size_t b = 0; b < couplings.size(); ++b) {
                results[o][d][b] = quadrature.spectrum(dimensions[d], couplings[b]);
            }
        }
    }
    output << std::scientific << std::setprecision(20);
    for (std::size_t d = 0; d < dimensions.size(); ++d) {
        const std::size_t first_channel = dimensions[d] == 2 ? 2 : 0;
        for (std::size_t b = 0; b < couplings.size(); ++b) {
            for (std::size_t c = first_channel; c < channels.size(); ++c) {
                for (std::size_t o = 0; o < orders.size(); ++o) {
                    output << "QUAD " << dimensions[d] << ' ' << couplings[b].label << ' '
                           << channels[c] << ' ' << orders[o] << ' ' << results[o][d][b][c] << '\n';
                }
            }
        }
    }
    output.flush();
    if (!output) {
        throw std::runtime_error("canonical output write failed");
    }
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r479a-center-quadrature\n";
        return 2;
    }
    try {
        write_rows(std::cout);
    } catch (const std::exception& error) {
        std::cerr << "r479a-center-quadrature: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

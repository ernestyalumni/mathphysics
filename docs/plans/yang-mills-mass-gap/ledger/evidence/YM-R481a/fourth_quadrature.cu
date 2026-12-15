#include "r479_angular_grid.cuh"

namespace {

using r479_grid::AngularPoint;
using r479_grid::Coupling;
using r479_grid::DeviceBuffer;
using r479_grid::LegendrePoint;
using r479_grid::RadialPoint;
using r479_grid::angular_half_rule;
using r479_grid::check_cuda;
using r479_grid::couplings;
using r479_grid::dimensions;
using r479_grid::gauss_legendre;
using r479_grid::orders;
using r479_grid::radial_rule;
using r479_grid::threads;

enum Feature : int {
    mass,
    rx,
    r2x2,
    r2a,
    delta,
    delta_x2,
    delta_a,
    rdelta_x,
    rdelta_x3,
    rdelta_xa,
    delta2,
    delta2_x2,
    delta2_a,
    delta2_a2,
    delta2_x4,
    delta2_x2a,
    feature_count,
};

struct PairFeatures {
    double value[feature_count];
};

__global__ void integrate_features(const RadialPoint* radial, const AngularPoint* angular,
                                   const double* gaussian_radii, PairFeatures* results,
                                   int order, double beta, double root_beta)
{
    const unsigned lane = threadIdx.x;
    const int half = order / 2;
    const int samples = order * half;
    const double h = root_beta * gaussian_radii[blockIdx.x];
    PairFeatures sum{};
    for (int index = static_cast<int>(lane); index < samples; index += static_cast<int>(threads)) {
        const RadialPoint r = radial[index / half];
        const AngularPoint s = angular[index % half];
        const double projection = r.radius * s.cosine;
        const double shifted = exp(-0.5 * beta * r.radius_squared + h * (projection - 2.0));
        const double odd_factor = -expm1(-2.0 * h * projection);
        const double measure = r.weight * s.weight * shifted;
        const double even = measure * (2.0 - odd_factor);
        const double odd_rx = measure * projection * odd_factor;
        const double x2 = s.cosine * s.cosine;
        const double a = s.sine_squared;
        const double even_delta = even * r.difference_squared;
        const double even_delta2 = even_delta * r.difference_squared;
        const double odd_rdelta_x = odd_rx * r.difference_squared;
        double* value = sum.value;

        value[mass] += even;
        value[rx] += odd_rx;
        value[r2x2] += even * r.radius_squared * x2;
        value[r2a] += even * r.radius_squared * a;
        value[delta] += even_delta;
        value[delta_x2] += even_delta * x2;
        value[delta_a] += even_delta * a;
        value[rdelta_x] += odd_rdelta_x;
        value[rdelta_x3] += odd_rdelta_x * x2;
        value[rdelta_xa] += odd_rdelta_x * a;
        value[delta2] += even_delta2;
        value[delta2_x2] += even_delta2 * x2;
        value[delta2_a] += even_delta2 * a;
        value[delta2_a2] += even_delta2 * a * a;
        value[delta2_x4] += even_delta2 * x2 * x2;
        value[delta2_x2a] += even_delta2 * x2 * a;
    }

    __shared__ PairFeatures partial[threads];
    partial[lane] = sum;
    __syncthreads();
    for (unsigned step = threads / 2; step > 0; step >>= 1) {
        if (lane < step) {
            for (int c = 0; c < feature_count; ++c) {
                partial[lane].value[c] += partial[lane + step].value[c];
            }
        }
        __syncthreads();
    }
    if (lane == 0) {
        results[blockIdx.x] = partial[0];
    }
}

long double square(long double x)
{
    return x * x;
}

long double torque_s2(long double x2, long double a)
{
    return 2.0L * x2 * a / 3.0L + 2.0L * square(a) / 9.0L;
}

struct MarkedMoments {
    long double x;
    long double y2;
    long double x2;
    long double xy2;
    long double y4;
};

MarkedMoments conditional_marked(const PairFeatures& features)
{
    const long double pair_mass = features.value[mass];
    std::array<long double, feature_count> mean{};
    for (int i = 0; i < feature_count; ++i) {
        mean[i] = features.value[i] / pair_mass;
    }

    const long double s2 = torque_s2(mean[delta_x2], mean[delta_a]);
    const long double s2_fourth = torque_s2(mean[delta2_x2], mean[delta2_a]);
    const long double s4_fourth =
        2.0L * mean[delta2_a2] * mean[delta2_x4] / 5.0L +
        2.0L * square(mean[delta2_x2a]) / 3.0L +
        8.0L * mean[delta2_a2] * mean[delta2_x2a] / 15.0L +
        8.0L * square(mean[delta2_a2]) / 75.0L;
    const long double ts2 = 2.0L * mean[rdelta_x3] * mean[rdelta_xa] / 3.0L;
    return {
        square(mean[rx]),
        (2.0L * square(mean[delta]) + s2) / 9.0L,
        square(mean[r2x2]) + square(mean[r2a]) / 3.0L,
        (2.0L * square(mean[rdelta_x]) + ts2) / 9.0L,
        (8.0L * square(mean[delta2]) + 4.0L * s2_fourth + 3.0L * s4_fourth) / 75.0L,
    };
}

long double fourth_response(MarkedMoments sums, long double normalizer, long double beta)
{
    const long double x = sums.x / normalizer;
    const long double y2 = sums.y2 / normalizer;
    const long double x2 = sums.x2 / normalizer;
    const long double xy2 = sums.xy2 / normalizer;
    const long double y4 = sums.y4 / normalizer;
    const long double beta2 = square(beta);
    const long double variance_x = x2 - square(x);
    const long double covariance = xy2 - x * y2;
    const long double even_cumulant = y4 - 3.0L * square(y2);
    return -beta * x + 4.0L * beta2 * y2 - 3.0L * beta2 * variance_x
        + 6.0L * beta2 * beta * covariance - square(beta2) * even_cumulant;
}

class Quadrature {
public:
    explicit Quadrature(int order)
        : order_(order), rule_(gauss_legendre(order)),
          radial_(rule_.size()), angular_(rule_.size() / 2),
          gaussian_radii_(rule_.size()), features_(rule_.size())
    {
        radial_.upload(radial_rule(rule_));
        angular_.upload(angular_half_rule(rule_));
    }

    long double evaluate(int dimension, Coupling coupling) const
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
        integrate_features<<<static_cast<unsigned>(order_), threads>>>(
            radial_.data(), angular_.data(), gaussian_radii_.data(), features_.data(),
            order_, coupling.value, static_cast<double>(root_beta));
        check_cuda(cudaGetLastError(), "launch fourth-response pair integration");
        std::vector<PairFeatures> conditional(radii.size());
        check_cuda(cudaMemcpy(conditional.data(), features_.data(),
                              conditional.size() * sizeof(PairFeatures), cudaMemcpyDeviceToHost),
                   "download fourth-response pair features");

        MarkedMoments sums{};
        long double normalizer = 0.0L;
        for (std::size_t i = 0; i < radii.size(); ++i) {
            const PairFeatures& feature = conditional[i];
            const long double pair_mass = feature.value[mass];
            if (!(pair_mass > 0.0L) || !std::isfinite(pair_mass)) {
                throw std::runtime_error("invalid positive pair mass in the fourth-response integral");
            }
            const long double g = radii[i];
            const long double distance = g - center;
            const long double pair_square = square(pair_mass);
            const long double pair_power = dimension == 2 ? pair_square : square(pair_square);
            const long double weight = half_extent * rule_[i].weight * g * g * g *
                                       std::exp(-0.5L * square(distance)) * pair_power;
            const MarkedMoments marked = conditional_marked(feature);
            normalizer += weight;
            sums.x += weight * marked.x;
            sums.y2 += weight * marked.y2;
            sums.x2 += weight * marked.x2;
            sums.xy2 += weight * marked.xy2;
            sums.y4 += weight * marked.y4;
        }
        if (!(normalizer > 0.0L) || !std::isfinite(normalizer)) {
            throw std::runtime_error("invalid outer normalizer in the fourth-response integral");
        }
        const long double result = fourth_response(sums, normalizer, beta);
        if (!std::isfinite(result)) {
            throw std::runtime_error("nonfinite fourth response");
        }
        return result;
    }

private:
    int order_;
    std::vector<LegendrePoint> rule_;
    DeviceBuffer<RadialPoint> radial_;
    DeviceBuffer<AngularPoint> angular_;
    DeviceBuffer<double> gaussian_radii_;
    DeviceBuffer<PairFeatures> features_;
};

void write_rows(std::ostream& output)
{
    using CouplingResults = std::array<long double, couplings.size()>;
    using DimensionResults = std::array<CouplingResults, dimensions.size()>;
    std::array<DimensionResults, orders.size()> results{};
    for (std::size_t o = 0; o < orders.size(); ++o) {
        const Quadrature quadrature(orders[o]);
        for (std::size_t d = 0; d < dimensions.size(); ++d) {
            for (std::size_t b = 0; b < couplings.size(); ++b) {
                results[o][d][b] = quadrature.evaluate(dimensions[d], couplings[b]);
            }
        }
    }
    output << std::scientific << std::setprecision(20);
    for (std::size_t d = 0; d < dimensions.size(); ++d) {
        for (std::size_t b = 0; b < couplings.size(); ++b) {
            for (std::size_t o = 0; o < orders.size(); ++o) {
                output << "Q4 " << dimensions[d] << ' ' << couplings[b].label << ' ' << orders[o]
                       << ' ' << results[o][d][b] << '\n';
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
        std::cerr << "usage: r481a-fourth-quadrature\n";
        return 2;
    }
    try {
        write_rows(std::cout);
    } catch (const std::exception& error) {
        std::cerr << "r481a-fourth-quadrature: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

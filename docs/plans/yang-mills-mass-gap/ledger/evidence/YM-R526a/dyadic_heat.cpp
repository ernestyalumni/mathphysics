#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Real = long double;
using Complex = std::complex<Real>;
constexpr int laws = 5;
constexpr Real pi = 3.141592653589793238462643383279502884L;
constexpr std::array<const char*, laws> names{"line", "bias", "critical", "mild", "uniform"};
using Values = std::array<Real, laws>;

struct Mode {
    Real laplacian;
    Real loop_window;
    Real displacement;
    Values transverse;
};

std::vector<Mode> direct_dft(int length)
{
    const int side = 4 * length;
    const Values biases{
        0.0L, 1.0L / 8.0L, (1.0L - std::sqrt(std::sqrt(2.0L) - 1.0L)) / 2.0L,
        1.0L / 4.0L, 1.0L / 2.0L,
    };
    std::vector<Values> probability(static_cast<std::size_t>(length));
    Values mass{};
    Values collision{};
    for (int offset = 0; offset < length; ++offset) {
        auto& weights = probability[offset];
        weights.fill(1.0L);
        for (int stride = 1; stride < length; stride *= 2) {
            const bool upper = (offset & stride) != 0;
            for (int law = 0; law < laws; ++law) {
                weights[law] *= upper ? biases[law] : 1.0L - biases[law];
            }
        }
        for (int law = 0; law < laws; ++law) {
            mass[law] += weights[law];
            collision[law] += weights[law] * weights[law];
        }
    }

    std::vector<Mode> modes(static_cast<std::size_t>(side));
    Values mode_mass{};
    for (int k = 0; k < side; ++k) {
        auto& mode = modes[k];
        const auto forward = std::polar(1.0L, 2.0L * pi * k / side);
        const auto displaced = std::polar(1.0L, 2.0L * pi * (k * length % side) / side);
        mode.laplacian = std::norm(forward - Complex(1.0L));
        mode.displacement = std::norm(displaced - Complex(1.0L));

        Complex window{};
        std::array<Complex, laws> dft{};
        for (int offset = 0; offset < length; ++offset) {
            const int index = k * offset % side;
            const auto phase = std::polar(1.0L, 2.0L * pi * index / side);
            window += phase;
            for (int law = 0; law < laws; ++law) {
                dft[law] += probability[offset][law] * phase;
            }
        }
        mode.loop_window = std::norm(window);
        for (int law = 0; law < laws; ++law) {
            mode.transverse[law] = std::norm(dft[law]);
            mode_mass[law] += mode.transverse[law];
        }
    }
    for (int law = 0; law < laws; ++law) {
        if (std::abs(mass[law] - 1.0L) > 2e-13L ||
            std::abs(mode_mass[law] / side - collision[law]) > 2e-13L) {
            throw std::runtime_error("digit normalization or direct DFT Parseval check failed");
        }
    }
    return modes;
}

struct Node {
    Real coordinate;
    Real weight;
};

struct Legendre {
    Real value;
    Real derivative;
};

Legendre polynomial(int degree, Real x)
{
    Real previous = 1.0L;
    Real current = x;
    for (int j = 2; j <= degree; ++j) {
        const Real next = ((2 * j - 1) * x * current - (j - 1) * previous) / j;
        previous = current;
        current = next;
    }
    return {current, degree * (previous - x * current) / (1.0L - x * x)};
}

std::vector<Node> gauss_legendre(int degree)
{
    std::vector<Node> nodes;
    nodes.reserve(static_cast<std::size_t>(degree));
    Real mass = 0.0L;
    const Real tolerance = 8.0L * std::numeric_limits<Real>::epsilon();
    for (int j = 0; j < degree / 2; ++j) {
        Real root = std::cos(pi * (j + 0.75L) / (degree + 0.5L));
        int step = 0;
        for (; step < 64; ++step) {
            const auto data = polynomial(degree, root);
            const Real offset = data.value / data.derivative;
            root -= offset;
            if (std::abs(offset) <= tolerance) {
                break;
            }
        }
        if (step == 64) {
            throw std::runtime_error("Legendre root did not converge");
        }
        const Real derivative = polynomial(degree, root).derivative;
        const Real weight = 2.0L / ((1.0L - root * root) * derivative * derivative);
        nodes.push_back({root, weight});
        nodes.push_back({-root, weight});
        mass += 2.0L * weight;
    }
    if (std::abs(mass - 2.0L) > 256.0L * std::numeric_limits<Real>::epsilon()) {
        throw std::runtime_error("quadrature weight normalization failed");
    }
    return nodes;
}

Values heat_mixture(const std::vector<Mode>& modes, Real time)
{
    Real window = 0.0L;
    Real separation = 0.0L;
    Values transverse{};
    for (const auto& mode : modes) {
        const Real decay = std::exp(-time * mode.laplacian);
        window += decay * mode.loop_window;
        separation += decay * mode.displacement;
        for (int law = 0; law < laws; ++law) {
            transverse[law] += decay * mode.transverse[law];
        }
    }
    const Real side = static_cast<Real>(modes.size());
    const Real side_squared = side * side;
    const Real normalization = 2.0L * window * separation / (side_squared * side_squared);
    for (auto& value : transverse) {
        value *= normalization * value;
    }
    return transverse;
}

struct Integral {
    Values values;
    Real ideal_bound;
};

Integral positive_heat_integral(int length, const std::vector<Mode>& modes, int degree)
{
    const auto nodes = gauss_legendre(degree);
    const Real minimum_time = std::ldexp(1.0L, -50);
    const Real tail_rate = modes[1].laplacian;
    const Real maximum_time = 64.0L / tail_rate;
    Values result{};
    for (Real left = minimum_time; left < maximum_time;) {
        const Real right = std::min(maximum_time, left * 1.25L);
        const Real midpoint = (right + left) / 2.0L;
        const Real radius = (right - left) / 2.0L;
        for (const auto& node : nodes) {
            const auto heat = heat_mixture(modes, midpoint + radius * node.coordinate);
            for (int law = 0; law < laws; ++law) {
                result[law] += radius * node.weight * heat[law];
            }
        }
        left = right;
    }
    const Real early = 4.0L * length * minimum_time;
    const Real late = 4.0L * length * std::exp(-64.0L) / tail_rate;
    const Real quadrature = 8.0L * length * maximum_time * std::ldexp(1.0L, -4 * degree);
    for (const auto value : result) {
        if (!std::isfinite(value) || value <= 0.0L) {
            throw std::runtime_error("nonpositive or nonfinite heat integral");
        }
    }
    return {result, early + late + quadrature};
}

std::vector<int> sizes(const std::string& stage)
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
        std::cerr << "usage: r526a-dyadic-heat pilot|core|held|stretch\n";
        return 2;
    }
    try {
        std::cout << std::scientific << std::setprecision(19);
        const std::string stage(argv[1]);
        const bool stretch = stage == "stretch";
        for (const auto length : sizes(stage)) {
            const auto modes = direct_dft(length);
            const auto low = positive_heat_integral(length, modes, stretch ? 20 : 16);
            const auto high = positive_heat_integral(length, modes, 24);
            for (int law = 0; law < laws; ++law) {
                std::cout << (stretch ? "HEAT20 " : "HEAT ") << length << ' ' << 4 * length << ' ' << names[law] << ' '
                          << low.values[law] << ' ' << high.values[law] << ' '
                          << low.ideal_bound << ' ' << high.ideal_bound << '\n';
            }
        }
        std::cout.flush();
        if (!std::cout) {
            throw std::runtime_error("canonical heat variance output failed");
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "r526a-dyadic-heat: " << error.what() << '\n';
        return 1;
    }
}

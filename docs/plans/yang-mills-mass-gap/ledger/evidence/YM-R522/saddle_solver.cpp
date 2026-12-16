#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace {

constexpr int dimension = 4;
constexpr int sites = 256;
constexpr int links = sites * dimension;
constexpr int roots = 16;
constexpr int faces = 6 * sites;
constexpr int controls = 7;
constexpr int max_updates = 50000;
constexpr double gradient_tolerance = 2.0e-10;
constexpr double solver_step = 1.0 / 32.0;
constexpr std::array<int, 4> denominators{0, 64, 32, 16};

using Vector = std::array<double, 3>;
using Q = std::array<double, 4>;
using Field = std::array<Q, links>;
using Gradients = std::array<Vector, links>;
using Coarse = std::array<std::array<Q, dimension>, roots>;
using Gauges = std::array<Q, roots>;
constexpr Q identity{1, 0, 0, 0};
constexpr Q negative_identity{-1, 0, 0, 0};

struct Face {
    std::array<int, 4> links;
};

void require(bool value, const char* text) {
    if (!value) throw std::runtime_error(text);
}

int direction(int site, int axis) {
    return (site >> (2 * axis)) & 3;
}

int step(int site, int axis) {
    const int shift = 2 * axis;
    return (site & ~(3 << shift)) | (((direction(site, axis) + 1) & 3) << shift);
}

int parity_mask(int site) {
    int mask = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        mask |= (direction(site, axis) & 1) << axis;
    }
    return mask;
}

int root_label(int site) {
    int label = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        label |= (direction(site, axis) >> 1) << axis;
    }
    return label;
}

int edge(int site, int axis) {
    return dimension * site + axis;
}

bool is_fixed(int link) {
    const int bit = 1 << (link % dimension);
    const int parity = parity_mask(link / dimension);
    return (parity & (2 * bit - 1)) == 0 || parity == bit;
}

struct Geometry {
    std::array<Face, faces> cells{};
    std::array<bool, links> fixed{};

    Geometry() {
        int face = 0;
        for (int site = 0; site < sites; ++site) {
            for (int mu = 0; mu < dimension; ++mu) {
                fixed[edge(site, mu)] = is_fixed(edge(site, mu));
                for (int nu = mu + 1; nu < dimension; ++nu) {
                    cells[face++] = {{edge(site, mu), edge(step(site, mu), nu),
                                      edge(step(site, nu), mu), edge(site, nu)}};
                }
            }
        }
        require(face == faces && std::count(fixed.begin(), fixed.end(), false) == 720,
                "bad fine geometry");
    }
};

double square(const Vector& v) {
    return v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
}

Vector scaled(const Vector& v, double a) {
    return {a*v[0], a*v[1], a*v[2]};
}

Q multiply(const Q& a, const Q& b) {
    return {a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + b[0]*a[1] - (a[2]*b[3] - a[3]*b[2]),
            a[0]*b[2] + b[0]*a[2] - (a[3]*b[1] - a[1]*b[3]),
            a[0]*b[3] + b[0]*a[3] - (a[1]*b[2] - a[2]*b[1])};
}

Q inverse(const Q& q) {
    return {q[0], -q[1], -q[2], -q[3]};
}

Q negate(const Q& q) {
    return {-q[0], -q[1], -q[2], -q[3]};
}

Vector imaginary(const Q& q) {
    return {q[1], q[2], q[3]};
}

Q unit(Q q) {
    const double norm = std::sqrt(q[0]*q[0] + square(imaginary(q)));
    require(std::isfinite(norm) && norm > 0.0, "nonfinite or zero quaternion");
    for (double& component : q) component /= norm;
    return q;
}

Q stereographic(const Vector& v) {
    const double length_squared = square(v);
    const double denominator = 1.0 + length_squared;
    return {(1.0-length_squared)/denominator, 2.0*v[0]/denominator,
            2.0*v[1]/denominator, 2.0*v[2]/denominator};
}

Q exponential(const Vector& v) {
    const double r = std::sqrt(square(v));
    const double s = r > 0.0 ? std::sin(r) / r : 1.0;
    return {std::cos(r), s*v[0], s*v[1], s*v[2]};
}

double angle(const Q& q) {
    return std::atan2(std::sqrt(square(imaginary(q))), q[0]);
}

Q plaquette(const Q& a, const Q& b, const Q& c, const Q& d) {
    return multiply(multiply(multiply(a, b), inverse(c)), inverse(d));
}

Gauges frames(int label) {
    Gauges result{};
    for (int root = 0; root < roots; ++root) {
        const Vector v{0.5*((2*root)%5-2), 0.5*((3*root+1)%7-3), 0.5*((5*root+2)%9-4)};
        result[root] = label == 0 ? identity : stereographic(v);
    }
    return result;
}

Coarse coarse_field(double delta, const Gauges& frames_at_root) {
    constexpr std::array<double, 4> twist{1.0/3, -2.0/3, 0.5, -0.25};
    Coarse result{};
    for (int root = 0; root < roots; ++root) {
        for (int axis = 0; axis < dimension; ++axis) {
            result[root][axis] = stereographic({0, 0, twist[axis]});
        }
    }
    result[0][0] = multiply(stereographic({delta, 0, 0}), result[0][0]);
    result[3][1] = multiply(stereographic({0, delta, 0}), result[3][1]);
    result[5][2] = multiply(stereographic({delta/2, -delta/2, delta/2}), result[5][2]);
    for (int root = 0; root < roots; ++root) {
        for (int axis = 0; axis < dimension; ++axis) {
            result[root][axis] = multiply(multiply(frames_at_root[root], result[root][axis]),
                                           inverse(frames_at_root[root ^ (1 << axis)]));
        }
    }
    return result;
}

double maximum_coarse_angle(const Coarse& coarse) {
    double result = 0.0;
    for (int root = 0; root < roots; ++root) {
        for (int mu = 0; mu < dimension; ++mu) {
            for (int nu = mu + 1; nu < dimension; ++nu) {
                const auto p = plaquette(coarse[root][mu], coarse[root ^ (1 << mu)][nu],
                                         coarse[root ^ (1 << nu)][mu], coarse[root][nu]);
                result = std::max(result, angle(p));
            }
        }
    }
    return result;
}

Field copied_reference(const Coarse& coarse) {
    Field result{};
    for (int site = 0; site < sites; ++site) {
        const int root = root_label(site);
        const int mask = parity_mask(site);
        for (int axis = 0; axis < dimension; ++axis) {
            result[edge(site, axis)] = ((mask >> axis) & 1) ? coarse[root][axis] : identity;
        }
    }
    return result;
}

struct Evaluation {
    long double energy = 0.0L;
    Gradients gradient{};
    double maximum_gradient = 0.0;
};

Evaluation evaluate(const Geometry& geometry, const Field& field, bool gradient) {
    Evaluation answer;
    for (const auto& face : geometry.cells) {
        const auto& k = face.links;
        const std::array<Q, 4> factors{field[k[0]], field[k[1]],
                                       inverse(field[k[2]]), inverse(field[k[3]])};
        std::array<Q, 5> prefix{};
        prefix[0] = identity;
        for (std::size_t j = 0; j < k.size(); ++j) {
            prefix[j+1] = multiply(prefix[j], factors[j]);
        }
        answer.energy += 1.0L - prefix[4][0];
        if (!gradient) continue;

        std::array<Q, 5> suffix{};
        suffix[4] = identity;
        for (int j = 3; j >= 0; --j) suffix[j] = multiply(factors[j], suffix[j+1]);
        for (std::size_t j = 0; j < k.size(); ++j) {
            if (geometry.fixed[k[j]]) continue;
            const Q other = multiply(suffix[j+1], prefix[j]);
            const auto derivative = j < 2 ? imaginary(multiply(factors[j], other))
                                          : scaled(imaginary(multiply(other, factors[j])), -1);
            for (std::size_t color = 0; color < derivative.size(); ++color) {
                answer.gradient[k[j]][color] += derivative[color];
            }
        }
    }
    if (gradient) {
        double largest = 0.0;
        for (const auto& g : answer.gradient) {
            require(std::isfinite(square(g)), "nonfinite left gradient");
            largest = std::max(largest, square(g));
        }
        answer.maximum_gradient = std::sqrt(largest);
    }
    return answer;
}

double greatest_fine_angle(const Geometry& geometry, const Field& field) {
    double result = 0.0;
    for (const auto& face : geometry.cells) {
        const auto& k = face.links;
        const auto p = plaquette(field[k[0]], field[k[1]], field[k[2]], field[k[3]]);
        result = std::max(result, angle(p));
    }
    return result;
}

struct Solution {
    Field field{};
    Evaluation final;
    int updates = 0;
};

Solution optimize(const Geometry& geometry, const Field& start, const Evaluation& initial) {
    Solution answer{start, initial, 0};
    while (answer.updates < max_updates && answer.final.maximum_gradient > gradient_tolerance) {
        for (int link = 0; link < links; ++link) {
            if (geometry.fixed[link]) continue;
            const auto q = exponential(scaled(answer.final.gradient[link], -solver_step));
            answer.field[link] = unit(multiply(q, answer.field[link]));
        }
        ++answer.updates;
        answer.final = evaluate(geometry, answer.field, true);
    }
    return answer;
}

double maximum_displacement(const Field& a, const Field& b) {
    double result = 0.0;
    for (int link = 0; link < links; ++link) {
        result = std::max(result, angle(multiply(a[link], inverse(b[link]))));
    }
    return result;
}

Vector ray(int link) {
    return {((3*link+1)%9-4)/8.0, ((5*link+2)%11-5)/8.0, ((7*link+3)%13-6)/8.0};
}

Q shift_at(int control, int link) {
    const Vector v = ray(link);
    constexpr std::array<double, 4> scales{0x1p-8, 0x1p-6, 0x1p-4, 1.5};
    if (control < 4) return stereographic(scaled(v, scales[control]));
    if (control == 4) return negate(stereographic(v));
    if (control == 5) return link == edge(1 + 4, 0) ? negative_identity : identity;
    return link % 7 == 0 ? negate(stereographic(v)) : stereographic(scaled(v, 0.5));
}

Field displaced(const Geometry& geometry, const Field& stationary, int control,
                const Gauges& frames_at_root) {
    Field result = stationary;
    for (int link = 0; link < links; ++link) {
        if (geometry.fixed[link]) continue;
        const Q g = frames_at_root[root_label(link / dimension)];
        const Q shift = multiply(multiply(g, shift_at(control, link)), inverse(g));
        result[link] = unit(multiply(shift, stationary[link]));
    }
    return result;
}

long double squared_distance(const Geometry& geometry, const Field& a, const Field& b) {
    long double value = 0.0L;
    for (int link = 0; link < links; ++link) {
        if (geometry.fixed[link]) continue;
        const double r = angle(multiply(a[link], inverse(b[link])));
        value += static_cast<long double>(r) * r;
    }
    return value;
}

void check_field(const Geometry& geometry, const Field& reference, const Field& test) {
    for (int link = 0; link < links; ++link) {
        const auto& q = test[link];
        const double norm = square(imaginary(q)) + q[0]*q[0];
        require(std::isfinite(norm) && std::abs(norm - 1.0) <= 1e-10, "nonunit field");
        if (geometry.fixed[link]) {
            require(std::memcmp(q.data(), reference[link].data(), sizeof(Q)) == 0,
                    "fixed link changed");
        }
    }
}

template <std::size_t N>
void write_array(const std::array<double, N>& values) {
    std::array<unsigned char, N * 8> buffer{};
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
    for (std::size_t i = 0; i < N; ++i) {
        std::uint64_t bits = 0;
        std::memcpy(&bits, &values[i], sizeof(bits));
        for (std::size_t j = 0; j < sizeof(bits); ++j) {
            buffer[8*i+j] = static_cast<unsigned char>(bits >> (8*j));
        }
    }
    std::cout.write(reinterpret_cast<const char*>(buffer.data()), buffer.size());
}

void run_case(int index) {
    const int denominator = denominators[index];
    const double delta = denominator == 0 ? 0.0 : 1.0 / denominator;
    const Geometry geometry;
    std::cout << "R522 " << index << ' ' << denominator << " 2 " << links << ' ' << controls << '\n';

    for (int label = 0; label < 2; ++label) {
        const Gauges gauge = frames(label);
        const Coarse coarse = coarse_field(delta, gauge);
        const Field ref = copied_reference(coarse);
        check_field(geometry, ref, ref);
        const Evaluation initial = evaluate(geometry, ref, true);
        const Solution candidate = optimize(geometry, ref, initial);
        check_field(geometry, ref, candidate.field);

        const double reference_energy = static_cast<double>(initial.energy);
        const double stationary_energy = static_cast<double>(candidate.final.energy);
        write_array(std::array<double, 8>{
            static_cast<double>(candidate.updates), reference_energy, stationary_energy,
            initial.maximum_gradient, candidate.final.maximum_gradient,
            maximum_displacement(candidate.field, ref), maximum_coarse_angle(coarse),
            greatest_fine_angle(geometry, candidate.field)});

        for (const auto& q : ref) write_array(q);
        for (const auto& q : candidate.field) write_array(q);
        std::array<std::array<double, 3>, controls> measurements{};
        for (int k = 0; k < controls; ++k) {
            const Field test = displaced(geometry, candidate.field, k, gauge);
            check_field(geometry, ref, test);
            for (const auto& q : test) write_array(q);
            const auto energy = evaluate(geometry, test, false).energy;
            const long double norm = squared_distance(geometry, test, candidate.field);
            require(norm > 0.0, "zero displacement control");
            measurements[k] = {static_cast<double>(energy), static_cast<double>(norm),
                               static_cast<double>((energy-candidate.final.energy)/norm)};
        }
        for (const auto& g : initial.gradient) write_array(g);
        for (const auto& g : candidate.final.gradient) write_array(g);
        for (const auto& row : measurements) write_array(row);
    }
    std::cout.flush();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: r522 CASE\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        int index = -1;
        const std::string_view token(argv[1]);
        const auto parsed = std::from_chars(token.data(), token.data() + token.size(), index);
        require(parsed.ec == std::errc{} && parsed.ptr == token.data() + token.size() &&
                index >= 0 && index < static_cast<int>(denominators.size()), "invalid case");
        run_case(index);
    } catch (const std::exception& error) {
        std::cerr << "R522 solver: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

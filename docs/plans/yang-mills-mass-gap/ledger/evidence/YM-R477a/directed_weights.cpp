#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Count = std::uint64_t;
using Wide = unsigned __int128;
constexpr Count scale = Count{1} << 32;
constexpr int largest_shell = 262144;
constexpr std::array<int, 4> radii{8, 16, 32, 64};

struct Bounds {
    Count lower;
    Count upper;
};

struct Bin {
    Wide lower;
    Wide upper;
    Count pairs;
};

Count floor_root(Wide value) {
    Count root = static_cast<Count>(std::sqrt(static_cast<long double>(value)));
    while (Wide{root} * root > value) {
        --root;
    }
    while (Wide{root + 1} * (root + 1) <= value) {
        ++root;
    }
    return root;
}

Count ceil_ratio(Wide numerator, Count denominator) {
    return static_cast<Count>((numerator + denominator - 1) / denominator);
}

Bounds taylor(int degree, Count argument) {
    Bounds value{scale, scale};
    for (int k = degree; k > 0; --k) {
        const Count denominator = 8 * scale * k;
        value = {scale - ceil_ratio(Wide{argument} * value.upper, denominator),
                 scale - static_cast<Count>(Wide{argument} * value.lower / denominator)};
    }
    return value;
}

Bounds radial_weight(int shell, int radius) {
    const Count x0 = floor_root(Wide{static_cast<Count>(shell)} * scale * scale) / radius;
    const Count x1 = std::min(8 * scale, x0 + 1);
    Bounds decay{taylor(19, x1).lower, taylor(20, x0).upper};
    for (int j = 0; j < 3; ++j) {
        decay = {static_cast<Count>(Wide{decay.lower} * decay.lower / scale),
                 ceil_ratio(Wide{decay.upper} * decay.upper, scale)};
    }
    return {static_cast<Count>(Wide{x0} * decay.lower / scale),
            ceil_ratio(Wide{x1} * decay.upper, scale)};
}

int below(int shell, int threshold) {
    const Count square = Count{static_cast<unsigned int>(threshold)} * threshold;
    if (shell >= static_cast<int>(square)) {
        return 0;
    }
    const Count root = floor_root(4 * Wide{square} * shell);
    return std::max(0, static_cast<int>(square + shell - root) - 1);
}

std::string decimal(Wide value) {
    if (value == 0) {
        return "0";
    }
    std::string result;
    while (value != 0) {
        result.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    }
    std::reverse(result.begin(), result.end());
    return result;
}

struct Prefix {
    std::vector<Count> count;
    std::vector<Count> lower;
    std::vector<Count> upper;
};

Prefix make_prefix(const std::vector<Count>& shells, int radius) {
    const int cap = (8 * radius) * (8 * radius);
    Prefix prefix{std::vector<Count>(cap + 1), std::vector<Count>(cap + 1),
                  std::vector<Count>(cap + 1)};
    for (int n = 1; n <= cap; ++n) {
        const Bounds weight = radial_weight(n, radius);
        prefix.count[n] = prefix.count[n - 1] + shells[n];
        prefix.lower[n] = prefix.lower[n - 1] + shells[n] * weight.lower;
        prefix.upper[n] = prefix.upper[n - 1] + shells[n] * weight.upper;
    }
    return prefix;
}

Bin integrate(const Prefix& prefix, int threshold) {
    Bin sum{};
    const int limit = (threshold + 1) * (threshold + 1);
    for (int n = 1; n < limit; ++n) {
        const int first = below(n, threshold);
        const int last = below(n, threshold + 1);
        const Count count = prefix.count[n] - prefix.count[n - 1];
        const Count lower = prefix.lower[n] - prefix.lower[n - 1];
        const Count upper = prefix.upper[n] - prefix.upper[n - 1];
        sum.pairs += count * (prefix.count[last] - prefix.count[first]);
        sum.lower += Wide{lower} * (prefix.lower[last] - prefix.lower[first]);
        sum.upper += Wide{upper} * (prefix.upper[last] - prefix.upper[first]);
    }
    return sum;
}

void reduce() {
    std::vector<Count> shells(largest_shell + 1);
    for (int n = 0; n <= largest_shell; ++n) {
        std::string kind;
        int shell;
        if (!(std::cin >> kind >> shell >> shells[n]) || kind != "SHELL" || shell != n) {
            throw std::runtime_error("invalid shell key");
        }
    }
    for (const int radius : radii) {
        const Prefix prefix = make_prefix(shells, radius);
        Wide total_lower = 0;
        Wide total_upper = 0;
        Wide neighboring_upper = 0;
        Wide previous = 0;
        for (int k = 4 * radius; k < 8 * radius; ++k) {
            std::string kind;
            int observed_radius;
            int observed_k;
            Count observed_pairs;
            if (!(std::cin >> kind >> observed_radius >> observed_k >> observed_pairs)
                || kind != "PAIR" || observed_radius != radius || observed_k != k) {
                throw std::runtime_error("invalid pair key");
            }
            const Bin bin = integrate(prefix, k);
            if (bin.pairs != observed_pairs || bin.lower > bin.upper) {
                throw std::runtime_error("inconsistent count or interval at one energy bin");
            }
            total_lower += bin.lower;
            total_upper += bin.upper;
            neighboring_upper = std::max(neighboring_upper, previous + bin.upper);
            previous = bin.upper;
            std::cout << "WEIGHT " << radius << ' ' << k << ' '
                      << decimal(bin.lower) << ' ' << decimal(bin.upper) << '\n';
        }
        std::cout << "SUMMARY " << radius << ' ' << decimal(total_lower) << ' '
                  << decimal(total_upper) << ' ' << decimal(neighboring_upper) << '\n';
    }
    std::string extra;
    if (std::cin >> extra) {
        throw std::runtime_error("extra input row");
    }
}
}  // namespace

int main() {
    try {
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        reduce();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

namespace {

constexpr std::uint32_t kMaxN = 262144; // (8 * 64)^2

[[noreturn]] void fail(const char* message) {
    std::cerr << "YM-R477a reader invariant failed: " << message << '\n';
    std::exit(1);
}

void require(bool condition, const char* message) {
    if (!condition) fail(message);
}

// Exact test of sqrt(n) + sqrt(m) < t for positive n,m and integer t.
// After reducing to a = t^2+n-m > 0, it is 4*t^2*n < a^2.
// Here t<=512 and n,m<=262144, so all intermediate values fit uint64_t.
bool strict_sum_less(std::uint64_t n, std::uint64_t m, std::uint64_t t) {
    const std::uint64_t tt = t * t;
    if (n >= tt) return false;

    const std::int64_t a = static_cast<std::int64_t>(tt)
                         + static_cast<std::int64_t>(n)
                         - static_cast<std::int64_t>(m);
    if (a <= 0) return false;

    const std::uint64_t lhs = 4ULL * tt * n;
    const std::uint64_t ua = static_cast<std::uint64_t>(a);
    return lhs < ua * ua;
}

// Sum r3(n)r3(m) over positive n,m with sqrt(n)+sqrt(m) < t.
// For each increasing n, the largest admissible m is nonincreasing.
std::uint64_t strict_cumulative(
    std::uint32_t t,
    const std::vector<std::uint64_t>& shell,
    const std::vector<std::uint64_t>& positive_prefix) {

    if (t <= 2) return 0;

    // A positive m exists exactly when n < (t-1)^2.
    const std::uint64_t limit =
        static_cast<std::uint64_t>(t - 1) * (t - 1);
    const std::uint64_t n_max =
        std::min<std::uint64_t>(kMaxN, limit - 1);

    std::uint64_t m = n_max;
    std::uint64_t total = 0;

    for (std::uint64_t n = 1; n <= n_max; ++n) {
        while (m != 0 && !strict_sum_less(n, m, t)) --m;
        require(m != 0, "two-pointer scan lost the positive-m branch");

        if (n == 1 || n == n_max) {
            require(strict_sum_less(n, m, t),
                    "two-pointer endpoint is not admissible");
            if (m < n_max) {
                require(!strict_sum_less(n, m + 1, t),
                        "two-pointer endpoint is not maximal");
            }
        }

        total += shell[n] * positive_prefix[m];
    }
    return total;
}

struct PairRow {
    std::uint32_t r;
    std::uint32_t k;
    std::uint64_t count;
};

} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    require(strict_sum_less(1, 1, 3), "squared predicate positive test");
    require(!strict_sum_less(1, 1, 2), "squared predicate equality test");
    require(strict_sum_less(1, 8, 4), "squared predicate strict-cut test");
    require(!strict_sum_less(1, 9, 4), "squared predicate upper-cut test");
    require(strict_sum_less(2, 2, 3), "squared predicate irrational test");
    require(!strict_sum_less(2, 3, 3), "squared predicate rejection test");

    // Jacobi's two-square formula, including its separate r2(0)=1 value.
    std::vector<std::int32_t> r2(kMaxN + 1, 0);
    for (std::int32_t d = 1; d <= static_cast<std::int32_t>(kMaxN); ++d) {
        if ((d & 1) == 0) continue;
        const std::int32_t delta = ((d & 3) == 1) ? 4 : -4;
        for (std::int32_t n = d;
             n <= static_cast<std::int32_t>(kMaxN); n += d) {
            r2[n] += delta;
        }
    }
    r2[0] = 1;

    for (std::uint32_t n = 1; n <= kMaxN; ++n) {
        require(r2[n] >= 0 && (r2[n] % 4) == 0,
                "Jacobi two-square sieve produced an invalid value");
    }

    // Add the signed third coordinate: z=0 once and each z!=0 twice.
    std::vector<std::uint64_t> shell(kMaxN + 1);
    for (std::uint32_t n = 0; n <= kMaxN; ++n)
        shell[n] = static_cast<std::uint64_t>(r2[n]);

    for (std::uint32_t z = 1; z * z <= kMaxN; ++z) {
        const std::uint32_t zz = z * z;
        for (std::uint32_t n = zz; n <= kMaxN; ++n)
            shell[n] += 2ULL * static_cast<std::uint64_t>(r2[n - zz]);
    }

    constexpr std::array<std::uint64_t, 8> expected_shell
        {1, 6, 12, 8, 6, 24, 24, 0};
    for (std::uint32_t n = 0; n < expected_shell.size(); ++n)
        require(shell[n] == expected_shell[n],
                "initial r3 shell counts do not match the fixture");

    // Positive-only prefix sums ensure that no zero photon mode is counted.
    std::vector<std::uint64_t> positive_prefix(kMaxN + 1, 0);
    for (std::uint32_t n = 1; n <= kMaxN; ++n)
        positive_prefix[n] = positive_prefix[n - 1] + shell[n];

    const std::uint64_t states = positive_prefix[kMaxN];
    require(states != 0 &&
            states <= std::numeric_limits<std::uint64_t>::max() / states,
            "ordered-pair counts may overflow uint64_t");
    const std::uint64_t all_ordered_pairs = states * states;

    std::vector<PairRow> pair_rows;
    pair_rows.reserve(480);
    constexpr std::array<std::uint32_t, 4> radii{8, 16, 32, 64};

    for (const std::uint32_t r : radii) {
        const std::uint32_t first = 4 * r;
        const std::uint32_t last = 8 * r;
        std::vector<std::uint64_t> cumulative;
        cumulative.reserve(last - first + 1);

        // Physical bin [k/r,(k+1)/r) corresponds to the exact integer
        // cut k <= sqrt(n)+sqrt(m) < k+1.
        for (std::uint32_t t = first; t <= last; ++t) {
            const std::uint64_t value =
                strict_cumulative(t, shell, positive_prefix);
            require(value <= all_ordered_pairs,
                    "cumulative pair count exceeds the full state square");
            if (!cumulative.empty())
                require(value >= cumulative.back(),
                        "strict cumulative counts are not monotone");
            cumulative.push_back(value);
        }

        std::uint64_t bin_sum = 0;
        for (std::size_t i = 0; i + 1 < cumulative.size(); ++i) {
            const std::uint64_t count = cumulative[i + 1] - cumulative[i];
            bin_sum += count;
            pair_rows.push_back(PairRow{
                r, first + static_cast<std::uint32_t>(i), count
            });
        }
        require(bin_sum == cumulative.back() - cumulative.front(),
                "half-open bins do not reconstruct their band total");
    }

    require(pair_rows.size() == 480, "wrong number of PAIR rows");

    for (std::uint32_t n = 0; n <= kMaxN; ++n)
        std::cout << "SHELL " << n << ' ' << shell[n] << '\n';

    for (const PairRow& row : pair_rows)
        std::cout << "PAIR " << row.r << ' ' << row.k << ' '
                  << row.count << '\n';

    return 0;
}

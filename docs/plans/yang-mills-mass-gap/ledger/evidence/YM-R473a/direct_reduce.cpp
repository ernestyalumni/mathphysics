#include "direct_geometry.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using r473a::Coordinate;
using r473a::Shape;
using Integer = boost::multiprecision::cpp_int;
using Allocation = std::vector<unsigned>;
using EnergyHistogram = std::vector<std::uint64_t>;
using EnergyCache = std::map<Allocation, EnergyHistogram>;

constexpr std::array<char, 3> axes{{'x', 'y', 'z'}};
constexpr unsigned maximum_label = 3;
constexpr std::size_t sites_per_lookup = 6;
constexpr unsigned lookup_bits = 2 * sites_per_lookup;
constexpr std::size_t lookup_size = std::size_t{1} << lookup_bits;

struct Bin {
    std::uint32_t signature;
    std::uint32_t count;
};

struct RationalInput {
    const char* name;
    unsigned numerator;
    unsigned denominator;
};

constexpr std::array<RationalInput, 2> inputs{{
    {"1/2", 1, 2},
    {"2/3", 2, 3},
}};

enum class Pattern { off, flat, xstripe, zstripe, checker, spike, sparse, mixed };

struct NamedPattern {
    Pattern value;
    const char* name;
};

constexpr std::array<NamedPattern, 8> patterns{{
    {Pattern::off, "off"},
    {Pattern::flat, "flat"},
    {Pattern::xstripe, "xstripe"},
    {Pattern::zstripe, "zstripe"},
    {Pattern::checker, "checker"},
    {Pattern::spike, "spike"},
    {Pattern::sparse, "sparse"},
    {Pattern::mixed, "mixed"},
}};

std::string shape_field(const Shape& shape)
{
    std::ostringstream field;
    field << shape.sides[0] << ' ' << shape.sides[1] << ' ' << shape.sides[2];
    return field.str();
}

void require(bool condition, const char* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

std::string read_line(std::istream& input)
{
    std::string line;
    require(static_cast<bool>(std::getline(input, line)), "missing histogram record");
    return line;
}

std::vector<Bin> read_histogram(std::istream& input, const Shape& shape)
{
    const auto bins = shape.bins();
    const std::string expected = "HIST " + shape_field(shape) + ' ' + std::to_string(shape.rank) +
                                 ' ' + std::to_string(bins);
    require(read_line(input) == expected, "histogram shape, rank or extent differs from design");
    std::vector<std::uint32_t> dense(bins);
    input.read(reinterpret_cast<char*>(dense.data()),
               static_cast<std::streamsize>(dense.size() * sizeof(dense[0])));
    require(static_cast<bool>(input), "truncated cube histogram");

    std::uint64_t total = 0;
    std::vector<Bin> result;
    for (std::size_t key = 0; key < bins; ++key) {
        const auto count = dense[key];
        require(count == dense[(bins - 1) ^ key], "cube histogram fails complement reversal");
        total += count;
        if (count != 0) {
            result.push_back({static_cast<std::uint32_t>(key), count});
        }
    }
    require(total == (std::uint64_t{1} << shape.rank), "histogram curvature count differs from rank");
    require(dense.front() == 1 && dense.back() == 1, "histogram lacks a unique extreme curvature");
    return result;
}

unsigned label(Pattern pattern, const Coordinate& coordinates)
{
    const auto [x, y, z] = coordinates;
    switch (pattern) {
    case Pattern::off:
        return 0;
    case Pattern::flat:
        return 2;
    case Pattern::xstripe:
        return static_cast<unsigned>(1 + x);
    case Pattern::zstripe:
        return static_cast<unsigned>(3 * z);
    case Pattern::checker:
        return static_cast<unsigned>(1 + (x + y + z) % 2);
    case Pattern::spike:
        return coordinates == Coordinate{0, 0, 0} ? 3 : 1;
    case Pattern::sparse:
        if (coordinates == Coordinate{0, 0, 0}) {
            return 3;
        }
        return coordinates == Coordinate{1, 1, 1} ? 2 : 0;
    case Pattern::mixed:
        return static_cast<unsigned>((17 * x + 5 * y + 11 * z + 3 * x * y) % 4);
    }
    throw std::logic_error("unregistered allocation pattern");
}

Allocation allocation(const Shape& shape, Pattern pattern)
{
    Allocation result(shape.volume());
    for (std::size_t site = 0; site < result.size(); ++site) {
        result[site] = label(pattern, shape.coordinate(site));
    }
    return result;
}

Allocation repeated_slice(const Shape& shape, const Allocation& source, std::size_t axis,
                          std::size_t slice)
{
    Allocation result(source.size());
    for (std::size_t site = 0; site < result.size(); ++site) {
        auto x = shape.coordinate(site);
        x[axis] = slice;
        result[site] = source[shape.site(x)];
    }
    return result;
}

std::array<unsigned, lookup_size> lookup(const Allocation& weights, std::size_t start)
{
    std::array<unsigned, lookup_size> table{};
    for (std::size_t key = 0; key < table.size(); ++key) {
        for (std::size_t c = 0; c < sites_per_lookup && start + c < weights.size(); ++c) {
            const auto half_bad = static_cast<unsigned>((key >> (2 * c)) & 3u);
            table[key] += weights[start + c] * half_bad;
        }
    }
    return table;
}

EnergyHistogram energy_histogram(const std::vector<Bin>& bins, const Allocation& weights)
{
    const unsigned sum = std::accumulate(weights.begin(), weights.end(), 0u);
    EnergyHistogram result(3 * sum + 1, 0);
    const auto low = lookup(weights, 0);
    const auto high = lookup(weights, sites_per_lookup);
    for (const Bin& bin : bins) {
        const auto energy_half = low[bin.signature & (lookup_size - 1)] +
                                 high[bin.signature >> lookup_bits];
        result[energy_half] += bin.count;
    }
    require(std::equal(result.begin(), result.end(), result.rbegin()),
            "exact energy histogram fails reversal");
    return result;
}

Integer power(Integer value, std::size_t exponent)
{
    Integer answer = 1;
    while (exponent != 0) {
        if ((exponent & 1) != 0) {
            answer *= value;
        }
        exponent >>= 1;
        if (exponent != 0) {
            value *= value;
        }
    }
    return answer;
}

Integer gcd(Integer a, Integer b)
{
    while (b != 0) {
        Integer remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}

struct Fraction {
    Integer numerator;
    Integer denominator;
};

Fraction partition(const EnergyHistogram& histogram, std::size_t rank, RationalInput q)
{
    const auto degree = 2 * (histogram.size() - 1);
    Integer numerator = 0;
    for (std::size_t half_energy = 0; half_energy < histogram.size(); ++half_energy) {
        const auto count = histogram[half_energy];
        if (count != 0) {
            const auto energy = 2 * half_energy;
            numerator += count * power(Integer(q.numerator), energy) *
                         power(Integer(q.denominator), degree - energy);
        }
    }
    const Integer denominator = (Integer(1) << rank) * power(Integer(q.denominator), degree);
    const Integer divisor = gcd(numerator, denominator);
    return {numerator / divisor, denominator / divisor};
}

class Partitions {
public:
    Partitions(const Shape& shape, RationalInput q, const std::vector<Bin>& bins,
               EnergyCache& energies)
        : rank_(shape.rank), q_(q), bins_(bins), energies_(energies)
    {
    }

    const Fraction& get(const Allocation& weights)
    {
        const auto cached = partitions_.find(weights);
        if (cached != partitions_.end()) {
            return cached->second;
        }
        auto energy = energies_.find(weights);
        if (energy == energies_.end()) {
            energy = energies_.emplace(weights, energy_histogram(bins_, weights)).first;
        }
        return partitions_.emplace(weights, partition(energy->second, rank_, q_)).first->second;
    }

private:
    std::size_t rank_;
    RationalInput q_;
    const std::vector<Bin>& bins_;
    EnergyCache& energies_;
    std::map<Allocation, Fraction> partitions_;
};

enum class Relation { lt, eq, gt };

Relation compare(const Fraction& base, const std::vector<const Fraction*>& factors)
{
    Integer left = power(base.numerator, factors.size());
    Integer right = power(base.denominator, factors.size());
    for (const Fraction* factor : factors) {
        left *= factor->denominator;
        right *= factor->numerator;
    }
    if (left < right) {
        return Relation::lt;
    }
    if (left > right) {
        return Relation::gt;
    }
    return Relation::eq;
}

const char* relation_name(Relation relation)
{
    switch (relation) {
    case Relation::lt:
        return "LT";
    case Relation::eq:
        return "EQ";
    case Relation::gt:
        return "GT";
    }
    throw std::logic_error("invalid comparison relation");
}

bool reduce_shape(std::ostream& output, const Shape& shape, const std::vector<Bin>& bins)
{
    const auto shape_text = shape_field(shape);
    bool gate = true;
    EnergyCache energies;
    for (const RationalInput q : inputs) {
        Partitions fractions(shape, q, bins, energies);
        for (const auto [pattern, name] : patterns) {
            const auto weights = allocation(shape, pattern);
            const std::string key = shape_text + ' ' + q.name + ' ' + name;
            const auto emit_z = [&](std::string_view variant, const Fraction& fraction) {
                output << "Z " << key << ' ' << variant << ' ' << fraction.numerator << ' '
                       << fraction.denominator << '\n';
            };
            const Fraction& base = fractions.get(weights);
            emit_z("base", base);

            std::array<std::vector<const Fraction*>, axes.size()> sliced;
            std::array<bool, axes.size()> repeated{};
            for (std::size_t a = 0; a < axes.size(); ++a) {
                for (std::size_t j = 0; j < shape.sides[a]; ++j) {
                    const auto copy = repeated_slice(shape, weights, a, j);
                    const Fraction& fraction = fractions.get(copy);
                    emit_z(axes[a] + std::to_string(j), fraction);
                    sliced[a].push_back(&fraction);
                    if (j == 0) {
                        repeated[a] = copy == weights;
                    }
                }
            }

            std::array<const Fraction*, maximum_label + 1> uniform{};
            for (unsigned a = 0; a <= maximum_label; ++a) {
                uniform[a] = &fractions.get(Allocation(shape.volume(), a));
                emit_z("u" + std::to_string(a), *uniform[a]);
            }

            for (std::size_t a = 0; a < axes.size(); ++a) {
                const Relation slab = compare(base, sliced[a]);
                output << "SLAB " << key << ' ' << axes[a] << ' ' << relation_name(slab) << '\n';
                if (slab == Relation::gt || (repeated[a] && slab != Relation::eq)) {
                    gate = false;
                    std::cerr << "slab gate failed for " << key << ' ' << axes[a] << ' '
                              << relation_name(slab) << '\n';
                }
            }
            std::vector<const Fraction*> selected;
            selected.reserve(weights.size());
            for (unsigned a : weights) {
                require(a <= maximum_label, "cube allocation is outside the registered labels");
                selected.push_back(uniform[a]);
            }
            const Relation cube = compare(base, selected);
            output << "CUBE " << key << ' ' << relation_name(cube) << '\n';
            const bool constant = std::all_of(repeated.begin(), repeated.end(),
                                              [](bool value) { return value; });
            if (cube == Relation::gt || (constant && cube != Relation::eq)) {
                gate = false;
                std::cerr << "cube gate failed for " << key << ' ' << relation_name(cube) << '\n';
            }
            if (shape.sides[0] == 3 && pattern == Pattern::spike && cube != Relation::lt) {
                std::cerr << "strict odd-shape spike prediction missed for " << key << '\n';
            }
        }
    }
    return gate;
}

bool reduce(std::istream& input, std::ostream& output)
{
    require(r473a::little_endian(), "the histogram transport requires a little-endian host");
    require(read_line(input) == r473a::histogram_magic, "invalid histogram stream header");
    std::ostringstream canonical;
    bool gate = true;
    for (const Shape& shape : r473a::shapes) {
        const auto bins = read_histogram(input, shape);
        if (!reduce_shape(canonical, shape, bins)) {
            gate = false;
        }
    }
    require(read_line(input) == "DONE", "invalid histogram completion marker");
    require(input.peek() == std::char_traits<char>::eof() && !input.bad(),
            "trailing data or read failure after histogram completion");
    output << canonical.str();
    output.flush();
    require(static_cast<bool>(output), "canonical stream write failed");
    return gate;
}

}  // namespace

int main(int argc, char**)
{
    if (argc != 1) {
        std::cerr << "usage: r473a-direct < HISTOGRAM\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    try {
        return reduce(std::cin, std::cout) ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "r473a-direct: " << error.what() << '\n';
        return 1;
    }
}

#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#if !defined(__SIZEOF_INT128__)
#error "This oracle requires the 128-bit integer type provided by GCC and Clang."
#endif

namespace {

using Wide = __int128_t;

constexpr int link_count = 6;
constexpr int max_nodes = 64;
constexpr int max_core_nodes = 40;
constexpr int max_degree = 6;
constexpr int identity = 0;
constexpr int epsilon = 1;
constexpr int transpose_epsilon = 3;

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::logic_error(message);
    }
}

Wide absolute(Wide value) {
    return value < 0 ? -value : value;
}

Wide gcd(Wide a, Wide b) {
    a = absolute(a);
    while (b != 0) {
        const Wide remainder = a % b;
        a = b;
        b = remainder;
    }
    return a;
}

std::string decimal(Wide value) {
    const bool negative = value < 0;
    value = absolute(value);
    std::string digits;
    do {
        digits.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    } while (value != 0);
    if (negative) {
        digits.push_back('-');
    }
    std::reverse(digits.begin(), digits.end());
    return digits;
}

struct Rational {
    Wide numerator = 0;
    Wide denominator = 1;

    void reduce() {
        const Wide common = gcd(numerator, denominator);
        numerator /= common;
        denominator /= common;
    }

    void add(Wide term, Wide divisor) {
        if (term == 0) {
            return;
        }
        const Wide shared = gcd(denominator, divisor);
        numerator = numerator * (divisor / shared) + term * (denominator / shared);
        denominator *= divisor / shared;
        reduce();
    }

    void divide(int divisor) {
        denominator *= divisor;
        reduce();
    }

    std::string str() const {
        if (denominator == 1) {
            return decimal(numerator);
        }
        return decimal(numerator) + "/" + decimal(denominator);
    }
};

using Pair = std::pair<int, int>;
using Pairing = std::vector<Pair>;
using Pairings = std::vector<Pairing>;
using PairingTable = std::array<Pairings, max_degree + 1>;
using IntegerMatrix = std::vector<std::vector<std::int64_t>>;

Pairings noncrossing(int begin, int end) {
    if (begin == end) {
        return {Pairing{}};
    }
    Pairings result;
    for (int mate = begin + 1; mate < end; mate += 2) {
        const auto inner = noncrossing(begin + 1, mate);
        const auto outer = noncrossing(mate + 1, end);
        for (const auto& inside : inner) {
            for (const auto& outside : outer) {
                Pairing pairing{{begin, mate}};
                pairing.insert(pairing.end(), inside.begin(), inside.end());
                pairing.insert(pairing.end(), outside.begin(), outside.end());
                result.push_back(std::move(pairing));
            }
        }
    }
    std::sort(result.begin(), result.end());
    return result;
}

PairingTable build_pairings() {
    PairingTable table;
    const std::array<int, 4> expected{1, 1, 2, 5};
    for (int degree = 0; degree <= max_degree; degree += 2) {
        table[degree] = noncrossing(0, degree);
        require(table[degree].size() == static_cast<std::size_t>(expected[degree / 2]),
                "wrong noncrossing pairing count");
    }
    return table;
}

int epsilon_tensor(const Pairing& pairing, unsigned assignment) {
    int value = 1;
    for (const auto& pair : pairing) {
        const int left = (assignment >> pair.first) & 1U;
        const int right = (assignment >> pair.second) & 1U;
        if (left == right) {
            return 0;
        }
        value *= right - left;
    }
    return value;
}

IntegerMatrix minor_matrix(const IntegerMatrix& matrix, std::size_t row,
                           std::size_t column) {
    IntegerMatrix minor;
    minor.reserve(matrix.size() - 1);
    for (std::size_t i = 0; i < matrix.size(); ++i) {
        if (i == row) {
            continue;
        }
        std::vector<std::int64_t> entries;
        entries.reserve(matrix.size() - 1);
        for (std::size_t j = 0; j < matrix.size(); ++j) {
            if (j != column) {
                entries.push_back(matrix[i][j]);
            }
        }
        minor.push_back(std::move(entries));
    }
    return minor;
}

std::int64_t determinant(const IntegerMatrix& matrix) {
    if (matrix.empty()) {
        return 1;
    }
    std::int64_t value = 0;
    for (std::size_t j = 0; j < matrix.size(); ++j) {
        const int sign = (j & 1U) ? -1 : 1;
        value += sign * matrix[0][j] * determinant(minor_matrix(matrix, 0, j));
    }
    return value;
}

struct HaarInverse {
    std::int64_t denominator = 1;
    IntegerMatrix numerator;
};

using HaarTable = std::array<HaarInverse, max_degree + 1>;

HaarTable build_haar(const PairingTable& pairings) {
    HaarTable table;
    const std::array<std::int64_t, 4> determinant_bound{1, 2, 32, 1L << 21};
    const std::array<std::int64_t, 4> cofactor_bound{1, 1, 4, 1L << 16};
    for (int degree = 2; degree <= max_degree; degree += 2) {
        const auto& basis = pairings[degree];
        const std::size_t dimension = basis.size();
        IntegerMatrix gram(dimension, std::vector<std::int64_t>(dimension, 0));
        for (unsigned word = 0; word < (1U << degree); ++word) {
            for (std::size_t i = 0; i < dimension; ++i) {
                const int left = epsilon_tensor(basis[i], word);
                for (std::size_t j = 0; j < dimension; ++j) {
                    gram[i][j] += left * epsilon_tensor(basis[j], word);
                }
            }
        }
        HaarInverse& inverse = table[degree];
        inverse.denominator = determinant(gram);
        require(inverse.denominator > 0 && inverse.denominator <= determinant_bound[degree / 2],
                "Haar Gram determinant failed its exact bound");
        inverse.numerator = IntegerMatrix(dimension, std::vector<std::int64_t>(dimension));
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                const int sign = ((i + j) & 1U) ? -1 : 1;
                const std::int64_t cofactor = sign * determinant(minor_matrix(gram, j, i));
                require(absolute(cofactor) <= cofactor_bound[degree / 2],
                        "Haar Gram cofactor failed its exact bound");
                inverse.numerator[i][j] = cofactor;
            }
        }
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                std::int64_t product = 0;
                for (std::size_t k = 0; k < dimension; ++k) {
                    product += gram[i][k] * inverse.numerator[k][j];
                }
                require(product == (i == j ? inverse.denominator : 0),
                        "Haar Gram inverse failed exact multiplication");
            }
        }
    }
    return table;
}

enum Link { x0, y0, z0, x1, y1, z1 };
constexpr std::array<Pair, link_count> incidence{{
    {0, 0}, {0, 0}, {0, 1}, {1, 1}, {1, 1}, {1, 0}
}};

struct Step {
    int link;
    bool inverse;
};

using Word = std::array<Step, 4>;

struct Face {
    Word word;
    unsigned odd_links;
};

constexpr std::array<Word, 6> face_words{{
    Word{{{x0, false}, {y0, false}, {x0, true}, {y0, true}}},
    Word{{{x0, false}, {z0, false}, {x1, true}, {z0, true}}},
    Word{{{y0, false}, {z0, false}, {y1, true}, {z0, true}}},
    Word{{{x1, false}, {y1, false}, {x1, true}, {y1, true}}},
    Word{{{x1, false}, {z1, false}, {x0, true}, {z1, true}}},
    Word{{{y1, false}, {z1, false}, {y0, true}, {z1, true}}},
}};

enum class Mutation { none, omit_z_link, both_z_seam };

struct BasisVector {
    unsigned support;
    std::array<std::size_t, 2> pairing;
};

using Basis = std::array<std::vector<BasisVector>, 8>;

unsigned selected(unsigned support, int link) {
    return (support >> link) & 1U;
}

Basis build_basis(const PairingTable& pairings, Mutation mutation) {
    Basis basis;
    for (unsigned support = 0; support < (1U << link_count); ++support) {
        if (mutation == Mutation::omit_z_link && selected(support, z1)) {
            continue;
        }
        std::array<unsigned, 2> count{};
        for (int link = 0; link < link_count; ++link) {
            if (selected(support, link)) {
                ++count[incidence[link].first];
                ++count[incidence[link].second];
            }
        }
        if (count[0] % 2 != 0 || count[1] % 2 != 0) {
            continue;
        }
        const unsigned x = selected(support, x0) ^ selected(support, x1);
        const unsigned y = selected(support, y0) ^ selected(support, y1);
        unsigned z = selected(support, z1);
        if (mutation == Mutation::both_z_seam) {
            z ^= selected(support, z0);
        }
        auto& sector = basis[x + 2 * y + 4 * z];
        for (std::size_t i = 0; i < pairings[count[0]].size(); ++i) {
            for (std::size_t j = 0; j < pairings[count[1]].size(); ++j) {
                sector.push_back({support, {i, j}});
            }
        }
    }
    return basis;
}

std::vector<Face> build_faces(Mutation mutation) {
    std::vector<Face> faces;
    for (const auto& word : face_words) {
        const auto omitted = [](const Step& step) { return step.link == z1; };
        if (mutation == Mutation::omit_z_link
            && std::any_of(word.begin(), word.end(), omitted)) {
            continue;
        }
        unsigned parity = 0;
        for (const Step& step : word) {
            parity ^= 1U << step.link;
        }
        faces.push_back({word, parity});
    }
    return faces;
}

struct HalfEdge {
    int neighbor;
    int number;
    int phase;
};

int transpose_phase(int phase) {
    return (4 - phase) & 3;
}

struct Matching {
    std::array<int, max_core_nodes> partner{};
    std::array<int, max_core_nodes> phase{};

    void set(int left, int right, int value) {
        partner[left] = right;
        partner[right] = left;
        phase[left] = value;
        phase[right] = transpose_phase(value);
    }
};

struct FixedMatching {
    Matching edges;
    int size = 0;
    std::int64_t closed_factor = 1;
};

struct Network {
    int nodes = 0;
    int edge_count = 0;
    std::array<int, max_nodes> degree{};
    std::array<std::array<HalfEdge, 2>, max_nodes> neighbors{};
    std::array<int, max_nodes> core_indices{};
    std::vector<int> core_nodes;
    std::array<std::vector<Pair>, link_count> occurrences;

    Network() {
        core_indices.fill(-1);
    }

    int add_node() {
        require(nodes < max_nodes, "wiring exceeds the registered index bound");
        return nodes++;
    }

    Pair add_fundamental(int link) {
        const int row = add_node();
        const int column = add_node();
        const int row_index = static_cast<int>(core_nodes.size());
        require(row_index + 1 < max_core_nodes, "too many fundamental endpoints");
        core_nodes.push_back(row);
        core_nodes.push_back(column);
        core_indices[row] = row_index;
        core_indices[column] = row_index + 1;
        occurrences[link].emplace_back(row_index, row_index + 1);
        return {row, column};
    }

    void connect(int left, int right, int phase) {
        require(left != right && degree[left] < 2 && degree[right] < 2,
                "fixed wiring is not a path or cycle");
        neighbors[left][degree[left]++] = {right, edge_count, phase};
        neighbors[right][degree[right]++] = {left, edge_count, transpose_phase(phase)};
        ++edge_count;
    }
};

void add_basis(Network& network, const BasisVector& basis, const PairingTable& pairings,
               bool bra) {
    std::array<std::vector<int>, 2> site_slots;
    for (int link = 0; link < link_count; ++link) {
        if (!selected(basis.support, link)) {
            continue;
        }
        const auto matrix = network.add_fundamental(link);
        Pair ends = matrix;
        if (bra) {
            // Conjugate(U epsilon) = epsilon U.
            ends.first = network.add_node();
            network.connect(ends.first, matrix.first, epsilon);
        } else {
            ends.second = network.add_node();
            network.connect(matrix.second, ends.second, epsilon);
        }
        site_slots[incidence[link].first].push_back(ends.first);
        site_slots[incidence[link].second].push_back(ends.second);
    }
    for (std::size_t site = 0; site < site_slots.size(); ++site) {
        const auto& slots = site_slots[site];
        for (const auto& pair : pairings[slots.size()][basis.pairing[site]]) {
            network.connect(slots[pair.first], slots[pair.second], epsilon);
        }
    }
}

void add_word(Network& network, const Word& word) {
    std::array<Pair, 4> ends{};
    for (std::size_t i = 0; i < word.size(); ++i) {
        const auto matrix = network.add_fundamental(word[i].link);
        if (word[i].inverse) {
            ends[i] = {network.add_node(), network.add_node()};
            // U^-1 = epsilon U^T epsilon^-1, and epsilon^-1 is epsilon^T.
            network.connect(ends[i].first, matrix.second, epsilon);
            network.connect(ends[i].second, matrix.first, epsilon);
        } else {
            ends[i] = matrix;
        }
    }
    for (std::size_t i = 0; i < ends.size(); ++i) {
        network.connect(ends[i].second, ends[(i + 1) % ends.size()].first, identity);
    }
}

int matrix_trace(int phase) {
    const int reduced = phase & 3;
    if (reduced == identity) {
        return 2;
    }
    return reduced == 2 ? -2 : 0;
}

FixedMatching contract_fixed(const Network& network) {
    FixedMatching result;
    result.size = static_cast<int>(network.core_nodes.size());
    result.edges.partner.fill(-1);
    std::array<bool, max_nodes> visited{};
    for (int i = 0; i < network.nodes; ++i) {
        const int expected = network.core_indices[i] < 0 ? 2 : 1;
        require(network.degree[i] == expected, "wrong fixed wiring node degree");
    }
    for (int i = 0; i < result.size; ++i) {
        if (result.edges.partner[i] >= 0) {
            continue;
        }
        int node = network.core_nodes[i];
        int previous = -1;
        int phase = 0;
        do {
            require(!visited[node], "fixed path intersects another path");
            visited[node] = true;
            const auto& edges = network.neighbors[node];
            const auto& next = edges[edges[0].number == previous ? 1 : 0];
            previous = next.number;
            phase += next.phase;
            node = next.neighbor;
        } while (network.core_indices[node] < 0);
        require(!visited[node], "fixed path did not end at an unused endpoint");
        visited[node] = true;
        result.edges.set(i, network.core_indices[node], phase & 3);
    }
    for (int start = 0; start < network.nodes; ++start) {
        if (visited[start]) {
            continue;
        }
        int node = start;
        int previous = -1;
        int phase = 0;
        do {
            require(!visited[node], "fixed cycle intersects another component");
            visited[node] = true;
            const auto& edges = network.neighbors[node];
            const auto& next = edges[edges[0].number == previous ? 1 : 0];
            previous = next.number;
            phase += next.phase;
            node = next.neighbor;
        } while (node != start);
        result.closed_factor *= matrix_trace(phase);
    }
    return result;
}

struct LinkOption {
    std::array<Pair, max_degree> epsilon_wires{};
    int wire_count = 0;
    std::int64_t weight = 0;
};

using LinkOptions = std::vector<LinkOption>;

LinkOptions build_link_options(const std::vector<Pair>& occurrences,
                               const Pairings& pairings, const HaarInverse& inverse) {
    LinkOptions options;
    for (std::size_t i = 0; i < pairings.size(); ++i) {
        for (std::size_t j = 0; j < pairings.size(); ++j) {
            const std::int64_t weight = inverse.numerator[i][j];
            if (weight == 0) {
                continue;
            }
            LinkOption option;
            option.weight = weight;
            for (const auto& pair : pairings[i]) {
                option.epsilon_wires[option.wire_count++] = {
                    occurrences[pair.first].first, occurrences[pair.second].first
                };
            }
            for (const auto& pair : pairings[j]) {
                option.epsilon_wires[option.wire_count++] = {
                    occurrences[pair.first].second, occurrences[pair.second].second
                };
            }
            options.push_back(option);
        }
    }
    return options;
}

std::int64_t cycle_trace(const FixedMatching& fixed, const Matching& haar) {
    std::uint64_t visited = 0;
    std::int64_t value = fixed.closed_factor;
    for (int start = 0; start < fixed.size; ++start) {
        if (visited & (std::uint64_t{1} << start)) {
            continue;
        }
        int node = start;
        int phase = 0;
        do {
            const int middle = fixed.edges.partner[node];
            visited |= (std::uint64_t{1} << node) | (std::uint64_t{1} << middle);
            phase += fixed.edges.phase[node] + haar.phase[middle];
            node = haar.partner[middle];
        } while (node != start);
        const int factor = matrix_trace(phase);
        if (factor == 0) {
            return 0;
        }
        value *= factor;
    }
    return value;
}

void accumulate_haar(const FixedMatching& fixed, const std::vector<LinkOptions>& options,
                     std::size_t link, Matching& matching, Wide weight, Wide& sum) {
    if (link == options.size()) {
        sum += weight * cycle_trace(fixed, matching);
        return;
    }
    for (const LinkOption& choice : options[link]) {
        for (int i = 0; i < choice.wire_count; ++i) {
            const auto& wire = choice.epsilon_wires[i];
            matching.set(wire.first, wire.second, epsilon);
        }
        accumulate_haar(fixed, options, link + 1, matching, weight * choice.weight, sum);
    }
}

struct Tables {
    PairingTable pairings;
    HaarTable haar;
};

void add_term(Rational& total, const BasisVector& left, const BasisVector& right,
              const Face* first, const Face* second, int multiplicity,
              const Tables& tables) {
    Network network;
    add_basis(network, left, tables.pairings, true);
    add_basis(network, right, tables.pairings, false);
    if (first != nullptr) {
        add_word(network, first->word);
    }
    if (second != nullptr) {
        add_word(network, second->word);
    }

    const FixedMatching fixed = contract_fixed(network);
    if (fixed.closed_factor == 0) {
        return;
    }
    std::vector<LinkOptions> options;
    options.reserve(link_count);
    Wide denominator = 1;
    std::size_t combinations = 1;
    for (const auto& occurrences : network.occurrences) {
        if (occurrences.empty()) {
            continue;
        }
        const auto degree = occurrences.size();
        require(degree <= max_degree && degree % 2 == 0, "unexpected Haar link degree");
        const auto& inverse = tables.haar[degree];
        denominator *= inverse.denominator;
        options.push_back(build_link_options(occurrences, tables.pairings[degree], inverse));
        combinations *= options.back().size();
    }
    require(combinations <= 625, "too many Haar pairing products for a registered term");
    Matching matching;
    Wide sum = 0;
    accumulate_haar(fixed, options, 0, matching, 1, sum);
    const int trace_bound = (first == nullptr ? 1 : 2) * (second == nullptr ? 1 : 2);
    require(absolute(sum) <= denominator * trace_bound,
            "magnetic word term exceeded its Haar norm bound");
    total.add(multiplicity * sum, denominator);
}

Rational moment(const BasisVector& left, const BasisVector& right, int order,
                const std::vector<Face>& faces, const Tables& tables) {
    Rational result;
    const unsigned odd = left.support ^ right.support;
    if (order == 0) {
        if (odd == 0) {
            add_term(result, left, right, nullptr, nullptr, 1, tables);
        }
    } else if (order == 1) {
        for (const Face& face : faces) {
            if (odd == face.odd_links) {
                add_term(result, left, right, &face, nullptr, 1, tables);
            }
        }
    } else {
        for (std::size_t i = 0; i < faces.size(); ++i) {
            for (std::size_t j = i; j < faces.size(); ++j) {
                if (odd == (faces[i].odd_links ^ faces[j].odd_links)) {
                    // The two scalar words commute, so each unequal ordered pair counts twice.
                    add_term(result, left, right, &faces[i], &faces[j], i == j ? 1 : 2, tables);
                }
            }
        }
    }
    result.divide(1 << order);
    const std::array<int, 3> bounds{1, 6, 36};
    require(absolute(result.numerator) <= bounds[order] * result.denominator,
            "moment lies outside its registered norm bound");
    return result;
}

std::size_t locate(const std::vector<BasisVector>& sector, unsigned mask) {
    for (std::size_t i = 0; i < sector.size(); ++i) {
        if (sector[i].support == mask) {
            return i;
        }
    }
    throw std::logic_error("pilot support is missing");
}

void emit_entry(int order, int sector, std::size_t row, std::size_t column,
                const Basis& basis, const std::vector<Face>& faces, const Tables& tables) {
    const auto value = moment(basis[sector][row], basis[sector][column], order, faces, tables);
    if (order == 0 && row == column) {
        require(value.numerator == value.denominator, "nonunit Gram diagonal");
    }
    std::cout << "entry " << order << ' ' << sector << ' ' << row << ' ' << column
              << ' ' << value.str() << '\n';
}

void emit(bool pilot, Mutation mutation) {
    Tables tables;
    tables.pairings = build_pairings();
    tables.haar = build_haar(tables.pairings);
    const auto basis = build_basis(tables.pairings, mutation);
    const auto faces = build_faces(mutation);
    constexpr std::array<std::size_t, 8> expected{7, 6, 6, 6, 34, 24, 24, 18};
    std::size_t total_rank = 0;
    for (int sector = 0; sector < 8; ++sector) {
        const std::size_t dimension = basis[sector].size();
        if (mutation == Mutation::none) {
            require(dimension == expected[sector], "incorrect unmutated sector rank");
        }
        if (mutation == Mutation::both_z_seam && sector >= 4) {
            require(dimension == 0, "combined seam did not erase odd z flux");
        }
        total_rank += dimension;
        std::cout << "rank " << sector << ' ' << dimension << '\n';
    }
    if (mutation == Mutation::omit_z_link) {
        require(total_rank == 25 && faces.size() == 4, "wrong omitted-link mutant geometry");
    } else {
        require(total_rank == 125 && faces.size() == 6, "wrong full geometry");
    }
    for (int order = 0; order <= 2; ++order) {
        if (pilot) {
            const auto vacuum = locate(basis[0], 0);
            const auto first = locate(basis[1], 1U << x0);
            const auto second = locate(basis[1], 1U << x1);
            emit_entry(order, 0, vacuum, vacuum, basis, faces, tables);
            emit_entry(order, 1, first, first, basis, faces, tables);
            emit_entry(order, 1, first, second, basis, faces, tables);
            emit_entry(order, 1, second, second, basis, faces, tables);
        } else {
            for (int sector = 0; sector < 8; ++sector) {
                for (std::size_t row = 0; row < basis[sector].size(); ++row) {
                    for (std::size_t column = row; column < basis[sector].size(); ++column) {
                        emit_entry(order, sector, row, column, basis, faces, tables);
                    }
                }
            }
        }
    }
}

}  // namespace

int main(int argc, char* argv[]) {
    try {
        if ((argc != 2 && argc != 4) ||
            (std::string(argv[1]) != "pilot" && std::string(argv[1]) != "full")) {
            throw std::invalid_argument(
                "usage: moments pilot|full [--mutant omit-z-link|both-z-seam]");
        }
        Mutation mutation = Mutation::none;
        if (argc == 4) {
            const std::string flag(argv[2]);
            const std::string value(argv[3]);
            if (flag == "--mutant" && value == "omit-z-link") {
                mutation = Mutation::omit_z_link;
            } else if (flag == "--mutant" && value == "both-z-seam") {
                mutation = Mutation::both_z_seam;
            } else {
                throw std::invalid_argument("unknown mutation");
            }
        }
        emit(std::string(argv[1]) == "pilot", mutation);
    } catch (const std::exception& error) {
        std::cerr << "moments: " << error.what() << '\n';
        return 1;
    }
}

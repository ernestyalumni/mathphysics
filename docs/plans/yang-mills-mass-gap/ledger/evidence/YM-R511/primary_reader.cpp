#include "geometry.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

namespace {

using namespace r511;
using ContextMarks = std::array<Marks, snapshots>;

struct Header {
    int cell = -1;
    int replica = -1;
};

Header read_header(std::istream& in) {
    std::string line;
    require(static_cast<bool>(std::getline(in, line)), "missing header");
    std::istringstream record(line);
    std::string tag;
    Header header;
    int beta = -1;
    std::uint64_t seed = 0;
    std::array<int, 11> metadata{};
    require(static_cast<bool>(record >> tag >> header.cell >> beta >> header.replica >> seed),
            "invalid header identity");
    for (auto& item : metadata) {
        require(static_cast<bool>(record >> item), "missing header metadata");
    }
    std::string extra;
    require(!(record >> extra), "unexpected header field");
    require(tag == "R511" && header.cell >= 0 && header.cell < static_cast<int>(betas.size()) &&
            header.replica >= 0 && header.replica < 4, "invalid header identifiers");
    require(beta == betas[header.cell] && seed == seed_for(header.cell, header.replica),
            "unexpected beta or chain seed");
    constexpr std::array<int, 11> expected{
        4, 4, 4, 4, burn, contexts, stride, early, late, marker_count,
        static_cast<int>(audited.size())};
    require(metadata == expected, "unexpected chain metadata");
    return header;
}

void print_rows(const Header& h, int context, const ContextMarks& values) {
    for (int snap = 0; snap < snapshots; ++snap) {
        long double mean = 0.0L;
        long double contact = 0.0L;
        long double midpoint = 0.0L;
        for (int i = 0; i < marker_count; ++i) {
            const double x = values[snap][i];
            require(std::isfinite(x) && x >= 0.0 && x <= 1.0, "mark outside registered range");
            mean += x;
            contact += static_cast<long double>(x) * x;
            midpoint += static_cast<long double>(x) * values[snap][i ^ 1];
        }
        std::cout << "R511ROW " << h.cell << ' ' << h.replica << ' ' << context << ' ' << snap
                  << ' ' << mean / marker_count << ' ' << contact / marker_count
                  << ' ' << midpoint / marker_count << '\n';
    }
}

void print_pairs(const Header& h, int context, const ContextMarks& values) {
    for (int phase = 0; phase < 2; ++phase) {
        const Marks& a = values[1 + 2 * phase];
        const Marks& b = values[2 + 2 * phase];
        std::array<long double, 2> cross{};
        std::array<long double, 2> within{};
        for (int lag_slot = 0; lag_slot < 2; ++lag_slot) {
            for (int i = 0; i < marker_count; ++i) {
                const int j = i ^ lag_slot;
                const long double ai = a[i], aj = a[j];
                const long double bi = b[i], bj = b[j];
                cross[lag_slot] += (ai * bj + bi * aj) / 2.0L;
                within[lag_slot] += (ai - bi) * (aj - bj) / 2.0L;
            }
        }
        std::cout << "R511PAIR " << h.cell << ' ' << h.replica << ' ' << context << ' ' << phase
                  << ' ' << cross[0] / marker_count << ' ' << cross[1] / marker_count
                  << ' ' << within[0] / marker_count << ' ' << within[1] / marker_count << '\n';
    }
}

void audit(const Header& h, int context, const ContextMarks& observed, std::istream& in,
           Buffer& buffer) {
    std::array<Field, field_audits> data{};
    for (auto& field : data) {
        read_array(in, field, buffer);
        check_field(field);
    }
    Quaternion observed_relative{};
    read_array(in, observed_relative, buffer);
    const auto& outer = data[0];
    const auto& rooted = data[1];
    const auto& reference = data[2];
    const auto& a_start = data[3];
    const auto& b_start = data[4];
    const Field expected_rooted = to_rooted(outer);
    const Field expected_reference = copy_reference(expected_rooted);

    for (int link = 0; link < links; ++link) {
        require(near(get(rooted, link), get(expected_rooted, link)), "rooted field audit mismatch");
        require(near(get(reference, link), get(expected_reference, link)), "reference audit mismatch");
        if (fixed(link)) {
            require(same(get(rooted, link), get(expected_rooted, link)),
                    "rooted fixed coordinate mismatch");
        } else {
            require(same(get(a_start, link), identity), "cold inner free link is not identity");
            require(!same(get(b_start, link), identity) &&
                    !same(get(b_start, link), get(rooted, link)),
                    "hot inner start copied an identity or rooted free link");
        }
    }
    for (std::size_t i = 2; i < data.size(); ++i) check_fixed(data[i], rooted);
    check_reference_curvature(reference, rooted);

    const auto rooted_values = marks(rooted);
    for (int i = 0; i < marker_count; ++i) {
        require(std::abs(rooted_values[i] - observed[0][i]) <= geometry_tol,
                "change from the outer to rooted marks");
    }

    constexpr std::array<int, snapshots> field_index{0, 5, 6, 7, 8};
    for (int snap = 0; snap < snapshots; ++snap) {
        const Marks recovered = marks(data[field_index[snap]]);
        for (int i = 0; i < marker_count; ++i) {
            require(std::abs(recovered[i] - observed[snap][i]) <= geometry_tol,
                    "audited mark does not match full field");
            std::cout << "R511MARK " << h.cell << ' ' << h.replica << ' ' << context << ' '
                      << snap << ' ' << i << ' ' << observed[snap][i] << ' ' << recovered[i] << '\n';
        }
    }

    const auto recovered_relative = relative_at_audit_link(rooted, reference);
    require(near(recovered_relative, observed_relative), "audit relative link disagrees");
    std::cout << "R511GEOM " << h.cell << ' ' << h.replica << ' ' << context;
    for (double component : recovered_relative) std::cout << ' ' << component;
    std::cout << '\n';
}

void run_reader(const char* path) {
    std::ifstream in(path, std::ios::binary);
    require(static_cast<bool>(in), "cannot open raw chain");
    const Header h = read_header(in);
    std::cout << std::scientific << std::setprecision(17);
    Buffer buffer{};
    for (int context = 0; context < contexts; ++context) {
        ContextMarks observed{};
        for (auto& vector : observed) read_array(in, vector, buffer);
        print_rows(h, context, observed);
        print_pairs(h, context, observed);
        if (std::binary_search(audited.begin(), audited.end(), context)) {
            audit(h, context, observed, in, buffer);
        }
    }
    require(in.peek() == std::char_traits<char>::eof() && !in.bad(),
            "trailing bytes after last audit");
    std::cout.flush();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: r511-reader RAW\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        run_reader(argv[1]);
    } catch (const std::exception& error) {
        std::cerr << "R511 primary reader: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr std::array<int, 4> fine_extent{8, 4, 4, 4};
constexpr std::array<int, 8> audit_frames{0, 1, 15, 31, 63, 127, 255, 511};
constexpr std::array<int, 3> betas{0, 8, 32};
constexpr int frames = 512;
constexpr int links = 8 * 4 * 4 * 4 * 4;
constexpr int time_slices = 4;
constexpr int marks_per_slice = 8;
constexpr int marks_per_frame = time_slices * marks_per_slice;
constexpr double audit_tolerance = 2.0e-12;
constexpr double norm_tolerance = 1.0e-10;
static_assert(sizeof(double) == sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559);

struct Header {
    int cell = -1;
    int beta = -1;
    int replica = -1;
};

void require(bool accepted, const char* message) {
    if (!accepted) throw std::runtime_error(message);
}

Header read_header(std::istream& in) {
    std::string line;
    require(static_cast<bool>(std::getline(in, line)), "missing header");
    std::istringstream fields(line);
    std::string tag;
    Header header;
    std::uint64_t seed = 0;
    std::array<int, 4> extent{};
    int burn = 0;
    int saved = 0;
    int stride = 0;
    int marks = 0;
    int audits = 0;
    require(static_cast<bool>(fields >> tag >> header.cell >> header.beta >> header.replica >> seed
                                     >> extent[0] >> extent[1] >> extent[2] >> extent[3]
                                     >> burn >> saved >> stride >> marks >> audits),
            "malformed header fields");
    std::string extra;
    require(!(fields >> extra), "unexpected header field");
    require(tag == "R504" && header.cell >= 0 &&
            header.cell < static_cast<int>(betas.size()) &&
            header.replica >= 0 && header.replica < 4, "header identity out of range");
    const auto expected_seed = 9504000000ULL + 10000ULL * header.cell + 100ULL * header.replica;
    require(header.beta == betas[header.cell] && seed == expected_seed, "unexpected beta or seed");
    require(extent == fine_extent && burn == 4096 && saved == frames && stride == 16 &&
            marks == marks_per_frame && audits == static_cast<int>(audit_frames.size()),
            "unexpected acquisition dimensions");
    return header;
}

void read_binary64(std::istream& in, double* values, std::size_t count,
                   std::vector<unsigned char>& buffer) {
    const std::size_t size = count * sizeof(double);
    require(size <= buffer.size(), "binary input buffer too small");
    in.read(reinterpret_cast<char*>(buffer.data()), static_cast<std::streamsize>(size));
    require(static_cast<bool>(in), "truncated frame payload");
    for (std::size_t i = 0; i < count; ++i) {
        std::uint64_t bits = 0;
        for (std::size_t b = 0; b < sizeof(bits); ++b) {
            bits |= static_cast<std::uint64_t>(buffer[i * sizeof(bits) + b]) << (8 * b);
        }
        std::memcpy(&values[i], &bits, sizeof(bits));
    }
}

int parity_mask(int site) {
    int mask = 0;
    for (int direction = 0; direction < 4; ++direction) {
        mask |= (site % fine_extent[direction] & 1) << direction;
        site /= fine_extent[direction];
    }
    return mask;
}

bool fixed_link(int link) {
    const int direction = link % 4;
    const int mask = parity_mask(link / 4);
    const int bit = 1 << direction;
    return (mask & (2 * bit - 1)) == 0 || mask == bit;
}

void check_raw_field(const std::vector<double>& field) {
    constexpr std::array<double, 4> identity{1.0, 0.0, 0.0, 0.0};
    int fixed = 0;
    for (int link = 0; link < links; ++link) {
        const double* q = field.data() + 4 * link;
        if (fixed_link(link)) {
            require(std::memcmp(identity.data(), q, 4 * sizeof(double)) == 0,
                    "fixed audit link differs from bitwise identity");
            ++fixed;
        }
        long double norm_squared = 0.0L;
        for (int component = 0; component < 4; ++component) {
            require(std::isfinite(q[component]), "nonfinite audit quaternion");
            norm_squared += static_cast<long double>(q[component]) * q[component];
        }
        require(std::abs(norm_squared - 1.0L) <= norm_tolerance, "nonunit audit quaternion");
    }
    require(fixed == 608, "unexpected fixed-link count");
}

int marked_link(int mark) {
    const int t = mark / marks_per_slice;
    const int x = mark % 2;
    const int y = (mark / 2) % 2;
    const int z = (mark / 4) % 2;
    const int site = 2 * t + 8 * (2 * x + 1 + 4 * (2 * y + 4 * (2 * z)));
    const int link = 4 * site + 2;
    require(!fixed_link(link), "unexpected fixed marked link");
    return link;
}

using Marks = std::array<double, marks_per_frame>;

void print_frame(const Header& header, int frame, const Marks& marks) {
    long double mean = 0.0L;
    std::array<long double, time_slices> pair{};
    for (int mark = 0; mark < marks_per_frame; ++mark) {
        const double f = marks[mark];
        require(std::isfinite(f) && f >= 0.0 && f <= 1.0, "mark outside the registered range");
        mean += f;
        const int time = mark / marks_per_slice;
        const int space = mark % marks_per_slice;
        for (int lag = 0; lag < time_slices; ++lag) {
            const int other = ((time + lag) % time_slices) * marks_per_slice + space;
            pair[lag] += static_cast<long double>(f) * marks[other];
        }
    }
    for (auto& value : pair) value /= marks_per_frame;
    require(std::abs(pair[1] - pair[3]) <= audit_tolerance, "cyclic lag identity failed");
    std::cout << "R504ROW " << header.cell << ' ' << header.replica << ' ' << frame
              << ' ' << mean / marks_per_frame;
    for (long double value : pair) std::cout << ' ' << value;
    std::cout << '\n';
}

void print_audit(const Header& header, int frame, const Marks& marks,
                 const std::vector<double>& field) {
    check_raw_field(field);
    for (int mark = 0; mark < marks_per_frame; ++mark) {
        const int link = marked_link(mark);
        const double q0 = std::clamp(field[4 * link], -1.0, 1.0);
        const double recovered = header.beta != 0 ? std::min(1.0, header.beta * (1.0 - q0))
                                                  : (1.0 - q0) / 2.0;
        const double observed = marks[mark];
        require(std::abs(recovered - observed) <= audit_tolerance,
                "audited mark differs from the recovered direction-2 link");
        std::cout << "R504AUDIT " << header.cell << ' ' << header.replica << ' ' << frame
                  << ' ' << mark << ' ' << observed << ' ' << recovered << '\n';
    }
}

void reduce(const char* path) {
    std::ifstream in(path, std::ios::binary);
    require(static_cast<bool>(in), "cannot open input stream");
    const Header header = read_header(in);
    Marks marks{};
    std::vector<double> field(4 * links);
    std::vector<unsigned char> buffer(field.size() * sizeof(double));
    std::cout << std::scientific << std::setprecision(17);
    for (int frame = 0; frame < frames; ++frame) {
        read_binary64(in, marks.data(), marks.size(), buffer);
        print_frame(header, frame, marks);
        if (std::binary_search(audit_frames.begin(), audit_frames.end(), frame)) {
            read_binary64(in, field.data(), field.size(), buffer);
            print_audit(header, frame, marks, field);
        }
    }
    require(in.peek() == std::char_traits<char>::eof() && !in.bad(),
            "unexpected data after the final audit field");
    std::cout.flush();
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: r504-reader RAW\n";
        return 2;
    }
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    try {
        reduce(argv[1]);
    } catch (const std::exception& error) {
        std::cerr << "R504 primary reader: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

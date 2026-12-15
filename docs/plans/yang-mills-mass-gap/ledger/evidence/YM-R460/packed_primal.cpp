#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace {

using Word = std::uint64_t;
using Mask = std::vector<std::uint8_t>;
using Shape = std::array<std::size_t, 4>;

constexpr std::size_t faces_per_site = 6;
constexpr std::size_t links_per_site = 4;
constexpr std::size_t word_bits = 64;
constexpr std::size_t record_buffer_size = 16'384;
static_assert(std::numeric_limits<unsigned long long>::digits == word_bits);
constexpr std::uint64_t word_budget = 250'000'000;
constexpr std::size_t large_cell = 3;
constexpr std::size_t large_cell_prefix = 16;
constexpr std::array<std::array<std::size_t, 2>, faces_per_site> axes{{
    {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}},
}};

struct Cell {
    Shape shape;
    std::size_t burn;
    std::size_t frames;
    std::size_t stride;
};

constexpr std::array<Cell, 4> cells{{
    {{4, 4, 4, 4}, 64, 32, 4},
    {{2, 2, 2, 2}, 512, 128, 8},
    {{4, 4, 4, 4}, 4096, 128, 16},
    {{6, 12, 12, 12}, 4096, 128, 16},
}};

struct Header {
    std::size_t cell;
    std::size_t c;
    std::size_t replica;
    std::uint64_t seed;
    Shape shape;
    std::size_t frames;
    std::size_t stride;
};

struct Frame {
    std::size_t id;
    std::size_t update;
    std::size_t count;
    bool witness;
    Mask mask;
};

void require(bool condition, const char* what)
{
    if (!condition) {
        throw std::runtime_error(what);
    }
}

void read_field(std::istream& row, std::string& field)
{
    require(static_cast<bool>(row >> field), "missing field in record");
}

template <class Integer>
void read_field(std::istream& row, Integer& field)
{
    std::string token;
    read_field(row, token);
    const auto end = token.data() + token.size();
    const auto result = std::from_chars(token.data(), end, field);
    require(result.ec == std::errc{} && result.ptr == end, "invalid integer field");
}

template <class... Fields>
void read_record(std::istream& input, Fields&... fields)
{
    std::array<char, record_buffer_size> buffer;
    input.getline(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    require(static_cast<bool>(input), "missing, unreadable, or oversized record");

    // gcount includes the newline if the stream consumed one.
    const auto chars = static_cast<std::size_t>(input.gcount() - (input.eof() ? 0 : 1));
    std::istringstream row(std::string(buffer.data(), chars));
    (read_field(row, fields), ...);
    std::string extra;
    require(!(row >> extra), "extra field in record");
}

Header read_header(std::istream& input)
{
    Header h{};
    std::string tag;
    read_record(input, tag, h.cell, h.c, h.replica, h.seed, h.shape[0], h.shape[1],
                h.shape[2], h.shape[3], h.frames, h.stride);
    require(tag == "R453", "expected R453 header");
    require(h.cell < cells.size() && h.c < 2 && h.replica < 4,
            "unregistered chain");
    const Cell& cell = cells[h.cell];
    require(h.shape == cell.shape && h.frames == cell.frames && h.stride == cell.stride,
            "header geometry or schedule disagrees with registration");
    const auto seed = 9'453'000'000ULL + 10'000 * h.cell + 1'000 * h.c + 100 * h.replica;
    require(h.seed == seed, "header seed disagrees with registration");
    return h;
}

bool marked(const Mask& mask, std::size_t face)
{
    return ((mask[face / 8] >> (face % 8)) & 1) != 0;
}

std::uint8_t nibble(char ch)
{
    if ('0' <= ch && ch <= '9') {
        return static_cast<std::uint8_t>(ch - '0');
    }
    require('a' <= ch && ch <= 'f', "mask contains a non-lowercase-hex digit");
    return static_cast<std::uint8_t>(10 + ch - 'a');
}

struct Face {
    std::array<std::size_t, 4> boundary;
    bool rhs;
};

class Geometry {
public:
    explicit Geometry(const Shape& shape)
        : shape_(shape), stride_{shape[1] * shape[2] * shape[3], shape[2] * shape[3],
                                 shape[3], 1},
          sites_(shape[0] * stride_[0])
    {
        faces_.reserve(sites_ * faces_per_site);
        for (std::size_t site = 0; site < sites_; ++site) {
            for (const auto& plane : axes) {
                const std::size_t a = plane[0];
                const std::size_t b = plane[1];
                const std::size_t next_a = next_site(site, a);
                const std::size_t next_b = next_site(site, b);
                const bool rhs = a == 0 && b == 1 && next_a < site && next_b < site;
                faces_.push_back({{
                    link(site, a), link(next_a, b), link(next_b, a), link(site, b),
                }, rhs});
            }
        }
    }

    std::size_t link_count() const
    {
        return sites_ * links_per_site;
    }

    const std::vector<Face>& faces() const
    {
        return faces_;
    }

    bool plane_witness(const Mask& mask) const
    {
        const std::size_t area = shape_[0] * shape_[1];
        std::vector<std::size_t> transverse_counts(stride_[1], 0);
        for (std::size_t site = 0; site < sites_; ++site) {
            if (marked(mask, site * faces_per_site)) {
                auto& count = transverse_counts[site % stride_[1]];
                if (++count == area) {
                    return true;
                }
            }
        }
        return false;
    }

private:
    static std::size_t link(std::size_t site, std::size_t axis)
    {
        return site * links_per_site + axis;
    }

    std::size_t next_site(std::size_t site, std::size_t axis) const
    {
        const std::size_t length = shape_[axis];
        const std::size_t step = stride_[axis];
        if ((site / step) % length == length - 1) {
            return site - (length - 1) * step;
        }
        return site + step;
    }

    Shape shape_;
    Shape stride_;
    std::size_t sites_;
    std::vector<Face> faces_;
};

Frame read_frame(std::istream& input, const Header& h, const Geometry& geometry,
                 std::size_t id)
{
    Frame frame{};
    unsigned witness = 0;
    std::string hex;
    read_record(input, frame.id, frame.update, frame.count, witness, hex);
    require(frame.id == id && frame.update == cells[h.cell].burn + (id + 1) * h.stride,
            "frame index or update disagrees with registration");
    require(witness <= 1, "plane witness is outside {0,1}");

    const std::size_t nfaces = geometry.faces().size();
    const std::size_t nbytes = (nfaces + 7) / 8;
    require(hex.size() == 2 * nbytes, "mask hex length disagrees with geometry");
    frame.mask.resize(nbytes);
    std::size_t count = 0;
    for (std::size_t i = 0; i < nbytes; ++i) {
        auto& byte = frame.mask[i];
        byte = static_cast<std::uint8_t>((nibble(hex[2 * i]) << 4) | nibble(hex[2 * i + 1]));
        count += static_cast<std::size_t>(__builtin_popcount(static_cast<unsigned>(byte)));
    }
    if (nfaces % 8 != 0) {
        require((frame.mask.back() >> (nfaces % 8)) == 0, "mask padding is nonzero");
    }
    require(count == frame.count, "active count disagrees with mask");
    frame.witness = geometry.plane_witness(frame.mask);
    require(frame.witness == (witness == 1), "plane witness disagrees with mask");
    return frame;
}

enum class Status { compatible, incompatible, unknown };
enum class Reason { elimination, plane, budget, outside_prefix };

struct Decision {
    Status status;
    Reason reason;
    std::uint64_t words;
};

struct PivotRow {
    std::vector<Word> words;
    std::size_t begin = 0;
    bool rhs = false;
};

Decision eliminate(const Geometry& geometry, const Mask& mask)
{
    std::vector<PivotRow> basis(geometry.link_count());
    const std::size_t nwords = (geometry.link_count() + word_bits - 1) / word_bits;
    std::vector<Word> scratch(nwords);
    std::uint64_t work = 0;
    const auto& faces = geometry.faces();
    for (std::size_t i = 0; i < faces.size(); ++i) {
        if (!marked(mask, i)) {
            continue;
        }
        const Face& face = faces[i];
        std::fill(scratch.begin(), scratch.end(), Word{0});
        for (const auto column : face.boundary) {
            scratch[column / word_bits] ^= Word{1} << (column % word_bits);
        }
        const auto last_column = *std::max_element(face.boundary.begin(), face.boundary.end());
        std::size_t end = last_column / word_bits + 1;
        bool rhs = face.rhs;
        while (true) {
            while (end > 0 && scratch[end - 1] == 0) {
                --end;
            }
            if (end == 0) {
                if (rhs) {
                    return {Status::incompatible, Reason::elimination, work};
                }
                break;
            }

            // A pivot is the highest remaining link. The stored row has the same
            // pivot, so XOR eliminates that link without introducing a higher one.
            const auto leading = static_cast<std::size_t>(__builtin_clzll(
                static_cast<unsigned long long>(scratch[end - 1])));
            const std::size_t pivot = word_bits * end - 1 - leading;
            PivotRow& row = basis[pivot];
            if (row.words.empty()) {
                std::size_t begin = 0;
                while (scratch[begin] == 0) {
                    ++begin;
                }
                row.words.assign(scratch.data() + begin, scratch.data() + end);
                row.begin = begin;
                row.rhs = rhs;
                break;
            }
            if (row.words.size() > word_budget - work) {
                return {Status::unknown, Reason::budget, work};
            }

            work += row.words.size();
            Word* const target = scratch.data() + row.begin;
            for (std::size_t j = 0; j < row.words.size(); ++j) {
                target[j] ^= row.words[j];
            }
            rhs = rhs != row.rhs;
        }
    }
    return {Status::compatible, Reason::elimination, work};
}

Decision classify(const Header& h, const Geometry& geometry, const Frame& frame,
                  bool all_g6)
{
    if (frame.witness) {
        return {Status::incompatible, Reason::plane, 0};
    }
    if (h.cell == large_cell && !all_g6 && frame.id >= large_cell_prefix) {
        return {Status::unknown, Reason::outside_prefix, 0};
    }
    return eliminate(geometry, frame.mask);
}

const char* name(Status status)
{
    switch (status) {
    case Status::compatible:
        return "yes";
    case Status::incompatible:
        return "no";
    case Status::unknown:
        return "unknown";
    }
    throw std::logic_error("invalid status");
}

const char* name(Reason reason)
{
    switch (reason) {
    case Reason::elimination:
        return "elimination";
    case Reason::plane:
        return "plane";
    case Reason::budget:
        return "budget";
    case Reason::outside_prefix:
        return "outside_prefix";
    }
    throw std::logic_error("invalid reason");
}

void reduce(std::istream& input, bool all_g6)
{
    const Header h = read_header(input);
    const Geometry geometry(h.shape);
    std::vector<Frame> frames;
    frames.reserve(h.frames);
    for (std::size_t id = 0; id < h.frames; ++id) {
        try {
            frames.push_back(read_frame(input, h, geometry, id));
        } catch (const std::runtime_error& error) {
            throw std::runtime_error("frame " + std::to_string(id) + " " + error.what());
        }
    }
    std::string tag;
    std::size_t count = 0;
    read_record(input, tag, count);
    require(tag == "DONE" && count == h.frames, "invalid completion marker");
    require(input.peek() == std::char_traits<char>::eof() && !input.bad(),
            "unexpected data or read failure after completion marker");

    struct TimedDecision {
        Decision decision;
        std::chrono::microseconds::rep elapsed_us;
    };
    std::vector<TimedDecision> results;
    results.reserve(h.frames);
    for (const auto& frame : frames) {
        const auto start = std::chrono::steady_clock::now();
        const Decision result = classify(h, geometry, frame, all_g6);
        const auto elapsed = std::chrono::duration_cast<std::chrono::microseconds>(
            std::chrono::steady_clock::now() - start);
        results.push_back({result, elapsed.count()});
    }
    for (std::size_t id = 0; id < h.frames; ++id) {
        const auto& frame = frames[id];
        const auto& result = results[id];
        std::cout << "frame " << h.cell << ' ' << h.c << ' ' << h.replica << ' ' << id
                  << ' ' << static_cast<unsigned>(frame.witness) << ' '
                  << name(result.decision.status) << '\n';
        std::cerr << "frame " << h.cell << ' ' << h.c << ' ' << h.replica << ' ' << id
                  << ' ' << name(result.decision.reason) << " words " << result.decision.words
                  << " elapsed_us " << result.elapsed_us << '\n';
    }
    std::cout.flush();
    require(static_cast<bool>(std::cout), "status stream write failed");
}

}  // namespace

int main(int argc, char** argv)
{
    const bool all_g6 = argc == 2 && std::string(argv[1]) == "--all-g6";
    if (argc != 1 && !all_g6) {
        std::cerr << "usage: packed-primal [--all-g6] < CHAIN\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    try {
        reduce(std::cin, all_g6);
    } catch (const std::exception& error) {
        std::cerr << "packed-primal: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

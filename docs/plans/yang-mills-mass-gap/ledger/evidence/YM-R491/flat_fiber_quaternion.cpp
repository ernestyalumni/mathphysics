// Primary quaternion reducer for the R491 registration at b10ed651.
// Uses the R483 first-parity forest and the +/- convention of
// Rust/lattice-gauge/src/su2.rs and Rust/lattice-gauge/cuda/su2_update.cu.
// Build: c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic flat_fiber_quaternion.cpp.
// Requires the header-only Boost.Multiprecision rational type.

#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <boost/multiprecision/cpp_int.hpp>

namespace {

using Rational = boost::multiprecision::cpp_rational;

constexpr int burn_updates = 4096;
constexpr int frames_per_chain = 1024;
constexpr int frame_stride = 16;
constexpr double norm_tolerance = 1.0e-8;

struct RegisteredCell {
    int dimension;
    int beta;
};

constexpr std::array<RegisteredCell, 7> cells{{
    {2, 0}, {2, 8}, {2, 32}, {4, 0}, {4, 8}, {4, 32}, {4, 128},
}};

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

enum class LinkKind { forest, prescribed, free };

struct Link {
    LinkKind kind;
    int free_type;
    int character;
    int prescribed_angle;
};

struct Face {
    std::array<int, 4> links;
    bool representative;
};

constexpr std::array<int, 4> face_sign{{1, 1, -1, -1}};

struct Geometry {
    int coarse_cells;
    int free_types;
    int first_free;
    std::vector<Link> links;
    std::vector<Face> faces;
};

int shift_forward(int site, int direction) {
    const int offset = 2 * direction;
    const int coordinate = (site >> offset) & 3;
    const int next = (coordinate + 1) & 3;
    return (site & ~(3 << offset)) | (next << offset);
}

int site_parity(int site, int dimension) {
    int parity = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        parity |= ((site >> (2 * axis)) & 1) << axis;
    }
    return parity;
}

Geometry make_geometry(int dimension) {
    const int sites = 1 << (2 * dimension);
    const int coarse_cells = 1 << dimension;
    int coarse_bits = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        coarse_bits |= 2 << (2 * axis);
    }

    // A positive forest edge goes from the parent to a child whose
    // lowest nonzero parity bit is the edge direction.
    std::vector<LinkKind> kinds;
    std::vector<int> free_type;
    int types = 0;
    for (int parity = 0; parity < coarse_cells; ++parity) {
        for (int direction = 0; direction < dimension; ++direction) {
            const int bit = 1 << direction;
            const bool forest = (parity & bit) == 0 && (parity & (bit - 1)) == 0;
            if (forest) {
                kinds.push_back(LinkKind::forest);
                free_type.push_back(-1);
            } else if (parity == bit) {
                kinds.push_back(LinkKind::prescribed);
                free_type.push_back(-1);
            } else {
                kinds.push_back(LinkKind::free);
                free_type.push_back(types++);
            }
        }
    }

    Geometry geometry{coarse_cells, types, -1, {}, {}};
    int forest_count = 0;
    int prescribed_count = 0;
    int free_count = 0;
    for (int site = 0; site < sites; ++site) {
        const int parity = site_parity(site, dimension);
        // Coordinate zero is the fastest base-four digit of site.
        const int character = (site & 2) == 0 ? 1 : -1;
        for (int direction = 0; direction < dimension; ++direction) {
            const int type = parity * dimension + direction;
            const LinkKind kind = kinds[type];
            int prescribed_angle = 0;
            if (kind == LinkKind::forest) {
                ++forest_count;
            } else if (kind == LinkKind::prescribed) {
                ++prescribed_count;
                if (direction == 1) {
                    prescribed_angle = character;
                }
            } else {
                if (geometry.first_free == -1) {
                    geometry.first_free = site * dimension + direction;
                }
                ++free_count;
            }
            geometry.links.push_back({kind, free_type[type], character, prescribed_angle});
        }

        const bool representative = (site & coarse_bits) == 0;
        for (int mu = 0; mu < dimension; ++mu) {
            for (int nu = mu + 1; nu < dimension; ++nu) {
                geometry.faces.push_back({{
                    site * dimension + mu,
                    shift_forward(site, mu) * dimension + nu,
                    shift_forward(site, nu) * dimension + mu,
                    site * dimension + nu,
                }, representative});
            }
        }
    }
    require(types == (dimension - 1) * (coarse_cells - 1) &&
                forest_count == coarse_cells * (coarse_cells - 1) &&
                prescribed_count == dimension * coarse_cells &&
                free_count == types * coarse_cells && geometry.first_free >= 0,
            "first-parity forest has unexpected link counts");
    return geometry;
}

using Matrix = std::vector<std::vector<Rational>>;

std::vector<Rational> solve_gram(Matrix gram, std::vector<Rational> rhs) {
    const int size = static_cast<int>(rhs.size());
    for (int col = 0; col < size; ++col) {
        require(gram[col][col] > 0, "harmonic Gram matrix has a nonpositive pivot");
        for (int row = col + 1; row < size; ++row) {
            if (gram[row][col] == 0) {
                continue;
            }
            const Rational multiplier = gram[row][col] / gram[col][col];
            for (int j = col + 1; j < size; ++j) {
                gram[row][j] -= multiplier * gram[col][j];
            }
            gram[row][col] = 0;
            rhs[row] -= multiplier * rhs[col];
        }
    }
    std::vector<Rational> angles(size);
    for (int row = size - 1; row >= 0; --row) {
        Rational value = rhs[row];
        for (int col = row + 1; col < size; ++col) {
            value -= gram[row][col] * angles[col];
        }
        angles[row] = value / gram[row][row];
    }
    return angles;
}

struct Harmonic {
    std::vector<double> angles;
    double classical_per_cell;
};

Harmonic build_harmonic(const Geometry& geometry, int dimension) {
    const int types = geometry.free_types;
    Matrix gram(types, std::vector<Rational>(types));
    std::vector<Rational> rhs(types);

    // The prescribed source is in one coarse character. Assemble its
    // Gram and forcing from representative plaquettes only. The
    // character restores the full field with no change of normalization.
    for (const Face& face : geometry.faces) {
        if (!face.representative) {
            continue;
        }
        std::vector<int> curl(types);
        int forcing = 0;
        for (int j = 0; j < 4; ++j) {
            const Link& link = geometry.links[face.links[j]];
            if (link.kind == LinkKind::free) {
                curl[link.free_type] += face_sign[j] * link.character;
            } else {
                forcing += face_sign[j] * link.prescribed_angle;
            }
        }
        for (int row = 0; row < types; ++row) {
            if (curl[row] == 0) {
                continue;
            }
            rhs[row] -= curl[row] * forcing;
            for (int col = 0; col < types; ++col) {
                if (curl[col] != 0) {
                    gram[row][col] += curl[row] * curl[col];
                }
            }
        }
    }
    const std::vector<Rational> amplitudes = solve_gram(std::move(gram), std::move(rhs));
    std::vector<Rational> angles;
    for (const Link& link : geometry.links) {
        if (link.kind == LinkKind::free) {
            angles.push_back(link.character * amplitudes[link.free_type]);
        } else {
            angles.push_back(Rational(link.prescribed_angle));
        }
    }

    // Audit the reconstructed full-volume Euler equation and stiffness,
    // not only the solution of the reduced representative system.
    Rational norm = 0;
    std::vector<Rational> residual(geometry.links.size());
    for (const Face& face : geometry.faces) {
        Rational theta = 0;
        for (int j = 0; j < 4; ++j) {
            theta += face_sign[j] * angles[face.links[j]];
        }
        norm += theta * theta;
        for (int j = 0; j < 4; ++j) {
            residual[face.links[j]] += face_sign[j] * theta;
        }
    }
    Harmonic result;
    for (std::size_t index = 0; index < geometry.links.size(); ++index) {
        if (geometry.links[index].kind == LinkKind::free) {
            require(residual[index] == 0, "nonzero exact harmonic residual");
        }
        result.angles.push_back(angles[index].convert_to<double>());
    }
    const Rational per_cell = norm / geometry.coarse_cells;
    const Rational expected = dimension == 2 ? Rational(1) : Rational(15) / 7;
    require(per_cell == expected, "exact classical stiffness differs from registration");
    result.classical_per_cell = per_cell.convert_to<double>();
    return result;
}

struct Quaternion {
    double scalar;
    double x;
    double y;
    double z;
};

constexpr Quaternion zero{0.0, 0.0, 0.0, 0.0};
constexpr Quaternion identity{1.0, 0.0, 0.0, 0.0};
constexpr Quaternion generator{0.0, 0.0, 0.0, 1.0};

Quaternion operator+(Quaternion u, Quaternion v) {
    return {u.scalar + v.scalar, u.x + v.x, u.y + v.y, u.z + v.z};
}

Quaternion operator*(double a, Quaternion u) {
    return {a * u.scalar, a * u.x, a * u.y, a * u.z};
}

Quaternion operator*(Quaternion u, Quaternion v) {
    // q = scalar + i vector.Pauli. The vector term has minus the cross product.
    return {
        u.scalar * v.scalar - u.x * v.x - u.y * v.y - u.z * v.z,
        u.scalar * v.x + v.scalar * u.x - (u.y * v.z - u.z * v.y),
        u.scalar * v.y + v.scalar * u.y - (u.z * v.x - u.x * v.z),
        u.scalar * v.z + v.scalar * u.z - (u.x * v.y - u.y * v.x),
    };
}

Quaternion dagger(Quaternion u) {
    return {u.scalar, -u.x, -u.y, -u.z};
}

struct Jet {
    Quaternion value;
    Quaternion first;
    Quaternion second;
};

Jet multiply(const Jet& left, const Jet& right) {
    return {
        left.value * right.value,
        left.first * right.value + left.value * right.first,
        left.second * right.value + 2.0 * (left.first * right.first) + left.value * right.second,
    };
}

Jet dagger(const Jet& jet) {
    return {dagger(jet.value), dagger(jet.first), dagger(jet.second)};
}

struct Derivatives {
    double first;
    double second;
};

Derivatives action_derivatives(const std::vector<Quaternion>& field, const Geometry& geometry,
                               const Harmonic& harmonic) {
    std::vector<std::array<Jet, 2>> links;
    links.reserve(field.size());
    for (std::size_t index = 0; index < field.size(); ++index) {
        const double angle = harmonic.angles[index];
        const Quaternion u = field[index];
        // U_e(s) = U_e exp(s h_e X). Taking the adjoint of each
        // derivative of this right product also handles inverse edges.
        const Jet forward{u, angle * (u * generator), (-angle * angle) * u};
        links.push_back({forward, dagger(forward)});
    }
    long double first = 0.0L;
    long double second = 0.0L;
    for (const Face& face : geometry.faces) {
        Jet plaquette{identity, zero, zero};
        for (int j = 0; j < 4; ++j) {
            const int inverse = face_sign[j] == -1 ? 1 : 0;
            plaquette = multiply(plaquette, links[face.links[j]][inverse]);
        }
        // The Wilson cost is 1 minus the real half trace.
        first -= plaquette.first.scalar;
        second -= plaquette.second.scalar;
    }
    return {static_cast<double>(first), static_cast<double>(second)};
}

struct Header {
    int cell;
    int dimension;
    int beta;
    int replica;
};

std::uint64_t parse_unsigned(const std::string& token) {
    std::uint64_t value = 0;
    const auto end = token.data() + token.size();
    const auto parsed = std::from_chars(token.data(), end, value);
    require(parsed.ec == std::errc{} && parsed.ptr == end, "invalid integer header token");
    return value;
}

double parse_beta(const std::string& token) {
    require(token.find_first_not_of("0123456789.+-eE") == std::string::npos,
            "invalid beta header token");
    std::size_t consumed = 0;
    const double value = std::stod(token, &consumed);
    require(consumed == token.size() && std::isfinite(value), "invalid beta header value");
    return value;
}

Header read_header(std::ifstream& input) {
    std::string line;
    require(static_cast<bool>(std::getline(input, line)), "missing R491 header");
    for (const unsigned char character : line) {
        require(character >= 32 && character <= 126, "non-printable R491 header character");
    }
    std::istringstream stream(line);
    std::vector<std::string> tokens;
    for (std::string token; stream >> token;) {
        tokens.push_back(token);
    }
    require(tokens.size() == 9 && tokens[0] == "R491", "invalid R491 header format");
    const auto cell = parse_unsigned(tokens[1]);
    const auto dimension = parse_unsigned(tokens[2]);
    const auto replica = parse_unsigned(tokens[4]);
    require(cell < cells.size() && replica < 4, "cell or replica outside registration");
    const RegisteredCell expected = cells[cell];
    require(dimension == static_cast<std::uint64_t>(expected.dimension) &&
                parse_beta(tokens[3]) == expected.beta,
            "dimension or beta differs from the registered cell");
    require(parse_unsigned(tokens[5]) == 9491000000ULL + 10000 * cell + 100 * replica &&
                parse_unsigned(tokens[6]) == burn_updates &&
                parse_unsigned(tokens[7]) == frames_per_chain &&
                parse_unsigned(tokens[8]) == frame_stride,
            "seed, burn, frame count, or stride differs from registration");
    return {static_cast<int>(cell), expected.dimension, expected.beta, static_cast<int>(replica)};
}

void check_payload_size(std::ifstream& input, std::size_t frame_bytes) {
    const auto payload = input.tellg();
    require(payload != std::streampos(-1), "missing binary payload offset");
    input.seekg(0, std::ios::end);
    const auto end = input.tellg();
    require(end != std::streampos(-1) &&
                end - payload == static_cast<std::streamoff>(frame_bytes * frames_per_chain),
            "binary payload size differs from the exact registered frame layout");
    input.seekg(payload);
    require(static_cast<bool>(input), "cannot return to the binary payload");
}

double read_little_endian(const unsigned char* source) {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
                  "R491 requires IEEE754 binary64");
    std::uint64_t bits = 0;
    for (int byte = 0; byte < 8; ++byte) {
        bits |= static_cast<std::uint64_t>(source[byte]) << (8 * byte);
    }
    double value;
    std::memcpy(&value, &bits, sizeof(value));
    return value;
}

void decode_frame(const std::vector<unsigned char>& bytes, const Geometry& geometry,
                  std::vector<Quaternion>& field, int frame) {
    for (std::size_t index = 0; index < field.size(); ++index) {
        const unsigned char* data = bytes.data() + 32 * index;
        const Quaternion u{read_little_endian(data), read_little_endian(data + 8),
                           read_little_endian(data + 16), read_little_endian(data + 24)};
        const double norm2 = u.scalar * u.scalar + u.x * u.x + u.y * u.y + u.z * u.z;
        if (!std::isfinite(u.scalar) || !std::isfinite(u.x) || !std::isfinite(u.y) ||
            !std::isfinite(u.z) || std::abs(std::sqrt(norm2) - 1.0) > norm_tolerance) {
            throw std::runtime_error("nonfinite or nonunit quaternion at frame " +
                                     std::to_string(frame) + " link " + std::to_string(index));
        }
        if (geometry.links[index].kind != LinkKind::free &&
            (u.scalar != 1.0 || u.x != 0.0 || u.y != 0.0 || u.z != 0.0)) {
            throw std::runtime_error("fixed link differs from identity at frame " +
                                     std::to_string(frame) + " link " + std::to_string(index));
        }
        field[index] = u;
    }
}

struct Score {
    double score;
    double tangent;
    double correction;
    double scalar_squared;
    double scalar_fourth;
};

Score reduce_frame(const Header& header, const Geometry& geometry, const Harmonic& harmonic,
                   const std::vector<Quaternion>& field) {
    const Derivatives action = action_derivatives(field, geometry, harmonic);
    const double score = header.beta * action.first / std::sqrt(geometry.coarse_cells);
    const double tangent =
        header.beta * (action.second / geometry.coarse_cells - harmonic.classical_per_cell);
    const double correction = tangent - score * score;
    const double scalar = field[geometry.first_free].scalar;
    const double squared = scalar * scalar;
    require(std::isfinite(score) && std::isfinite(tangent) && std::isfinite(correction),
            "nonfinite score or tangent");
    if (header.beta == 0) {
        require(score == 0.0 && tangent == 0.0 && correction == 0.0,
                "beta-zero derivative fields must vanish exactly");
    }
    return {score, tangent, correction, squared, squared * squared};
}

void check_identity_control(const Geometry& geometry, const Harmonic& harmonic) {
    const Quaternion cross = Quaternion{0.0, 1.0, 0.0, 0.0} * Quaternion{0.0, 0.0, 1.0, 0.0};
    require(cross.scalar == 0.0 && cross.x == 0.0 && cross.y == 0.0 && cross.z == -1.0,
            "Pauli negative-cross convention control failed");
    const std::vector<Quaternion> unit_field(geometry.links.size(), identity);
    const Derivatives result = action_derivatives(unit_field, geometry, harmonic);
    require(result.first == 0.0 &&
                std::abs(result.second / geometry.coarse_cells -
                         harmonic.classical_per_cell) <= 1.0e-12,
            "quaternion derivatives fail the identity-field harmonic control");
}

void reduce_file(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    require(static_cast<bool>(input), "cannot open input file");
    const Header header = read_header(input);
    const Geometry geometry = make_geometry(header.dimension);
    std::vector<Quaternion> field(geometry.links.size());
    std::vector<unsigned char> bytes(32 * field.size());
    check_payload_size(input, bytes.size());

    const Harmonic harmonic = build_harmonic(geometry, header.dimension);
    check_identity_control(geometry, harmonic);
    std::vector<Score> scores;
    scores.reserve(frames_per_chain);
    for (int frame = 0; frame < frames_per_chain; ++frame) {
        input.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        require(input.gcount() == static_cast<std::streamsize>(bytes.size()), "truncated binary frame");
        decode_frame(bytes, geometry, field, frame);
        scores.push_back(reduce_frame(header, geometry, harmonic, field));
    }

    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (int frame = 0; frame < frames_per_chain; ++frame) {
        const Score& result = scores[frame];
        std::cout << "SCORE " << header.cell << ' ' << header.dimension << ' ' << header.beta
                  << ' ' << header.replica << ' ' << frame << ' ' << result.score << ' '
                  << result.tangent << ' ' << result.correction << ' ' << result.scalar_squared
                  << ' ' << result.scalar_fourth << '\n';
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: flat_fiber_quaternion RAW_FRAME_FILE\n";
        return 1;
    }
    try {
        reduce_file(argv[1]);
    } catch (const std::exception& error) {
        std::cerr << "R491 quaternion reader: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

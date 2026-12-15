// Primary modular reader for the R483a registration at 7af53fa5.
// The L=4 graph and fluctuation coefficients follow R483 at 11c2f78f.
// Build with c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic walsh_hessian.cpp.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Residue = std::int64_t;
using Vector = std::vector<Residue>;
using Site = std::array<int, 4>;

struct Field {
    Residue prime;

    Residue add(Residue a, Residue b) const {
        const Residue sum = a + b;
        return sum < prime ? sum : sum - prime;
    }

    Residue negate(Residue a) const {
        return a == 0 ? 0 : prime - a;
    }

    Residue subtract(Residue a, Residue b) const {
        return add(a, negate(b));
    }

    Residue multiply(Residue a, Residue b) const {
        return (a * b) % prime;
    }

    Residue signed_value(Residue value, int sign) const {
        return sign == 1 ? value : negate(value);
    }

    Residue inverse(Residue value) const {
        Residue result = 1;
        for (Residue exponent = prime - 2; exponent != 0; exponent /= 2) {
            if (exponent % 2 != 0) {
                result = multiply(result, value);
            }
            value = multiply(value, value);
        }
        return result;
    }
};

struct Matrix {
    int rows;
    int cols;
    Vector values;

    Matrix(int rows, int cols)
        : rows(rows), cols(cols), values(rows * cols, 0) {}

    Residue& operator()(int row, int col) {
        return values[row * cols + col];
    }

    Residue operator()(int row, int col) const {
        return values[row * cols + col];
    }
};

struct Inverse {
    Matrix matrix;
    Residue determinant;
};

Inverse invert(const Field& field, Matrix left, int character) {
    const int size = left.rows;
    Matrix right(size, size);
    for (int row = 0; row < size; ++row) {
        right(row, row) = 1;
    }
    Residue determinant = 1;
    for (int col = 0; col < size; ++col) {
        int pivot = col;
        while (pivot < size && left(pivot, col) == 0) {
            ++pivot;
        }
        if (pivot == size) {
            throw std::runtime_error("singular D0 Walsh block " + std::to_string(character));
        }
        if (pivot != col) {
            for (int j = 0; j < size; ++j) {
                std::swap(left(col, j), left(pivot, j));
                std::swap(right(col, j), right(pivot, j));
            }
            determinant = field.negate(determinant);
        }
        const Residue entry = left(col, col);
        determinant = field.multiply(determinant, entry);
        const Residue reciprocal = field.inverse(entry);
        for (int j = 0; j < size; ++j) {
            left(col, j) = field.multiply(left(col, j), reciprocal);
            right(col, j) = field.multiply(right(col, j), reciprocal);
        }
        for (int row = 0; row < size; ++row) {
            const Residue factor = left(row, col);
            if (row == col || factor == 0) {
                continue;
            }
            for (int j = 0; j < size; ++j) {
                left(row, j) =
                    field.subtract(left(row, j), field.multiply(factor, left(col, j)));
                right(row, j) =
                    field.subtract(right(row, j), field.multiply(factor, right(col, j)));
            }
        }
    }
    return {std::move(right), determinant};
}

Matrix multiply(const Field& field, const Matrix& left, const Matrix& right) {
    Matrix result(left.rows, right.cols);
    for (int row = 0; row < left.rows; ++row) {
        for (int inner = 0; inner < left.cols; ++inner) {
            const Residue coefficient = left(row, inner);
            if (coefficient == 0) {
                continue;
            }
            for (int col = 0; col < right.cols; ++col) {
                result(row, col) = field.add(
                    result(row, col), field.multiply(coefficient, right(inner, col)));
            }
        }
    }
    return result;
}

Residue product_trace(const Field& field, const Matrix& left, const Matrix& right) {
    Residue result = 0;
    for (int row = 0; row < left.rows; ++row) {
        for (int col = 0; col < left.cols; ++col) {
            result = field.add(result, field.multiply(left(row, col), right(col, row)));
        }
    }
    return result;
}

int walsh_sign(int character, int cell_offset) {
    int sign = 1;
    for (int bits = character & cell_offset; bits != 0; bits &= bits - 1) {
        sign = -sign;
    }
    return sign;
}

enum class LinkKind { forest, prescribed, free };

struct LinkType {
    LinkKind kind;
    int index;
};

struct OrientedLink {
    LinkType type;
    int cell_offset;
    int orientation;
};

using Plaquette = std::array<OrientedLink, 4>;

struct Geometry {
    int dimension;
    int cells;
    int free_types;
    std::vector<Plaquette> plaquettes;
};

OrientedLink make_link(const std::vector<LinkType>& types, int dimension,
                       const Site& site, int direction, int orientation) {
    int parity = 0;
    int cell_offset = 0;
    for (int axis = 0; axis < dimension; ++axis) {
        parity |= (site[axis] % 2) << axis;
        cell_offset |= ((site[axis] / 2) % 2) << axis;
    }
    return {types[parity * dimension + direction], cell_offset, orientation};
}

Geometry make_geometry(int dimension) {
    const int cells = 1 << dimension;
    std::vector<LinkType> types;
    int forest_links = 0;
    int prescribed_links = 0;
    int free_links = 0;
    for (int parity = 0; parity < cells; ++parity) {
        for (int direction = 0; direction < dimension; ++direction) {
            const int bit = 1 << direction;
            // This positive edge goes from the parent to the child whose
            // first nonzero parity bit is direction.
            if ((parity & bit) == 0 && (parity & (bit - 1)) == 0) {
                types.push_back({LinkKind::forest, -1});
                ++forest_links;
            } else if (parity == bit) {
                types.push_back({LinkKind::prescribed, direction});
                ++prescribed_links;
            } else {
                types.push_back({LinkKind::free, free_links});
                ++free_links;
            }
        }
    }
    if (forest_links != cells - 1 || prescribed_links != dimension ||
        free_links != (dimension - 1) * (cells - 1)) {
        throw std::runtime_error("unexpected forest or prescribed-link count");
    }

    Geometry geometry{dimension, cells, free_links, {}};
    for (int parity = 0; parity < cells; ++parity) {
        Site site{};
        for (int axis = 0; axis < dimension; ++axis) {
            site[axis] = (parity >> axis) & 1;
        }
        for (int mu = 0; mu < dimension; ++mu) {
            Site next_mu = site;
            ++next_mu[mu];
            for (int nu = mu + 1; nu < dimension; ++nu) {
                Site next_nu = site;
                ++next_nu[nu];
                geometry.plaquettes.push_back({
                    make_link(types, dimension, site, mu, 1),
                    make_link(types, dimension, next_mu, nu, 1),
                    make_link(types, dimension, next_nu, mu, -1),
                    make_link(types, dimension, site, nu, -1),
                });
            }
        }
    }
    return geometry;
}

struct CurlBlocks {
    Matrix free;
    Matrix prescribed;
};

CurlBlocks make_curl(const Field& field, const Geometry& geometry, int character) {
    const int faces = static_cast<int>(geometry.plaquettes.size());
    CurlBlocks curl{Matrix(faces, geometry.free_types), Matrix(faces, geometry.dimension)};
    for (int row = 0; row < faces; ++row) {
        for (const OrientedLink& link : geometry.plaquettes[row]) {
            if (link.type.kind == LinkKind::forest) {
                continue;
            }
            Matrix& block = link.type.kind == LinkKind::free ? curl.free : curl.prescribed;
            const int sign = link.orientation * walsh_sign(character, link.cell_offset);
            Residue& entry = block(row, link.type.index);
            entry = field.add(entry, field.signed_value(1, sign));
        }
    }
    return curl;
}

Matrix normal_matrix(const Field& field, const Matrix& curl) {
    Matrix normal(curl.cols, curl.cols);
    for (int row = 0; row < curl.rows; ++row) {
        for (int j = 0; j < curl.cols; ++j) {
            if (curl(row, j) == 0) {
                continue;
            }
            for (int k = 0; k < curl.cols; ++k) {
                normal(j, k) = field.add(normal(j, k), field.multiply(curl(row, j), curl(row, k)));
            }
        }
    }
    return normal;
}

struct Sector {
    CurlBlocks curl;
    Matrix inverse;
};

struct Base {
    std::vector<Sector> sectors;
    Residue determinant = 1;
};

Base make_base(const Field& field, const Geometry& geometry) {
    Base base;
    for (int character = 0; character < geometry.cells; ++character) {
        CurlBlocks curl = make_curl(field, geometry, character);
        Inverse inverse = invert(field, normal_matrix(field, curl.free), character);
        base.determinant = field.multiply(base.determinant, inverse.determinant);
        base.sectors.push_back({std::move(curl), std::move(inverse.matrix)});
    }
    return base;
}

Vector harmonic_extension(const Field& field, const Sector& sector, int direction) {
    const Matrix& curl = sector.curl.free;
    Vector right(curl.cols);
    for (int row = 0; row < curl.rows; ++row) {
        const Residue prescribed = sector.curl.prescribed(row, direction);
        if (prescribed == 0) {
            continue;
        }
        for (int col = 0; col < curl.cols; ++col) {
            right[col] = field.subtract(right[col], field.multiply(curl(row, col), prescribed));
        }
    }
    Vector solution(curl.cols);
    for (int row = 0; row < curl.cols; ++row) {
        for (int col = 0; col < curl.cols; ++col) {
            solution[row] =
                field.add(solution[row], field.multiply(sector.inverse(row, col), right[col]));
        }
    }
    return solution;
}

struct FaceAngles {
    std::array<Residue, 4> alpha{};
    Residue theta = 0;
};

FaceAngles face_angles(const Field& field, const Plaquette& face, const Vector& harmonic,
                       int character, int direction) {
    FaceAngles angles;
    for (int j = 0; j < 4; ++j) {
        const OrientedLink& link = face[j];
        Residue angle = 0;
        if (link.type.kind == LinkKind::free) {
            angle = harmonic[link.type.index];
        } else if (link.type.kind == LinkKind::prescribed && link.type.index == direction) {
            angle = 1;
        }
        angle = field.signed_value(angle, walsh_sign(character, link.cell_offset));
        // Before a backward fluctuation, its own inverse background
        // has already passed into the plaquette prefix.
        angles.alpha[j] = angles.theta;
        if (link.orientation == -1) {
            angles.alpha[j] = field.subtract(angles.alpha[j], angle);
        }
        angles.theta = field.add(angles.theta, field.signed_value(angle, link.orientation));
    }
    return angles;
}

struct HessianBlocks {
    Matrix longitudinal;
    Matrix transverse;
    Matrix phase;

    explicit HessianBlocks(int size)
        : longitudinal(size, size), transverse(size, size), phase(size, size) {}
};

void add_block_entry(const Field& field, HessianBlocks& block, const OrientedLink& row,
                     const OrientedLink& col, int input, int output, Residue z_longitudinal,
                     Residue z_transverse, Residue phase) {
    const int r = row.type.index;
    const int c = col.type.index;
    // Project from the column's input character to the row character.
    // Only the first derivative carries the source character.
    const int input_sign = walsh_sign(input, col.cell_offset);
    const int diagonal_sector_sign = input_sign * walsh_sign(input, row.cell_offset);
    const int mixed_sector_sign = input_sign * walsh_sign(output, row.cell_offset);
    block.longitudinal(r, c) = field.add(
        block.longitudinal(r, c), field.signed_value(z_longitudinal, diagonal_sector_sign));
    block.transverse(r, c) = field.add(
        block.transverse(r, c), field.signed_value(z_transverse, diagonal_sector_sign));
    block.phase(r, c) = field.add(
        block.phase(r, c), field.signed_value(phase, mixed_sector_sign));
}

void add_face(const Field& field, const Plaquette& face, const FaceAngles& angles,
              int source_character, std::vector<HessianBlocks>& blocks) {
    const Residue minus_theta_squared = field.negate(field.multiply(angles.theta, angles.theta));
    for (int j = 0; j < 4; ++j) {
        if (face[j].type.kind != LinkKind::free) {
            continue;
        }
        for (int k = j; k < 4; ++k) {
            if (face[k].type.kind != LinkKind::free) {
                continue;
            }
            const int orientation = face[j].orientation * face[k].orientation;
            const Residue z_longitudinal = field.signed_value(minus_theta_squared, orientation);
            Residue z_transverse = minus_theta_squared;
            Residue phase = 0;
            if (j != k) {
                const Residue difference = field.subtract(angles.alpha[k], angles.alpha[j]);
                const Residue angle = field.subtract(field.add(difference, difference), angles.theta);
                z_transverse =
                    field.signed_value(field.negate(field.multiply(angle, angle)), orientation);
                phase = field.signed_value(angle, orientation);
            }
            for (int input = 0; input < static_cast<int>(blocks.size()); ++input) {
                const int output = input ^ source_character;
                add_block_entry(field, blocks[input], face[j], face[k], input, output,
                                z_longitudinal, z_transverse, phase);
                if (j != k) {
                    add_block_entry(field, blocks[input], face[k], face[j], input, output,
                                    z_longitudinal, z_transverse, field.negate(phase));
                }
            }
        }
    }
}

struct Result {
    Residue classical = 0;
    Residue longitudinal = 0;
    Residue transverse = 0;
    Residue phase = 0;
    Residue total = 0;
};

Result solve(const Field& field, const Geometry& geometry, const Base& base,
             int source_character, int direction) {
    const Vector harmonic =
        harmonic_extension(field, base.sectors[source_character], direction);
    std::vector<HessianBlocks> blocks;
    for (int character = 0; character < geometry.cells; ++character) {
        blocks.emplace_back(geometry.free_types);
    }

    Result result;
    for (const Plaquette& face : geometry.plaquettes) {
        const FaceAngles angles = face_angles(field, face, harmonic, source_character, direction);
        result.classical = field.add(result.classical, field.multiply(angles.theta, angles.theta));
        add_face(field, face, angles, source_character, blocks);
    }
    // The character has squared norm one at each cell, while the
    // face list contains just one cell's representatives.
    result.classical = field.multiply(result.classical, geometry.cells);

    std::vector<Matrix> weighted_phase;
    for (int input = 0; input < geometry.cells; ++input) {
        const int output = input ^ source_character;
        const Matrix& phase = blocks[input].phase;
        const Matrix& reverse = blocks[output].phase;
        for (int row = 0; row < phase.rows; ++row) {
            for (int col = 0; col < phase.cols; ++col) {
                if (phase(row, col) != field.negate(reverse(col, row))) {
                    throw std::runtime_error("phase blocks fail the negative-transpose check");
                }
            }
        }
        const Matrix& inverse = base.sectors[input].inverse;
        result.longitudinal =
            field.add(result.longitudinal, product_trace(field, inverse, blocks[input].longitudinal));
        result.transverse =
            field.add(result.transverse, product_trace(field, inverse, blocks[input].transverse));
        weighted_phase.push_back(multiply(field, base.sectors[output].inverse, phase));
    }
    result.longitudinal = field.multiply(result.longitudinal, field.inverse(2));
    // Each weighted phase block maps the input to its shifted character.
    // Pair it with the return block to close the full trace.
    for (int input = 0; input < geometry.cells; ++input) {
        const int output = input ^ source_character;
        result.phase =
            field.add(result.phase, product_trace(field, weighted_phase[output], weighted_phase[input]));
    }
    result.total = field.add(field.add(result.longitudinal, result.transverse), result.phase);
    return result;
}

void validate_controls(const Field& field, int dimension, int character, int direction,
                       const Result& result) {
    if (character == 1 && direction == 0 && (result.classical != 0 || result.total != 0)) {
        throw std::runtime_error("coarse gradient must give zero classical and total terms");
    }
    if (dimension == 2 && direction == 1) {
        const Residue expected = field.negate(field.multiply(13, field.inverse(2)));
        if (result.classical != 4 || result.total != expected) {
            throw std::runtime_error("two-dimensional disk control failed at q=" +
                                     std::to_string(character));
        }
    }
}

bool run_field(Residue prime, int dimension) {
    const Field field{prime};
    try {
        const Geometry geometry = make_geometry(dimension);
        const Base base = make_base(field, geometry);
        std::vector<std::pair<int, int>> keys{{1, 0}, {1, 1}, {3, 1}, {geometry.cells - 1, 1}};
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());

        std::vector<Result> results;
        for (const auto& [character, direction] : keys) {
            Result result = solve(field, geometry, base, character, direction);
            validate_controls(field, dimension, character, direction, result);
            results.push_back(result);
        }
        std::cout << "DET " << prime << ' ' << dimension << ' ' << base.determinant << '\n';
        for (std::size_t key = 0; key < keys.size(); ++key) {
            const auto [character, direction] = keys[key];
            const Result& result = results[key];
            std::cout << "HESS " << prime << ' ' << dimension << ' ' << character << ' ' << direction
                      << ' ' << result.classical << ' ' << result.longitudinal << ' '
                      << result.transverse << ' ' << result.phase << ' ' << result.total << '\n';
        }
    } catch (const std::runtime_error& error) {
        std::cerr << "R483a p=" << prime << " d=" << dimension << ": " << error.what() << '\n';
        return false;
    }
    return true;
}

}  // namespace

int main() {
    bool success = true;
    for (Residue prime : {998244353LL, 1000000007LL, 1000000009LL}) {
        for (int dimension : {2, 3, 4}) {
            if (!run_field(prime, dimension)) {
                success = false;
            }
        }
    }
    return success ? 0 : 1;
}

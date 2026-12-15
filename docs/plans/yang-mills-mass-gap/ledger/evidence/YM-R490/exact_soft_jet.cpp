#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Matrix = std::vector<Word>;
using Series = std::array<Matrix, 3>;

constexpr std::array<Word, 3> primes{{469'762'049, 998'244'353, 1'004'535'809}};
constexpr std::array<int, 2> dimensions{{2, 4}};
constexpr std::array<const char*, 5> components{{
    "classical", "longitudinal", "transverse", "phase", "total",
}};
constexpr int jet_order = 3;
constexpr int dot_chunk = 16;
constexpr int wave_axis = 0;
constexpr int source_direction = 1;
static_assert(static_cast<Wide>(dot_chunk) * (primes.back() - 1) * (primes.back() - 1) <=
              std::numeric_limits<Wide>::max() - primes.back());

struct Field {
    Word p;

    Word add(Word a, Word b) const
    {
        const Word sum = a + b;
        return sum >= p ? sum - p : sum;
    }

    Word sub(Word a, Word b) const
    {
        return a >= b ? a - b : a + p - b;
    }

    Word signed_word(int x) const
    {
        return x >= 0 ? static_cast<Word>(x) : p - static_cast<Word>(-x);
    }

    Word mul(Word a, Word b) const
    {
        return static_cast<Word>(static_cast<Wide>(a) * b % p);
    }

    Word power(Word a, Word exponent) const
    {
        Word result = 1;
        while (exponent != 0) {
            if ((exponent & 1u) != 0) {
                result = mul(result, a);
            }
            exponent >>= 1;
            if (exponent != 0) {
                a = mul(a, a);
            }
        }
        return result;
    }

    Word inv(Word value) const
    {
        if (value == 0) {
            throw std::runtime_error("attempted to invert zero in the residue field");
        }
        return power(value, p - 2);
    }
};

using Jet = std::array<Word, jet_order>;

Jet add(const Field& field, const Jet& a, const Jet& b)
{
    return {field.add(a[0], b[0]), field.add(a[1], b[1]), field.add(a[2], b[2])};
}

Jet subtract(const Field& field, const Jet& a, const Jet& b)
{
    return {field.sub(a[0], b[0]), field.sub(a[1], b[1]), field.sub(a[2], b[2])};
}

Jet scale(const Field& field, const Jet& a, Word value)
{
    return {field.mul(a[0], value), field.mul(a[1], value), field.mul(a[2], value)};
}

Jet multiply(const Field& field, const Jet& a, const Jet& b)
{
    const Word constant = field.mul(a[0], b[0]);
    const Word linear = field.add(field.mul(a[0], b[1]), field.mul(a[1], b[0]));
    const Word quadratic = field.add(
        field.add(field.mul(a[0], b[2]), field.mul(a[1], b[1])), field.mul(a[2], b[0]));
    return {constant, linear, quadratic};
}

Jet negative_pulse(const Field& field, const Jet& a)
{
    // x -> x^{-1} sends u to -u + u^2 modulo u^3.
    return {a[0], field.sub(0, a[1]), field.add(a[1], a[2])};
}

Jet x_power(const Field& field, int exponent)
{
    return {1, field.signed_word(exponent), field.signed_word(exponent * (exponent - 1) / 2)};
}

Jet entry(const Series& matrix, int index)
{
    return {matrix[0][index], matrix[1][index], matrix[2][index]};
}

void add_entry(const Field& field, Series& matrix, int index, const Jet& value)
{
    for (int k = 0; k < jet_order; ++k) {
        matrix[k][index] = field.add(matrix[k][index], value[k]);
    }
}

class Algebra {
public:
    Algebra(Field field, int dim) : field_(field), dim_(dim), square_(dim * dim)
    {
    }

    Series zero() const
    {
        return {empty(), empty(), empty()};
    }

    Matrix product(const Matrix& left, const Matrix& right) const
    {
        Matrix result = empty();
        Matrix transpose = empty();
        for (int i = 0; i < dim_; ++i) {
            for (int j = 0; j < dim_; ++j) {
                transpose[j * dim_ + i] = right[i * dim_ + j];
            }
        }
        for (int i = 0; i < dim_; ++i) {
            const Word* a = left.data() + i * dim_;
            for (int j = 0; j < dim_; ++j) {
                const Word* b = transpose.data() + j * dim_;
                Wide sum = 0;
                int k = 0;
                for (; k + dot_chunk <= dim_; k += dot_chunk) {
                    for (int l = 0; l < dot_chunk; ++l) {
                        sum += static_cast<Wide>(a[k + l]) * b[k + l];
                    }
                    sum %= field_.p;
                }
                for (; k < dim_; ++k) {
                    sum += static_cast<Wide>(a[k]) * b[k];
                }
                result[i * dim_ + j] = static_cast<Word>(sum % field_.p);
            }
        }
        return result;
    }

    Series product(const Series& left, const Series& right) const
    {
        Series result = zero();
        for (int k = 0; k < jet_order; ++k) {
            for (int i = 0; i <= k; ++i) {
                sum_into(result[k], product(left[i], right[k - i]));
            }
        }
        return result;
    }

    Series base_left(const Matrix& left, const Series& right) const
    {
        return {product(left, right[0]), product(left, right[1]), product(left, right[2])};
    }

    Series base_right(const Series& left, const Matrix& right) const
    {
        return {product(left[0], right), product(left[1], right), product(left[2], right)};
    }

    Jet trace_product(const Series& left, const Series& right) const
    {
        Jet result{};
        for (int row = 0; row < dim_; ++row) {
            for (int col = 0; col < dim_; ++col) {
                result = add(field_, result, multiply(field_, entry(left, row * dim_ + col),
                                                      entry(right, col * dim_ + row)));
            }
        }
        return result;
    }

    Series inverse(const Series& h) const
    {
        Series g = zero();
        g[0] = base_inverse(h[0]);
        if (product(h[0], g[0]) != identity()) {
            throw std::runtime_error("constant inverse has a nonzero residual");
        }
        const Matrix rhs1 = product(h[1], g[0]);
        g[1] = negative(product(g[0], rhs1));
        Matrix residual1 = product(h[0], g[1]);
        sum_into(residual1, rhs1);
        if (residual1 != empty()) {
            throw std::runtime_error("linear inverse has a nonzero residual");
        }

        Matrix rhs2 = product(h[1], g[1]);
        sum_into(rhs2, product(h[2], g[0]));
        g[2] = negative(product(g[0], rhs2));
        Matrix residual2 = product(h[0], g[2]);
        sum_into(residual2, rhs2);
        if (residual2 != empty()) {
            throw std::runtime_error("quadratic inverse has a nonzero residual");
        }
        return g;
    }

private:
    Matrix empty() const
    {
        return Matrix(static_cast<std::size_t>(square_));
    }

    Matrix identity() const
    {
        Matrix result = empty();
        for (int i = 0; i < dim_; ++i) {
            result[i * dim_ + i] = 1;
        }
        return result;
    }

    void sum_into(Matrix& sum, const Matrix& term) const
    {
        for (int i = 0; i < square_; ++i) {
            sum[i] = field_.add(sum[i], term[i]);
        }
    }

    Matrix negative(Matrix matrix) const
    {
        for (Word& value : matrix) {
            value = field_.sub(0, value);
        }
        return matrix;
    }

    Matrix base_inverse(Matrix left) const
    {
        Matrix right = identity();
        for (int col = 0; col < dim_; ++col) {
            int pivot = col;
            while (pivot < dim_ && left[pivot * dim_ + col] == 0) {
                ++pivot;
            }
            if (pivot == dim_) {
                throw std::runtime_error("Wilson curl square is singular in a registered field");
            }
            if (pivot != col) {
                std::swap_ranges(left.data() + col * dim_, left.data() + (col + 1) * dim_,
                                 left.data() + pivot * dim_);
                std::swap_ranges(right.data() + col * dim_, right.data() + (col + 1) * dim_,
                                 right.data() + pivot * dim_);
            }
            const Word factor = field_.inv(left[col * dim_ + col]);
            for (int j = 0; j < dim_; ++j) {
                left[col * dim_ + j] = field_.mul(left[col * dim_ + j], factor);
                right[col * dim_ + j] = field_.mul(right[col * dim_ + j], factor);
            }
            for (int i = 0; i < dim_; ++i) {
                if (i == col) {
                    continue;
                }
                const Word coefficient = left[i * dim_ + col];
                if (coefficient != 0) {
                    for (int j = 0; j < dim_; ++j) {
                        left[i * dim_ + j] =
                            field_.sub(left[i * dim_ + j], field_.mul(coefficient, left[col * dim_ + j]));
                        right[i * dim_ + j] =
                            field_.sub(right[i * dim_ + j], field_.mul(coefficient, right[col * dim_ + j]));
                    }
                }
            }
        }
        return right;
    }

    Field field_;
    int dim_;
    int square_;
};

using Coordinate = std::array<int, 4>;

struct LinkType {
    int free;
    int prescribed;
};

struct PathLink {
    LinkType type;
    int shift;
    int sign;
};

using Plaquette = std::array<PathLink, 4>;

struct Geometry {
    int d;
    int dim;
    std::vector<Plaquette> plaquettes;
};

PathLink take_step(Coordinate& cursor, int axis, int sign, int d,
                   const std::vector<LinkType>& types)
{
    Coordinate base = cursor;
    if (sign < 0) {
        --base[axis];
    }
    cursor[axis] += sign;
    int parity = 0;
    int shift = 0;
    for (int a = 0; a < d; ++a) {
        if (base[a] < 0 || base[a] > 2) {
            throw std::logic_error("positive edge base outside the plaquette lift");
        }
        parity |= (base[a] & 1) << a;
        if (base[a] == 2) {
            if (shift != 0) {
                throw std::logic_error("edge base crosses two coarse coordinates");
            }
            shift = a + 1;
        }
    }
    return {types[parity * d + axis], shift, sign};
}

Geometry geometry(int d)
{
    const int sites = 1 << d;
    Geometry result{d, 0, {}};
    std::vector<LinkType> types(static_cast<std::size_t>(sites * d), {-1, -1});
    for (int parity = 0; parity < sites; ++parity) {
        for (int mu = 0; mu < d; ++mu) {
            auto& type = types[parity * d + mu];
            const int lower_and_self = (1 << (mu + 1)) - 1;
            if (parity == (1 << mu)) {
                type.prescribed = mu;
            } else if ((parity & lower_and_self) != 0) {
                type.free = result.dim++;
            }
        }
    }
    if (result.dim != (d - 1) * (sites - 1)) {
        throw std::logic_error("wrong number of forest-restricted Wilson types");
    }
    for (int parity = 0; parity < sites; ++parity) {
        Coordinate start{};
        for (int a = 0; a < d; ++a) {
            start[a] = (parity >> a) & 1;
        }
        for (int mu = 0; mu < d; ++mu) {
            for (int nu = mu + 1; nu < d; ++nu) {
                Coordinate cursor = start;
                const Plaquette plaque{{
                    take_step(cursor, mu, 1, d, types),
                    take_step(cursor, nu, 1, d, types),
                    take_step(cursor, mu, -1, d, types),
                    take_step(cursor, nu, -1, d, types),
                }};
                if (cursor != start) {
                    throw std::logic_error("oriented Wilson plaquette did not close");
                }
                result.plaquettes.push_back(plaque);
            }
        }
    }
    return result;
}

struct Momentum {
    std::array<Word, 5> positive;
    std::array<Word, 5> negative;
};

std::vector<Word> roots(const Field& field, int n)
{
    const auto size = static_cast<Word>(n);
    if ((field.p - 1) % size != 0) {
        throw std::runtime_error("registered field does not contain the requested roots");
    }
    const Word root = field.power(3, (field.p - 1) / size);
    std::vector<Word> result(static_cast<std::size_t>(n));
    result[0] = 1;
    for (int j = 1; j < n; ++j) {
        result[j] = field.mul(result[j - 1], root);
        if (result[j] == 1) {
            throw std::runtime_error("generator has a short cycle in a registered field");
        }
    }
    if (field.mul(result.back(), root) != 1) {
        throw std::runtime_error("generator does not close the registered root cycle");
    }
    return result;
}

Momentum momentum(int point, int d, const std::vector<Word>& ring)
{
    const int n = static_cast<int>(ring.size());
    Momentum result{};
    result.positive.fill(1);
    result.negative.fill(1);
    for (int axis = d - 1; axis >= 0; --axis) {
        const int k = point % n;
        point /= n;
        result.positive[axis + 1] = ring[k];
        result.negative[axis + 1] = ring[(n - k) % n];
    }
    return result;
}

int external_shift(const PathLink& link)
{
    return link.shift == wave_axis + 1 ? 1 : 0;
}

Word internal_phase(const Field& field, const Momentum& p, const PathLink& row,
                    const PathLink& col)
{
    return field.mul(p.negative[row.shift], p.positive[col.shift]);
}

Series shifted_square(const Field& field, const Geometry& shape, const Algebra& algebra,
                      const Momentum& p)
{
    Series h = algebra.zero();
    for (const auto& plaque : shape.plaquettes) {
        for (const auto& row : plaque) {
            if (row.type.free < 0) {
                continue;
            }
            for (const auto& col : plaque) {
                if (col.type.free < 0) {
                    continue;
                }
                const int q_shift = external_shift(col) - external_shift(row);
                const Word root_factor = internal_phase(field, p, row, col);
                const auto signed_phase = field.mul(root_factor,
                                                    field.signed_word(row.sign * col.sign));
                const auto value = scale(field, x_power(field, q_shift), signed_phase);
                add_entry(field, h, row.type.free * shape.dim + col.type.free, value);
            }
        }
    }
    return h;
}

struct PlaquetteResponse {
    Jet theta;
    std::array<Jet, 4> alpha;
};

PlaquetteResponse response_in_order(const Field& field, const Plaquette& plaque,
                                    const std::array<Jet, 4>& values, int start)
{
    PlaquetteResponse result{};
    Jet prefix{};
    for (int t = 0; t < 4; ++t) {
        const int j = (start + t) % 4;
        result.alpha[j] = plaque[j].sign < 0 ? subtract(field, prefix, values[j]) : prefix;
        prefix = add(field, prefix, scale(field, values[j], field.signed_word(plaque[j].sign)));
    }
    result.theta = prefix;
    return result;
}

Jet oriented_ell(const Field& field, const PlaquetteResponse& response, int row, int col,
                 int start)
{
    if (row == col) {
        return {};
    }
    const int row_order = (row + 4 - start) % 4;
    const int col_order = (col + 4 - start) % 4;
    const bool forward = row_order < col_order;
    const int first = forward ? row : col;
    const int last = forward ? col : row;
    const Jet ell = subtract(field, scale(field, subtract(field, response.alpha[last],
                                                          response.alpha[first]), 2),
                             response.theta);
    return forward ? ell : scale(field, ell, field.p - 1);
}

struct External {
    Jet classical;
    std::vector<PlaquetteResponse> plaques;
};

External external_response(const Field& field, const Geometry& shape, const Algebra& algebra)
{
    Momentum origin{};
    origin.positive.fill(1);
    origin.negative.fill(1);
    const auto inverse = algebra.inverse(shifted_square(field, shape, algebra, origin));
    std::vector<Jet> rhs(static_cast<std::size_t>(shape.dim));
    for (const auto& plaque : shape.plaquettes) {
        Jet prescribed{};
        for (const auto& link : plaque) {
            if (link.type.prescribed == source_direction) {
                prescribed = add(field, prescribed, scale(field, x_power(field, external_shift(link)),
                                                          field.signed_word(link.sign)));
            }
        }
        for (const auto& link : plaque) {
            if (link.type.free >= 0) {
                const Jet adjoint = scale(field, x_power(field, -external_shift(link)),
                                          field.signed_word(link.sign));
                rhs[link.type.free] = subtract(field, rhs[link.type.free],
                                                multiply(field, adjoint, prescribed));
            }
        }
    }

    std::vector<Jet> free_angles(rhs.size());
    for (int row = 0; row < shape.dim; ++row) {
        for (int col = 0; col < shape.dim; ++col) {
            const Jet lhs = entry(inverse, row * shape.dim + col);
            free_angles[row] = add(field, free_angles[row], multiply(field, lhs, rhs[col]));
        }
    }

    External result{};
    result.plaques.reserve(shape.plaquettes.size());
    std::vector<Jet> residual(static_cast<std::size_t>(shape.dim));
    for (const auto& plaque : shape.plaquettes) {
        std::array<Jet, 4> phased{};
        for (int j = 0; j < 4; ++j) {
            const auto& link = plaque[j];
            const Jet local = link.type.free >= 0 ? free_angles[link.type.free] :
                              Jet{link.type.prescribed == source_direction ? Word{1} : Word{0}, 0, 0};
            phased[j] = multiply(field, x_power(field, external_shift(link)), local);
        }
        const auto mark = response_in_order(field, plaque, phased, 0);
        for (int j = 0; j < 4; ++j) {
            const auto& link = plaque[j];
            if (link.type.free >= 0) {
                const Jet adjoint = scale(field, x_power(field, -external_shift(link)),
                                          field.signed_word(link.sign));
                residual[link.type.free] = add(field, residual[link.type.free],
                                               multiply(field, adjoint, mark.theta));
            }
        }
        for (int start = 1; start < 4; ++start) {
            const auto shifted = response_in_order(field, plaque, phased, start);
            if (shifted.theta != mark.theta) {
                throw std::runtime_error("cyclic plaquette relabeling changed its angle");
            }
            for (int j = 0; j < 4; ++j) {
                for (int k = 0; k < 4; ++k) {
                    if (oriented_ell(field, shifted, j, k, start) !=
                        oriented_ell(field, mark, j, k, 0)) {
                        throw std::runtime_error("cyclic plaquette relabeling changed its first response");
                    }
                }
            }
        }
        result.classical = add(field, result.classical,
                               multiply(field, mark.theta, negative_pulse(field, mark.theta)));
        result.plaques.push_back(mark);
    }
    if (std::any_of(residual.begin(), residual.end(), [](const Jet& x) { return x != Jet{}; })) {
        throw std::runtime_error("source harmonic continuation has a nonzero field residual");
    }
    return result;
}

struct Term {
    int index;
    int transpose;
    int left_shift;
    int right_shift;
    Jet longitudinal;
    Jet transverse;
    Jet first;
    Jet reversed_shifted;
};

std::vector<Term> response_terms(const Field& field, const Geometry& shape,
                                 const External& external)
{
    std::vector<Term> result;
    for (std::size_t p = 0; p < shape.plaquettes.size(); ++p) {
        const auto& plaque = shape.plaquettes[p];
        const auto& mark = external.plaques[p];
        const Jet theta_norm = multiply(field, mark.theta, negative_pulse(field, mark.theta));
        for (int j = 0; j < 4; ++j) {
            const auto& left = plaque[j];
            if (left.type.free < 0) {
                continue;
            }
            for (int k = 0; k < 4; ++k) {
                const auto& right = plaque[k];
                if (right.type.free < 0) {
                    continue;
                }
                const Word sign = field.signed_word(left.sign * right.sign);
                const Word minus_sign = field.sub(0, sign);
                const Jet ell = oriented_ell(field, mark, j, k, 0);
                const Jet ell_norm = multiply(field, ell, negative_pulse(field, ell));
                const Jet longitudinal = scale(field, theta_norm, minus_sign);
                const Jet transverse = scale(field, j == k ? theta_norm : ell_norm, minus_sign);
                const Jet signed_ell = scale(field, ell, sign);
                const Jet first = multiply(field, signed_ell, x_power(field, -external_shift(left)));
                // M(-q,p+q) combines x^(r_k-r_j) with x^r_j.
                const Jet reversed = multiply(field, negative_pulse(field, signed_ell),
                                              x_power(field, external_shift(right)));
                result.push_back({
                    left.type.free * shape.dim + right.type.free,
                    right.type.free * shape.dim + left.type.free,
                    left.shift, right.shift,
                    longitudinal, transverse, first, reversed,
                });
            }
        }
    }
    return result;
}

struct Response {
    Jet longitudinal;
    Jet transverse;
    Jet phase;
};

Response momentum_response(const Field& field, const Geometry& shape, const Algebra& algebra,
                           const Momentum& p, const std::vector<Term>& terms, bool cyclic_check)
{
    const Series plus_inverse = algebra.inverse(shifted_square(field, shape, algebra, p));
    const Matrix& base_inverse = plus_inverse[0];
    Series first = algebra.zero();
    Series adjoint = algebra.zero();
    Series opposite = algebra.zero();
    Response response{};
    for (const auto& term : terms) {
        const Word phase = field.mul(p.negative[term.left_shift], p.positive[term.right_shift]);
        const Word inverse_phase = field.mul(p.positive[term.left_shift],
                                             p.negative[term.right_shift]);
        add_entry(field, first, term.index, scale(field, term.first, phase));
        add_entry(field, adjoint, term.transpose, scale(field, negative_pulse(field, term.first),
                                                        inverse_phase));
        add_entry(field, opposite, term.index, scale(field, term.reversed_shifted, phase));
        const Word trace = field.mul(phase, base_inverse[term.transpose]);
        response.longitudinal = add(field, response.longitudinal,
                                    scale(field, term.longitudinal, trace));
        response.transverse = add(field, response.transverse, scale(field, term.transverse, trace));
    }
    for (int k = 0; k < jet_order; ++k) {
        for (std::size_t index = 0; index < adjoint[k].size(); ++index) {
            if (field.add(adjoint[k][index], opposite[k][index]) != 0) {
                throw std::runtime_error("formal adjoint is not the negative shifted pulse");
            }
        }
    }

    const Series first_product = algebra.product(plus_inverse, first);
    const Series second_product = algebra.base_left(base_inverse, adjoint);
    const Jet phase_trace = algebra.trace_product(first_product, second_product);
    if (cyclic_check) {
        const auto left = algebra.product(adjoint, plus_inverse);
        const auto right = algebra.base_right(first, base_inverse);
        if (algebra.trace_product(left, right) != phase_trace) {
            throw std::runtime_error("cyclic phase trace identity failed");
        }
    }
    response.phase = scale(field, phase_trace, field.p - 1);
    return response;
}

using Results = std::array<Jet, components.size()>;

Results run_mesh(const Field& field, int d, int n)
{
    const Geometry shape = geometry(d);
    const Algebra algebra(field, shape.dim);
    const auto external = external_response(field, shape, algebra);
    const auto terms = response_terms(field, shape, external);
    const auto ring = roots(field, n);
    int points = 1;
    for (int a = 0; a < d; ++a) {
        points *= n;
    }

    Response mixed{};
    for (int point = 0; point < points; ++point) {
        const auto p = momentum(point, d, ring);
        const auto row = momentum_response(field, shape, algebra, p, terms,
                                           point == 0 || point + 1 == points);
        mixed.longitudinal = add(field, mixed.longitudinal, row.longitudinal);
        mixed.transverse = add(field, mixed.transverse, row.transverse);
        mixed.phase = add(field, mixed.phase, row.phase);
    }
    const Word average = field.inv(static_cast<Word>(points));
    const Jet longitudinal = scale(field, mixed.longitudinal, field.mul(average, field.inv(2)));
    const Jet transverse = scale(field, mixed.transverse, average);
    const Jet phase = scale(field, mixed.phase, average);
    const Jet total = add(field, add(field, longitudinal, transverse), phase);
    return {external.classical, longitudinal, transverse, phase, total};
}

bool gates(const Field& field, int d, int n, const Results& result)
{
    const Word classical_expected = field.sub(0, field.inv(field.power(2, static_cast<Word>(4 - d))));
    const Jet& total = result.back();
    const bool classical_good = result.front() == Jet{0, 0, classical_expected};
    const bool even_total = total[1] == 0;
    const Word disk_coefficient = field.mul(13, field.inv(32));
    const bool disk_good = d != 2 || total == Jet{0, 0, disk_coefficient};
    if (!classical_good || !even_total || !disk_good) {
        std::cerr << "R490 prediction discrepancy p " << field.p << " d " << d << " n " << n
                  << " classical_ok " << classical_good << " even_total_ok " << even_total
                  << " disk_ok " << disk_good << '\n';
    }
    std::cerr << "SOFT " << field.p << ' ' << d << ' ' << n << ' ' << field.sub(0, total[2]) << '\n';
    return classical_good && even_total && disk_good;
}

bool emit_mesh(std::ostream& output, const Field& field, int d, int n)
{
    const Results result = run_mesh(field, d, n);
    for (std::size_t i = 0; i < result.size(); ++i) {
        const auto& jet = result[i];
        output << "JET " << field.p << ' ' << d << ' ' << n << ' ' << components[i] << ' '
               << jet[0] << ' ' << jet[1] << ' ' << jet[2] << '\n';
    }
    return gates(field, d, n, result);
}

bool run(std::ostream& output, bool stretch)
{
    std::ostringstream stream;
    bool passed = true;
    for (Word prime : primes) {
        const Field field{prime};
        for (int d : dimensions) {
            if (stretch) {
                if (!emit_mesh(stream, field, d, 8)) {
                    passed = false;
                }
            } else {
                for (int n : {2, 4}) {
                    if (!emit_mesh(stream, field, d, n)) {
                        passed = false;
                    }
                }
            }
        }
    }
    output << stream.str();
    output.flush();
    if (!output) {
        throw std::runtime_error("canonical stream write failed");
    }
    return passed;
}

}  // namespace

int main(int argc, char** argv)
{
    if (argc != 2 || (std::string(argv[1]) != "core" && std::string(argv[1]) != "stretch")) {
        std::cerr << "usage: r490-exact-jet core|stretch\n";
        return 2;
    }
    try {
        return run(std::cout, std::string(argv[1]) == "stretch") ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "r490-exact-jet: " << error.what() << '\n';
        return 1;
    }
}

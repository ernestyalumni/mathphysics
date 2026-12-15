// Exact jet port of Kimi's R485 fourier_kimi.cpp at ffd5ebc8.
// Original Git blob d0bfa78208fd1a479de2ccab7bbe26f4075a403d.
// R490 registration 7f56bd78. Geometry and phase stencils are below.
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Residue = std::uint32_t;
using Wide = std::uint64_t;
using Off = std::array<int, 4>;

Residue prime = 0;

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

Residue reduce(Wide value) {
    return static_cast<Residue>(value % prime);
}

Residue add_residue(Residue a, Residue b) {
    const Residue sum = a + b;
    return sum < prime ? sum : sum - prime;
}

Residue negate_residue(Residue a) {
    return a == 0 ? 0 : prime - a;
}

Residue multiply_residue(Residue a, Residue b) {
    return reduce(Wide(a) * b);
}

Residue power(Residue base, Residue exponent) {
    Residue result = 1;
    while (exponent != 0) {
        if ((exponent & 1U) != 0) {
            result = multiply_residue(result, base);
        }
        base = multiply_residue(base, base);
        exponent >>= 1;
    }
    return result;
}

struct Jet {
    Residue constant = 0;
    Residue linear = 0;
    Residue quadratic = 0;

    bool is_zero() const {
        return (constant | linear | quadratic) == 0;
    }

    bool is_constant() const {
        return (linear | quadratic) == 0;
    }
};

bool operator==(Jet a, Jet b) {
    return a.constant == b.constant && a.linear == b.linear && a.quadratic == b.quadratic;
}

bool operator!=(Jet a, Jet b) {
    return !(a == b);
}

Jet operator+(Jet a, Jet b) {
    return {add_residue(a.constant, b.constant), add_residue(a.linear, b.linear),
            add_residue(a.quadratic, b.quadratic)};
}

Jet operator-(Jet a) {
    return {negate_residue(a.constant), negate_residue(a.linear), negate_residue(a.quadratic)};
}

Jet operator-(Jet a, Jet b) {
    return a + (-b);
}

Jet scale(Jet a, Residue b) {
    return {multiply_residue(a.constant, b), multiply_residue(a.linear, b),
            multiply_residue(a.quadratic, b)};
}

Jet operator*(Jet a, Jet b) {
    if (b.is_constant()) {
        return scale(a, b.constant);
    }
    if (a.is_constant()) {
        return scale(b, a.constant);
    }
    return {
        multiply_residue(a.constant, b.constant),
        reduce(Wide(a.constant) * b.linear + Wide(a.linear) * b.constant),
        reduce(Wide(a.constant) * b.quadratic + Wide(a.linear) * b.linear +
               Wide(a.quadratic) * b.constant),
    };
}

Jet invert_unit(Jet a) {
    require(a.constant != 0, "nonunit jet pivot");
    const Residue c = power(a.constant, prime - 2);
    const Residue l = negate_residue(multiply_residue(c, multiply_residue(a.linear, c)));
    const Residue q = negate_residue(
        multiply_residue(c, add_residue(multiply_residue(a.linear, l),
                                        multiply_residue(a.quadratic, c))));
    return {c, l, q};
}

Jet reverse_external(Jet a) {
    // Substitute u -> -u + u^2, since x = 1 + u is inverted.
    return {a.constant, negate_residue(a.linear), add_residue(a.linear, a.quadratic)};
}

struct Twin {
    Jet at;
    Jet opposite;

    Twin() = default;

    Twin(Jet at, Jet opposite) : at(at), opposite(opposite) {}

    Twin(int value) {
        const Residue magnitude = static_cast<Residue>(value >= 0 ? value : -value);
        const Residue residue = value >= 0 ? magnitude : negate_residue(magnitude);
        at = {residue, 0, 0};
        opposite = at;
    }

    bool is_zero() const {
        return at.is_zero() && opposite.is_zero();
    }
};

bool operator==(Twin a, Twin b) {
    return a.at == b.at && a.opposite == b.opposite;
}

bool operator!=(Twin a, Twin b) {
    return !(a == b);
}

Twin operator+(Twin a, Twin b) {
    return {a.at + b.at, a.opposite + b.opposite};
}

Twin operator-(Twin a) {
    return {-a.at, -a.opposite};
}

Twin operator-(Twin a, Twin b) {
    return a + (-b);
}

Twin operator*(Twin a, Twin b) {
    return {a.at * b.at, a.opposite * b.opposite};
}

Twin& operator+=(Twin& a, Twin b) {
    a = a + b;
    return a;
}

Twin& operator-=(Twin& a, Twin b) {
    a = a - b;
    return a;
}

Twin star(Twin a) {
    return {a.opposite, a.at};
}

Twin norm_squared(Twin a) {
    return a * star(a);
}

using Momentum = std::array<Twin, 4>;

Momentum shift(const Momentum& base, const Momentum& external) {
    Momentum result;
    for (std::size_t axis = 0; axis < result.size(); ++axis) {
        result[axis] = base[axis] * external[axis];
    }
    return result;
}

Momentum reverse(const Momentum& momentum) {
    Momentum result;
    for (std::size_t axis = 0; axis < result.size(); ++axis) {
        result[axis] = star(momentum[axis]);
    }
    return result;
}

Twin phase(const Momentum& momentum, const Off& offset) {
    Twin result(1);
    for (std::size_t axis = 0; axis < momentum.size(); ++axis) {
        if (offset[axis] == 1) {
            result = result * momentum[axis];
        } else if (offset[axis] == -1) {
            result = result * star(momentum[axis]);
        } else if (offset[axis] != 0) {
            throw std::runtime_error("unexpected coarse offset in R485 phase stencil");
        }
    }
    return result;
}

struct Mat {
    int R = 0;
    int C = 0;
    std::vector<Twin> a;

    Mat() = default;
    Mat(int rows, int cols) : R(rows), C(cols), a(std::size_t(rows) * cols) {}

    Twin& operator()(int row, int col) {
        return a[std::size_t(row) * C + col];
    }

    const Twin& operator()(int row, int col) const {
        return a[std::size_t(row) * C + col];
    }
};

Mat multiply(const Mat& left, const Mat& right) {
    require(left.C == right.R, "matrix dimension mismatch");
    Mat result(left.R, right.C);
    for (int i = 0; i < left.R; ++i) {
        for (int k = 0; k < left.C; ++k) {
            const Twin factor = left(i, k);
            if (!factor.is_zero()) {
                for (int j = 0; j < right.C; ++j) {
                    result(i, j) += factor * right(k, j);
                }
            }
        }
    }
    return result;
}

Mat adjoint(const Mat& input) {
    Mat result(input.C, input.R);
    for (int i = 0; i < input.R; ++i) {
        for (int j = 0; j < input.C; ++j) {
            result(j, i) = star(input(i, j));
        }
    }
    return result;
}

Twin trace_product(const Mat& left, const Mat& right) {
    Twin result;
    for (int i = 0; i < left.R; ++i) {
        for (int j = 0; j < left.C; ++j) {
            result += left(i, j) * right(j, i);
        }
    }
    return result;
}

std::vector<Jet> invert_component(const Mat& input, bool use_opposite) {
    const int n = input.R;
    std::vector<Jet> original(std::size_t(n) * n);
    std::vector<Jet> right(std::size_t(n) * n);
    const auto index = [n](int row, int col) { return std::size_t(row) * n + col; };
    for (int i = 0; i < n; ++i) {
        right[index(i, i)] = {1, 0, 0};
        for (int j = 0; j < n; ++j) {
            original[index(i, j)] = use_opposite ? input(i, j).opposite : input(i, j).at;
        }
    }
    std::vector<Jet> left = original;
    // Pivot independently in each component since a candidate could
    // have a vanishing constant term on only one side of the twin.
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        while (pivot < n && left[index(pivot, col)].constant == 0) {
            ++pivot;
        }
        require(pivot < n, "no unit pivot for jet matrix inverse");
        if (pivot != col) {
            for (int j = 0; j < n; ++j) {
                std::swap(left[index(col, j)], left[index(pivot, j)]);
                std::swap(right[index(col, j)], right[index(pivot, j)]);
            }
        }
        const Jet reciprocal = invert_unit(left[index(col, col)]);
        for (int j = col; j < n; ++j) {
            left[index(col, j)] = left[index(col, j)] * reciprocal;
        }
        for (int j = 0; j < n; ++j) {
            right[index(col, j)] = right[index(col, j)] * reciprocal;
        }
        for (int row = 0; row < n; ++row) {
            const Jet factor = left[index(row, col)];
            if (row != col && !factor.is_zero()) {
                left[index(row, col)] = {};
                for (int j = col + 1; j < n; ++j) {
                    left[index(row, j)] = left[index(row, j)] - factor * left[index(col, j)];
                }
                for (int j = 0; j < n; ++j) {
                    right[index(row, j)] = right[index(row, j)] - factor * right[index(col, j)];
                }
            }
        }
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Jet residual{};
            for (int k = 0; k < n; ++k) {
                residual = residual + original[index(i, k)] * right[index(k, j)];
            }
            const Jet expected{i == j ? Residue(1) : Residue(0), 0, 0};
            if (residual != expected) {
                throw std::runtime_error("nonzero full-jet matrix inverse residual");
            }
        }
    }
    return right;
}

Mat inverse(const Mat& input) {
    require(input.R == input.C && input.R > 0, "invalid jet inverse shape");
    const auto direct = invert_component(input, false);
    const auto opposite = invert_component(input, true);
    Mat result(input.R, input.C);
    for (std::size_t index = 0; index < result.a.size(); ++index) {
        result.a[index] = {direct[index], opposite[index]};
    }
    return result;
}

// Kimi's R485 geometry, polarization, and insertion stencils,
// evaluated with exact coefficients and the formal adjoint.
struct LinkType {
    int kind = 0; // 0: forest/zero, 1: free, 2: prescribed second half
    int index = -1; // free index or prescribed direction
};

struct Occurrence {
    int kind = 0;
    int index = -1;
    int sign = 1;
    Off r{};
};

struct Plaquette {
    std::array<Occurrence, 4> e;
};

struct Geometry {
    int d;
    int N = 0;
    std::vector<LinkType> types;
    std::vector<Plaquette> plaquettes;

    explicit Geometry(int dim) : d(dim), types(std::size_t(1 << d) * d) {
        for (int c = 0; c < (1 << d); ++c) {
            for (int mu = 0; mu < d; ++mu) {
                LinkType lt;
                bool forest = false;
                if ((c & (1 << mu)) == 0) {
                    const int child = c | (1 << mu);
                    int first = 0;
                    while ((child & (1 << first)) == 0) ++first;
                    forest = (first == mu);
                }

                if (forest) {
                    lt.kind = 0;
                } else if (c == (1 << mu)) {
                    lt.kind = 2;
                    lt.index = mu;
                } else {
                    lt.kind = 1;
                    lt.index = N++;
                }
                types[std::size_t(c) * d + mu] = lt;
            }
        }

        const int expected_N = (d - 1) * ((1 << d) - 1);
        if (N != expected_N) throw std::runtime_error("wrong free-link count");

        for (int b = 0; b < (1 << d); ++b) {
            for (int mu = 0; mu < d; ++mu) {
                for (int nu = mu + 1; nu < d; ++nu) {
                    std::array<std::array<int, 4>, 4> v{};
                    for (int a = 0; a < d; ++a) v[0][a] = (b >> a) & 1;
                    v[1] = v[0];
                    v[1][mu]++;
                    v[2] = v[0];
                    v[2][nu]++;
                    v[3] = v[0];

                    const int dir[4] = {mu, nu, mu, nu};
                    const int sgn[4] = {1, 1, -1, -1};
                    Plaquette p;

                    for (int j = 0; j < 4; ++j) {
                        int c = 0;
                        Off r{};
                        for (int a = 0; a < d; ++a) {
                            const int x = v[j][a];
                            r[a] = x / 2;
                            if ((x % 2) != 0) c |= (1 << a);
                        }
                        const LinkType lt = types[std::size_t(c) * d + dir[j]];
                        p.e[j].kind = lt.kind;
                        p.e[j].index = lt.index;
                        p.e[j].sign = sgn[j];
                        p.e[j].r = r;
                    }
                    plaquettes.push_back(p);
                }
            }
        }

        const int expected_P = (1 << d) * d * (d - 1) / 2;
        if (int(plaquettes.size()) != expected_P)
            throw std::runtime_error("wrong plaquette count");
    }

    void build_C(const Momentum& k, Mat& Cf, Mat& Cr) const {
        const int P = int(plaquettes.size());
        Cf = Mat(P, N);
        Cr = Mat(P, d);

        for (int p = 0; p < P; ++p) {
            for (const Occurrence& e : plaquettes[p].e) {
                if (e.kind == 0) continue;
                const Twin w = e.sign * phase(k, e.r);
                if (e.kind == 1)
                    Cf(p, e.index) += w;
                else
                    Cr(p, e.index) += w;
            }
        }
    }
};

Mat curl_gram(const Mat& Cf) {
    const int P = Cf.R, N = Cf.C;
    Mat A(N, N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            Twin x(0);
            for (int p = 0; p < P; ++p) x += star(Cf(p, i)) * Cf(p, j);
            A(i, j) = x;
        }
    }
    return A;
}

struct Polarization {
    std::array<Twin, 4> H{};
    std::array<Twin, 4> alpha{};
    Twin ell[4][4];
    Twin theta = Twin(0);
};

std::vector<Polarization>
polarize(const Geometry& geo, const Momentum& q, const std::vector<Twin>& h, int source_mu) {
    std::vector<Polarization> out(geo.plaquettes.size());

    for (std::size_t p = 0; p < geo.plaquettes.size(); ++p) {
        const Plaquette& pl = geo.plaquettes[p];
        Polarization& z = out[p];
        Twin running(0);

        for (int j = 0; j < 4; ++j) {
            const Occurrence& e = pl.e[j];
            Twin value(0);
            if (e.kind == 1)
                value = h[e.index];
            else if (e.kind == 2 && e.index == source_mu)
                value = Twin(1);

            z.H[j] = value * phase(q, e.r);
            z.alpha[j] = running - (e.sign == -1 ? z.H[j] : Twin(0));
            running += e.sign * z.H[j];
        }
        z.theta = running;

        for (int j = 0; j < 4; ++j)
            for (int k = j + 1; k < 4; ++k)
                z.ell[j][k] = 2 * (z.alpha[k] - z.alpha[j]) - z.theta;
    }
    return out;
}

void assemble(const Geometry& geo,
              const std::vector<Polarization>& pol,
              const Momentum& q,
              const Momentum& p,
              Mat& Zlong,
              Mat& Ztrans,
              Mat& M,
              bool only_M = false) {
    const int N = geo.N;
    Zlong = Mat(N, N);
    Ztrans = Mat(N, N);
    M = Mat(N, N);
    const Momentum pq = shift(p, q);

    for (std::size_t ip = 0; ip < geo.plaquettes.size(); ++ip) {
        const Plaquette& pl = geo.plaquettes[ip];
        const Polarization& z = pol[ip];
        const Twin theta2 = norm_squared(z.theta);

        int f[4], nf = 0;
        for (int j = 0; j < 4; ++j)
            if (pl.e[j].kind == 1) f[nf++] = j;

        if (!only_M) {
            for (int a = 0; a < nf; ++a) {
                const int j = f[a];
                const Occurrence& ej = pl.e[j];
                Ztrans(ej.index, ej.index) -= theta2;

                for (int b = 0; b < nf; ++b) {
                    const int k = f[b];
                    const Occurrence& ek = pl.e[k];
                    Off dr{};
                    for (int c = 0; c < 4; ++c) dr[c] = ek.r[c] - ej.r[c];
                    const Twin w = (-(ej.sign * ek.sign) * theta2) * phase(p, dr);
                    Zlong(ej.index, ek.index) += w;
                }
            }
        }

        for (int a = 0; a < nf; ++a) {
            for (int b = a + 1; b < nf; ++b) {
                const int j = f[a], k = f[b];
                const Occurrence& ej = pl.e[j];
                const Occurrence& ek = pl.e[k];
                const int ia = ej.index, ib = ek.index;
                const int eps = ej.sign * ek.sign;
                const Twin ell = z.ell[j][k];

                if (!only_M) {
                    Off dr{};
                    for (int c = 0; c < 4; ++c) dr[c] = ek.r[c] - ej.r[c];
                    const Twin w = (-eps * norm_squared(ell)) * phase(p, dr);
                    Ztrans(ia, ib) += w;
                    Ztrans(ib, ia) += star(w);
                }

                const Twin upper_phase = phase(p, ek.r) * star(phase(pq, ej.r));
                const Twin lower_phase = phase(p, ej.r) * star(phase(pq, ek.r));
                const Twin w = eps * ell;
                M(ia, ib) += w * upper_phase;
                M(ib, ia) -= w * lower_phase;
            }
        }
    }
}

struct Response {
    Twin classical;
    Twin longitudinal;
    Twin transverse;
    Twin phase;

    Twin total() const {
        return longitudinal + transverse + phase;
    }
};

std::vector<Twin> mesh_roots(int n) {
    require((prime - 1) % n == 0, "mesh order does not divide prime minus one");
    const Residue root = power(3, (prime - 1) / n);
    require(power(root, n) == 1 && power(root, n / 2) != 1,
            "generator 3 did not produce exact mesh order");
    const Residue inverse_root = power(root, n - 1);
    std::vector<Twin> roots;
    Residue direct = 1;
    Residue opposite = 1;
    for (int j = 0; j < n; ++j) {
        for (const Twin& previous : roots) {
            require(previous.at.constant != direct, "duplicate mesh root");
        }
        roots.emplace_back(Jet{direct, 0, 0}, Jet{opposite, 0, 0});
        direct = multiply_residue(direct, root);
        opposite = multiply_residue(opposite, inverse_root);
    }
    require(direct == 1 && opposite == 1, "mesh root cycle did not close");
    return roots;
}

Momentum mesh_momentum(int index, int dimension, const std::vector<Twin>& roots) {
    const int n = static_cast<int>(roots.size());
    Momentum momentum;
    momentum.fill(Twin(1));
    for (int axis = 0; axis < dimension; ++axis) {
        momentum[axis] = roots[index % n];
        index /= n;
    }
    return momentum;
}

int reindex_momentum(int index, int dimension, int n, bool invert_digits) {
    Off digits{};
    for (int axis = 0; axis < dimension; ++axis) {
        digits[axis] = index % n;
        index /= n;
    }
    int shifted = 0;
    int stride = 1;
    for (int axis = 0; axis < dimension; ++axis) {
        int digit;
        if (invert_digits) {
            digit = (n - digits[axis]) % n;
        } else {
            // Cyclically permute internal axes and shift the first root.
            digit = (digits[(axis + 1) % dimension] + (axis == 0 ? 1 : 0)) % n;
        }
        shifted += stride * digit;
        stride *= n;
    }
    return shifted;
}

Mat inverse_at(const Geometry& geometry, const Momentum& momentum) {
    Mat cf;
    Mat cr;
    geometry.build_C(momentum, cf, cr);
    return inverse(curl_gram(cf));
}

std::vector<Twin> forcing(const Mat& free, const Mat& prescribed, int direction) {
    std::vector<Twin> rhs(free.C);
    for (int row = 0; row < free.C; ++row) {
        for (int face = 0; face < free.R; ++face) {
            rhs[row] += star(free(face, row)) * prescribed(face, direction);
        }
    }
    return rhs;
}

void check_harmonic(const Mat& gram, const std::vector<Twin>& rhs, const std::vector<Twin>& h) {
    for (int row = 0; row < gram.R; ++row) {
        Twin residual = rhs[row];
        for (int col = 0; col < gram.C; ++col) {
            residual += gram(row, col) * h[col];
        }
        require(residual.is_zero(), "nonzero full-jet source harmonic residual");
    }
}

std::vector<Twin> source_angles(const Geometry& geometry, const Momentum& q, int direction) {
    Mat cf;
    Mat cr;
    geometry.build_C(q, cf, cr);
    const Mat gram = curl_gram(cf);
    const Mat g = inverse(gram);
    const std::vector<Twin> rhs = forcing(cf, cr, direction);
    std::vector<Twin> h(geometry.N);
    for (int row = 0; row < g.R; ++row) {
        for (int col = 0; col < g.C; ++col) {
            h[row] -= g(row, col) * rhs[col];
        }
    }
    check_harmonic(gram, rhs, h);
    return h;
}

using Components = std::array<Twin, 3>;

Response compute(const Geometry& geometry, int n) {
    constexpr int source_direction = 1;
    Momentum q;
    q.fill(Twin(1));
    q[0] = {Jet{1, 1, 0}, Jet{1, prime - 1, 1}};
    const Momentum minus_q = reverse(q);
    const std::vector<Twin> h = source_angles(geometry, q, source_direction);
    std::vector<Twin> minus_h;
    for (const Twin& value : h) {
        minus_h.push_back(star(value));
    }
    Mat reverse_cf;
    Mat reverse_cr;
    geometry.build_C(minus_q, reverse_cf, reverse_cr);
    check_harmonic(curl_gram(reverse_cf), forcing(reverse_cf, reverse_cr, source_direction),
                   minus_h);
    const auto pol = polarize(geometry, q, h, source_direction);
    const auto minus_pol = polarize(geometry, minus_q, minus_h, source_direction);

    Response response;
    for (const Polarization& angles : pol) {
        response.classical += norm_squared(angles.theta);
    }
    const std::vector<Twin> roots = mesh_roots(n);
    int count = 1;
    for (int axis = 0; axis < geometry.d; ++axis) {
        count *= n;
    }
    const Residue half = power(2, prime - 2);
    const Twin half_weight(Jet{half, 0, 0}, Jet{half, 0, 0});
    std::vector<Components> terms;
    terms.reserve(count);
    for (int index = 0; index < count; ++index) {
        const Momentum p = mesh_momentum(index, geometry.d, roots);
        const Momentum pq = shift(p, q);
        const Mat gp = inverse_at(geometry, p);
        const Mat gpq = inverse_at(geometry, pq);

        Mat z_long;
        Mat z_trans;
        Mat phase_matrix;
        assemble(geometry, pol, q, p, z_long, z_trans, phase_matrix);
        const Mat phase_adjoint = adjoint(phase_matrix);
        Mat unused_long;
        Mat unused_trans;
        Mat reverse_phase;
        assemble(geometry, minus_pol, minus_q, pq,
                 unused_long, unused_trans, reverse_phase, true);
        for (std::size_t j = 0; j < phase_adjoint.a.size(); ++j) {
            if (reverse_phase.a[j] != -phase_adjoint.a[j]) {
                throw std::runtime_error("opposite-momentum phase adjoint identity failed");
            }
        }

        const Twin longitudinal = half_weight * trace_product(gp, z_long);
        const Twin transverse = trace_product(gp, z_trans);
        const Mat left = multiply(gpq, phase_matrix);
        const Mat right = multiply(gp, phase_adjoint);
        const Twin trace = trace_product(left, right);
        require(trace == trace_product(right, left), "phase cyclic trace identity failed");
        if (index == 0 || index == count - 1) {
            const Mat rotated = multiply(phase_adjoint, left);
            require(trace == trace_product(rotated, gp), "four-factor cyclic trace identity failed");
        }
        const Components term{longitudinal, transverse, -trace};
        for (const Twin& value : term) {
            if (value != star(value)) {
                throw std::runtime_error("trace differs from its formal conjugate");
            }
        }
        terms.push_back(term);
    }

    Components sums{};
    Components cyclic_sums{};
    std::vector<bool> visited(count, false);
    for (int index = 0; index < count; ++index) {
        const int inverted = reindex_momentum(index, geometry.d, n, true);
        const int cyclic = reindex_momentum(index, geometry.d, n, false);
        require(!visited[cyclic], "cyclic mesh indexing is not a permutation");
        visited[cyclic] = true;
        for (std::size_t component = 0; component < sums.size(); ++component) {
            sums[component] += terms[index][component];
            cyclic_sums[component] += terms[cyclic][component];
            if (terms[index][component].at != reverse_external(terms[inverted][component].at)) {
                throw std::runtime_error("mesh inversion and external reversal disagree");
            }
        }
    }
    require(sums == cyclic_sums, "cyclic mesh sum changed");
    const Residue average = power(static_cast<Residue>(count), prime - 2);
    const Twin weight(Jet{average, 0, 0}, Jet{average, 0, 0});
    response.longitudinal = weight * sums[0];
    response.transverse = weight * sums[1];
    response.phase = weight * sums[2];
    return response;
}

void control_response(const Response& response, int dimension) {
    const Residue classical_expected =
        dimension == 2 ? negate_residue(power(4, prime - 2)) : prime - 1;
    require(response.classical.at == Jet{0, 0, classical_expected} &&
                response.classical == star(response.classical),
            "classical jet differs from the registered exact normalization");
    const Jet total = response.total().at;
    require(total.linear == 0, "total has a nonzero coefficient of u");
    if (dimension == 2) {
        const Residue disk = multiply_residue(13, power(32, prime - 2));
        require(total == Jet{0, 0, disk}, "two-dimensional disk control failed");
    }
}

int parse_integer(const char* argument) {
    const std::string text(argument);
    int value = 0;
    const char* end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, value);
    require(parsed.ec == std::errc{} && parsed.ptr == end, "invalid integer argument");
    return value;
}

void emit(int dimension, int n, const char* label, Twin value) {
    const Jet jet = value.at;
    std::cout << "JET " << prime << ' ' << dimension << ' ' << n << ' ' << label << ' '
              << jet.constant << ' ' << jet.linear << ' ' << jet.quadratic << '\n';
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: fourier_jet_kimi PRIME D N\n";
        return 2;
    }
    try {
        const int selected_prime = parse_integer(argv[1]);
        const int dimension = parse_integer(argv[2]);
        const int n = parse_integer(argv[3]);
        require(selected_prime == 469762049 || selected_prime == 998244353 ||
                    selected_prime == 1004535809, "prime outside registration");
        require(dimension == 2 || dimension == 4, "dimension outside registration");
        require(n == 2 || n == 4 || n == 8, "mesh outside registration");
        prime = static_cast<Residue>(selected_prime);
        const Geometry geometry(dimension);
        const Response response = compute(geometry, n);
        control_response(response, dimension);
        emit(dimension, n, "classical", response.classical);
        emit(dimension, n, "longitudinal", response.longitudinal);
        emit(dimension, n, "transverse", response.transverse);
        emit(dimension, n, "phase", response.phase);
        emit(dimension, n, "total", response.total());
        std::cerr << "SOFT " << prime << ' ' << dimension << ' ' << n << ' '
                  << negate_residue(response.total().at.quadratic) << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "R490 Kimi-port reader: " << error.what() << '\n';
        return 1;
    }
}

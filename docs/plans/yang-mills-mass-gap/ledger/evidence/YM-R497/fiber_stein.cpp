#include "r491_quaternion_pinned.hpp"

#include <algorithm>
#include <cstdio>
#include <map>

namespace {

using Vec3 = std::array<double, 3>;
using VectorField = std::vector<Vec3>;
using Dense = std::vector<double>;

constexpr std::array<int, 8> audited_frames{{0, 1, 15, 31, 63, 127, 255, 511}};
constexpr double cutoff_inner = 1.5;
constexpr double cutoff_outer = 2.5;

struct FreeLayout {
    int cells;
    int types;
    std::vector<int> index;
    std::vector<int> native;
};

int coarse_cell(int site, int dimension) {
    int result = 0;
    for (int a = 0; a < dimension; ++a) {
        result |= ((site >> (2 * a + 1)) & 1) << a;
    }
    return result;
}

FreeLayout free_layout(const Geometry& geometry, int dimension) {
    FreeLayout layout{geometry.coarse_cells, geometry.free_types,
                      std::vector<int>(geometry.links.size(), -1),
                      std::vector<int>(geometry.coarse_cells * geometry.free_types, -1)};
    for (std::size_t i = 0; i < geometry.links.size(); ++i) {
        const Link& link = geometry.links[i];
        if (link.kind == LinkKind::free) {
            const int cell = coarse_cell(static_cast<int>(i) / dimension, dimension);
            const int index = cell * layout.types + link.free_type;
            require(layout.native[index] == -1, "duplicate free link in scalar block layout");
            layout.index[i] = index;
            layout.native[index] = static_cast<int>(i);
        }
    }
    require(std::all_of(layout.native.begin(), layout.native.end(), [](int i) { return i >= 0; }),
            "missing free link in scalar block layout");
    return layout;
}

int walsh_sign(int character, int cell) {
    return __builtin_parity(static_cast<unsigned>(character & cell)) ? -1 : 1;
}

Dense multiply_dense(const Dense& left, const Dense& right, int n) {
    Dense result(static_cast<std::size_t>(n * n), 0.0);
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            const double value = left[i * n + k];
            for (int j = 0; j < n; ++j) {
                result[i * n + j] += value * right[k * n + j];
            }
        }
    }
    return result;
}

Dense cholesky_inverse(const Dense& gram, int n) {
    Dense factor(gram.size(), 0.0);
    for (int col = 0; col < n; ++col) {
        double pivot = gram[col * n + col];
        for (int k = 0; k < col; ++k) {
            pivot -= factor[col * n + k] * factor[col * n + k];
        }
        require(pivot > 0.0 && std::isfinite(pivot), "nonpositive scalar Walsh Gram pivot");
        const double root = std::sqrt(pivot);
        factor[col * n + col] = root;
        for (int row = col + 1; row < n; ++row) {
            double value = gram[row * n + col];
            for (int k = 0; k < col; ++k) {
                value -= factor[row * n + k] * factor[col * n + k];
            }
            factor[row * n + col] = value / root;
        }
    }

    Dense inverse(gram.size(), 0.0);
    std::vector<double> column(static_cast<std::size_t>(n));
    for (int col = 0; col < n; ++col) {
        for (int i = 0; i < n; ++i) {
            double value = i == col ? 1.0 : 0.0;
            for (int k = 0; k < i; ++k) {
                value -= factor[i * n + k] * column[k];
            }
            column[i] = value / factor[i * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {
            double value = column[i];
            for (int k = i + 1; k < n; ++k) {
                value -= factor[k * n + i] * column[k];
            }
            column[i] = value / factor[i * n + i];
            inverse[i * n + col] = column[i];
        }
    }
    const Dense product = multiply_dense(gram, inverse, n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            require(std::abs(product[i * n + j] - (i == j ? 1.0 : 0.0)) < 1e-11,
                    "scalar Walsh inverse residual failed");
        }
    }
    return inverse;
}

class Covariance {
public:
    Covariance(const Geometry& geometry, const FreeLayout& layout)
        : cells_(layout.cells), types_(layout.types) {
        blocks_.reserve(static_cast<std::size_t>(cells_));
        for (int k = 0; k < cells_; ++k) {
            Dense gram(static_cast<std::size_t>(types_ * types_), 0.0);
            for (const Face& face : geometry.faces) {
                if (!face.representative) {
                    continue;
                }
                for (int i = 0; i < 4; ++i) {
                    const int left = layout.index[face.links[i]];
                    if (left < 0) {
                        continue;
                    }
                    for (int j = 0; j < 4; ++j) {
                        const int right = layout.index[face.links[j]];
                        if (right >= 0) {
                            const int phase = walsh_sign(k, (left / types_) ^ (right / types_));
                            gram[(left % types_) * types_ + right % types_] +=
                                face_sign[i] * face_sign[j] * phase;
                        }
                    }
                }
            }
            blocks_.push_back(cholesky_inverse(gram, types_));
        }
    }

    double entry(int left, int right) const {
        const int dx = (left / types_) ^ (right / types_);
        const int position = (left % types_) * types_ + right % types_;
        double result = 0.0;
        for (int k = 0; k < cells_; ++k) {
            result += walsh_sign(k, dx) * blocks_[k][position];
        }
        return result / cells_;
    }

    const Dense& block(int character) const {
        return blocks_[character];
    }

    VectorField apply(const VectorField& source) const {
        VectorField modes = source;
        walsh(modes);
        VectorField result(source.size());
        for (int k = 0; k < cells_; ++k) {
            const auto& block = blocks_[k];
            for (int row = 0; row < types_; ++row) {
                Vec3 value{};
                for (int col = 0; col < types_; ++col) {
                    const double factor = block[row * types_ + col];
                    const Vec3& x = modes[k * types_ + col];
                    value[0] += factor * x[0];
                    value[1] += factor * x[1];
                    value[2] += factor * x[2];
                }
                result[k * types_ + row] = value;
            }
        }
        walsh(result);
        for (auto& row : result) {
            for (double& value : row) {
                value /= cells_;
            }
        }
        return result;
    }

private:
    void walsh(VectorField& values) const {
        for (int step = 1; step < cells_; step *= 2) {
            for (int base = 0; base < cells_; base += 2 * step) {
                for (int offset = 0; offset < step; ++offset) {
                    const int left = (base + offset) * types_;
                    const int right = left + step * types_;
                    for (int type = 0; type < types_; ++type) {
                        for (int a = 0; a < 3; ++a) {
                            const double l = values[left + type][a];
                            const double r = values[right + type][a];
                            values[left + type][a] = l + r;
                            values[right + type][a] = l - r;
                        }
                    }
                }
            }
        }
    }

    int cells_;
    int types_;
    std::vector<Dense> blocks_;
};

struct HessianTerm {
    int left;
    int right;
    double parallel;
    double perpendicular;
    double first;
    bool representative;
};

std::vector<HessianTerm> hessian_terms(const Geometry& geometry, const FreeLayout& layout,
                                      const Harmonic& harmonic) {
    const double root_cells = std::sqrt(layout.cells);
    std::vector<HessianTerm> terms;
    for (const Face& face : geometry.faces) {
        double theta = 0.0;
        std::array<double, 4> alpha{};
        for (int j = 0; j < 4; ++j) {
            const double h = harmonic.angles[face.links[j]];
            alpha[j] = theta - (face_sign[j] < 0 ? h : 0.0);
            theta += face_sign[j] * h;
        }
        const double theta_coefficient = -theta * theta / layout.cells;
        for (int j = 0; j < 4; ++j) {
            const int left = layout.index[face.links[j]];
            if (left < 0) {
                continue;
            }
            terms.push_back({left, left, theta_coefficient, theta_coefficient, 0.0,
                             face.representative});
            for (int k = j + 1; k < 4; ++k) {
                const int right = layout.index[face.links[k]];
                if (right >= 0) {
                    const int sign = face_sign[j] * face_sign[k];
                    const double ell = 2.0 * (alpha[k] - alpha[j]) - theta;
                    terms.push_back({left, right, sign * theta_coefficient,
                                     -sign * ell * ell / layout.cells, sign * ell / root_cells,
                                     face.representative});
                }
            }
        }
    }
    return terms;
}

long double gaussian_constant(const FreeLayout& layout, const Covariance& covariance,
                             const std::vector<HessianTerm>& terms) {
    long double trace_a = 0.0L;
    for (const auto& term : terms) {
        const int multiplicity = term.left == term.right ? 1 : 2;
        trace_a += multiplicity * covariance.entry(term.left, term.right) *
                   (term.parallel + 2.0 * term.perpendicular);
    }

    const int n = layout.types;
    std::vector<Dense> shifted(static_cast<std::size_t>(layout.cells),
                               Dense(static_cast<std::size_t>(n * n), 0.0));
    constexpr int source_character = 1;
    for (int k = 0; k < layout.cells; ++k) {
        auto& block = shifted[k];
        for (const auto& term : terms) {
            if (term.representative && term.left != term.right) {
                const int i = term.left % n;
                const int j = term.right % n;
                const int cell_i = term.left / n;
                const int cell_j = term.right / n;
                const int shifted_k = k ^ source_character;
                block[i * n + j] += term.first * walsh_sign(shifted_k, cell_i) *
                                   walsh_sign(k, cell_j);
                block[j * n + i] -= term.first * walsh_sign(shifted_k, cell_j) *
                                   walsh_sign(k, cell_i);
            }
        }
    }
    long double trace_b = 0.0L;
    for (int k = 0; k < layout.cells; ++k) {
        const int shifted_k = k ^ source_character;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                require(std::abs(shifted[k][i * n + j] + shifted[shifted_k][j * n + i]) < 1e-12,
                        "first derivative Walsh blocks lost skew transpose");
            }
        }
        const Dense left = multiply_dense(covariance.block(shifted_k), shifted[k], n);
        const Dense right = multiply_dense(shifted[k], covariance.block(k), n);
        for (std::size_t i = 0; i < left.size(); ++i) {
            trace_b += 2.0L * left[i] * right[i];
        }
    }
    return 0.5L * (trace_a - trace_b);
}

void apply_a(const std::vector<HessianTerm>& terms, const VectorField& x, VectorField& result) {
    for (const auto& term : terms) {
        const int j = term.left;
        const int k = term.right;
        result[j][0] += term.perpendicular * x[k][0];
        result[j][1] += term.perpendicular * x[k][1];
        result[j][2] += term.parallel * x[k][2];
        if (j != k) {
            result[k][0] += term.perpendicular * x[j][0];
            result[k][1] += term.perpendicular * x[j][1];
            result[k][2] += term.parallel * x[j][2];
        }
    }
}

void apply_b(const std::vector<HessianTerm>& terms, const VectorField& x, VectorField& result) {
    for (const auto& term : terms) {
        const int j = term.left;
        const int k = term.right;
        const double b = term.first;
        // Native plus-Pauli coordinates give -iM on x + i y.
        result[j][0] += b * x[k][1];
        result[j][1] -= b * x[k][0];
        result[k][0] -= b * x[j][1];
        result[k][1] += b * x[j][0];
    }
}

long double dot(const VectorField& left, const VectorField& right) {
    long double result = 0.0L;
    for (std::size_t i = 0; i < left.size(); ++i) {
        for (int a = 0; a < 3; ++a) {
            result += static_cast<long double>(left[i][a]) * right[i][a];
        }
    }
    return result;
}

struct Polynomial {
    VectorField gradient;
    double divergence;
    double gaussian_response;
};

Polynomial polynomial(const VectorField& x, const std::vector<HessianTerm>& terms,
                      const Covariance& covariance, long double constant) {
    VectorField ax(x.size());
    VectorField bx(x.size());
    apply_a(terms, x, ax);
    apply_b(terms, x, bx);
    const double t = static_cast<double>(0.5L * dot(x, ax));
    const double score = static_cast<double>(0.5L * dot(x, bx));
    const auto gbx = covariance.apply(bx);
    VectorField cx(x.size());
    apply_b(terms, gbx, cx);
    VectorField gradient(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (int a = 0; a < 3; ++a) {
            gradient[i][a] = 0.5 * (-ax[i][a] + score * bx[i][a] + cx[i][a]);
        }
    }
    return {gradient, static_cast<double>(-constant + 0.5L * dot(bx, gbx)), t - score * score};
}

double vector_dot(const Vec3& left, const Vec3& right) {
    return left[0] * right[0] + left[1] * right[1] + left[2] * right[2];
}

struct Radial {
    double cosine;
    double sinc;
    double sinc_gradient;
};

Radial radial(double r) {
    if (r < 1e-4) {
        const double r2 = r * r;
        return {std::cos(r), 1.0 + r2 * (-1.0 / 6.0 + r2 / 120.0),
                -1.0 / 3.0 + r2 * (1.0 / 30.0 - r2 / 840.0)};
    }
    const double cosine = std::cos(r);
    const double sinc = std::sin(r) / r;
    return {cosine, sinc, (cosine - sinc) / (r * r)};
}

Quaternion exponential(const Vec3& y) {
    const auto data = radial(std::sqrt(vector_dot(y, y)));
    return {data.cosine, data.sinc * y[0], data.sinc * y[1], data.sinc * y[2]};
}

struct Chart {
    VectorField logarithms;
    std::vector<double> radii;
    bool interior;
    bool supported;
};

Chart logarithms(const std::vector<Quaternion>& field, const FreeLayout& layout) {
    Chart chart{VectorField(layout.native.size()), std::vector<double>(layout.native.size()),
                true, true};
    for (std::size_t i = 0; i < layout.native.size(); ++i) {
        const auto q = field[layout.native[i]];
        const double sine = std::hypot(q.x, q.y, q.z);
        const double radius = std::atan2(sine, q.scalar);
        chart.radii[i] = radius;
        if (sine == 0.0) {
            if (q.scalar < 0.0) {
                chart.interior = false;
            }
        } else {
            const double factor = radius / sine;
            chart.logarithms[i] = {factor * q.x, factor * q.y, factor * q.z};
        }
        if (radius >= cutoff_outer) {
            chart.supported = false;
        }
    }
    return chart;
}

struct Cutoff {
    long double value;
    long double directional;
};

Cutoff cutoff(const Chart& chart, const VectorField& v, double root_beta) {
    if (!chart.supported) {
        return {0.0L, 0.0L};
    }
    std::vector<long double> factors(chart.radii.size(), 1.0L);
    std::vector<long double> derivatives(chart.radii.size(), 0.0L);
    std::vector<long double> prefix(chart.radii.size() + 1, 1.0L);
    for (std::size_t i = 0; i < chart.radii.size(); ++i) {
        const double r = chart.radii[i];
        if (r > cutoff_inner) {
            const long double u = r - cutoff_inner;
            const long double left = 1.0L - u;
            // Stable positive form of the registered quintic on its support.
            factors[i] = left * left * left * (1.0L + 3.0L * u + 6.0L * u * u);
            derivatives[i] = -30.0L * u * u * left * left *
                             vector_dot(chart.logarithms[i], v[i]) / (r * root_beta);
        }
        prefix[i + 1] = prefix[i] * factors[i];
    }
    long double suffix = 1.0L;
    long double directional = 0.0L;
    for (std::size_t i = chart.radii.size(); i-- > 0;) {
        directional += prefix[i] * derivatives[i] * suffix;
        suffix *= factors[i];
    }
    return {prefix.back(), directional};
}

struct TangentLink {
    Quaternion value;
    Quaternion tangent;
};

TangentLink multiply_tangent(const TangentLink& left, const TangentLink& right) {
    return {left.value * right.value, left.tangent * right.value + left.value * right.tangent};
}

TangentLink dagger_tangent(const TangentLink& link) {
    return {dagger(link.value), dagger(link.tangent)};
}

struct DensityDerivative {
    long double force;
    long double haar;
};

DensityDerivative density_derivative(const Geometry& geometry, const FreeLayout& layout,
                                     const Chart& chart, const VectorField& v, double root_beta) {
    std::vector<std::array<TangentLink, 2>> links(
        geometry.links.size(), std::array<TangentLink, 2>{{{identity, zero}, {identity, zero}}});
    long double haar = 0.0L;
    for (std::size_t i = 0; i < layout.native.size(); ++i) {
        const auto& y = chart.logarithms[i];
        const Radial radial_data = radial(chart.radii[i]);
        const double projection = vector_dot(y, v[i]);
        const double common = radial_data.sinc_gradient * projection;
        const TangentLink direct{
            {radial_data.cosine, radial_data.sinc * y[0],
             radial_data.sinc * y[1], radial_data.sinc * y[2]},
            {-radial_data.sinc * projection,
             radial_data.sinc * v[i][0] + common * y[0],
             radial_data.sinc * v[i][1] + common * y[1],
             radial_data.sinc * v[i][2] + common * y[2]},
        };
        links[layout.native[i]] = {direct, dagger_tangent(direct)};
        haar += 2.0L * common / radial_data.sinc;
    }

    long double derivative = 0.0L;
    for (const auto& face : geometry.faces) {
        TangentLink plaquette{identity, zero};
        for (int j = 0; j < 4; ++j) {
            const int inverse = face_sign[j] < 0 ? 1 : 0;
            plaquette = multiply_tangent(plaquette, links[face.links[j]][inverse]);
        }
        derivative -= plaquette.tangent.scalar;
    }
    return {-root_beta * derivative, haar / root_beta};
}

void check_gaussian_identity(const std::vector<HessianTerm>& terms, const Covariance& covariance,
                             const VectorField& x, long double gaussian) {
    const Polynomial poly = polynomial(x, terms, covariance, gaussian);
    const long double left = poly.divergence - dot(x, poly.gradient);
    const long double right = poly.gaussian_response - gaussian;
    require(std::abs(left - right) <= 2e-10L * (1.0L + std::abs(right)),
            "synthetic pointwise Gaussian Stein identity failed");
}

void check_score_orientation(const Geometry& geometry, const Harmonic& harmonic,
                             const FreeLayout& layout, const std::vector<HessianTerm>& terms) {
    std::map<std::pair<int, int>, double> coefficients;
    for (const auto& term : terms) {
        if (term.left != term.right) {
            const int left = std::min(term.left, term.right);
            const int right = std::max(term.left, term.right);
            coefficients[{left, right}] += term.left == left ? term.first : -term.first;
        }
    }
    const auto largest = std::max_element(coefficients.begin(), coefficients.end(),
        [](const auto& left, const auto& right) { return std::abs(left.second) < std::abs(right.second); });
    require(largest != coefficients.end(), "no pair available for sampled score orientation check");
    const auto [left, right] = largest->first;
    const double expected = largest->second;
    if (geometry.coarse_cells == 16) {
        require(std::abs(expected) > 1e-6, "four-dimensional score sign control is degenerate");
    }

    const auto symmetric = [&](double step) {
        std::vector<Quaternion> field(geometry.links.size(), identity);
        field[layout.native[left]] = exponential({step, 0.0, 0.0});
        field[layout.native[right]] = exponential({0.0, step, 0.0});
        const double positive = action_derivatives(field, geometry, harmonic).first;
        field[layout.native[left]] = exponential({-step, 0.0, 0.0});
        field[layout.native[right]] = exponential({0.0, -step, 0.0});
        const double negative = action_derivatives(field, geometry, harmonic).first;
        return (positive + negative) / (2.0 * step * step * std::sqrt(geometry.coarse_cells));
    };
    const double observed = (4.0 * symmetric(5e-4) - symmetric(1e-3)) / 3.0;
    require(std::abs(observed - expected) <= 2e-9 * (1.0 + std::abs(expected)),
            "sampled right-insertion score disagrees with the native-color first derivative");
}

void check_controls(const Geometry& geometry, const Harmonic& harmonic, const FreeLayout& layout,
                    const std::vector<HessianTerm>& terms, const Covariance& covariance,
                    long double gaussian, int dimension) {
    const long double reference = dimension == 2 ? -13.0L / 8.0L : -1.82654204592126L;
    require(std::abs(gaussian - reference) <= 2e-9L,
            "Gaussian determinant constant differs from the registered reference");
    check_identity_control(geometry, harmonic);
    VectorField x(layout.native.size());
    check_gaussian_identity(terms, covariance, x, gaussian);
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (int a = 0; a < 3; ++a) {
            const int residue = static_cast<int>((3 * i + 2 * static_cast<std::size_t>(a)) % 11);
            x[i][a] = (residue - 5) / 16.0;
        }
    }
    check_gaussian_identity(terms, covariance, x, gaussian);
    x.front()[0] += 0.625;
    x.back()[1] -= 0.375;
    check_gaussian_identity(terms, covariance, x, gaussian);
    check_score_orientation(geometry, harmonic, layout, terms);
}

struct SteinEvaluation {
    long double value;
    Cutoff window;
    DensityDerivative density;
    double divergence;
    VectorField direction;
};

SteinEvaluation evaluate_stein(const Geometry& geometry, const FreeLayout& layout,
                              const std::vector<HessianTerm>& terms, const Covariance& covariance,
                              long double gaussian, int beta, const std::vector<Quaternion>& field,
                              bool audit) {
    const Chart chart = logarithms(field, layout);
    if (!chart.supported && !audit) {
        return {};
    }
    require(chart.interior, "audited field touches the exact logarithm cut locus");
    const double root_beta = std::sqrt(beta);
    VectorField x = chart.logarithms;
    for (auto& link : x) {
        for (double& component : link) {
            component *= root_beta;
        }
    }
    const Polynomial poly = polynomial(x, terms, covariance, gaussian);
    VectorField direction = covariance.apply(poly.gradient);
    const auto window = cutoff(chart, direction, root_beta);
    const auto density = density_derivative(geometry, layout, chart, direction, root_beta);
    const long double total = window.value * (density.force + density.haar + poly.divergence) +
                              window.directional;
    require(std::isfinite(total) && std::isfinite(density.force) && std::isfinite(density.haar) &&
                std::isfinite(poly.divergence),
            "nonfinite Wilson Stein calculation");
    return {total, window, density, poly.divergence, std::move(direction)};
}

struct Parameters {
    Geometry geometry;
    Harmonic harmonic;
    FreeLayout layout;
    Covariance covariance;
    std::vector<HessianTerm> terms;
    long double gaussian;

    explicit Parameters(int dimension)
        : geometry(make_geometry(dimension)), harmonic(build_harmonic(geometry, dimension)),
          layout(free_layout(geometry, dimension)), covariance(geometry, layout),
          terms(hessian_terms(geometry, layout, harmonic)),
          gaussian(gaussian_constant(layout, covariance, terms)) {
        check_controls(geometry, harmonic, layout, terms, covariance, gaussian, dimension);
    }
};

void gaussian_receipt(int dimension, long double gaussian) {
    std::cerr << std::scientific << std::setprecision(17)
              << "GAUSSIAN " << dimension << ' ' << gaussian << '\n';
}

void audit_frame(std::ostream& output, const Header& header, int frame, const SteinEvaluation& value,
                 const FreeLayout& layout) {
    output << "AUDIT " << header.cell << ' ' << header.replica << ' ' << frame << ' '
           << value.window.value << ' ' << value.density.force << ' ' << value.density.haar << ' '
           << value.divergence << ' ' << value.window.directional << '\n';
    for (std::size_t native = 0; native < layout.index.size(); ++native) {
        const int position = layout.index[native];
        if (position >= 0) {
            const auto& direction = value.direction[position];
            output << "DIR " << header.cell << ' ' << header.replica << ' ' << frame << ' '
                   << native << ' ' << direction[0] << ' ' << direction[1] << ' ' << direction[2]
                   << '\n';
        }
    }
}

void save_audit(const std::string& path, const std::string& contents) {
    std::FILE* file = std::fopen(path.c_str(), "wx");
    require(file != nullptr, "cannot create a new private audit file");
    const auto count = std::fwrite(contents.data(), 1, contents.size(), file);
    const int closed = std::fclose(file);
    require(count == contents.size() && closed == 0, "audit write failed");
}

void reduce_stein(const std::string& raw_path, const std::string& audit_path) {
    std::ifstream input(raw_path, std::ios::binary);
    require(static_cast<bool>(input), "cannot open registered R491 chain");
    const auto header = read_header(input);
    require(header.cell == 1 || header.cell == 2 || header.cell == 4 || header.cell == 5 ||
                header.cell == 6,
            "cell is outside the registered Stein replay");
    const Parameters parameters(header.dimension);
    gaussian_receipt(header.dimension, parameters.gaussian);
    std::vector<Quaternion> field(parameters.geometry.links.size());
    std::vector<unsigned char> bytes(32 * field.size());
    check_payload_size(input, bytes.size());

    std::ostringstream rows;
    std::ostringstream audits;
    rows << std::scientific << std::setprecision(17);
    audits << std::scientific << std::setprecision(17);
    for (int frame = 0; frame < frames_per_chain; ++frame) {
        input.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        require(input.gcount() == static_cast<std::streamsize>(bytes.size()), "truncated R491 frame");
        decode_frame(bytes, parameters.geometry, field, frame);
        const auto base = reduce_frame(header, parameters.geometry, parameters.harmonic, field);
        const bool audit = std::binary_search(audited_frames.begin(), audited_frames.end(), frame);
        const auto stein = evaluate_stein(parameters.geometry, parameters.layout, parameters.terms,
                                          parameters.covariance, parameters.gaussian, header.beta,
                                          field, audit);
        rows << "STEIN " << header.cell << ' ' << header.replica << ' ' << frame << ' '
             << base.correction << ' ' << stein.value << ' ' << base.correction - stein.value
             << '\n';
        if (audit) {
            audit_frame(audits, header, frame, stein, parameters.layout);
        }
    }
    save_audit(audit_path, audits.str());
    std::cout << rows.str();
    std::cout.flush();
    require(static_cast<bool>(std::cout), "Stein output write failed");
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: r497-stein RAW_R491_CHAIN NEW_AUDIT_FILE\n"
                     "       r497-stein --controls DIMENSION\n";
        return 2;
    }
    try {
        if (std::string(argv[1]) == "--controls") {
            const auto dimension = parse_unsigned(argv[2]);
            require(dimension == 2 || dimension == 4, "control dimension must be 2 or 4");
            const Parameters parameters(static_cast<int>(dimension));
            gaussian_receipt(static_cast<int>(dimension), parameters.gaussian);
        } else {
            reduce_stein(argv[1], argv[2]);
        }
    } catch (const std::exception& error) {
        std::cerr << "r497-stein: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

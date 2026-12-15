#include "r497a_stein_pinned.hpp"

namespace {

using LinkCounts = std::array<int, 3>;

std::vector<Dense> first_derivative_modes(const Parameters& parameters) {
    const auto& layout = parameters.layout;
    const int n = layout.types;
    std::vector<Dense> modes(layout.cells, Dense(static_cast<std::size_t>(n * n), 0.0));
    for (int k = 0; k < layout.cells; ++k) {
        auto& mode = modes[k];
        for (const auto& term : parameters.terms) {
            if (!term.representative || term.left == term.right) {
                continue;
            }
            const int i = term.left % n;
            const int j = term.right % n;
            const int ci = term.left / n;
            const int cj = term.right / n;
            const int shifted = k ^ 1;
            mode[i * n + j] += term.first * walsh_sign(shifted, ci) * walsh_sign(k, cj);
            mode[j * n + i] -= term.first * walsh_sign(shifted, cj) * walsh_sign(k, ci);
        }
    }
    return modes;
}

std::vector<double> linear_divergence(const Parameters& parameters) {
    const auto& layout = parameters.layout;
    const int n = layout.types;
    const auto& covariance = parameters.covariance;
    std::vector<double> result(layout.native.size(), 0.0);
    for (const auto& term : parameters.terms) {
        const double trace = covariance.entry(term.left, term.right) *
                             (term.parallel + 2.0 * term.perpendicular);
        result[term.left] -= 0.5 * trace;
        if (term.left != term.right) {
            result[term.right] -= 0.5 * trace;
        }
    }

    const auto modes = first_derivative_modes(parameters);
    std::vector<double> by_type(n, 0.0);
    for (int k = 0; k < layout.cells; ++k) {
        const auto& m = modes[k];
        Dense transposed(m.size());
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                transposed[i * n + j] = m[j * n + i];
            }
        }
        const auto left = multiply_dense(covariance.block(k), transposed, n);
        const auto right = multiply_dense(covariance.block(k ^ 1), m, n);
        // On the two transverse colors, GBGB has complex block
        // G_k M_k^T G_(k^1) M_k. The factor 2 cancels the Hessian factor 1/2.
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                by_type[i] += left[i * n + j] * right[j * n + i] / layout.cells;
            }
        }
    }
    long double total = 0.0L;
    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i] += by_type[i % n];
        total += result[i];
    }
    require(std::abs(total + parameters.gaussian) < 2e-10L,
            "linkwise linear divergence does not sum to the Gaussian trace");
    return result;
}

struct BareStein {
    VectorField direction;
    std::vector<double> divergence;
};

BareStein uncut(const Parameters& parameters, const std::vector<double>& linear,
               const VectorField& x) {
    VectorField ax(x.size());
    VectorField bx(x.size());
    apply_a(parameters.terms, x, ax);
    apply_b(parameters.terms, x, bx);
    const auto gbx = parameters.covariance.apply(bx);
    const double score = static_cast<double>(0.5L * dot(x, bx));
    VectorField gradient(x.size());
    apply_b(parameters.terms, gbx, gradient);

    std::vector<double> divergence(linear);
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (int a = 0; a < 3; ++a) {
            gradient[i][a] = 0.5 * (-ax[i][a] + score * bx[i][a] + gradient[i][a]);
        }
        // The term proportional to the score has zero color trace in GB.
        divergence[i] += 0.5 * vector_dot(bx[i], gbx[i]);
    }
    return {parameters.covariance.apply(gradient), std::move(divergence)};
}

Cutoff link_window(const Vec3& y, double r, const Vec3& direction, double root_beta) {
    if (r <= cutoff_inner) {
        return {1.0L, 0.0L};
    }
    if (r >= cutoff_outer) {
        return {0.0L, 0.0L};
    }
    const long double u = r - cutoff_inner;
    const long double left = 1.0L - u;
    return {left * left * left * (1.0L + 3.0L * u + 6.0L * u * u),
            -30.0L * u * u * left * left * vector_dot(y, direction) / (r * root_beta)};
}

VectorField scaled_coordinates(const Chart& chart, double root_beta) {
    VectorField x = chart.logarithms;
    for (auto& link : x) {
        for (double& component : link) {
            component *= root_beta;
        }
    }
    return x;
}

struct LinkwiseStein {
    long double value;
    DensityDerivative density;
    long double divergence;
    long double cutoff_derivative;
    VectorField bare;
    VectorField weighted;
    std::vector<double> bare_divergence;
    std::vector<Cutoff> windows;
    LinkCounts counts;
};

LinkwiseStein evaluate_linkwise(const Parameters& parameters, const std::vector<double>& linear,
                                int beta, const std::vector<Quaternion>& field) {
    const Chart chart = logarithms(field, parameters.layout);
    require(chart.interior, "raw field touches the exact logarithm cut locus");
    const double root_beta = std::sqrt(beta);
    auto bare = uncut(parameters, linear, scaled_coordinates(chart, root_beta));
    VectorField weighted(bare.direction.size());
    std::vector<Cutoff> windows(bare.direction.size());
    long double divergence = 0.0L;
    long double cutoff_derivative = 0.0L;
    LinkCounts counts{};
    for (std::size_t i = 0; i < bare.direction.size(); ++i) {
        const auto window = link_window(chart.logarithms[i], chart.radii[i], bare.direction[i],
                                        root_beta);
        windows[i] = window;
        divergence += window.value * bare.divergence[i];
        cutoff_derivative += window.directional;
        for (int a = 0; a < 3; ++a) {
            weighted[i][a] = static_cast<double>(window.value * bare.direction[i][a]);
        }
        const double radius = chart.radii[i];
        const int region = radius <= cutoff_inner ? 0 : radius < cutoff_outer ? 1 : 2;
        ++counts[region];
    }

    const auto density = density_derivative(parameters.geometry, parameters.layout, chart,
                                            weighted, root_beta);
    const long double total = density.force + density.haar + divergence + cutoff_derivative;
    require(std::isfinite(total) && std::isfinite(density.force) && std::isfinite(density.haar) &&
                std::isfinite(divergence) && std::isfinite(cutoff_derivative),
            "nonfinite linkwise Wilson Stein calculation");
    return {total, density, divergence, cutoff_derivative, std::move(bare.direction),
            std::move(weighted), std::move(bare.divergence), std::move(windows), counts};
}

void check_window_controls() {
    const auto middle = link_window({2.0, 0.0, 0.0}, 2.0, {0.5, 0.0, 0.0}, 2.0);
    const auto tangential = link_window({2.0, 0.0, 0.0}, 2.0, {0.0, 1.0, 1.0}, 2.0);
    const auto inner = link_window({1.5, 0.0, 0.0}, 1.5, {0.5, 0.0, 0.0}, 2.0);
    const auto outer = link_window({2.5, 0.0, 0.0}, 2.5, {0.5, 0.0, 0.0}, 2.0);
    require(middle.value == 0.5L && middle.directional == -15.0L / 32.0L &&
                tangential.directional == 0.0L && inner.value == 1.0L &&
                inner.directional == 0.0L && outer.value == 0.0L && outer.directional == 0.0L,
            "closed-form linkwise cutoff controls failed");
}

void check_local_divergence(const Parameters& parameters, const std::vector<double>& linear,
                            const VectorField& x, const std::vector<int>& probes, bool weighted) {
    constexpr double root_beta = 2.0;
    const auto bare = uncut(parameters, linear, x);
    for (const int i : probes) {
        Vec3 y = x[i];
        for (double& coordinate : y) {
            coordinate /= root_beta;
        }
        const auto window = link_window(y, std::sqrt(vector_dot(y, y)), bare.direction[i],
                                        root_beta);
        const long double expected = weighted
            ? window.value * bare.divergence[i] + window.directional
            : bare.divergence[i];
        const double step = weighted ? 1.0 / 8192.0 : 1.0 / 8.0;
        long double observed = 0.0L;
        VectorField probe = x;
        for (int a = 0; a < 3; ++a) {
            const auto at = [&](double offset) {
                probe[i][a] = x[i][a] + offset * step;
                const auto v = uncut(parameters, linear, probe).direction[i];
                if (!weighted) {
                    return static_cast<long double>(v[a]);
                }
                Vec3 log = probe[i];
                for (double& coordinate : log) {
                    coordinate /= root_beta;
                }
                return link_window(log, std::sqrt(vector_dot(log, log)), v, root_beta).value * v[a];
            };
            const long double inner_plus = at(1);
            const long double inner_minus = at(-1);
            const long double outer_plus = at(2);
            const long double outer_minus = at(-2);
            observed += (8.0L * (inner_plus - inner_minus) - (outer_plus - outer_minus)) /
                        (12.0L * step);
            probe[i][a] = x[i][a];
        }
        const long double tolerance = weighted ? 2e-8L : 2e-10L;
        require(std::abs(observed - expected) <= tolerance * (1.0L + std::abs(expected)),
                "synthetic linkwise divergence did not match differentiated coordinates");
    }
}

void check_linkwise_controls(const Parameters& parameters, const std::vector<double>& linear) {
    check_window_controls();
    constexpr int beta = 4;
    const int count = static_cast<int>(parameters.layout.native.size());
    VectorField x(count);
    std::vector<Quaternion> field(parameters.geometry.links.size(), identity);
    for (int i = 0; i < count; ++i) {
        for (int a = 0; a < 3; ++a) {
            x[i][a] = ((3 * i + 2 * a) % 11 - 5) / 16.0;
        }
        field[parameters.layout.native[i]] =
            exponential({x[i][0] / 2.0, x[i][1] / 2.0, x[i][2] / 2.0});
    }
    const auto product = evaluate_stein(parameters.geometry, parameters.layout, parameters.terms,
                                        parameters.covariance, parameters.gaussian, beta, field,
                                        true);
    const auto linkwise = evaluate_linkwise(parameters, linear, beta, field);
    require(linkwise.counts == LinkCounts{count, 0, 0} &&
                std::abs(linkwise.value - product.value) < 2e-10L,
            "linkwise and product corrections differ on plateau");
    const std::vector<int> probes{0, 1, parameters.layout.types, count / 2, count - 1};
    check_local_divergence(parameters, linear, x, probes, false);
    x[0] = {4.0, 0.0, 0.0};
    x[count - 1] = {0.0, 5.5, 0.0};
    check_local_divergence(parameters, linear, x, probes, true);
}

void audit_linkwise(std::ostream& output, const Header& header, int frame,
                    const LinkwiseStein& value, const FreeLayout& layout) {
    output << "AUDIT " << header.cell << ' ' << header.replica << ' ' << frame << ' '
           << value.density.force << ' ' << value.density.haar << ' ' << value.divergence << ' '
           << value.cutoff_derivative << '\n';
    for (std::size_t native = 0; native < layout.index.size(); ++native) {
        const int i = layout.index[native];
        if (i >= 0) {
            output << "DIR " << header.cell << ' ' << header.replica << ' ' << frame << ' '
                   << native << ' ' << value.windows[i].value;
            for (const double a : value.bare[i]) {
                output << ' ' << a;
            }
            for (const double a : value.weighted[i]) {
                output << ' ' << a;
            }
            output << ' ' << value.bare_divergence[i] << ' ' << value.windows[i].directional << '\n';
        }
    }
}

void reduce_linkwise(const std::string& raw_path, const std::string& audit_path) {
    std::ifstream input(raw_path, std::ios::binary);
    require(static_cast<bool>(input), "cannot open registered R491 chain");
    const auto header = read_header(input);
    require(header.cell == 1 || header.cell == 2 || header.cell == 4 || header.cell == 5 ||
                header.cell == 6,
            "cell is outside the registered linkwise Stein replay");
    const Parameters parameters(header.dimension);
    const auto linear = linear_divergence(parameters);
    check_linkwise_controls(parameters, linear);
    gaussian_receipt(header.dimension, parameters.gaussian);

    std::vector<Quaternion> field(parameters.geometry.links.size());
    std::vector<unsigned char> bytes(32 * field.size());
    check_payload_size(input, bytes.size());

    std::ostringstream rows;
    std::ostringstream audits;
    rows << std::scientific << std::setprecision(17);
    audits << std::scientific << std::setprecision(17);
    std::array<long long, 3> link_counts{};
    for (int frame = 0; frame < frames_per_chain; ++frame) {
        input.read(reinterpret_cast<char*>(bytes.data()), static_cast<std::streamsize>(bytes.size()));
        require(input.gcount() == static_cast<std::streamsize>(bytes.size()), "truncated R491 frame");
        decode_frame(bytes, parameters.geometry, field, frame);
        const auto base = reduce_frame(header, parameters.geometry, parameters.harmonic, field);
        const auto stein = evaluate_linkwise(parameters, linear, header.beta, field);
        for (std::size_t i = 0; i < link_counts.size(); ++i) {
            link_counts[i] += stein.counts[i];
        }
        rows << "STEIN " << header.cell << ' ' << header.replica << ' ' << frame << ' '
             << base.correction << ' ' << stein.value << ' ' << base.correction - stein.value
             << '\n';
        if (std::binary_search(audited_frames.begin(), audited_frames.end(), frame)) {
            audit_linkwise(audits, header, frame, stein, parameters.layout);
        }
    }
    save_audit(audit_path, audits.str());
    std::cout << rows.str();
    std::cout.flush();
    require(static_cast<bool>(std::cout), "linkwise Stein output write failed");
    std::cerr << "WINDOW " << header.cell << ' ' << header.replica << ' ' << link_counts[0] << ' '
              << link_counts[1] << ' ' << link_counts[2] << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: r497-linkwise RAW_R491_CHAIN NEW_AUDIT_FILE\n"
                     "       r497-linkwise --controls DIMENSION\n";
        return 2;
    }
    try {
        if (std::string(argv[1]) == "--controls") {
            const auto dimension = parse_unsigned(argv[2]);
            require(dimension == 2 || dimension == 4, "control dimension must be 2 or 4");
            const Parameters parameters(static_cast<int>(dimension));
            const auto linear = linear_divergence(parameters);
            check_linkwise_controls(parameters, linear);
            gaussian_receipt(static_cast<int>(dimension), parameters.gaussian);
        } else {
            reduce_linkwise(argv[1], argv[2]);
        }
    } catch (const std::exception& error) {
        std::cerr << "r497-linkwise: " << error.what() << '\n';
        return 1;
    }
    return 0;
}

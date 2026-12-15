#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using Integer = boost::multiprecision::cpp_int;

constexpr int digits = 112;
constexpr int pad = 2;

const Integer& scale() {
    static const Integer value("1" + std::string(digits, '0'));
    return value;
}

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

Integer floor_ratio(const Integer& numerator, const Integer& denominator) {
    Integer quotient = numerator / denominator;
    if (numerator < 0 && numerator % denominator != 0) {
        --quotient;
    }
    return quotient;
}

Integer ceil_ratio(const Integer& numerator, const Integer& denominator) {
    return -floor_ratio(-numerator, denominator);
}

struct Interval {
    Integer lo;
    Integer hi;
};

Interval whole(int value) {
    Integer exact = value * scale();
    return {exact, exact};
}

Interval rational(int numerator, int denominator) {
    const Integer scaled = numerator * scale();
    return {floor_ratio(scaled, denominator), ceil_ratio(scaled, denominator)};
}

Interval operator+(const Interval& left, const Interval& right) {
    return {left.lo + right.lo, left.hi + right.hi};
}

Interval operator-(const Interval& left, const Interval& right) {
    return {left.lo - right.hi, left.hi - right.lo};
}

Interval operator-(const Interval& value) {
    return {-value.hi, -value.lo};
}

Interval operator*(const Interval& left, const Interval& right) {
    if (left.lo >= 0 && right.lo >= 0) {
        return {floor_ratio(left.lo * right.lo, scale()),
                ceil_ratio(left.hi * right.hi, scale())};
    }
    const std::array<Integer, 4> products{
        left.lo * right.lo, left.lo * right.hi, left.hi * right.lo, left.hi * right.hi,
    };
    const auto extremes = std::minmax_element(products.begin(), products.end());
    return {floor_ratio(*extremes.first, scale()), ceil_ratio(*extremes.second, scale())};
}

Interval operator*(int factor, const Interval& interval) {
    require(factor >= 0, "negative integer multiplication");
    return {factor * interval.lo, factor * interval.hi};
}

Interval operator/(const Interval& left, const Interval& right) {
    if (right.hi < 0) {
        return (-left) / (-right);
    }
    require(right.lo > 0, "interval denominator contains zero");
    const Integer& lower_divisor = left.lo >= 0 ? right.hi : right.lo;
    const Integer& upper_divisor = left.hi >= 0 ? right.lo : right.hi;
    return {floor_ratio(left.lo * scale(), lower_divisor),
            ceil_ratio(left.hi * scale(), upper_divisor)};
}

Interval operator/(const Interval& interval, int divisor) {
    require(divisor > 0, "nonpositive integer division");
    return {floor_ratio(interval.lo, divisor), ceil_ratio(interval.hi, divisor)};
}

Interval square(const Interval& value) {
    if (value.lo >= 0) {
        return value * value;
    }
    if (value.hi <= 0) {
        return (-value) * (-value);
    }
    const Integer left = -value.lo;
    const Integer& radius = std::max(left, value.hi);
    return {0, ceil_ratio(radius * radius, scale())};
}

Interval power(Interval base, unsigned exponent) {
    Interval result = whole(1);
    while (exponent > 0) {
        if ((exponent & 1U) != 0) {
            result = result * base;
        }
        exponent >>= 1U;
        if (exponent > 0) {
            base = square(base);
        }
    }
    return result;
}

Interval root(const Interval& value) {
    require(value.lo >= 0, "negative square-root enclosure");
    const Integer low_input = value.lo * scale();
    const Integer high_input = value.hi * scale();
    const Integer lower = sqrt(low_input);
    Integer upper = sqrt(high_input);
    if (upper * upper < high_input) {
        ++upper;
    }
    return {lower, upper};
}

Integer maximum_absolute(const Interval& value) {
    const Integer left = -value.lo;
    return std::max(left, value.hi);
}

Interval absolute(const Interval& value) {
    if (value.lo >= 0) {
        return value;
    }
    if (value.hi <= 0) {
        return -value;
    }
    return {0, maximum_absolute(value)};
}

Interval symmetric_remainder(const Interval& value, const Interval& upper_error) {
    require(upper_error.hi >= 0, "negative symmetric error");
    return {value.lo - upper_error.hi, value.hi + upper_error.hi};
}

Interval positive_remainder(const Interval& value, const Interval& upper_error) {
    require(upper_error.hi >= 0, "negative positive error");
    return {value.lo, value.hi + upper_error.hi};
}

bool intersects(const Interval& left, const Interval& right) {
    return std::max(left.lo, right.lo) <= std::min(left.hi, right.hi);
}

Integer width_bound(int decimal_power) {
    return Integer("1" + std::string(digits - decimal_power, '0'));
}

std::string decimal(const Integer& value) {
    const Integer magnitude = value < 0 ? -value : value;
    auto output = magnitude.str();
    if (output.size() <= digits) {
        output.insert(output.begin(), digits + 1 - output.size(), '0');
    }
    output.insert(output.end() - digits, '.');
    if (value < 0) {
        output.insert(output.begin(), '-');
    }
    return output;
}

Interval bessel_i(int order, int beta) {
    Interval term = whole(1);
    for (int n = 1; n <= order; ++n) {
        term = beta * term / (2 * n);
    }
    Interval value = whole(0);
    for (int j = 0; j < 160; ++j) {
        value = value + term;
        term = (beta * beta) * term / (4 * (j + 1) * (order + j + 1));
    }
    const auto next_ratio = rational(beta * beta, 4 * 161 * (order + 161));
    return positive_remainder(value, term / (whole(1) - next_ratio));
}

Interval atan_inverse(int denominator) {
    Interval term = rational(1, denominator);
    Interval total = whole(0);
    for (int j = 0; j < 100; ++j) {
        const auto addend = term / (2 * j + 1);
        total = j % 2 == 0 ? total + addend : total - addend;
        term = term / (denominator * denominator);
    }
    return symmetric_remainder(total, term / 201);
}

Interval cosine(const Interval& angle) {
    const auto squared = square(angle);
    Interval term = whole(1);
    Interval total = whole(0);
    for (int j = 0; j < 90; ++j) {
        total = j % 2 == 0 ? total + term : total - term;
        term = term * squared / ((2 * j + 1) * (2 * j + 2));
    }
    return symmetric_remainder(total, term);
}

class FourierGrid {
public:
    explicit FourierGrid(int period) : period_(period), cosines_(period / 2 + 1) {
        const Interval pi = 16 * atan_inverse(5) - 4 * atan_inverse(239);
        for (int j = 0; j <= period / 2; ++j) {
            cosines_[j] = cosine((2 * j) * pi / period);
        }
    }

    const Interval& cosine_at(int multiple) const {
        const int remainder = multiple % period_;
        return cosines_[std::min(remainder, period_ - remainder)];
    }

    Interval wave_number_squared(int mode) const {
        return 2 * (whole(1) - cosine_at(mode));
    }

private:
    int period_;
    std::vector<Interval> cosines_;
};

Interval twice_atanh(const Interval& u) {
    const auto squared = square(u);
    Interval term = u;
    Interval total = whole(0);
    for (int j = 0; j < 145; ++j) {
        total = total + term / (2 * j + 1);
        term = term * squared;
    }
    const Interval magnitude{0, maximum_absolute(term)};
    return symmetric_remainder(2 * total, 2 * magnitude / 291 / (whole(1) - squared));
}

Interval negative_log(Interval ratio) {
    require(ratio.lo > 0 && ratio.hi < scale(), "invalid positive transfer ratio");
    int shifts = 0;
    while (ratio.lo < scale() / 2) {
        ratio = 2 * ratio;
        ++shifts;
    }
    require(ratio.hi <= scale(), "log reduction extends above one");
    static const Interval log_two = twice_atanh(rational(1, 3));
    const auto u = (ratio - whole(1)) / (ratio + whole(1));
    return shifts * log_two - twice_atanh(u);
}

struct Gates {
    bool passed = true;

    void check(bool condition, const std::string& message) {
        if (!condition) {
            std::cerr << "FAIL " << message << '\n';
            passed = false;
        }
    }
};

std::vector<int> all_modes(int residual) {
    if (residual == 8) {
        return {1, 2, 4};
    }
    if (residual == 256) {
        return {16, 20, 22};
    }
    return {32, 40, 41, 42, 43, 44, 45};
}

std::vector<std::vector<int>> filter_modes(int residual) {
    if (residual == 8) {
        return {};
    }
    if (residual == 256) {
        return {{16, 20, 22}};
    }
    return {{32, 40, 45}, {32, 40, 42, 43, 45}, {32, 40, 41, 42, 43, 44, 45}};
}

class Transfer {
public:
    Transfer(int links, int beta, int cutoff, int native_period)
        : cutoff_(cutoff), powers_(cutoff + 1, std::vector<Interval>(native_period + 1)),
          ratios_(cutoff), bound_ratio_(power(rational(beta, 2 * (cutoff + 2)), links)) {
        require(bound_ratio_.hi < scale(), "label tail has no ratio bound");
        std::vector<Interval> bessel(cutoff + 1);
        for (int k = 0; k <= cutoff_; ++k) {
            bessel[k] = bessel_i(k + 1, beta);
        }
        for (int k = 0; k <= cutoff_; ++k) {
            const auto eigenvalue = k == 0 ? whole(1) : power(bessel[k] / bessel[0], links);
            powers_[k][0] = whole(1);
            for (int step = 1; step <= native_period; ++step) {
                powers_[k][step] = powers_[k][step - 1] * eigenvalue;
            }
            if (k < cutoff_) {
                ratios_[k] = power(bessel[k + 1] / bessel[k], links);
            }
        }
    }

    int cutoff() const {
        return cutoff_;
    }

    const Interval& ratio(int k) const {
        return ratios_[k];
    }

    Interval tail_majorant(int exponent) const {
        return powers_[cutoff_][exponent] / (whole(1) - power(bound_ratio_, exponent));
    }

    Interval omitted_trace(int period) const {
        return tail_majorant(period) * power(bound_ratio_, period);
    }

    Interval trace(int period) const {
        Interval partial = whole(0);
        for (const auto& eigenvalue_powers : powers_) {
            partial = partial + eigenvalue_powers[period];
        }
        return positive_remainder(partial, omitted_trace(period));
    }

    Interval ordered_pair_numerator(int left, int right) const {
        Interval partial = whole(0);
        for (int i = 0; i <= cutoff_; ++i) {
            for (int neighbor : {i - 1, i + 1}) {
                if (neighbor >= 0 && neighbor <= cutoff_) {
                    partial = partial + powers_[i][left] * powers_[neighbor][right];
                }
            }
        }
        // The second trace has the same entries since the character mark is self-adjoint.
        return 2 * partial;
    }

    Interval folded_mass(int k, int residual, const Interval& native_trace) const {
        return 2 * (powers_[k][residual + pad] * powers_[k + 1][pad]) / native_trace;
    }

private:
    int cutoff_;
    std::vector<std::vector<Interval>> powers_;
    std::vector<Interval> ratios_;
    Interval bound_ratio_;
};

Interval sampled_dft(const std::vector<Interval>& time_data, int mode, const FourierGrid& grid) {
    Interval result = whole(0);
    for (std::size_t j = 0; j < time_data.size(); ++j) {
        result = result + time_data[j] * grid.cosine_at(mode * static_cast<int>(j));
    }
    return result;
}

Interval spectral_weight(const Interval& ratio, const Interval& k_squared, int residual) {
    const auto numerator = (whole(1) - power(ratio, residual)) * (whole(1) - square(ratio));
    const auto denominator = square(whole(1) - ratio) + ratio * k_squared;
    return numerator / denominator;
}

Interval spectral_dft(const Transfer& transfer, const std::vector<Interval>& mass,
                      int residual, const Interval& k_squared) {
    Interval result = whole(0);
    for (int k = 0; k < transfer.cutoff(); ++k) {
        result = result + mass[k] * spectral_weight(transfer.ratio(k), k_squared, residual);
    }
    return result;
}

Interval u_squared(const Interval& ratio) {
    return square(whole(1) - ratio) / ratio;
}

Interval compact_coordinate(const Interval& ratio, const Interval& anchor_squared) {
    return anchor_squared / (anchor_squared + u_squared(ratio));
}

Interval chebyshev(int n, const Interval& y) {
    Interval previous = whole(1);
    Interval current = y;
    for (int j = 2; j <= n; ++j) {
        const auto next = 2 * (y * current) - previous;
        previous = current;
        current = next;
    }
    return current;
}

struct Shell {
    std::string name;
    int lower_eighths;
    int upper_eighths;
    int reference_eighths;
};

struct Filter {
    int half_degree;
    Interval w_lower;
    Interval z_reference;
    Interval p_coefficient;
    std::vector<Interval> nodes;

    Interval p(const Interval& z) const {
        return p_coefficient * square(chebyshev(half_degree, 2 * z / z_reference - whole(1)));
    }

    Interval q(const Interval& z) const {
        Interval result = whole(1);
        for (const auto& node : nodes) {
            result = result * (whole(1) + node * z);
        }
        return result;
    }

    std::vector<Interval> partial_fractions() const {
        std::vector<Interval> coefficients(nodes.size() + 1);
        const auto chebyshev_leading = power(whole(2), half_degree - 1);
        const auto rescaling = power(whole(2) / z_reference, half_degree);
        Interval node_product = whole(1);
        for (const auto& node : nodes) {
            node_product = node_product * node;
        }
        coefficients[0] = p_coefficient * square(chebyshev_leading * rescaling) / node_product;
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            Interval denominator = whole(1);
            for (std::size_t j = 0; j < nodes.size(); ++j) {
                if (j != i) {
                    denominator = denominator * (whole(1) - nodes[j] / nodes[i]);
                }
            }
            coefficients[i + 1] = p(-whole(1) / nodes[i]) / denominator;
        }
        return coefficients;
    }
};

Filter make_filter(const Shell& shell, const Interval& gap, const Interval& first_ratio,
                   int residual, const std::vector<int>& modes, const FourierGrid& grid) {
    const auto anchor_squared = grid.wave_number_squared(modes[0]);
    const int degree = static_cast<int>(modes.size()) - 1;
    const auto eighth = root(root(root(first_ratio)));
    const auto left_ratio = power(eighth, shell.lower_eighths);
    const auto right_ratio = power(eighth, shell.upper_eighths);
    const auto reference_ratio = power(eighth, shell.reference_eighths);
    const auto lower_edge = shell.lower_eighths * gap / 8;
    const auto w_lower = 2 * (lower_edge * (whole(1) - power(left_ratio, residual))) /
                         (u_squared(right_ratio) + anchor_squared);
    const auto z_reference = compact_coordinate(reference_ratio, anchor_squared);
    const auto z_right = compact_coordinate(right_ratio, anchor_squared);
    require(z_reference.hi < z_right.lo && w_lower.lo > 0, "shell image geometry failed");
    const auto normalization = chebyshev(degree / 2, 2 * z_right / z_reference - whole(1));
    Filter filter{degree / 2, w_lower, z_reference,
                  power(whole(2), degree) / square(normalization), {}};
    for (std::size_t j = 1; j < modes.size(); ++j) {
        auto node = grid.wave_number_squared(modes[j]) / anchor_squared - whole(1);
        require(node.lo >= scale() / 2 && node.hi <= scale() &&
                    (filter.nodes.empty() || node.lo > filter.nodes.back().hi),
                "registered relative node ordering or support failed");
        filter.nodes.push_back(std::move(node));
    }
    return filter;
}

struct Record {
    std::string key;
    std::vector<Interval> fields;
};

void print_row(const std::string& type, const std::string& cell, const std::string& extra,
               const std::vector<Interval>& fields) {
    std::cout << type << ' ' << cell << extra;
    for (const auto& interval : fields) {
        std::cout << ' ' << decimal(interval.lo) << ' ' << decimal(interval.hi);
    }
    std::cout << '\n';
}

std::vector<Record> cell(int links, int beta, int residual, int cutoff,
                         const FourierGrid& grid, Gates& gates) {
    const int native_period = residual + 2 * pad;
    const Transfer transfer(links, beta, cutoff, native_period);
    const auto native_trace = transfer.trace(native_period);
    const auto tail = transfer.tail_majorant(native_period);
    const auto fourier_allowance = (4 * residual) * tail;
    const auto label = std::to_string(links) + " " + std::to_string(beta) + " " +
                       std::to_string(residual) + " " + std::to_string(cutoff);

    const auto gap0 = negative_log(transfer.ratio(0));
    const auto gap1 = negative_log(transfer.ratio(1));
    gates.check(gap1.lo > (9 * gap0 / 8).hi, "SHELL_TRUTH " + label);
    std::vector<Interval> mass(cutoff);
    for (int k = 0; k < cutoff; ++k) {
        mass[k] = transfer.folded_mass(k, residual, native_trace);
    }
    const std::vector<Interval> gap_record{gap0, gap1, mass[0]};
    print_row("GAP", label, "", gap_record);
    std::vector<Record> records{{"GAP", gap_record}};
    std::cout << "TAIL " << label << ' ' << decimal(transfer.omitted_trace(native_period).hi)
              << ' ' << decimal(fourier_allowance.hi) << '\n';

    std::vector<Interval> time_data(residual);
    for (int j = 0; j < residual; ++j) {
        time_data[j] = transfer.ordered_pair_numerator(pad + j, pad + residual - j) / native_trace;
    }
    std::map<int, Interval> euclidean;
    for (const int mode : all_modes(residual)) {
        const auto dft = symmetric_remainder(sampled_dft(time_data, mode, grid), fourier_allowance);
        const auto folded = positive_remainder(
            spectral_dft(transfer, mass, residual, grid.wave_number_squared(mode)),
            fourier_allowance);
        const auto name = "FOURIER " + std::to_string(mode);
        gates.check(intersects(dft, folded), "FOURIER_PATHS " + label + " " + name);
        gates.check(dft.hi - dft.lo <= width_bound(80) &&
                        folded.hi - folded.lo <= width_bound(80),
                    "FOURIER_WIDTH " + label + " " + name);
        euclidean.emplace(mode, dft);
        print_row("FOURIER", label, " " + std::to_string(mode), {dft, folded});
        records.push_back({name, {dft, folded}});
    }

    if (residual == 8) {
        const auto numerator = transfer.ordered_pair_numerator(pad, pad + residual);
        const auto native = positive_remainder(time_data[0], 4 * tail);
        const auto wrong_pad = positive_remainder(
            transfer.ordered_pair_numerator(pad - 1, pad + residual),
            4 * transfer.tail_majorant(native_period - 1)) / native_trace;
        const auto wrong_norm = positive_remainder(numerator, 4 * tail) / transfer.trace(residual);
        gates.check(!intersects(native, wrong_pad), "PAD_MUTANT " + label);
        gates.check(!intersects(native, wrong_norm), "NATIVE_NORM_MUTANT " + label);
        print_row("MUTANT", label, "", {native, wrong_pad, wrong_norm});
        records.push_back({"MUTANT", {native, wrong_pad, wrong_norm}});
    }

    const std::array<Shell, 2> shells{{{"empty", 2, 4, 6}, {"occupied", 7, 9, 10}}};
    for (const auto& modes : filter_modes(residual)) {
        const int degree = static_cast<int>(modes.size()) - 1;
        const Interval anchor_squared = grid.wave_number_squared(modes.front());
        const auto max_weight = whole(1) + whole(1) / root(anchor_squared);
        for (const auto& shell : shells) {
            const auto filter = make_filter(shell, gap0, transfer.ratio(0), residual, modes, grid);
            const auto coefficients = filter.partial_fractions();
            Interval via_euclidean = whole(0);
            Interval amplification = whole(0);
            for (std::size_t j = 0; j < coefficients.size(); ++j) {
                via_euclidean = via_euclidean + coefficients[j] * euclidean.at(modes[j]);
                amplification = amplification + absolute(coefficients[j]);
            }
            via_euclidean = via_euclidean / filter.w_lower;
            amplification = amplification / filter.w_lower;

            Interval via_positive = whole(0);
            for (int k = 0; k < cutoff; ++k) {
                const auto ratio = transfer.ratio(k);
                const auto z = compact_coordinate(ratio, anchor_squared);
                via_positive = via_positive + mass[k] * spectral_weight(ratio, anchor_squared, residual) *
                                                filter.p(z) / filter.q(z);
            }
            via_positive = positive_remainder(
                via_positive / filter.w_lower,
                (2 * tail) * max_weight * filter.p(whole(1)) / filter.w_lower);
            const auto name = shell.name + " " + std::to_string(degree);
            gates.check(intersects(via_euclidean, via_positive), "FILTER_PATHS " + label + " " + name);
            gates.check(via_euclidean.hi - via_euclidean.lo <= width_bound(55) &&
                            via_positive.hi - via_positive.lo <= width_bound(55),
                        "FILTER_WIDTH " + label + " " + name);
            if (shell.name == "occupied") {
                gates.check(via_positive.lo > mass[0].hi, "OCCUPIED_MASS " + label + " " + name);
            }
            if (residual == 2048 && degree == 6 && shell.name == "empty") {
                const auto predicted = mass[0] / 10;
                gates.check(via_positive.hi <= predicted.lo && via_euclidean.hi <= predicted.lo,
                            "EMPTY_SUPPRESSION " + label);
            }
            print_row("FILTER", label, " " + name, {via_euclidean, via_positive});
            records.push_back({"FILTER " + name, {via_euclidean, via_positive}});
            print_row("AMP", label, " " + name, {amplification});
            records.push_back({"AMP " + name, {amplification}});
        }
    }
    return records;
}

void compare_cutoffs(const std::vector<Record>& small, const std::vector<Record>& big,
                     const std::string& context, Gates& gates) {
    require(small.size() == big.size(), "cutoffs produced different record counts");
    for (std::size_t j = 0; j < small.size(); ++j) {
        require(small[j].key == big[j].key && small[j].fields.size() == big[j].fields.size(),
                "cutoffs produced different record layouts");
        for (std::size_t field = 0; field < small[j].fields.size(); ++field) {
            gates.check(intersects(small[j].fields[field], big[j].fields[field]),
                        "CUTOFF_INTERSECTION " + context + " " + small[j].key + " " +
                            std::to_string(field));
        }
    }
}

}  // namespace

int main() {
    try {
        Gates gates;
        for (int residual : {8, 256, 2048}) {
            const FourierGrid grid(residual);
            for (int links : {2, 4}) {
                for (int beta : {1, 4, 8}) {
                    const auto context = std::to_string(links) + " " + std::to_string(beta) + " " +
                                         std::to_string(residual);
                    try {
                        const auto small = cell(links, beta, residual, 12, grid, gates);
                        const auto big = cell(links, beta, residual, 24, grid, gates);
                        compare_cutoffs(small, big, context, gates);
                    } catch (const std::exception& error) {
                        gates.check(false, "STRUCTURAL " + context + " " + error.what());
                    }
                }
            }
        }
        std::cout.flush();
        require(static_cast<bool>(std::cout), "output write failed");
        std::cerr << (gates.passed ? "R502 PRIMARY PASS\n" : "R502 PRIMARY FAILED\n");
        return gates.passed ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << "R502 failure: " << error.what() << '\n';
        return 1;
    }
}

#include <cmath>
#include <utility>
#include <vector>

std::pair<long double, long double> calculate(int L) {
    long double pi = std::acos(-1.0L);
    long double N = static_cast<long double>(4 * L);
    long double L4 = static_cast<long double>(L) * static_cast<long double>(L) *
                     static_cast<long double>(L) * static_cast<long double>(L);

    std::vector<long double> a(N), b(N), s(N);

    for (int k = 0; k < static_cast<int>(N); ++k) {
        long double sin1 = std::sin(pi * static_cast<long double>(k) / N);
        long double sin2 = std::sin(pi * static_cast<long double>(L) * static_cast<long double>(k) / N);
        a[k] = 4.0L * sin1 * sin1;
        b[k] = 4.0L * sin2 * sin2;
        if (k == 0) {
            s[k] = L * L;
        } else {
            s[k] = b[k] / a[k];
        }
    }

    long double line = 0.0L;
    long double avg = 0.0L;

    for (int i = 0; i < static_cast<int>(N); ++i) {
        for (int j = 0; j < static_cast<int>(N); ++j) {
            for (int k = 0; k < static_cast<int>(N); ++k) {
                for (int m = 0; m < static_cast<int>(N); ++m) {
                    long double den = a[i] + a[j] + a[k] + a[m];
                    if (den > 0.0L) {
                        long double v = (s[i] * b[j] + s[j] * b[i]) / den;
                        line += v;
                        avg += v * s[k] * s[m] / L4;
                    }
                }
            }
        }
    }

    long double N4 = N * N * N * N;
    return {line / N4, avg / N4};
}

#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    try {
        const std::vector<int> core = {2, 4, 8, 16, 32};
        auto lengths = core;
        if (argc == 2 && std::string(argv[1]) == "--stretch") {
            lengths = {64};
        } else if (argc != 1) {
            throw std::invalid_argument("usage: maxwell_qwen [--stretch]");
        }
        std::cout << std::setprecision(18);
        for (int length : lengths) {
            const auto [line, averaged] = calculate(length);
            constexpr long double tolerance = 2e-8L;
            if (!std::isfinite(line) || !std::isfinite(averaged) ||
                line < length / 4.0L - tolerance || averaged < -tolerance ||
                averaged > 2.0L + tolerance) {
                throw std::runtime_error("Maxwell variance bounds did not pass");
            }
            std::cout << "VAR " << length << " " << 4 * length <<
                         " " << line << " " << averaged << "\n";
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return 1;
    }
}

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using ld = long double;

struct Accumulator {
    ld sum = 0.0L;
    ld correction = 0.0L;

    void add(ld x) {
        ld y = x - correction;
        ld t = sum + y;
        correction = (t - sum) - y;
        sum = t;
    }
};

struct GLRule {
    int n;
    std::vector<ld> x, w;
};

static GLRule makeGL(int n) {
    GLRule rule;
    rule.n = n;
    rule.x.resize(n);
    rule.w.resize(n);

    const ld pi = std::acos(-1.0L);
    const ld eps = 4.0L * std::numeric_limits<ld>::epsilon();

    for (int i = 0; i < (n + 1) / 2; ++i) {
        ld z = std::cos(pi * (static_cast<ld>(i) + 0.75L) /
                        (static_cast<ld>(n) + 0.5L));

        for (int iteration = 0; iteration < 100; ++iteration) {
            ld pm2 = 1.0L;
            ld pm1 = z;
            for (int k = 2; k <= n; ++k) {
                ld p = ((2.0L * k - 1.0L) * z * pm1 -
                        (k - 1.0L) * pm2) / k;
                pm2 = pm1;
                pm1 = p;
            }
            ld dp = n * (z * pm1 - pm2) / (z * z - 1.0L);
            ld dz = pm1 / dp;
            z -= dz;
            if (std::fabs(dz) <= eps * (1.0L + std::fabs(z)))
                break;
        }

        ld pm2 = 1.0L;
        ld pm1 = z;
        for (int k = 2; k <= n; ++k) {
            ld p = ((2.0L * k - 1.0L) * z * pm1 -
                    (k - 1.0L) * pm2) / k;
            pm2 = pm1;
            pm1 = p;
        }
        ld dp = n * (z * pm1 - pm2) / (z * z - 1.0L);
        ld weight = 2.0L / ((1.0L - z * z) * dp * dp);

        rule.x[i] = -z;
        rule.x[n - 1 - i] = z;
        rule.w[i] = weight;
        rule.w[n - 1 - i] = weight;
    }
    return rule;
}

struct PairRule {
    std::vector<ld> weight;
    std::vector<ld> r2;
    std::vector<ld> remaining;
};

static PairRule makePairRule(ld beta, const GLRule& gl) {
    PairRule p;
    const int n = gl.n;
    p.weight.resize(n);
    p.r2.resize(n);
    p.remaining.resize(n);

    const ld pi = std::acos(-1.0L);
    const ld midpoint = pi / 4.0L;
    const ld halfwidth = pi / 4.0L;

    for (int i = 0; i < n; ++i) {
        ld t = midpoint + halfwidth * gl.x[i];
        ld st = std::sin(t);
        ld ct = std::cos(t);
        ld r = 2.0L * st;
        ld r2 = r * r;
        ld density = (16.0L / pi) * st * st * ct * ct;

        p.r2[i] = r2;
        p.remaining[i] = 4.0L - r2;
        p.weight[i] = halfwidth * gl.w[i] * density *
                      std::exp(-beta * r2 / 2.0L);
    }
    return p;
}

struct AngularMoments {
    ld q, t, u, a;
};

/*
 * Positive series with z = h*r and
 * p_k = z^(2k)/(4^k k!(k+1)!):
 *
 * Q       = sum p_k
 * Q-Q''   = sum 3*p_k/(2(k+2))
 * 2Q+Q''  = sum 3(2k+3)*p_k/(2(k+2))
 * rQ'     = (2/h) sum k*p_k.
 */
static AngularMoments angularMoments(ld z2, ld h) {
    ld p = 1.0L;
    ld q = 0.0L, t = 0.0L, u = 0.0L, kp = 0.0L;
    const ld tolerance = 1.0e-22L;
    const int maxTerms = 4096;

    for (int k = 0; k < maxTerms; ++k) {
        ld kf = static_cast<ld>(k);
        q += p;
        t += p * (3.0L / (2.0L * (kf + 2.0L)));
        u += p * (3.0L * (2.0L * kf + 3.0L) /
                  (2.0L * (kf + 2.0L)));
        kp += kf * p;

        ld ratio = z2 / (4.0L * (kf + 1.0L) * (kf + 2.0L));
        if (k >= 1 && ratio < 0.5L && p < tolerance * q) {
            ld a = (h == 0.0L) ? 0.0L : 2.0L * kp / h;
            return {q, t, u, a};
        }
        p *= ratio;
    }
    throw std::runtime_error("Bessel moment series did not converge");
}

struct PairMoments {
    ld z, a, parallel, perpendicular, sigma;
};

static PairMoments pairMoments(ld h, const PairRule& rule) {
    Accumulator z, a, par, per, sig;
    const ld h2 = h * h;
    const int n = static_cast<int>(rule.weight.size());

    for (int i = 0; i < n; ++i) {
        AngularMoments ang = angularMoments(h2 * rule.r2[i], h);
        ld w = rule.weight[i];

        z.add(w * ang.q);
        a.add(w * ang.a);
        par.add(w * rule.remaining[i] * ang.t / 3.0L);
        per.add(w * rule.remaining[i] * ang.u / 9.0L);
        sig.add(w * rule.r2[i] * ang.t / 3.0L);
    }

    ld shift = std::exp(-2.0L * h);
    return {z.sum * shift, a.sum * shift, par.sum * shift,
            per.sum * shift, sig.sum * shift};
}

struct Stiffness {
    ld A = 0.0L, B = 0.0L, C = 0.0L;
};

static Stiffness computeStiffness(int d, ld beta, const GLRule& gl,
                                  const PairRule& pairRule) {
    const ld sqrtBeta = std::sqrt(beta);
    const ld center = 2.0L * d * sqrtBeta;
    const ld upper = center + 18.0L;
    const ld midpoint = upper / 2.0L;
    const ld halfwidth = upper / 2.0L;

    Accumulator denominator, numeratorA, numeratorB;
    Accumulator numeratorA2, numeratorProduct;

    for (int i = 0; i < gl.n; ++i) {
        ld g = midpoint + halfwidth * gl.x[i];
        ld h = sqrtBeta * g;
        PairMoments p = pairMoments(h, pairRule);

        ld dg = g - center;
        ld base = halfwidth * gl.w[i] * g * g * g *
                  std::exp(-0.5L * dg * dg);
        ld z2 = p.z * p.z;
        ld a2 = p.a * p.a;
        ld product = p.perpendicular * (p.parallel + p.perpendicular);

        if (d == 2) {
            denominator.add(base * z2);
            numeratorA2.add(base * a2);
            numeratorProduct.add(base * product);
        } else {
            denominator.add(base * z2 * z2);
            numeratorA.add(base * p.z * a2 * p.sigma);
            numeratorB.add(base * p.z * a2 * p.perpendicular);
            numeratorA2.add(base * z2 * a2);
            numeratorProduct.add(base * z2 * product);
        }
    }

    if (!(denominator.sum > 0.0L))
        throw std::runtime_error("Nonpositive outer denominator");

    ld inverse = 1.0L / denominator.sum;
    ld expectationA2 = numeratorA2.sum * inverse;
    ld expectationProduct = numeratorProduct.sum * inverse;

    Stiffness result;
    result.C = 0.25L * (beta * expectationA2 -
                        2.0L * beta * beta * expectationProduct);

    if (d == 4) {
        result.A = 0.25L * beta * beta * d *
                   (numeratorA.sum * inverse);
        result.B = 0.25L * beta * beta * (d - 1) *
                   (numeratorB.sum * inverse);
    }
    return result;
}

static ld besselI(unsigned int m, ld x) {
    if (x == 0.0L)
        return 0.0L;

    ld logFirst = m * std::log(x / 2.0L) -
                  std::lgamma(static_cast<ld>(m) + 1.0L);
    if (logFirst < -700.0L)
        return 0.0L;

    ld term = std::exp(logFirst);
    ld sum = term;
    ld x24 = x * x / 4.0L;
    const ld tolerance = 1.0e-22L;

    for (int k = 0; k < 10000; ++k) {
        term *= x24 / ((static_cast<ld>(k) + 1.0L) *
                       (static_cast<ld>(m) + k + 1.0L));
        sum += term;
        if (term < tolerance * sum)
            return sum;
    }
    throw std::runtime_error("Character Bessel series did not converge");
}

/*
 * The cutoff uses
 * I_m(x) <= (x/2)^m/m! * exp(x^2/(4(m+1))).
 * For m>=8, the polynomial ratio is at most 2, giving a
 * geometric bound for both remaining character sums.
 */
static ld characterC(ld beta) {
    Accumulator denominator, numerator;
    bool controlled = false;

    for (int m = 1; m <= 128; ++m) {
        ld im = besselI(static_cast<unsigned int>(m), beta);
        ld im2 = im * im;
        ld m2 = static_cast<ld>(m) * m;
        ld dterm = m2 * im2 * im2;
        denominator.add(dterm);
        numerator.add((m2 - 1.0L) * dterm);

        if (m < 8 || !(denominator.sum > 0.0L))
            continue;

        ld q = beta / (2.0L * (m + 2.0L));
        ld rho = 2.0L * q * q * q * q;
        if (!(rho < 0.05L))
            continue;

        ld mp = static_cast<ld>(m + 1);
        ld logB = mp * std::log(beta / 2.0L) -
                  std::lgamma(mp + 1.0L) +
                  beta * beta / (4.0L * (mp + 1.0L));
        ld polynomial = mp * mp * (mp * mp - 1.0L);
        ld logNext = std::log(polynomial) + 4.0L * logB;

        ld tail = 0.0L;
        if (logNext >= -650.0L)
            tail = std::exp(logNext) / (1.0L - rho);

        if (tail <= 1.0e-24L * denominator.sum) {
            controlled = true;
            break;
        }
    }

    if (!controlled)
        throw std::runtime_error("Character cutoff was not controlled");

    return (4.0L / 3.0L) * numerator.sum / denominator.sum;
}

int main() {
    try {
        const std::array<std::string, 8> betaNames = {
            "1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8"
        };
        const std::array<ld, 8> betas = {
            1.0L / 64.0L, 1.0L / 16.0L, 1.0L / 4.0L,
            1.0L / 2.0L, 1.0L, 2.0L, 4.0L, 8.0L
        };

        std::vector<GLRule> gl;
        gl.push_back(makeGL(96));
        gl.push_back(makeGL(192));

        std::vector<std::array<PairRule, 2>> pairRules(betas.size());
        for (std::size_t b = 0; b < betas.size(); ++b)
            for (int o = 0; o < 2; ++o)
                pairRules[b][o] = makePairRule(betas[b], gl[o]);

        std::cout << std::scientific << std::setprecision(18);
        const int dimensions[2] = {2, 4};
        const char channels[3] = {'A', 'B', 'C'};

        for (int d : dimensions) {
            const int firstChannel = d == 2 ? 2 : 0;
            for (std::size_t b = 0; b < betas.size(); ++b) {
                std::array<std::array<ld, 3>, 2> values{};
                for (int o = 0; o < 2; ++o) {
                    Stiffness value =
                        computeStiffness(d, betas[b], gl[o],
                                         pairRules[b][o]);
                    values[o] = {value.A, value.B, value.C};
                }

                for (int c = firstChannel; c < 3; ++c) {
                    for (int o = 0; o < 2; ++o) {
                        std::cout << "QUAD " << d << ' ' << betaNames[b]
                                  << ' ' << channels[c] << ' ' << gl[o].n
                                  << ' ' << values[o][c] << '\n';
                    }
                }
            }
        }

        for (std::size_t b = 0; b < betas.size(); ++b) {
            std::cout << "CHAR 2 " << betaNames[b]
                      << " C " << characterC(betas[b]) << '\n';
        }
    } catch (const std::exception& e) {
        std::cerr << "reader error: " << e.what() << '\n';
        return 1;
    }
    return 0;
}

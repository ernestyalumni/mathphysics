#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using ld = long double;

static const ld PI = std::acos(-1.0L);

struct Node {
    ld x, w;
};

// Gauss-Legendre quadrature on [a,b].
static std::vector<Node> gaussLegendre(int n, ld a, ld b) {
    std::vector<ld> x(n), w(n);
    const ld eps = 8 * std::numeric_limits<ld>::epsilon();

    auto evaluate = [&](int n, ld x, ld &p, ld &dp) {
        ld pm1 = 1.0L;
        p = x;
        for (int j = 2; j <= n; ++j) {
            ld pj = ((2 * j - 1) * x * p - (j - 1) * pm1) / j;
            pm1 = p;
            p = pj;
        }
        dp = n * (x * p - pm1) / (x * x - 1.0L);
    };

    for (int i = 0; i < (n + 1) / 2; ++i) {
        ld z = std::cos(PI * (i + 0.75L) / (n + 0.5L));
        ld p, dp;
        for (int it = 0; it < 100; ++it) {
            evaluate(n, z, p, dp);
            ld dz = p / dp;
            z -= dz;
            if (std::abs(dz) < eps) break;
        }
        evaluate(n, z, p, dp);
        ld wi = 2.0L / ((1.0L - z * z) * dp * dp);
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = wi;
        w[n - 1 - i] = wi;
    }

    std::vector<Node> out(n);
    ld mid = (a + b) / 2, half = (b - a) / 2;
    for (int i = 0; i < n; ++i) {
        out[i].x = mid + half * x[i];
        out[i].w = half * w[i];
    }
    return out;
}

struct Kahan {
    ld s = 0.0L, c = 0.0L;
    void add(ld x) {
        ld y = x - c;
        ld t = s + y;
        c = (t - s) - y;
        s = t;
    }
};

static ld pochhammer(ld a, int n) {
    ld r = 1.0L;
    for (int i = 0; i < n; ++i) r *= a + i;
    return r;
}

// r^a (4-r^2)^b x^c (1-x^2)^d.
struct Feature {
    int a, b, c, d;
};

struct FeatureInfo {
    Feature f;
    int eps, off, p0;
    ld angular0;
};

static const std::vector<Feature> features = {
    {0,0,0,0}, // 0: zero-mark mass
    {1,0,1,0}, // 1: r x
    {2,0,2,0}, // 2: r^2 x^2
    {2,0,0,1}, // 3: r^2 (1-x^2)
    {0,1,0,0}, // 4: Q
    {0,1,2,0}, // 5: Q x^2
    {0,1,0,1}, // 6: Q (1-x^2)
    {1,1,1,0}, // 7: r Q x
    {1,1,1,1}, // 8: r Q x (1-x^2)
    {1,1,3,0}, // 9: r Q x^3
    {0,2,0,0}, // 10: Q^2
    {0,2,0,1}, // 11: Q^2 (1-x^2)
    {0,2,2,0}, // 12: Q^2 x^2
    {0,2,0,2}, // 13: Q^2 (1-x^2)^2
    {0,2,4,0}, // 14: Q^2 x^4
    {0,2,2,1}  // 15: Q^2 x^2 (1-x^2)
};

static std::vector<FeatureInfo> makeFeatureInfo() {
    std::vector<FeatureInfo> v;
    for (const Feature &f : features) {
        int eps = f.c & 1;
        int off = (f.a + eps) / 2;
        int p0 = (f.c + eps) / 2;
        ld a0 = pochhammer(0.5L, p0) * pochhammer(1.5L, f.d)
              / pochhammer(2.0L, p0 + f.d);
        v.push_back({f, eps, off, p0, a0});
    }
    return v;
}

static const std::vector<FeatureInfo> finfo = makeFeatureInfo();

// hatL[p][B] = 4^{-p}/pi * integral_0^2
//     r^(2+2p) (4-r^2)^(B+1/2) exp(-beta r^2/2) dr.
// The r=2 sin(phi) substitution removes both endpoint square roots.
struct RadialTable {
    std::vector<std::array<ld,3>> hatL;
};

static RadialTable makeRadialTable(ld beta, int order, int maxP) {
    auto quad = gaussLegendre(order, 0.0L, PI / 2);
    std::vector<std::array<ld,3>> J(maxP + 1);
    for (auto &a : J) a = {0.0L, 0.0L, 0.0L};

    for (const Node &nd : quad) {
        ld s = std::sin(nd.x), c = std::cos(nd.x);
        ld s2 = s * s, c2 = c * c;
        ld cp[3] = {c2, c2 * c2, c2 * c2 * c2};
        ld common = nd.w * std::exp(-2.0L * beta * s2);
        ld sp = s2;
        for (int p = 0; p <= maxP; ++p) {
            for (int B = 0; B < 3; ++B)
                J[p][B] += common * sp * cp[B];
            sp *= s2;
        }
    }

    RadialTable rt;
    rt.hatL.resize(maxP + 1);
    ld fourB[3] = {1.0L, 4.0L, 16.0L};
    for (int p = 0; p <= maxP; ++p)
        for (int B = 0; B < 3; ++B)
            rt.hatL[p][B] = (16.0L / PI) * fourB[B] * J[p][B];
    return rt;
}

// Positive polar series. The e^(2 beta) belonging to the shifted pair
// factor is omitted here and cancels in every normalized calculation.
static ld polarSeries(const FeatureInfo &fi, ld z2, ld z,
                      const RadialTable &rt) {
    const int eps = fi.eps, off = fi.off, B = fi.f.b, D = fi.f.d;
    ld term = fi.angular0 * (off ? 4.0L : 1.0L) * rt.hatL[off][B];
    Kahan sum;
    sum.add(term);

    const ld tailTol = 5.0e-26L;
    for (int n = 0; ; ++n) {
        // L_{p+1}/L_p <= 4 and the angular ratio is at most one.
        ld rho = 4.0L * z2 /
            ((2.0L*n + eps + 1.0L) * (2.0L*n + eps + 2.0L));
        if (rho < 1.0L) {
            ld tail = term * rho / (1.0L - rho);
            if (tail < tailTol * sum.s) break;
        }

        if (n + 1 + off >= static_cast<int>(rt.hatL.size()))
            throw std::runtime_error("polar series table exhausted");

        ld ar = (n + fi.p0 + 0.5L) / (n + fi.p0 + D + 2.0L);
        ld radialRatio = rt.hatL[n + 1 + off][B] / rt.hatL[n + off][B];
        term *= rho * ar * radialRatio;
        sum.add(term);
    }
    (void)z;
    return sum.s;
}

struct ConditionalMoments {
    std::array<ld,5> p; // X, Y^2, X^2, X Y^2, Y^4
};

static ConditionalMoments conditionalMoments(const std::array<ld,16> &q) {
    ConditionalMoments cm;

    // E[t]=xy.
    cm.p[0] = q[1] * q[1];

    // E[Y^2]=QQ'(2+E[s^2])/9.
    cm.p[1] = (2.0L/9.0L) * q[4] * q[4]
            + (2.0L/27.0L) * q[5] * q[6]
            + (2.0L/81.0L) * q[6] * q[6];

    // E[t^2]=x^2 y^2 + AB/3.
    cm.p[2] = q[2] * q[2] + (1.0L/3.0L) * q[3] * q[3];

    // E[ts^2]=xy(y^2 A+x^2 B)/3.
    cm.p[3] = (2.0L/9.0L) * q[7] * q[7]
            + (2.0L/27.0L) * q[8] * q[9];

    // Fully expanded E[s^4] from equation (4), followed by
    // E[Y^4]=Q^2 Q'^2(8+4E[s^2]+3E[s^4])/75.
    ld bracket =
          8.0L * q[10] * q[10]
        + (8.0L/3.0L) * q[12] * q[11]
        + (8.0L/9.0L) * q[11] * q[11]
        + (6.0L/5.0L) * q[13] * q[14]
        + 2.0L * q[15] * q[15]
        + (8.0L/5.0L) * q[13] * q[15]
        + (8.0L/25.0L) * q[13] * q[13];
    cm.p[4] = bracket / 75.0L;
    return cm;
}

struct OuterRecord {
    ld logw;
    std::array<ld,5> p;
};

static ld fourthResponse(int d, ld beta, int order) {
    const ld sb = std::sqrt(beta);

    // The Gaussian-radius tail is bounded using
    // log V0 <= const + 2 sqrt(beta) R.
    ld R0 = 2.0L * d * sb;
    ld Rmax = R0 + 30.0L;
    ld zmax = sb * Rmax;
    int maxP = static_cast<int>(std::ceil(
        zmax + 18.0L * std::sqrt(zmax + 1.0L) + 55.0L)) + 3;

    RadialTable radial = makeRadialTable(beta, order, maxP);
    auto unitGL = gaussLegendre(order, 0.0L, 1.0L);

    int panels = static_cast<int>(std::ceil(Rmax / 2.0L));
    ld panelWidth = Rmax / panels;
    std::vector<OuterRecord> records;
    records.reserve(panels * order);
    ld maxLogW = -std::numeric_limits<ld>::infinity();

    for (int panel = 0; panel < panels; ++panel) {
        ld left = panel * panelWidth;
        for (const Node &nd : unitGL) {
            ld R = left + panelWidth * nd.x;
            ld qw = panelWidth * nd.w;
            ld z = sb * R;
            ld z2 = z * z;

            ld s0 = polarSeries(finfo[0], z2, z, radial);
            std::array<ld,16> q;
            q[0] = 1.0L;
            for (int i = 1; i < 16; ++i) {
                ld sf = polarSeries(finfo[i], z2, z, radial);
                q[i] = (finfo[i].eps ? z : 1.0L) * sf / s0;
            }
            ConditionalMoments cm = conditionalMoments(q);

            // R^3 exp(-R^2/2) is the four-dimensional Gaussian radius.
            // V0=exp(2 beta)s0; exp(2 beta d) is R-independent and cancels.
            ld logw = std::log(qw) + 3.0L * std::log(R)
                    - R * R / 2.0L + d * std::log(s0);
            maxLogW = std::max(maxLogW, logw);
            records.push_back({logw, cm.p});
        }
    }

    Kahan den;
    std::array<Kahan,5> num;
    for (const OuterRecord &rec : records) {
        ld w = std::exp(rec.logw - maxLogW);
        den.add(w);
        for (int j = 0; j < 5; ++j) num[j].add(w * rec.p[j]);
    }
    if (!(den.s > 0.0L)) throw std::runtime_error("empty outer quadrature");

    std::array<ld,5> m;
    for (int j = 0; j < 5; ++j) m[j] = num[j].s / den.s;

    ld varX = m[2] - m[0] * m[0];
    ld covXY2 = m[3] - m[0] * m[1];
    ld fourthY = m[4] - 3.0L * m[1] * m[1];
    ld b2 = beta * beta;
    return -beta * m[0]
           + 4.0L * b2 * m[1]
           - 3.0L * b2 * varX
           + 6.0L * beta * b2 * covXY2
           - b2 * b2 * fourthY;
}

// log I_m(beta), evaluated by a scaled positive series.
static ld logBesselI(int m, ld beta) {
    ld a = beta / 2.0L;
    ld a2 = a * a;
    ld logFirst = m * std::log(a) - std::lgamma(static_cast<ld>(m) + 1.0L);

    ld term = 1.0L;
    Kahan sum;
    sum.add(1.0L);
    for (int k = 0; k < 10000; ++k) {
        ld ratio = a2 / ((k + 1.0L) * (k + m + 1.0L));
        term *= ratio;
        sum.add(term);
        if (ratio < 1.0L &&
            term * ratio / (1.0L - ratio) < 1.0e-26L * sum.s)
            break;
    }
    return logFirst + std::log(sum.s);
}

// Independent exact-closed-square character calculation.
static ld characterFourth(ld beta) {
    std::vector<ld> logWeight;
    ld maxLog = -std::numeric_limits<ld>::infinity();
    int quiet = 0;

    for (int m = 1; m <= 10000; ++m) {
        ld logI = logBesselI(m, beta);
        ld lw = 2.0L * std::log(static_cast<ld>(m)) + 4.0L * logI;
        logWeight.push_back(lw);
        maxLog = std::max(maxLog, lw);

        if (m > std::ceil(2.0L * beta + 20.0L) && lw < maxLog - 90.0L) {
            if (++quiet >= 3) break;
        } else {
            quiet = 0;
        }
    }

    Kahan sw, s1, s2;
    for (size_t i = 0; i < logWeight.size(); ++i) {
        int m = static_cast<int>(i + 1);
        ld mm = static_cast<ld>(m) * m;
        ld w = std::exp(logWeight[i] - maxLog);
        sw.add(w);
        s1.add(w * (mm - 1.0L));
        s2.add(w * (3.0L * mm * mm - 10.0L * mm + 7.0L));
    }

    ld mean1 = s1.s / sw.s;
    ld mean2 = s2.s / sw.s;
    return 256.0L * (mean1 * mean1 / 3.0L - mean2 / 15.0L);
}

int main() {
    const ld betas[8] = {
        1.0L/64.0L, 1.0L/16.0L, 0.25L, 0.5L,
        1.0L, 2.0L, 4.0L, 8.0L
    };
    const char *names[8] = {
        "1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8"
    };

    std::cout << std::scientific << std::setprecision(17);

    for (int d : {2, 4}) {
        for (int i = 0; i < 8; ++i) {
            for (int order : {96, 192}) {
                ld value = fourthResponse(d, betas[i], order);
                std::cout << "Q4 " << d << ' ' << names[i] << ' '
                          << order << ' ' << value << '\n';
            }
        }
    }

    for (int i = 0; i < 8; ++i) {
        ld value = characterFourth(betas[i]);
        std::cout << "C4 2 " << names[i] << ' ' << value << '\n';
    }
    return 0;
}

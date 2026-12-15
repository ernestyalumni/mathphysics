#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;
using Vec = std::array<double, 4>;
using Off = std::array<int, 4>;

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double TOL = 3.0e-8;
constexpr double INV_TOL = 2.0e-10;

bool failed = false;
double max_inverse_residual = 0.0;

void fail(const std::string& s) {
    failed = true;
    std::cerr << "FAIL " << s << '\n';
}

cd phase(double x) { return {std::cos(x), std::sin(x)}; }

double dot(const Vec& k, const Off& r) {
    double x = 0.0;
    for (int a = 0; a < 4; ++a) x += k[a] * double(r[a]);
    return x;
}

Vec add(const Vec& a, const Vec& b) {
    Vec c{};
    for (int i = 0; i < 4; ++i) c[i] = a[i] + b[i];
    return c;
}

Vec neg(const Vec& a) {
    Vec b{};
    for (int i = 0; i < 4; ++i) b[i] = -a[i];
    return b;
}

struct Mat {
    int R = 0, C = 0;
    std::vector<cd> a;

    Mat() = default;
    Mat(int r, int c) : R(r), C(c), a(std::size_t(r) * std::size_t(c), cd(0.0, 0.0)) {}

    cd& operator()(int i, int j) { return a[std::size_t(i) * C + j]; }
    const cd& operator()(int i, int j) const { return a[std::size_t(i) * C + j]; }
};

Mat multiply(const Mat& A, const Mat& B) {
    if (A.C != B.R) throw std::runtime_error("matrix dimension mismatch");
    Mat C(A.R, B.C);
    for (int i = 0; i < A.R; ++i) {
        for (int k = 0; k < A.C; ++k) {
            const cd x = A(i, k);
            if (x == cd(0.0, 0.0)) continue;
            for (int j = 0; j < B.C; ++j) C(i, j) += x * B(k, j);
        }
    }
    return C;
}

cd trace_product(const Mat& A, const Mat& B) {
    cd t(0.0, 0.0);
    for (int i = 0; i < A.R; ++i)
        for (int j = 0; j < A.C; ++j) t += A(i, j) * B(j, i);
    return t;
}

// Hermitian positive-definite inversion by explicit complex Cholesky solves.
Mat inverse_spd(const Mat& A) {
    const int n = A.R;
    if (n == 0 || A.C != n) throw std::runtime_error("non-square inverse");

    Mat L(n, n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            cd x = A(i, j);
            for (int k = 0; k < j; ++k) x -= L(i, k) * std::conj(L(j, k));
            if (i == j) {
                if (x.real() <= 0.0 || std::abs(x.imag()) > 1.0e-9)
                    throw std::runtime_error("G^{-1} is not positive definite");
                L(i, i) = cd(std::sqrt(x.real()), 0.0);
            } else {
                L(i, j) = x / L(j, j);
            }
        }
    }

    Mat G(n, n);
    std::vector<cd> y(n), x(n);
    for (int col = 0; col < n; ++col) {
        std::fill(y.begin(), y.end(), cd(0.0, 0.0));
        std::fill(x.begin(), x.end(), cd(0.0, 0.0));

        for (int i = 0; i < n; ++i) {
            cd v = (i == col ? cd(1.0, 0.0) : cd(0.0, 0.0));
            for (int k = 0; k < i; ++k) v -= L(i, k) * y[k];
            y[i] = v / L(i, i);
        }
        for (int i = n - 1; i >= 0; --i) {
            cd v = y[i];
            for (int k = i + 1; k < n; ++k) v -= std::conj(L(k, i)) * x[k];
            x[i] = v / L(i, i);
        }
        for (int i = 0; i < n; ++i) G(i, col) = x[i];
    }

    // Remove roundoff-sized non-Hermitian noise.
    for (int i = 0; i < n; ++i) {
        G(i, i) = cd(G(i, i).real(), 0.0);
        for (int j = i + 1; j < n; ++j) {
            cd z = 0.5 * (G(i, j) + std::conj(G(j, i)));
            G(i, j) = z;
            G(j, i) = std::conj(z);
        }
    }

    Mat R = multiply(A, G);
    double residual = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i == j) R(i, j) -= cd(1.0, 0.0);
            residual = std::max(residual, std::abs(R(i, j)));
        }
    }
    max_inverse_residual = std::max(max_inverse_residual, residual);
    if (residual > INV_TOL) {
        std::ostringstream os;
        os << "inverse residual " << residual;
        throw std::runtime_error(os.str());
    }
    return G;
}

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

    void build_C(const Vec& k, Mat& Cf, Mat& Cr) const {
        const int P = int(plaquettes.size());
        Cf = Mat(P, N);
        Cr = Mat(P, d);

        for (int p = 0; p < P; ++p) {
            for (const Occurrence& e : plaquettes[p].e) {
                if (e.kind == 0) continue;
                const cd w = double(e.sign) * phase(dot(k, e.r));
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
            cd x(0.0, 0.0);
            for (int p = 0; p < P; ++p) x += std::conj(Cf(p, i)) * Cf(p, j);
            A(i, j) = (i == j ? cd(x.real(), 0.0) : x);
        }
    }
    return A;
}

struct Polarization {
    std::array<cd, 4> H{};
    std::array<cd, 4> alpha{};
    cd ell[4][4];
    cd theta = cd(0.0, 0.0);
};

std::vector<Polarization>
polarize(const Geometry& geo, const Vec& q, const std::vector<cd>& h, int source_mu) {
    std::vector<Polarization> out(geo.plaquettes.size());

    for (std::size_t p = 0; p < geo.plaquettes.size(); ++p) {
        const Plaquette& pl = geo.plaquettes[p];
        Polarization& z = out[p];
        cd running(0.0, 0.0);

        for (int j = 0; j < 4; ++j) {
            const Occurrence& e = pl.e[j];
            cd value(0.0, 0.0);
            if (e.kind == 1)
                value = h[e.index];
            else if (e.kind == 2 && e.index == source_mu)
                value = cd(1.0, 0.0);

            z.H[j] = value * phase(dot(q, e.r));
            z.alpha[j] = running - (e.sign == -1 ? z.H[j] : cd(0.0, 0.0));
            running += double(e.sign) * z.H[j];
        }
        z.theta = running;

        for (int j = 0; j < 4; ++j)
            for (int k = j + 1; k < 4; ++k)
                z.ell[j][k] = 2.0 * (z.alpha[k] - z.alpha[j]) - z.theta;
    }
    return out;
}

void assemble(const Geometry& geo,
              const std::vector<Polarization>& pol,
              const Vec& q,
              const Vec& p,
              Mat& Zlong,
              Mat& Ztrans,
              Mat& M,
              bool only_M = false) {
    const int N = geo.N;
    Zlong = Mat(N, N);
    Ztrans = Mat(N, N);
    M = Mat(N, N);
    const Vec pq = add(p, q);

    for (std::size_t ip = 0; ip < geo.plaquettes.size(); ++ip) {
        const Plaquette& pl = geo.plaquettes[ip];
        const Polarization& z = pol[ip];
        const double theta2 = std::norm(z.theta);

        int f[4], nf = 0;
        for (int j = 0; j < 4; ++j)
            if (pl.e[j].kind == 1) f[nf++] = j;

        if (!only_M) {
            for (int a = 0; a < nf; ++a) {
                const int j = f[a];
                const Occurrence& ej = pl.e[j];
                Ztrans(ej.index, ej.index) -= cd(theta2, 0.0);

                for (int b = 0; b < nf; ++b) {
                    const int k = f[b];
                    const Occurrence& ek = pl.e[k];
                    Off dr{};
                    for (int c = 0; c < 4; ++c) dr[c] = ek.r[c] - ej.r[c];
                    const cd w = (-theta2 * double(ej.sign * ek.sign)) * phase(dot(p, dr));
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
                const cd ell = z.ell[j][k];

                if (!only_M) {
                    Off dr{};
                    for (int c = 0; c < 4; ++c) dr[c] = ek.r[c] - ej.r[c];
                    const cd w = (-double(eps) * std::norm(ell)) * phase(dot(p, dr));
                    Ztrans(ia, ib) += w;
                    Ztrans(ib, ia) += std::conj(w);
                }

                const double upper_angle = dot(p, ek.r) - dot(pq, ej.r);
                const double lower_angle = dot(p, ej.r) - dot(pq, ek.r);
                const cd w = double(eps) * ell;
                M(ia, ib) += w * phase(upper_angle);
                M(ib, ia) -= w * phase(lower_angle);
            }
        }
    }
}

struct Response {
    double classical = 0.0;
    double longitudinal = 0.0;
    double transverse = 0.0;
    double phase = 0.0;
    double total = 0.0;
};

struct Workspace {
    int d, n, N, P;
    Geometry geo;
    std::vector<Vec> mesh;
    std::vector<int> mesh_j0;
    std::vector<Mat> cached_G;
    bool cache = false;

    Workspace(int dim, int side) : d(dim), n(side), geo(dim) {
        N = geo.N;
        P = 1;
        for (int a = 0; a < d; ++a) P *= n;

        mesh.resize(P);
        mesh_j0.resize(P);
        for (int index = 0; index < P; ++index) {
            int x = index;
            Vec p{};
            for (int a = 0; a < d; ++a) {
                const int j = x % n;
                x /= n;
                p[a] = 2.0 * PI * double(j) / double(n);
                if (a == 0) mesh_j0[index] = j;
            }
            mesh[index] = p;
        }

        const std::size_t bytes =
            std::size_t(P) * std::size_t(N) * std::size_t(N) * sizeof(cd);
        cache = bytes <= (std::size_t(384) << 20);

        if (cache) {
            cached_G.reserve(P);
            for (int index = 0; index < P; ++index)
                cached_G.push_back(inverse_at(mesh[index]));
        }
    }

    Mat inverse_at(const Vec& k) {
        Mat Cf, Cr;
        geo.build_C(k, Cf, Cr);
        return inverse_spd(curl_gram(Cf));
    }

    int commensurate_shift(const std::string& qid) const {
        if (qid == "zero") return 0;
        if (qid == "mode1") return 1;
        if (qid == "pi" && n % 2 == 0) return n / 2;
        return -1;
    }

    Response compute(const Vec& q, const std::string& qid, int source_mu) {
        Mat Cf, Cr;
        geo.build_C(q, Cf, Cr);

        const int shift = commensurate_shift(qid);
        Mat external_owned;
        const Mat* external_G = nullptr;
        if (shift >= 0 && cache) {
            external_G = &cached_G[shift];
        } else {
            external_owned = inverse_spd(curl_gram(Cf));
            external_G = &external_owned;
        }

        std::vector<cd> rhs(N, cd(0.0, 0.0));
        for (int i = 0; i < N; ++i)
            for (int p = 0; p < Cf.R; ++p)
                rhs[i] += std::conj(Cf(p, i)) * Cr(p, source_mu);

        std::vector<cd> h(N, cd(0.0, 0.0));
        for (int i = 0; i < N; ++i) {
            cd x(0.0, 0.0);
            for (int j = 0; j < N; ++j) x += (*external_G)(i, j) * rhs[j];
            h[i] = -x;
        }

        const std::vector<Polarization> pol = polarize(geo, q, h, source_mu);

        long double classical = 0.0L;
        for (const Polarization& z : pol) classical += std::norm(z.theta);

        long double sum_long = 0.0L, sum_trans = 0.0L, sum_phase = 0.0L;
        double worst_sign = 0.0, worst_imag = 0.0;
        const int check_index = P - 1;
        Mat check_M;

        for (int index = 0; index < P; ++index) {
            const Vec& p = mesh[index];
            const Vec pq = add(p, q);

            Mat gp_owned, gq_owned;
            const Mat* Gp = nullptr;
            const Mat* Gq = nullptr;

            if (cache) {
                Gp = &cached_G[index];
            } else {
                gp_owned = inverse_at(p);
                Gp = &gp_owned;
            }

            if (shift == 0) {
                Gq = Gp;
            } else if (shift > 0 && cache) {
                const int j0 = mesh_j0[index];
                const int shifted = index + ((j0 + shift) % n - j0);
                Gq = &cached_G[shifted];
            } else {
                gq_owned = inverse_at(pq);
                Gq = &gq_owned;
            }

            Mat Zl, Zt, M;
            assemble(geo, pol, q, p, Zl, Zt, M);
            if (index == check_index) check_M = M;

            const cd tl = trace_product(*Gp, Zl);
            const cd tt = trace_product(*Gp, Zt);
            const double lp = 0.5 * tl.real();
            const double tp = tt.real();

            Mat T = multiply(*Gq, M);
            Mat U = multiply(T, *Gp);
            cd positive_trace(0.0, 0.0);
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j)
                    positive_trace += U(i, j) * std::conj(M(i, j));

            const double pp = -positive_trace.real();
            worst_sign = std::max(worst_sign, std::max(lp, pp));
            worst_imag = std::max(worst_imag,
                                  std::max(std::abs(tl.imag()),
                                           std::max(std::abs(tt.imag()),
                                                    std::abs(positive_trace.imag()))));

            sum_long += lp;
            sum_trans += tp;
            sum_phase += pp;
        }

        if (worst_sign > TOL) {
            std::ostringstream os;
            os << "residual sign at " << qid << " mu=" << source_mu
               << " value=" << worst_sign;
            fail(os.str());
        }
        if (worst_imag > TOL) {
            std::ostringstream os;
            os << "Hermitian trace residual at " << qid << " value=" << worst_imag;
            fail(os.str());
        }

        // Independent numerical check of M(-q,p+q) = -M(q,p)^*.
        std::vector<cd> hm(N);
        for (int i = 0; i < N; ++i) hm[i] = std::conj(h[i]);
        const Vec nq = neg(q);
        const std::vector<Polarization> polm = polarize(geo, nq, hm, source_mu);
        const Vec pcheck = mesh[check_index];
        const Vec pplusq = add(pcheck, q);

        Mat dummy_l, dummy_t, Mminus;
        assemble(geo, polm, nq, pplusq, dummy_l, dummy_t, Mminus, true);
        double identity_residual = 0.0;
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                identity_residual =
                    std::max(identity_residual,
                             std::abs(Mminus(i, j) + std::conj(check_M(j, i))));
        if (identity_residual > TOL) {
            std::ostringstream os;
            os << "opposite-momentum residual at " << qid
               << " value=" << identity_residual;
            fail(os.str());
        }

        Response r;
        r.classical = double(classical);
        r.longitudinal = double(sum_long / P);
        r.transverse = double(sum_trans / P);
        r.phase = double(sum_phase / P);
        r.total = r.longitudinal + r.transverse + r.phase;
        return r;
    }
};

struct Job {
    std::string qid;
    double q;
    int mu;
};

} // namespace

int main(int argc, char** argv) {
#if defined(__APPLE__) || defined(__linux__)
    setenv("OMP_NUM_THREADS", "1", 0);
    setenv("OPENBLAS_NUM_THREADS", "1", 0);
    setenv("VECLIB_MAXIMUM_THREADS", "1", 0);
#endif

    std::cout << std::scientific << std::setprecision(17);
    std::cerr << std::scientific << std::setprecision(17);

    try {
        if (argc != 4) {
            std::cerr << "usage: r485 d n core|stretch\n";
            return 2;
        }

        const int d = std::stoi(argv[1]);
        const int n = std::stoi(argv[2]);
        const std::string mode = argv[3];

        if ((d != 2 && d != 4) || (mode != "core" && mode != "stretch")) {
            std::cerr << "invalid dimension or mode\n";
            return 2;
        }

        if (d == 2) {
            if (mode != "core" || (n != 2 && n != 4 && n != 8)) {
                std::cerr << "d=2 requires core and n=2,4,8\n";
                return 2;
            }
        } else if (mode == "core") {
            if (n != 2 && n != 4 && n != 6 && n != 8) {
                std::cerr << "invalid d=4 core mesh\n";
                return 2;
            }
        } else {
            if (n != 10 && n != 12 && n != 16) {
                std::cerr << "invalid d=4 stretch mesh\n";
                return 2;
            }
        }

        std::vector<Job> jobs;
        if (d == 2) {
            jobs.push_back({"pi", PI, 1});
            if (n != 2) jobs.push_back({"mode1", 2.0 * PI / double(n), 1});
        } else if (mode == "core") {
            jobs = {{"zero", 0.0, 1}, {"pi", PI, 1},
                    {"1/8", 1.0 / 8.0, 1}, {"1/16", 1.0 / 16.0, 1},
                    {"1/32", 1.0 / 32.0, 1}, {"1/64", 1.0 / 64.0, 1}};
        } else {
            jobs = {{"zero", 0.0, 1}, {"1/8", 1.0 / 8.0, 1},
                    {"1/16", 1.0 / 16.0, 1}};
        }
        jobs.push_back({"pi", PI, 0}); // Pure-gradient control.

        Workspace ws(d, n);
        bool have_baseline = false;
        double baseline = 0.0;

        for (const Job& job : jobs) {
            Vec q{};
            q[0] = job.q;
            const Response r = ws.compute(q, job.qid, job.mu);

            auto expect = [&](const char* field, double value, double wanted) {
                if (std::abs(value - wanted) > TOL) {
                    std::ostringstream os;
                    os << "control " << job.qid << " mu=" << job.mu << " "
                       << field << " actual=" << value << " expected=" << wanted;
                    fail(os.str());
                }
            };

            if (d == 2 && job.mu == 1) {
                const double s = std::sin(0.5 * job.q);
                const double s2 = s * s;
                expect("classical", r.classical, s2);
                expect("longitudinal", r.longitudinal, -3.0 * s2 / 8.0);
                expect("transverse", r.transverse, 5.0 * s2 / 4.0);
                expect("phase", r.phase, -5.0 * s2 / 2.0);
                expect("total", r.total, -13.0 * s2 / 8.0);
            } else if (job.mu == 0) {
                expect("gradient classical", r.classical, 0.0);
                expect("gradient longitudinal", r.longitudinal, 0.0);
                expect("gradient total", r.total, 0.0);
            } else if (job.qid == "zero") {
                expect("zero classical", r.classical, 0.0);
            }

            if (job.qid == "zero" && job.mu == 1) {
                have_baseline = true;
                baseline = r.total;
            }

            std::cout << "SYM " << d << ' ' << n << ' ' << job.qid << ' ' << job.mu
                      << ' ' << r.classical
                      << ' ' << r.longitudinal
                      << ' ' << r.transverse
                      << ' ' << r.phase
                      << ' ' << r.total << '\n';

            const bool soft = job.qid == "1/8" || job.qid == "1/16" ||
                              job.qid == "1/32" || job.qid == "1/64";
            if (soft && have_baseline) {
                const double s = std::sin(0.5 * job.q);
                const double normalized = (r.total - baseline) / (4.0 * s * s);
                // Keep stdout restricted to the requested SYM records.
                std::cerr << "NORM " << d << ' ' << n << ' ' << job.qid
                          << " 1 " << normalized << '\n';
            }
        }

        return failed ? 1 : 0;
    } catch (const std::exception& e) {
        std::cerr << "FAIL " << e.what() << '\n';
        return 2;
    }
}

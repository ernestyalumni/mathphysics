#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using cplx = std::complex<double>;
using Mat = cplx[2][2];

static constexpr int L = 4;
static constexpr int NFRAMES = 1024;
static constexpr double NORM_TOL = 1e-10;
static constexpr double RES_TOL = 1e-8;
static constexpr cplx I(0.0, 1.0);

struct Header {
  int cell{}, d{}, replica{};
  int beta{};
  long long seed{};
  int burn{}, frames{}, stride{};
};

static void mat_zero(Mat& m) {
  m[0][0] = m[0][1] = m[1][0] = m[1][1] = 0;
}
static void mat_copy(Mat& o, const Mat& a) {
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) o[i][j] = a[i][j];
}
static void mat_mul(Mat& o, const Mat& a, const Mat& b) {
  Mat t;
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j)
      t[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j];
  mat_copy(o, t);
}
static void mat_add(Mat& o, const Mat& a, const Mat& b) {
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) o[i][j] = a[i][j] + b[i][j];
}
static void mat_adj(Mat& o, const Mat& a) {
  o[0][0] = std::conj(a[0][0]);
  o[0][1] = std::conj(a[1][0]);
  o[1][0] = std::conj(a[0][1]);
  o[1][1] = std::conj(a[1][1]);
}
static void mat_scale(Mat& o, const Mat& a, cplx s) {
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) o[i][j] = a[i][j] * s;
}
static double tau_re(const Mat& m) {
  return 0.5 * std::real(m[0][0] + m[1][1]);
}
// U = w I + x (iσ1) + y (iσ2) + z (iσ3)
static void quat_to_mat(Mat& m, double w, double x, double y, double z) {
  m[0][0] = cplx(w, z);
  m[0][1] = cplx(y, x);
  m[1][0] = cplx(-y, x);
  m[1][1] = cplx(w, -z);
}
static void X_mat(Mat& m) {  // iσ3
  m[0][0] = I;
  m[0][1] = 0;
  m[1][0] = 0;
  m[1][1] = -I;
}
static void X2_mat(Mat& m) {  // (iσ3)^2 = -I
  m[0][0] = -1;
  m[0][1] = 0;
  m[1][0] = 0;
  m[1][1] = -1;
}

struct Lattice {
  int d{}, V{}, nlinks{}, Vc{};
  std::vector<int> coords;  // V * d
  std::vector<uint8_t> is_forest, is_second, is_fixed, is_free;
  std::vector<int> free_of, free_id;  // free_id[link]=k or -1; free_of[k]=link
  int nfree{}, first_free{-1};
  std::vector<double> h;  // angle per link
  double A_cl{};

  int site_index(const int* x) const {
    int s = 0;
    for (int mu = d - 1; mu >= 0; --mu) s = s * L + x[mu];
    return s;
  }
  void site_coords(int s, int* x) const {
    for (int mu = 0; mu < d; ++mu) {
      x[mu] = s % L;
      s /= L;
    }
  }
  int neigh(int s, int mu, int delta) const {
    int x[8];
    site_coords(s, x);
    x[mu] = (x[mu] + delta + L) % L;
    return site_index(x);
  }
  int parity_of(int s) const {
    int x[8], p = 0;
    site_coords(s, x);
    for (int mu = 0; mu < d; ++mu)
      if (x[mu] & 1) p |= (1 << mu);
    return p;
  }
  int link_index(int s, int mu) const { return s * d + mu; }

  void build(int dim) {
    d = dim;
    V = 1;
    for (int i = 0; i < d; ++i) V *= L;
    nlinks = V * d;
    Vc = 1 << d;
    coords.assign(V * d, 0);
    for (int s = 0; s < V; ++s) site_coords(s, &coords[s * d]);

    is_forest.assign(nlinks, 0);
    is_second.assign(nlinks, 0);
    is_fixed.assign(nlinks, 0);
    is_free.assign(nlinks, 0);
    free_id.assign(nlinks, -1);
    free_of.clear();
    nfree = 0;
    first_free = -1;

    for (int s = 0; s < V; ++s) {
      int p = parity_of(s);
      for (int mu = 0; mu < d; ++mu) {
        int ell = link_index(s, mu);
        bool forest = ((p & (1 << mu)) == 0) && ((p & ((1 << mu) - 1)) == 0);
        bool second = (p == (1 << mu));
        is_forest[ell] = forest ? 1 : 0;
        is_second[ell] = second ? 1 : 0;
        is_fixed[ell] = (forest || second) ? 1 : 0;
        is_free[ell] = is_fixed[ell] ? 0 : 1;
        if (is_free[ell]) {
          free_id[ell] = nfree++;
          free_of.push_back(ell);
          if (first_free < 0 || ell < first_free) first_free = ell;
        }
      }
    }
    if (nfree != (d - 1) * (Vc - 1) * Vc || first_free != d + 1) {
      std::cerr << "unexpected free mask or first raw free link\n";
      std::exit(3);
    }
  }

  // fixed angles: forest 0; second-half dir1 gets (-1)^{x0/2}; else 0
  double theta_fixed(int ell) const {
    if (!is_fixed[ell] || is_forest[ell]) return 0.0;
    int mu = ell % d;
    if (mu != 1) return 0.0;
    int s = ell / d;
    int x0 = coords[s * d + 0];
    return ((x0 / 2) & 1) ? -1.0 : 1.0;
  }

  void solve_harmonic() {
    h.assign(nlinks, 0.0);
    for (int ell = 0; ell < nlinks; ++ell)
      if (is_fixed[ell]) h[ell] = theta_fixed(ell);

    std::vector<double> D(nfree * (size_t)nfree, 0.0), rhs(nfree, 0.0);

    auto accum = [&](int ell[], double c[]) {
      double thf = 0.0;
      for (int k = 0; k < 4; ++k)
        if (is_fixed[ell[k]]) thf += c[k] * h[ell[k]];
      for (int a = 0; a < 4; ++a) {
        if (!is_free[ell[a]]) continue;
        int i = free_id[ell[a]];
        rhs[i] -= c[a] * thf;
        for (int b = 0; b < 4; ++b) {
          if (!is_free[ell[b]]) continue;
          int j = free_id[ell[b]];
          D[i * (size_t)nfree + j] += c[a] * c[b];
        }
      }
    };

    for (int s = 0; s < V; ++s) {
      for (int mu = 0; mu < d; ++mu) {
        for (int nu = mu + 1; nu < d; ++nu) {
          int s_mu = neigh(s, mu, 1);
          int s_nu = neigh(s, nu, 1);
          int ell[4] = {link_index(s, mu), link_index(s_mu, nu),
                        link_index(s_nu, mu), link_index(s, nu)};
          double c[4] = {1, 1, -1, -1};
          accum(ell, c);
        }
      }
    }

    // dense Cholesky D = L L^T
    std::vector<double> Lch(nfree * (size_t)nfree, 0.0);
    for (int i = 0; i < nfree; ++i) {
      for (int j = 0; j <= i; ++j) {
        double sum = D[i * (size_t)nfree + j];
        for (int k = 0; k < j; ++k)
          sum -= Lch[i * (size_t)nfree + k] * Lch[j * (size_t)nfree + k];
        if (i == j) {
          if (sum <= 0.0) {
            std::cerr << "Cholesky failure at " << i << "\n";
            std::exit(2);
          }
          Lch[i * (size_t)nfree + j] = std::sqrt(sum);
        } else {
          Lch[i * (size_t)nfree + j] = sum / Lch[j * (size_t)nfree + j];
        }
      }
    }
    std::vector<double> y(nfree), sol(nfree);
    for (int i = 0; i < nfree; ++i) {
      double sum = rhs[i];
      for (int k = 0; k < i; ++k) sum -= Lch[i * (size_t)nfree + k] * y[k];
      y[i] = sum / Lch[i * (size_t)nfree + i];
    }
    for (int i = nfree - 1; i >= 0; --i) {
      double sum = y[i];
      for (int k = i + 1; k < nfree; ++k)
        sum -= Lch[k * (size_t)nfree + i] * sol[k];
      sol[i] = sum / Lch[i * (size_t)nfree + i];
    }
    for (int k = 0; k < nfree; ++k) h[free_of[k]] = sol[k];

    // residual
    std::vector<double> res(nfree, 0.0);
    for (int i = 0; i < nfree; ++i) {
      double sum = 0.0;
      for (int j = 0; j < nfree; ++j)
        sum += D[i * (size_t)nfree + j] * sol[j];
      res[i] = sum - rhs[i];
    }
    double rinf = 0.0;
    for (double r : res) rinf = std::max(rinf, std::abs(r));
    if (rinf > RES_TOL) {
      std::cerr << "harmonic residual " << rinf << "\n";
      std::exit(3);
    }

    // A_cl = sum_p theta_p^2 / V_c
    double energy = 0.0;
    for (int s = 0; s < V; ++s) {
      for (int mu = 0; mu < d; ++mu) {
        for (int nu = mu + 1; nu < d; ++nu) {
          int s_mu = neigh(s, mu, 1);
          int s_nu = neigh(s, nu, 1);
          double th = h[link_index(s, mu)] + h[link_index(s_mu, nu)] -
                      h[link_index(s_nu, mu)] - h[link_index(s, nu)];
          energy += th * th;
        }
      }
    }
    A_cl = energy / (double)Vc;
    double target = (d == 2) ? 1.0 : (15.0 / 7.0);
    if (std::abs(A_cl - target) > 1e-8) {
      std::cerr << "A_cl mismatch: got " << A_cl << " want " << target << "\n";
      std::exit(4);
    }
  }
};

static void link_mats(const double* q, double hh, Mat G[3]) {
  // G[0]=U, G[1]=U', G[2]=U'' at s=0 for forward U(s)=U exp(s h iσ3)
  Mat U, X, X2, UX, UX2;
  quat_to_mat(U, q[0], q[1], q[2], q[3]);
  X_mat(X);
  X2_mat(X2);
  mat_mul(UX, U, X);
  mat_mul(UX2, U, X2);
  mat_copy(G[0], U);
  mat_scale(G[1], UX, hh);
  mat_scale(G[2], UX2, hh * hh);
}

static void link_mats_adj(const double* q, double hh, Mat G[3]) {
  // adjoint of forward: (U R)^† = R(-) U† ; derivatives are adjoints at each order
  Mat U, Ua, X, X2, T;
  quat_to_mat(U, q[0], q[1], q[2], q[3]);
  mat_adj(Ua, U);
  X_mat(X);
  X2_mat(X2);
  mat_copy(G[0], Ua);
  // g' = (-h X) U†
  mat_mul(T, X, Ua);
  mat_scale(G[1], T, -hh);
  // g'' = (-h X)^2 U† = h^2 X^2 U†
  mat_mul(T, X2, Ua);
  mat_scale(G[2], T, hh * hh);
}

static void deriv_plaquette(const Mat A[3], const Mat B[3], const Mat C[3],
                           const Mat D[3], double& tp, double& tpp) {
  // M=ABCD; M', M''; τ=ReTr/2
  Mat M, Mp, Mpp, T1, T2, T3, T4, ACC;

  auto mul4 = [](Mat& o, const Mat& a, const Mat& b, const Mat& c, const Mat& d) {
    Mat t, u;
    mat_mul(t, a, b);
    mat_mul(u, t, c);
    mat_mul(o, u, d);
  };

  mul4(M, A[0], B[0], C[0], D[0]);

  // M' = A'BCD + AB'CD + ABC'D + ABCD'
  mul4(T1, A[1], B[0], C[0], D[0]);
  mul4(T2, A[0], B[1], C[0], D[0]);
  mul4(T3, A[0], B[0], C[1], D[0]);
  mul4(T4, A[0], B[0], C[0], D[1]);
  mat_add(ACC, T1, T2);
  mat_add(Mp, ACC, T3);
  mat_add(Mp, Mp, T4);

  // M'' = A''BCD + AB''CD + ABC''D + ABCD''
  //     + 2 A'B'CD + 2 A'BC'D + 2 A'BCD'
  //     + 2 AB'C'D + 2 AB'CD' + 2 ABC'D'
  mat_zero(Mpp);
  mul4(T1, A[2], B[0], C[0], D[0]);
  mat_add(Mpp, Mpp, T1);
  mul4(T1, A[0], B[2], C[0], D[0]);
  mat_add(Mpp, Mpp, T1);
  mul4(T1, A[0], B[0], C[2], D[0]);
  mat_add(Mpp, Mpp, T1);
  mul4(T1, A[0], B[0], C[0], D[2]);
  mat_add(Mpp, Mpp, T1);

  auto add2 = [&](const Mat& a, const Mat& b, const Mat& c, const Mat& d) {
    mul4(T1, a, b, c, d);
    mat_scale(T2, T1, 2.0);
    mat_add(Mpp, Mpp, T2);
  };
  add2(A[1], B[1], C[0], D[0]);
  add2(A[1], B[0], C[1], D[0]);
  add2(A[1], B[0], C[0], D[1]);
  add2(A[0], B[1], C[1], D[0]);
  add2(A[0], B[1], C[0], D[1]);
  add2(A[0], B[0], C[1], D[1]);

  tp = tau_re(Mp);
  tpp = tau_re(Mpp);
}

static void frame_derivatives(const Lattice& lat, const double* Q, double& Hp,
                              double& Hpp) {
  Hp = 0.0;
  Hpp = 0.0;
  const int d = lat.d;
  for (int s = 0; s < lat.V; ++s) {
    for (int mu = 0; mu < d; ++mu) {
      for (int nu = mu + 1; nu < d; ++nu) {
        int s_mu = lat.neigh(s, mu, 1);
        int s_nu = lat.neigh(s, nu, 1);
        int e0 = lat.link_index(s, mu);
        int e1 = lat.link_index(s_mu, nu);
        int e2 = lat.link_index(s_nu, mu);
        int e3 = lat.link_index(s, nu);
        Mat A[3], B[3], C[3], D[3];
        link_mats(Q + 4 * e0, lat.h[e0], A);
        link_mats(Q + 4 * e1, lat.h[e1], B);
        link_mats_adj(Q + 4 * e2, lat.h[e2], C);
        link_mats_adj(Q + 4 * e3, lat.h[e3], D);
        double tp, tpp;
        deriv_plaquette(A, B, C, D, tp, tpp);
        Hp += -tp;
        Hpp += -tpp;
      }
    }
  }
}

static bool exact_identity(const double* q) {
  constexpr double identity[4] = {1.0, 0.0, 0.0, 0.0};
  return std::memcmp(q, identity, sizeof(identity)) == 0;
}

static Header parse_header(const std::string& line) {
  constexpr int dims[] = {2, 2, 2, 4, 4, 4, 4};
  constexpr int betas[] = {0, 8, 32, 0, 8, 32, 128};
  Header h;
  std::string tag;
  std::istringstream fields(line);
  if (!(fields >> tag >> h.cell >> h.d >> h.beta >> h.replica >> h.seed >>
        h.burn >> h.frames >> h.stride) ||
      tag != "R491" || h.cell < 0 || h.cell >= 7 ||
      h.d != dims[h.cell] || h.beta != betas[h.cell] ||
      h.replica < 0 || h.replica > 3 ||
      h.seed != 9491000000LL + 10000LL * h.cell + 100LL * h.replica ||
      h.burn != 4096 || h.frames != NFRAMES || h.stride != 16) {
    std::cerr << "invalid registered header fields\n";
    std::exit(5);
  }
  std::ostringstream canonical;
  canonical << "R491 " << h.cell << ' ' << h.d << ' ' << h.beta << ' '
            << h.replica << ' ' << h.seed << ' ' << h.burn << ' '
            << h.frames << ' ' << h.stride;
  if (line != canonical.str()) {
    std::cerr << "noncanonical header bytes\n";
    std::exit(5);
  }
  return h;
}

int main(int argc, char** argv) {
  if (argc != 2) {
    std::cerr << "usage: " << argv[0] << " stream\n";
    return 1;
  }
  static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
  const std::uint16_t endian_probe = 1;
  if (*reinterpret_cast<const unsigned char*>(&endian_probe) != 1) {
    std::cerr << "R491 requires a little-endian IEEE754 host\n";
    return 6;
  }
  std::ifstream in(argv[1], std::ios::binary);
  if (!in) {
    std::cerr << "cannot open\n";
    return 1;
  }
  std::string line;
  if (!std::getline(in, line)) {
    std::cerr << "empty\n";
    return 1;
  }
  Header hdr = parse_header(line);

  Lattice lat;
  lat.build(hdr.d);
  lat.solve_harmonic();

  const std::size_t frame_doubles = (std::size_t)lat.nlinks * 4;
  const std::size_t frame_bytes = frame_doubles * sizeof(double);
  const std::size_t expect = frame_bytes * (std::size_t)NFRAMES;

  std::streampos payload_pos = in.tellg();
  in.seekg(0, std::ios::end);
  std::streampos end_pos = in.tellg();
  if (payload_pos == std::streampos(-1) || end_pos < payload_pos ||
      static_cast<std::size_t>(end_pos - payload_pos) != expect) {
    std::cerr << "exact size fail: got " << (end_pos - payload_pos) << " want "
              << expect << "\n";
    return 6;
  }
  in.seekg(payload_pos);

  std::vector<double> Q(frame_doubles);
  const double inv_Vc = 1.0 / (double)lat.Vc;
  const double sqrt_Vc = std::sqrt((double)lat.Vc);

  for (int f = 0; f < NFRAMES; ++f) {
    in.read(reinterpret_cast<char*>(Q.data()), frame_bytes);
    if (!in) {
      std::cerr << "short read frame " << f << "\n";
      return 7;
    }
    for (int ell = 0; ell < lat.nlinks; ++ell) {
      const double* q = &Q[4 * ell];
      double n2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
      if (!std::isfinite(n2) || std::abs(n2 - 1.0) > NORM_TOL) {
        std::cerr << "unit norm fail frame " << f << " link " << ell << "\n";
        return 8;
      }
      if (lat.is_fixed[ell] && !exact_identity(q)) {
        std::cerr << "fixed identity fail frame " << f << " link " << ell
                  << "\n";
        return 9;
      }
    }

    double Hp = 0, Hpp = 0;
    frame_derivatives(lat, Q.data(), Hp, Hpp);
    const double score = hdr.beta * Hp / sqrt_Vc;
    const double tangent = hdr.beta * (Hpp * inv_Vc - lat.A_cl);
    const double B = tangent - score * score;
    double w = Q[4 * lat.first_free];
    double w2 = w * w;
    double w4 = w2 * w2;

    std::printf(
        "SCORE %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g\n", hdr.cell,
        hdr.d, hdr.beta, hdr.replica, f, score, tangent, B, w2, w4);
  }
  return 0;
}

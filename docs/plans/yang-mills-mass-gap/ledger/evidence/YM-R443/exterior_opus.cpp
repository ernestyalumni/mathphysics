// YM-R443 independent CPU reader: exact SU(2) electric traces on the periodic 2^3
// lattice, all eight center sectors, full graph and patch exterior.
//
// Model (C2 conventions). One SU(2) class variable per site, integrated by the exact
// Gauss-Chebyshev (second kind) rule over F_p of order 2(N+1), N = 3K+1. A present
// link l from site s to s^(1<<r) contributes
//     K_l(a,b) = sum_{i=0..K} W_i sigma_l^i chi_i(a) chi_i(b),
// with sigma_l = -1 iff l is a seam link (r-coordinate of s equals 1), l carries the
// twist, and bit r of the twist mask m is set. A deleted link is the label-zero
// identity with weight one, i.e. kernel 1, whatever W0 is. Sites are bits xyz
// (x = bit 0). Retained weights are uniform on all present links.
//
// Geometries:
//   full      all 24 links.
//   ext       delete +x at (0,0,0),(0,1,0) and +y at (0,0,0),(1,0,0): each of the four
//             lower (z=0) horizontal pairs keeps only its seam member, which keeps its
//             twist sign. Vertical and upper pairs unchanged. 20 links.
//   dropboth  control: delete both members of the four lower pairs. 16 links.
//   lostseam  control: ext, but only the x seam at (1,0,0) loses its twist.
//
// Each of the four white tensors (white sites 1,2,4,7) is generated from its own
// physical link list; no cubic-symmetry shortcut is used in any geometry.
//
// Input  (stdin, whitespace separated, repeated): ID K PRIME W0 ... WK
//        Weights are decimal integers of any size and sign; they are reduced mod PRIME.
// Output (stdout): GEOMETRY ID PRIME T0 ... T7, canonical residues in [0, PRIME),
//        T_m for twist mask m (bit 0 = x, bit 1 = y, bit 2 = z).
// Arguments: geometries to emit, in order, from {full, ext, dropboth, lostseam};
//        default "full ext".
// Exit codes: 1 bad input/arguments, 2 prime admits no exact quadrature,
//        3 geometry self-audit failure, 4 memory cap exceeded.

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

typedef unsigned long long u64;

static const u64 PRIME_BOUND = 1ull << 26;
static const u64 MEMORY_CAP = 448ull << 20;  // bytes; headroom below 512 MiB
static const u64 K_PARSE_CAP = 10000;        // rejected later by the memory cap anyway

[[noreturn]] static void die(int code, const std::string &msg) {
    std::cout.flush();
    std::cerr << "r443-cpu-reader: " << msg << '\n';
    std::exit(code);
}

// For 0 <= x < p^2, multiplying by floor(2^64/p) and shifting underestimates
// floor(x/p) by at most one. All primes are odd and below 2^26.
struct Mod {
    u64 p = 0, multiplier = 0;
    void init(u64 pp) { p = pp; multiplier = (~u64(0)) / p; }
    inline u64 mul(u64 a, u64 b) const {
        u64 x = a * b;
        u64 r = x - u64((__uint128_t(x) * multiplier) >> 64) * p;
        return r < p ? r : r - p;
    }
};

static u64 powmod(u64 b, u64 e, u64 p) {
    u64 r = 1 % p;
    b %= p;
    while (e) {
        if (e & 1) r = r * b % p;
        b = b * b % p;
        e >>= 1;
    }
    return r;
}

static bool is_prime(u64 p) {
    if (p < 2) return false;
    for (u64 d = 2; d * d <= p; ++d)
        if (p % d == 0) return false;
    return true;
}

// ---------------------------------------------------------------------------
// Exact quadrature (C2 Gauss-Chebyshev, second kind, over F_p).

struct Quad {
    Mod md;
    int K = 0, N = 0;
    std::vector<u64> w;                  // class-measure weights at nodes l=1..N (0..N-1)
    std::vector<std::vector<u64> > chi;  // chi[i][l] = chi_i(u_l), i = 0..K
};

static bool build_quad(Quad &Q, int K, u64 p) {
    Q.md.init(p);
    Q.K = K;
    const int N = 3 * K + 1;
    Q.N = N;
    const u64 M = 2ull * (u64)(N + 1);  // required exact order of the root of unity
    if ((p - 1) % M != 0) return false;

    std::vector<u64> qs;  // prime factors of M
    {
        u64 t = M;
        for (u64 q = 2; q * q <= t; ++q)
            if (t % q == 0) {
                qs.push_back(q);
                while (t % q == 0) t /= q;
            }
        if (t > 1) qs.push_back(t);
    }
    // zeta = g^((p-1)/M) has exact order M iff zeta^(M/q) != 1 for each prime q | M.
    u64 zeta = 0;
    for (u64 g = 2; g < p; ++g) {
        u64 z = powmod(g, (p - 1) / M, p);
        bool good = true;
        for (u64 q : qs)
            if (powmod(z, M / q, p) == 1) { good = false; break; }
        if (good) { zeta = z; break; }
    }
    if (zeta == 0) return false;
    const u64 zinv = powmod(zeta, p - 2, p);
    const u64 inv2 = (p + 1) / 2;
    const u64 invN1 = powmod((u64)(N + 1) % p, p - 2, p);

    // zeta^l plays exp(i pi l/(N+1)); u_l = 2cos(theta_l);
    // w_l = 2 sin^2(theta_l)/(N+1) = (1 - (zeta^2l + zeta^-2l)/2)/(N+1).
    std::vector<u64> u(N);
    Q.w.assign(N, 0);
    u64 a = 1, b = 1;
    for (int l = 1; l <= N; ++l) {
        a = a * zeta % p;
        b = b * zinv % p;
        u[l - 1] = (a + b) % p;
        u64 c2 = (a * a % p + b * b % p) % p * inv2 % p;  // cos(2 theta_l)
        u64 s2 = (1 + p - c2) % p;                       // 2 sin^2(theta_l)
        Q.w[l - 1] = s2 * invN1 % p;
    }

    // chi_n(u_l), n = 0..3K, by chi_{n+1} = u chi_n - chi_{n-1}.
    const int D = 3 * K;
    std::vector<std::vector<u64> > c(D + 1, std::vector<u64>(N));
    for (int l = 0; l < N; ++l) {
        c[0][l] = 1 % p;
        if (D >= 1) c[1][l] = u[l];
        for (int n = 1; n < D; ++n)
            c[n + 1][l] = (u[l] * c[n][l] + p - c[n - 1][l]) % p;
    }
    // Exactness gate: int chi_n chi_m = delta_nm for all n,m <= 3K. Each site carries
    // at most six kernels of degree K, so every integrand lies in this range
    // (total degree 6K <= 2N-1).
    for (int n = 0; n <= D; ++n)
        for (int m = n; m <= D; ++m) {
            u64 s = 0;
            for (int l = 0; l < N; ++l)
                s = (s + Q.md.mul(Q.w[l], Q.md.mul(c[n][l], c[m][l]))) % p;
            if (s != (n == m ? 1 % p : 0)) return false;
        }
    c.resize(K + 1);
    Q.chi.swap(c);
    return true;
}

// ---------------------------------------------------------------------------
// Single-link kernels in the node basis (symmetric in a,b).

struct Kernels {
    std::vector<u64> plain;  // sum_i W_i chi_i(a) chi_i(b)
    std::vector<u64> alt;    // sum_i W_i (-1)^i chi_i(a) chi_i(b)
};

static void build_kernels(const Quad &Q, const std::vector<u64> &W, Kernels &Kn) {
    const int N = Q.N, K = Q.K;
    const u64 p = Q.md.p;
    Kn.plain.assign((size_t)N * N, 0);
    Kn.alt.assign((size_t)N * N, 0);
    for (int a = 0; a < N; ++a)
        for (int b = 0; b < N; ++b) {
            u64 s = 0, sa = 0;
            for (int i = 0; i <= K; ++i) {
                u64 t = Q.md.mul(W[i], Q.md.mul(Q.chi[i][a], Q.chi[i][b]));
                s = (s + t) % p;
                sa = (sa + ((i & 1) ? p - t : t)) % p;
            }
            Kn.plain[(size_t)a * N + b] = s;
            Kn.alt[(size_t)a * N + b] = sa;
        }
}

// ---------------------------------------------------------------------------
// Physical link lists.

enum Geometry { FULL = 0, EXT = 1, DROPBOTH = 2, LOSTSEAM = 3 };
static const char *const GEOMETRY_NAME[4] = {"full", "ext", "dropboth", "lostseam"};
static const int EXPECTED_LINKS[4] = {24, 20, 16, 20};

struct Link {
    int tail, head, dir;
    bool seam;     // wraps the periodic boundary in direction dir
    bool present;  // false: label-zero identity, weight one
    bool twisted;  // receives the twist sign of its axis
};

static int site(int x, int y, int z) { return x | (y << 1) | (z << 2); }
static int parity(int s) { return __builtin_popcount((unsigned)s) & 1; }

// Link index 3*s + r is the positive r-link at site s.
static std::vector<Link> physical_links(Geometry g) {
    std::vector<Link> L;
    for (int s = 0; s < 8; ++s)
        for (int r = 0; r < 3; ++r) {
            Link l;
            l.tail = s;
            l.head = s ^ (1 << r);
            l.dir = r;
            l.seam = ((s >> r) & 1) != 0;
            l.present = true;
            l.twisted = l.seam;
            L.push_back(l);
        }
    if (g != FULL) {
        L[3 * site(0, 0, 0) + 0].present = false;
        L[3 * site(0, 1, 0) + 0].present = false;
        L[3 * site(0, 0, 0) + 1].present = false;
        L[3 * site(1, 0, 0) + 1].present = false;
    }
    // Seam partners of the deleted links (the lower survivors in ext).
    const int survivor[4][2] = {
        {site(1, 0, 0), 0}, {site(1, 1, 0), 0}, {site(0, 1, 0), 1}, {site(1, 1, 0), 1}};
    for (int k = 0; k < 4; ++k) {
        Link &l = L[3 * survivor[k][0] + survivor[k][1]];
        if (g == DROPBOTH) l.present = false;
        if (g == LOSTSEAM && k == 0) l.twisted = false;
    }
    return L;
}

static void audit(Geometry g, const std::vector<Link> &L) {
    const std::string tag = std::string("geometry ") + GEOMETRY_NAME[g] + ": ";
    if (L.size() != 24) die(3, tag + "link count");
    int present = 0;
    for (const Link &l : L) {
        if (l.present) ++present;
        if (parity(l.tail) == parity(l.head)) die(3, tag + "link not bipartite");
        if (l.twisted && !l.seam) die(3, tag + "twist on an interior link");
    }
    if (present != EXPECTED_LINKS[g]) die(3, tag + "present-link count");
    for (int r = 0; r < 3; ++r)
        for (int s = 0; s < 8; ++s) {
            if ((s >> r) & 1) continue;
            const Link &inner = L[3 * s + r];             // r-coordinate 0
            const Link &seam = L[3 * (s ^ (1 << r)) + r];  // r-coordinate 1, wraps
            if (inner.seam || !seam.seam) die(3, tag + "seam labels");
            const bool lower = r < 2 && ((s >> 2) & 1) == 0;
            bool want_inner = true, want_seam = true, want_twist = true;
            if (lower && g != FULL) {
                want_inner = false;
                want_seam = (g != DROPBOTH);
                want_twist = (g != LOSTSEAM || r != 0 || s != site(0, 0, 0));
            }
            if (inner.present != want_inner || seam.present != want_seam ||
                (seam.present && seam.twisted != want_twist))
                die(3, tag + "pair membership");
        }
}

// ---------------------------------------------------------------------------
// Tensors and contraction.

static const int WHITE[4] = {1, 2, 4, 7};
static const int BLACK[4] = {0, 3, 5, 6};

struct Workspace {
    std::vector<u64> G[3];
    std::vector<u64> H[4];
    std::vector<u64> acc;
};

// Product of the kernels of the present links joining white v to its r-neighbor.
// G[c*N + j]: c = node of v, j = node of the black neighbor.
static void pair_kernel(const Quad &Q, const Kernels &Kn, const std::vector<Link> &L,
                        int v, int r, int m, std::vector<u64> &G) {
    const size_t NN = (size_t)Q.N * Q.N;
    const int b = v ^ (1 << r);
    G.assign(NN, 1 % Q.md.p);
    int members = 0;
    for (const Link &l : L) {
        if (l.dir != r) continue;
        if (!((l.tail == v && l.head == b) || (l.tail == b && l.head == v))) continue;
        ++members;
        if (!l.present) continue;
        const bool flip = l.twisted && ((m >> r) & 1);
        const std::vector<u64> &k = flip ? Kn.alt : Kn.plain;  // symmetric kernel
        for (size_t i = 0; i < NN; ++i) G[i] = Q.md.mul(G[i], k[i]);
    }
    if (members != 2) die(3, "edge pair does not have two physical links");
}

// H[i][j][k] = sum_c w_c Gx(c,i) Gy(c,j) Gz(c,k); i,j,k index the black neighbors
// in x, y, z. Each accumulator gets N terms < 2^52 (N <= 4096 by the memory cap).
static void white_tensor(const Quad &Q, const std::vector<u64> G[3],
                         std::vector<u64> &H, std::vector<u64> &acc) {
    const int N = Q.N;
    const size_t NN = (size_t)N * N;
    const Mod &md = Q.md;
    const u64 p = md.p;
    H.assign(NN * N, 0);
    acc.assign(NN, 0);
    for (int i = 0; i < N; ++i) {
        for (size_t q = 0; q < NN; ++q) acc[q] = 0;
        for (int c = 0; c < N; ++c) {
            const u64 t = md.mul(Q.w[c], G[0][(size_t)c * N + i]);
            if (t == 0) continue;
            const u64 *gy = &G[1][(size_t)c * N];
            const u64 *gz = &G[2][(size_t)c * N];
            for (int j = 0; j < N; ++j) {
                const u64 pc = md.mul(t, gy[j]);
                u64 *a = &acc[(size_t)j * N];
                for (int k = 0; k < N; ++k) a[k] += pc * gz[k];
            }
        }
        u64 *h = &H[(size_t)i * NN];
        for (size_t q = 0; q < NN; ++q) h[q] = acc[q] % p;
    }
}

// Sum over the four black nodes of w_b0 w_b3 w_b5 w_b6 times the four white tensors,
// each addressed through a stride table derived from the adjacency.
static u64 contract(const Quad &Q, const std::vector<u64> H[4]) {
    const int N = Q.N;
    const Mod &md = Q.md;
    const u64 p = md.p;
    const size_t axis_stride[3] = {(size_t)N * N, (size_t)N, 1};
    size_t S[4][4];
    for (int wi = 0; wi < 4; ++wi) {
        int hits = 0;
        for (int bj = 0; bj < 4; ++bj) {
            S[wi][bj] = 0;
            for (int r = 0; r < 3; ++r)
                if ((WHITE[wi] ^ (1 << r)) == BLACK[bj]) { S[wi][bj] = axis_stride[r]; ++hits; }
        }
        if (hits != 3) die(3, "white site lacks one black neighbor per axis");
    }
    const u64 *h0 = H[0].data(), *h1 = H[1].data(), *h2 = H[2].data(), *h3 = H[3].data();
    u64 total = 0;
    for (int n0 = 0; n0 < N; ++n0)
        for (int n1 = 0; n1 < N; ++n1) {
            const u64 w01 = md.mul(Q.w[n0], Q.w[n1]);
            for (int n2 = 0; n2 < N; ++n2) {
                size_t base[4];
                for (int wi = 0; wi < 4; ++wi)
                    base[wi] = n0 * S[wi][0] + n1 * S[wi][1] + n2 * S[wi][2];
                const u64 pre = md.mul(w01, Q.w[n2]);
                u64 s = 0;  // N terms < 2^26
                for (int n3 = 0; n3 < N; ++n3) {
                    u64 t = md.mul(h0[base[0] + n3 * S[0][3]], h1[base[1] + n3 * S[1][3]]);
                    t = md.mul(t, h2[base[2] + n3 * S[2][3]]);
                    t = md.mul(t, h3[base[3] + n3 * S[3][3]]);
                    s += md.mul(t, Q.w[n3]);
                }
                total = (total + md.mul(pre, s % p)) % p;
            }
        }
    return total;
}

static u64 trace(const Quad &Q, const Kernels &Kn, const std::vector<Link> &L, int m,
                 Workspace &ws) {
    for (int wi = 0; wi < 4; ++wi) {
        for (int r = 0; r < 3; ++r) pair_kernel(Q, Kn, L, WHITE[wi], r, m, ws.G[r]);
        white_tensor(Q, ws.G, ws.H[wi], ws.acc);
    }
    return contract(Q, ws.H);
}

// ---------------------------------------------------------------------------
// Input.

static bool parse_uint(const std::string &s, u64 &out) {
    if (s.empty() || s.size() > 19) return false;
    u64 v = 0;
    for (char ch : s) {
        if (ch < '0' || ch > '9') return false;
        v = v * 10 + (u64)(ch - '0');
    }
    out = v;
    return true;
}

static bool reduce_decimal(const std::string &s, u64 p, u64 &out) {
    size_t i = 0;
    bool neg = false;
    if (i < s.size() && (s[i] == '+' || s[i] == '-')) { neg = (s[i] == '-'); ++i; }
    if (i == s.size()) return false;
    u64 r = 0;
    for (; i < s.size(); ++i) {
        const char ch = s[i];
        if (ch < '0' || ch > '9') return false;
        r = (r * 10 + (u64)(ch - '0')) % p;
    }
    out = neg ? (p - r) % p : r;
    return true;
}

int main(int argc, char **argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::vector<int> geos;
    for (int a = 1; a < argc; ++a) {
        const std::string s = argv[a];
        int g = -1;
        for (int k = 0; k < 4; ++k)
            if (s == GEOMETRY_NAME[k]) g = k;
        if (g < 0) die(1, "unknown geometry '" + s + "' (full, ext, dropboth, lostseam)");
        geos.push_back(g);
    }
    if (geos.empty()) { geos.push_back(FULL); geos.push_back(EXT); }

    std::vector<std::vector<Link> > links(4);
    for (int g = 0; g < 4; ++g) {
        links[g] = physical_links((Geometry)g);
        audit((Geometry)g, links[g]);
    }

    Workspace ws;
    std::string id, ks, ps, tok;
    while (std::cin >> id) {
        if (!(std::cin >> ks >> ps)) die(1, "truncated record " + id);
        u64 K64 = 0, p = 0;
        if (!parse_uint(ks, K64) || K64 > K_PARSE_CAP) die(1, "bad K in record " + id);
        if (!parse_uint(ps, p) || p < 3 || p >= PRIME_BOUND || (p & 1) == 0 || !is_prime(p))
            die(1, "PRIME must be an odd prime below 2^26 in record " + id);
        const int K = (int)K64;
        std::vector<u64> W(K + 1, 0);
        for (int i = 0; i <= K; ++i)
            if (!(std::cin >> tok) || !reduce_decimal(tok, p, W[i]))
                die(1, "bad weight W" + std::to_string(i) + " in record " + id);

        const u64 N = 3 * K64 + 1;
        const u64 bytes = 8 * (4 * N * N * N + 10 * N * N);
        if (bytes > MEMORY_CAP) die(4, "memory cap exceeded for K=" + ks + " in record " + id);

        Quad Q;
        if (!build_quad(Q, K, p))
            die(2, "prime " + ps + " admits no exact quadrature of order 2(N+1), N=" +
                       std::to_string(N) + ", record " + id);
        Kernels Kn;
        build_kernels(Q, W, Kn);

        for (int g : geos) {
            std::cout << GEOMETRY_NAME[g] << ' ' << id << ' ' << p;
            for (int m = 0; m < 8; ++m) std::cout << ' ' << trace(Q, Kn, links[g], m, ws);
            std::cout << '\n';
        }
        std::cout.flush();
    }
    return 0;
}

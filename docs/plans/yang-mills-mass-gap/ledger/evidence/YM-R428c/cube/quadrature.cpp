#include <iostream>
#include <vector>
#include <string>
#include <cstdint>

typedef unsigned long long u64;
typedef long long i64;

// For 0<=x<p^2, multiplying by floor(2^64/p) and shifting
// underestimates floor(x/p) by at most one. All primes are odd.
struct Mod {
    u64 p, multiplier;
    void init(u64 pp) { p = pp; multiplier = (~u64(0))/p; }
    inline u64 mul(u64 a, u64 b) const {
        u64 x = a*b;
        u64 r = x - u64((__uint128_t(x) * multiplier) >> 64)*p;
        return r < p ? r : r-p;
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

// Everything that depends on one record (prime, K, W vectors).
struct Ctx {
    Mod md;
    int N;
    std::vector<u64> w;               // quadrature weights, l=1..N stored at 0..N-1
    std::vector<u64> F[3][2];         // F[r][s][a*N+b] = A_r(a,b) * A_r^{(s)}(a,b)
    bool ok;
};

// Build the Gauss-Chebyshev (2nd kind) nodes/weights over F_p and the edge tables.
static void build(Ctx &C, int K, u64 p, const std::vector<u64> W[3]) {
    C.md.init(p);
    int N = 3 * K + 1;
    C.N = N;
    C.ok = false;
    u64 M = 2ull * (u64)(N + 1);  // required exact order of the root of unity
    if ((p - 1) % M != 0) return;

    // prime factors of M
    std::vector<u64> qs;
    {
        u64 t = M;
        for (u64 q = 2; q * q <= t; ++q) {
            if (t % q == 0) {
                qs.push_back(q);
                while (t % q == 0) t /= q;
            }
        }
        if (t > 1) qs.push_back(t);
    }
    // zeta = g^((p-1)/M); exact order M iff zeta^(M/q) != 1 for every prime q | M.
    u64 zeta = 0;
    for (u64 g = 2; g < p; ++g) {
        u64 z = powmod(g, (p - 1) / M, p);
        bool good = true;
        for (size_t i = 0; i < qs.size(); ++i)
            if (powmod(z, M / qs[i], p) == 1) { good = false; break; }
        if (good) { zeta = z; break; }
    }
    if (zeta == 0) return;
    u64 zinv = powmod(zeta, p - 2, p);
    u64 inv2 = (p + 1) / 2;
    u64 invN1 = powmod((u64)(N + 1) % p, p - 2, p);

    // zeta^l plays the role of exp(i*pi*l/(N+1)).
    // u_l = 2cos(theta_l) = zeta^l + zeta^-l
    // w_l = 2 sin^2(theta_l)/(N+1) = (1 - (zeta^2l + zeta^-2l)/2)/(N+1)
    std::vector<u64> u(N), zl(N), zil(N);
    C.w.assign(N, 0);
    u64 a = 1, b = 1;
    for (int l = 1; l <= N; ++l) {
        a = a * zeta % p;
        b = b * zinv % p;
        zl[l - 1] = a;
        zil[l - 1] = b;
        u[l - 1] = (a + b) % p;
        u64 a2 = a * a % p, b2 = b * b % p;
        u64 c2 = (a2 + b2) % p * inv2 % p;  // cos(2 theta_l)
        u64 s2 = (1 + p - c2) % p;          // 2 sin^2(theta_l)
        C.w[l - 1] = s2 * invN1 % p;
    }
    // Normalization checks: int 1 = 1, int u^2 = 1 (SU(2) class measure).
    {
        u64 s0 = 0, s2 = 0;
        for (int l = 0; l < N; ++l) {
            s0 = (s0 + C.w[l]) % p;
            s2 = (s2 + C.w[l] * (u[l] * u[l] % p)) % p;
        }
        if (s0 != 1 % p || (N >= 2 && s2 != 1 % p)) return;
    }

    // chi_i(u_l), i=0..K, by recurrence chi_{i+1} = u chi_i - chi_{i-1}
    std::vector<std::vector<u64> > chi(K + 1, std::vector<u64>(N));
    for (int l = 0; l < N; ++l) {
        chi[0][l] = 1 % p;
        if (K >= 1) chi[1][l] = u[l];
        for (int i = 1; i < K; ++i)
            chi[i + 1][l] = (u[l] * chi[i][l] + p - chi[i - 1][l]) % p;
    }

    for (int r = 0; r < 3; ++r) {
        std::vector<u64> A((size_t)N * N), B((size_t)N * N);
        for (int x = 0; x < N; ++x) {
            // pre-multiplied W_r[i]*chi_i(x) (plain and sign-alternated)
            std::vector<u64> t(K + 1), ts(K + 1);
            for (int i = 0; i <= K; ++i) {
                t[i] = W[r][i] * chi[i][x] % p;
                ts[i] = (i & 1) ? (p - t[i]) % p : t[i];
            }
            for (int y = 0; y < N; ++y) {
                u64 s = 0, ss = 0;
                for (int i = 0; i <= K; ++i) {
                    s += t[i] * chi[i][y];    // <= 10 products < 2^52, no overflow
                    ss += ts[i] * chi[i][y];
                }
                A[(size_t)x * N + y] = s % p;
                B[(size_t)x * N + y] = ss % p;
            }
        }
        C.F[r][0].assign((size_t)N * N, 0);
        C.F[r][1].assign((size_t)N * N, 0);
        for (size_t i = 0; i < (size_t)N * N; ++i) {
            C.F[r][0][i] = A[i] * A[i] % p;  // twist bit 0: both factors identical
            C.F[r][1][i] = A[i] * B[i] % p;  // twist bit 1: second factor has (-1)^i
        }
    }
    C.ok = true;
}

// Compute t_m for twist mask m.
// Cube vertices are bits xyz; black = even popcount {0,3,5,6}, white = odd popcount {1,2,4,7}.
// Edge in direction r joins v and v^(1<<r), so every white vertex has exactly one black
// neighbor per direction. H[x,y,z] = sum_c w_c F0(c,x) F1(c,y) F2(c,z), where x,y,z are
// the node indices of the black neighbors in directions x,y,z.
static u64 twist(const Ctx &C, int m) {
    const int N = C.N;
    const u64 p = C.md.p;
    const Mod &md = C.md;
    const size_t NN = (size_t)N * N, N3 = NN * N;
    const std::vector<u64> &F0 = C.F[0][m & 1];
    const std::vector<u64> &F1 = C.F[1][(m >> 1) & 1];
    const std::vector<u64> &F2 = C.F[2][(m >> 2) & 1];

    // P[c][x][y] = w_c F0(c,x) F1(c,y)
    std::vector<u64> P(N3);
    for (int c = 0; c < N; ++c)
        for (int x = 0; x < N; ++x) {
            u64 t = md.mul(C.w[c], F0[(size_t)c * N + x]);
            for (int y = 0; y < N; ++y)
                P[((size_t)c * N + x) * N + y] = md.mul(t, F1[(size_t)c * N + y]);
        }
    // H[x][y][z] = sum_c P[c][x][y] F2(c,z); at most N products < 2^52 per accumulator.
    std::vector<u64> H(N3);
    std::vector<u64> acc(N);
    for (int x = 0; x < N; ++x)
        for (int y = 0; y < N; ++y) {
            for (int z = 0; z < N; ++z) acc[z] = 0;
            for (int c = 0; c < N; ++c) {
                u64 pc = P[((size_t)c * N + x) * N + y];
                const u64 *f = &F2[(size_t)c * N];
                for (int z = 0; z < N; ++z) acc[z] += pc * f[z];
            }
            u64 *h = &H[((size_t)x * N + y) * N];
            for (int z = 0; z < N; ++z) h[z] = acc[z] % p;
        }

    // Black vertices: b0=vertex 0, b3=vertex 3, b5=vertex 5, b6=vertex 6.
    //  white 1 (x->0, y->3, z->5): H[b0][b3][b5]
    //  white 2 (x->3, y->0, z->6): H[b3][b0][b6]  (stored with w_{b6} folded in: A2)
    //  white 4 (x->5, y->6, z->0): H[b5][b6][b0]  (transposed to T4[b5][b0][b6])
    //  white 7 (x->6, y->5, z->3): H[b6][b5][b3]  (transposed to T7[b5][b3][b6])
    std::vector<u64> A2(N3), T4(N3), T7(N3);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < N; ++j)
            for (int k = 0; k < N; ++k) {
                A2[((size_t)i * N + j) * N + k] = md.mul(H[((size_t)i * N + j) * N + k], C.w[k]);
                T4[((size_t)i * N + k) * N + j] = H[((size_t)i * N + j) * N + k];  // [b5=i][b0=k][b6=j]
                T7[((size_t)j * N + k) * N + i] = H[((size_t)i * N + j) * N + k];  // [b5=j][b3=k][b6=i]
            }

    u64 total = 0;
    for (int b0 = 0; b0 < N; ++b0)
        for (int b3 = 0; b3 < N; ++b3) {
            const u64 *a2 = &A2[((size_t)b3 * N + b0) * N];
            u64 w03 = md.mul(C.w[b0], C.w[b3]);
            u64 sub = 0;
            for (int b5 = 0; b5 < N; ++b5) {
                const u64 *t4 = &T4[((size_t)b5 * N + b0) * N];
                const u64 *t7 = &T7[((size_t)b5 * N + b3) * N];
                u64 s = 0;
                for (int b6 = 0; b6 < N; ++b6)
                    s += md.mul(a2[b6], t4[b6]) * t7[b6];  // N terms < 2^52 each
                s %= p;
                u64 h1 = H[((size_t)b0 * N + b3) * N + b5];
                u64 term = md.mul(md.mul(C.w[b5], h1), s);
                sub += term;
            }
            sub %= p;
            total = (total + md.mul(w03, sub)) % p;
        }
    return total % p;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(0);
    std::string id;
    int K;
    u64 p;
    while (std::cin >> id >> K >> p) {
        std::vector<u64> W[3];
        for (int r = 0; r < 3; ++r) {
            W[r].assign(K + 1, 0);
            for (int i = 0; i <= K; ++i) {
                i64 v;
                std::cin >> v;
                i64 q = (i64)p;
                v %= q;
                if (v < 0) v += q;
                W[r][i] = (u64)v;
            }
        }
        Ctx C;
        build(C, K, p, W);
        u64 t[8];
        for (int m = 0; m < 8; ++m) t[m] = 0;
        if (!C.ok) return 2;
        {
            if (W[0] == W[1] && W[1] == W[2]) {
                // All directions identical: t_m depends only on popcount(m).
                u64 byw[4];
                const int rep[4] = {0, 1, 3, 7};
                for (int h = 0; h < 4; ++h) byw[h] = twist(C, rep[h]);
                for (int m = 0; m < 8; ++m)
                    t[m] = byw[(m & 1) + ((m >> 1) & 1) + ((m >> 2) & 1)];
            } else {
                for (int m = 0; m < 8; ++m) t[m] = twist(C, m);
            }
        }
        std::cout << id << ' ' << p;
        for (int m = 0; m < 8; ++m) std::cout << ' ' << t[m];
        std::cout << '\n';
    }
    return 0;
}

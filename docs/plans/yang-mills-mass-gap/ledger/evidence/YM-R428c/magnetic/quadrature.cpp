#include <cstdint>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

typedef uint64_t u64;
typedef long long ll;

static u64 MODP;

static u64 pw(u64 b, u64 e) {
    u64 r = 1 % MODP;
    b %= MODP;
    while (e) {
        if (e & 1) r = r * b % MODP;
        b = b * b % MODP;
        e >>= 1;
    }
    return r;
}

static void applyAxis(const std::vector<u64>& in, std::vector<u64>& out,
                      const u64 V[16][16], size_t stride) {
    for (size_t hi = 0; hi < 65536; hi += stride * 16) {
        for (size_t lo = 0; lo < stride; ++lo) {
            for (size_t i = 0; i < 16; ++i) {
                u64 s = 0;
                for (size_t k = 0; k < 16; ++k)
                    s += V[i][k] * in[hi + lo + k * stride];
                out[hi + lo + i * stride] = s % MODP;
            }
        }
    }
}

int main() {
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream iss(line);
        std::vector<ll> v;
        ll x;
        while (iss >> x) v.push_back(x);
        if (v.size() != 20) return 2;
        ll id = v[0];
        ll Pin = v[1];
        ll d = v[2];
        if (Pin < 35 || Pin >= (1LL << 25) || (Pin - 1) % 34 != 0) {
            return 3;
        }
        MODP = (u64)Pin;
        const u64 P = MODP;
        u64 w[6], a[11];
        for (int i = 0; i < 6; ++i) {
            ll t = v[3 + i] % Pin;
            if (t < 0) t += Pin;
            w[i] = (u64)t;
        }
        for (int i = 0; i < 11; ++i) {
            ll t = v[9 + i] % Pin;
            if (t < 0) t += Pin;
            a[i] = (u64)t;
        }

        // find r of exact order 34
        u64 r = 0;
        for (u64 c = 2; c < 5000 && c < P; ++c) {
            u64 g = pw(c, (P - 1) / 34);
            if (pw(g, 34) == 1 && pw(g, 17) != 1 && pw(g, 2) != 1) {
                r = g;
                break;
            }
        }
        bool ok = (r != 0);
        u64 t[17], rho[17];
        u64 U[17][11];
        if (ok) {
            u64 rinv = pw(r, P - 2);
            u64 inv2 = (P + 1) / 2;
            u64 inv17 = pw(17, P - 2);
            u64 sumw = 0;
            for (int j = 1; j <= 16; ++j) {
                u64 rj = pw(r, (u64)j), rij = pw(rinv, (u64)j);
                t[j] = (rj + rij) % P;
                u64 r2 = rj * rj % P, ri2 = rij * rij % P;
                u64 s = (r2 + ri2) % P * inv2 % P;
                rho[j] = (1 + P - s) % P * inv17 % P;
                sumw = (sumw + rho[j]) % P;
                U[j][0] = 1;
                U[j][1] = t[j];
                for (int i = 1; i < 10; ++i)
                    U[j][i + 1] = (t[j] * U[j][i] % P + P - U[j][i - 1]) % P;
            }
            if (sumw != 1 % P) ok = false;
        }
        if (!ok) {
            return 3;
        }
        // zero-based node arrays
        u64 rh[16], Un[16][11];
        for (int j = 0; j < 16; ++j) {
            rh[j] = rho[j + 1];
            for (int i = 0; i < 11; ++i) Un[j][i] = U[j + 1][i];
        }

        // labels
        int n;
        int li[11], le[11];
        if (d == -1) {
            n = 6;
            for (int i = 0; i < 6; ++i) { li[i] = i; le[i] = 0; }
        } else {
            n = 0;
            for (int i = 0; i <= 5; ++i) {
                for (int e = -1; e <= 1; e += 2) {
                    if (i + e >= 0) { li[n] = i; le[n] = e; ++n; }
                }
            }
        }
        // W matrices
        std::vector<u64> W(16 * n * n);
        for (int g = 0; g < 16; ++g) {
            for (int A = 0; A < n; ++A) {
                for (int B = 0; B < n; ++B) {
                    int i = li[A], e = le[A], l = li[B], f = le[B];
                    int lo = i > l ? i - l : l - i;
                    u64 s = 0;
                    for (int j = lo; j <= i + l; j += 2) {
                        u64 iv;
                        if (d == -1) {
                            iv = 1;
                        } else {
                            ll val = 2LL * (i + 1 + e) * (l + 1 + f) -
                                     (ll)e * f * (j * (j + 2) - i * (i + 2) - l * (l + 2));
                            ll m = val % (ll)P;
                            if (m < 0) m += (ll)P;
                            iv = (u64)m;
                        }
                        s = (s + Un[g][j] * iv) % P;
                    }
                    u64 cw = (d == -1) ? w[l] : a[B];
                    W[(size_t)g * n * n + A * n + B] = s * cw % P;
                }
            }
        }
        // pair products
        size_t nn = (size_t)n * n;
        std::vector<u64> AP(256 * nn);
        for (int g0 = 0; g0 < 16; ++g0) {
            for (int g1 = 0; g1 < 16; ++g1) {
                u64* out = &AP[(size_t)(g0 * 16 + g1) * nn];
                for (int A = 0; A < n; ++A) {
                    for (int B = 0; B < n; ++B) {
                        u64 s = 0;
                        for (int C = 0; C < n; ++C)
                            s += W[(size_t)g0 * nn + A * n + C] * W[(size_t)g1 * nn + C * n + B];
                        out[A * n + B] = s % P;
                    }
                }
            }
        }
        // trace T[g0][g1][g2][g3] = tr(W0 W1 W3 W2)
        std::vector<u64> T(65536);
        for (int g0 = 0; g0 < 16; ++g0)
            for (int g1 = 0; g1 < 16; ++g1) {
                const u64* X = &AP[(size_t)(g0 * 16 + g1) * nn];
                for (int g3 = 0; g3 < 16; ++g3)
                    for (int g2 = 0; g2 < 16; ++g2) {
                        const u64* Y = &AP[(size_t)(g3 * 16 + g2) * nn];
                        u64 s = 0;
                        for (int A = 0; A < n; ++A)
                            for (int B = 0; B < n; ++B)
                                s += X[A * n + B] * Y[B * n + A];
                        T[(size_t)((g0 * 16 + g1) * 16 + g2) * 16 + g3] = s % P;
                    }
            }
        // edge matrices
        u64 E[2][16][16];
        for (int bit = 0; bit < 2; ++bit)
            for (int g = 0; g < 16; ++g)
                for (int h = 0; h < 16; ++h) {
                    u64 s = 0;
                    for (int i = 0; i < 6; ++i) {
                        u64 term = w[i] * Un[g][i] % P * Un[h][i] % P;
                        if (bit && (i & 1)) term = (P - term) % P;
                        s += term;
                    }
                    E[bit][g][h] = s % P;
                }

        u64 R[8];
        std::vector<u64> S(65536), S1(65536), S2(65536);
        for (int m = 0; m < 8; ++m) {
            int bx = (m & 1) != 0, by = (m & 2) != 0, bz = (m & 4) != 0;
            static u64 Ux[16][16], Uy[16][16], V[16][16];
            for (int g = 0; g < 16; ++g)
                for (int h = 0; h < 16; ++h) {
                    Ux[g][h] = E[0][g][h] * E[bx][g][h] % P;
                    Uy[g][h] = E[0][g][h] * E[by][g][h] % P;
                    V[g][h] = E[0][g][h] * E[bz][g][h] % P;
                }
            // upper scalar array: vertices 4,5,6,7 -> digits (a,b,c,dd)
            for (int g4 = 0; g4 < 16; ++g4)
                for (int g5 = 0; g5 < 16; ++g5) {
                    u64 p45 = rh[g4] * rh[g5] % P * Ux[g4][g5] % P;
                    for (int g6 = 0; g6 < 16; ++g6) {
                        u64 p456 = p45 * rh[g6] % P * Uy[g4][g6] % P;
                        for (int g7 = 0; g7 < 16; ++g7) {
                            u64 val = p456 * rh[g7] % P * Ux[g6][g7] % P * Uy[g5][g7] % P;
                            S[(size_t)((g4 * 16 + g5) * 16 + g6) * 16 + g7] = val;
                        }
                    }
                }
            applyAxis(S, S1, V, 4096);
            applyAxis(S1, S2, V, 256);
            applyAxis(S2, S1, V, 16);
            applyAxis(S1, S2, V, 1);
            // lower: edges (0,1)x (2,3)x (0,2)y (1,3)y
            u64 total = 0;
            for (int g0 = 0; g0 < 16; ++g0)
                for (int g1 = 0; g1 < 16; ++g1) {
                    u64 p01 = rh[g0] * rh[g1] % P * E[bx][g0][g1] % P;
                    for (int g2 = 0; g2 < 16; ++g2) {
                        u64 p012 = p01 * rh[g2] % P * E[by][g0][g2] % P;
                        for (int g3 = 0; g3 < 16; ++g3) {
                            size_t idx = (size_t)((g0 * 16 + g1) * 16 + g2) * 16 + g3;
                            u64 val = p012 * rh[g3] % P * E[bx][g2][g3] % P * E[by][g1][g3] % P;
                            val = val * T[idx] % P * S2[idx] % P;
                            total += val;
                            if (total >= P) total -= P;
                        }
                    }
                }
            R[m] = total % P;
        }
        std::printf("%lld %lld", id, Pin);
        for (int m = 0; m < 8; ++m) std::printf(" %llu", (unsigned long long)R[m]);
        std::printf("\n");
    }
    return 0;
}

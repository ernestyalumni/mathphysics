// L2a. Independent K5c1 polynomial recurrence with range enlarged to 36.
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <algorithm>

typedef __int128 i128;
typedef long long i64;
typedef unsigned long long u64;

static i64 kTab[10][10][10][2][2];
static i64 cTab[10][10][10][2][2];
static i128 fTab[10][10][10];
static i128 binom[14][14];
static i128 fact[24];

static bool adm(int a, int b, int c) {
    return ((a + b + c) % 2 == 0) && a <= b + c && b <= a + c && c <= a + b;
}

struct Poly {
    int dA, dB, dC;
    std::vector<i128> v;
    Poly(int a, int b, int c) : dA(a), dB(b), dC(c), v((size_t)(a + 1) * (b + 1) * (c + 1), 0) {}
    size_t idx(int pA, int pB, int pC) const {
        return ((size_t)pA * (dB + 1) + pB) * (dC + 1) + pC;
    }
};

static i128 normN(int A, int B, int C) {
    int x = (A + B - C) / 2, y = (B + C - A) / 2, z = (C + A - B) / 2;
    int h = x + y + z;
    return fact[h + 1] * fact[x] * fact[y] * fact[z];
}

// P = [AB]^x [BC]^y [CA]^z, indexed by number of + exponents in each slot.
static Poly buildP(int A, int B, int C) {
    int x = (A + B - C) / 2, y = (B + C - A) / 2, z = (C + A - B) / 2;
    Poly P(A, B, C);
    for (int j = 0; j <= x; j++)
        for (int k = 0; k <= y; k++)
            for (int l = 0; l <= z; l++) {
                int pA = (x - j) + l;
                int pB = j + (y - k);
                int pC = k + (z - l);
                i128 c = binom[x][j] * binom[y][k] * binom[z][l];
                if ((j + k + l) & 1) c = -c;
                P.v[P.idx(pA, pB, pC)] += c;
            }
    return P;
}

static i128 fockNorm(const Poly& P) {
    i128 s = 0;
    for (int a = 0; a <= P.dA; a++)
        for (int b = 0; b <= P.dB; b++)
            for (int c = 0; c <= P.dC; c++) {
                i128 co = P.v[P.idx(a, b, c)];
                if (co == 0) continue;
                i128 w = fact[a] * fact[P.dA - a] * fact[b] * fact[P.dB - b] * fact[c] * fact[P.dC - c];
                s += co * co * w;
            }
    return s;
}

// sg: 0 means O^+, 1 means O^-.
static bool slotOp(int d, int p, int dir, int sg, int& np, i64& coef) {
    if (dir > 0) {
        np = (sg == 0) ? p + 1 : p;
        coef = 1;
        return true;
    }
    if (sg == 0) {
        int m = d - p;
        if (m == 0) return false;
        np = p;
        coef = -m;
        return true;
    }
    if (p == 0) return false;
    np = p - 1;
    coef = p;
    return true;
}

static bool failed = false;

static i64 computeK(int A, int B, int C, int dA, int dB) {
    int A2 = A + dA, B2 = B + dB;
    if (A2 < 0 || A2 > 9 || B2 < 0 || B2 > 9) return 0;
    Poly P = buildP(A, B, C);
    Poly R(A2, B2, C);
    for (int pA = 0; pA <= A; pA++)
        for (int pB = 0; pB <= B; pB++)
            for (int pC = 0; pC <= C; pC++) {
                i128 c = P.v[P.idx(pA, pB, pC)];
                if (c == 0) continue;
                for (int term = 0; term < 2; term++) {
                    int sgA = term, sgB = 1 - term;
                    int nA, nB;
                    i64 cA, cB;
                    if (!slotOp(A, pA, dA, sgA, nA, cA)) continue;
                    if (!slotOp(B, pB, dB, sgB, nB, cB)) continue;
                    i128 add = c * cA * cB;
                    if (term == 1) add = -add;
                    R.v[R.idx(nA, nB, pC)] += add;
                }
            }
    if (!adm(A2, B2, C)) {
        for (size_t i = 0; i < R.v.size(); i++)
            if (R.v[i] != 0) {
                std::fprintf(stderr, "nonzero result into inadmissible target\n");
                failed = true;
                return 0;
            }
        return 0;
    }
    Poly Q = buildP(A2, B2, C);
    size_t first = 0;
    while (first < Q.v.size() && Q.v[first] == 0) first++;
    if (first == Q.v.size()) {
        failed = true;
        return 0;
    }
    if (R.v[first] % Q.v[first] != 0) {
        std::fprintf(stderr, "non-integer k\n");
        failed = true;
        return 0;
    }
    i128 k = R.v[first] / Q.v[first];
    for (size_t i = 0; i < Q.v.size(); i++)
        if (R.v[i] != k * Q.v[i]) {
            std::fprintf(stderr, "polynomial mismatch\n");
            failed = true;
            return 0;
        }
    if (k < -150 || k > 150) { failed = true; return 0; }
    return (i64)k;
}

static void buildTables() {
    for (int n = 0; n < 14; n++) {
        binom[n][0] = 1;
        for (int k = 1; k <= n; k++)
            binom[n][k] = binom[n - 1][k - 1] + (k <= n - 1 ? binom[n - 1][k] : 0);
    }
    fact[0] = 1;
    for (int i = 1; i < 24; i++) fact[i] = fact[i - 1] * i;
    for (int A = 0; A <= 9; A++)
        for (int B = 0; B <= 9; B++)
            for (int C = 0; C <= 9; C++) {
                fTab[A][B][C] = 0;
                for (int ia = 0; ia < 2; ia++)
                    for (int ib = 0; ib < 2; ib++) {
                        kTab[A][B][C][ia][ib] = 0;
                        cTab[A][B][C][ia][ib] = 0;
                    }
                if (!adm(A, B, C)) continue;
                fTab[A][B][C] = fockNorm(buildP(A, B, C));
                if (fTab[A][B][C] != normN(A, B, C)) failed = true;
                for (int ia = 0; ia < 2; ia++)
                    for (int ib = 0; ib < 2; ib++) {
                        int dA = ia ? 1 : -1, dB = ib ? 1 : -1;
                        i64 k = computeK(A, B, C, dA, dB);
                        kTab[A][B][C][ia][ib] = k;
                        if (k != 0) {
                            i128 num = (i128)k * normN(A + dA, B + dB, C);
                            i128 den = normN(A, B, C);
                            if (num % den != 0) {
                                std::fprintf(stderr, "corner integer not integral\n");
                                failed = true;
                            } else {
                                if (num / den < -150 || num / den > 150) failed = true;
                                else cTab[A][B][C][ia][ib] = (i64)(num / den);
                            }
                        }
                    }
            }
    // adjoint check: k_ST F_T = s k_TS F_S
    for (int A = 0; A <= 9; A++)
        for (int B = 0; B <= 9; B++)
            for (int C = 0; C <= 9; C++) {
                if (!adm(A, B, C)) continue;
                for (int ia = 0; ia < 2; ia++)
                    for (int ib = 0; ib < 2; ib++) {
                        int dA = ia ? 1 : -1, dB = ib ? 1 : -1;
                        int A2 = A + dA, B2 = B + dB;
                        if (A2 < 0 || A2 > 9 || B2 < 0 || B2 > 9) continue;
                        if (!adm(A2, B2, C)) continue;
                        i128 kst = kTab[A][B][C][ia][ib];
                        i128 kts = kTab[A2][B2][C][1 - ia][1 - ib];
                        int s = (dA == dB) ? 1 : -1;
                        if (kst * fTab[A2][B2][C] != (i128)s * kts * fTab[A][B][C]) {
                            std::fprintf(stderr, "adjoint relation failed\n");
                            failed = true;
                        }
                    }
            }
}

// state generation
static int vedge[8][3];
static std::vector<int> checkAt[12];
static std::vector<u64> words;
static u64 cntDeg[37];
static int lab[12];

static void rec(int e, int sum, u64 word) {
    if (e < 0) {
        words.push_back(word);
        cntDeg[sum]++;
        return;
    }
    for (int v = 0; v <= 9 && sum + v <= 36; v++) {
        lab[e] = v;
        bool ok = true;
        for (size_t q = 0; q < checkAt[e].size(); q++) {
            int vx = checkAt[e][q];
            if (!adm(lab[vedge[vx][0]], lab[vedge[vx][1]], lab[vedge[vx][2]])) {
                ok = false;
                break;
            }
        }
        if (ok) rec(e - 1, sum + v, word | ((u64)v << (4 * e)));
    }
}

static std::vector<unsigned char> buf;
static FILE* outf = nullptr;
static bool writeOk = true;

static void flushBuf() {
    if (!buf.empty()) {
        if (std::fwrite(buf.data(), 1, buf.size(), outf) != buf.size()) writeOk = false;
        buf.clear();
    }
}
static void put32(uint32_t x) {
    for (int i = 0; i < 4; i++) buf.push_back((unsigned char)((x >> (8 * i)) & 255));
    if (buf.size() >= (1u << 20)) flushBuf();
}
static void put64(u64 x) {
    for (int i = 0; i < 8; i++) buf.push_back((unsigned char)((x >> (8 * i)) & 255));
    if (buf.size() >= (1u << 20)) flushBuf();
}

static i128 gcd128(i128 a, i128 b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) {
        i128 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: prog outfile\n");
        return 1;
    }
    {
        FILE* t = std::fopen(argv[1], "rb");
        if (t) {
            std::fclose(t);
            std::fprintf(stderr, "output file already exists\n");
            return 1;
        }
    }
    buildTables();
    if (failed) {
        std::fprintf(stderr, "verification failed\n");
        return 2;
    }

    for (int v = 0; v < 8; v++) {
        int co[3] = {v & 1, (v >> 1) & 1, (v >> 2) & 1};
        for (int a = 0; a < 3; a++) {
            int b = (a + 1) % 3, c = (a + 2) % 3;
            vedge[v][a] = 4 * a + co[b] + 2 * co[c];
        }
        int mn = std::min(vedge[v][0], std::min(vedge[v][1], vedge[v][2]));
        checkAt[mn].push_back(v);
    }
    for (int i = 0; i < 12; i++) lab[i] = 0;
    for (int i = 0; i < 37; i++) cntDeg[i] = 0;
    rec(11, 0, 0);
    if (words.empty() || words.size() >= 4000000) return 5;
    std::sort(words.begin(), words.end());

    // faces
    int E[6][4];
    int cb[6][4], cc[6][4], ca[6][4], pbp[6][4], pcp[6][4];
    for (int f = 0; f < 6; f++) {
        int a = f / 2, w = f % 2;
        int b = (a + 1) % 3, c = (a + 2) % 3;
        int lst[4] = {4 * b + 0 + 2 * w, 4 * b + 1 + 2 * w, 4 * c + w + 0, 4 * c + w + 2};
        std::sort(lst, lst + 4);
        for (int i = 0; i < 4; i++) E[f][i] = lst[i];
        for (int u = 0; u < 2; u++)
            for (int t = 0; t < 2; t++) {
                int q = u * 2 + t;
                cb[f][q] = 4 * b + t + 2 * w;
                cc[f][q] = 4 * c + w + 2 * u;
                ca[f][q] = 4 * a + u + 2 * t;
                for (int i = 0; i < 4; i++) {
                    if (E[f][i] == cb[f][q]) pbp[f][q] = i;
                    if (E[f][i] == cc[f][q]) pcp[f][q] = i;
                }
            }
    }

    outf = std::fopen(argv[1], "wbx");
    if (!outf) {
        std::fprintf(stderr, "cannot open output\n");
        return 1;
    }
    put64((u64)words.size());
    for (size_t i = 0; i < words.size(); i++) put64(words[i]);

    u64 total = 0, neg = 0;
    for (size_t s = 0; s < words.size(); s++) {
        u64 wd = words[s];
        int L[12];
        for (int e = 0; e < 12; e++) L[e] = (int)((wd >> (4 * e)) & 15);
        for (int f = 0; f < 6; f++) {
            for (int mask = 0; mask < 16; mask++) {
                int dir[4];
                bool ok = true;
                u64 tw = wd;
                int NL[4];
                for (int j = 0; j < 4; j++) {
                    dir[j] = ((mask >> j) & 1) ? 1 : -1;
                    int nl = L[E[f][j]] + dir[j];
                    if (nl < 0 || nl > 9) {
                        ok = false;
                        break;
                    }
                    NL[j] = nl;
                    u64 sh = (u64)1 << (4 * E[f][j]);
                    if (dir[j] > 0) tw += sh; else tw -= sh;
                }
                if (!ok) continue;
                i128 num = 1;
                for (int q = 0; q < 4; q++) {
                    int A = L[cb[f][q]], B = L[cc[f][q]], C = L[ca[f][q]];
                    int ia = dir[pbp[f][q]] > 0 ? 1 : 0;
                    int ib = dir[pcp[f][q]] > 0 ? 1 : 0;
                    i64 cv = cTab[A][B][C][ia][ib];
                    if (cv == 0) {
                        num = 0;
                        break;
                    }
                    num *= cv;
                }
                if (num == 0) continue;
                std::vector<u64>::const_iterator it = std::lower_bound(words.begin(), words.end(), tw);
                if (it == words.end() || *it != tw) continue;
                i128 den = 1;
                for (int j = 0; j < 4; j++) den *= (NL[j] + 1);
                i128 g = gcd128(num, den);
                num /= g;
                den /= g;
                if (num > 2147483647 || num < -2147483647 - 1 || den > 4294967295LL) {
                    std::fprintf(stderr, "coefficient out of range\n");
                    flushBuf();
                    std::fclose(outf);
                    return 3;
                }
                put32((uint32_t)s);
                put32((uint32_t)(it - words.begin()));
                put32((uint32_t)(int32_t)(i64)num);
                put32((uint32_t)(i64)den);
                total++;
                if (num < 0) neg++;
            }
        }
    }
    flushBuf();
    if (std::fclose(outf) != 0) writeOk = false;
    if (!writeOk) {
        std::fprintf(stderr, "write error\n");
        return 4;
    }
    for (int n = 0; n <= 36; n++)
        std::printf("COUNT %d %llu\n", n, (unsigned long long)cntDeg[n]);
    std::printf("EDGES %llu %llu\n", (unsigned long long)total, (unsigned long long)neg);
    return 0;
}

// YM-N39c CUDA program: directed order-2 reciprocal Gram on the 600-cell cubature.
//   gram39c moments                       interval node averages of all 1365 monomials (degree <= 11)
//   gram39c gram FEATURES_CSV JOBS_TXT    four 47x47 interval Gram sums per job, tiled over the 120^3 triples
// Build: nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false gram39c.cu -o gram39c
// All floating-point arithmetic is explicit directed binary64 (__dadd_rd/ru, __dmul_rd/ru, __ddiv_rd/ru);
// no fused operation, no fast-math. Output is deterministic (fixed summation order).
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

constexpr int NPOINT = 120;
constexpr int NTRIPLE = NPOINT * NPOINT * NPOINT;
constexpr int NS = 47;
constexpr int NMONO = 15;
constexpr int NENT = NS * (NS + 1) / 2;   // 1128 upper-triangular entries
constexpr int TILE = 32768;
constexpr int SLICE = 1024;                // triples per Gram block within a tile
constexpr int NSLICE = TILE / SLICE;       // 32
constexpr int CH = 16;                     // triples per shared-memory chunk
constexpr int THREADS = 256;
constexpr int EPT = (NENT + THREADS - 1) / THREADS;  // entries per thread (5)
constexpr int NW = 4;                      // weights per job: h^2, G, J1, J2
constexpr int VECLEN = 6 * NS * 2 + 3;     // per job: six interval vectors and three kappa

#define CHECK(x) do { cudaError_t s_ = (x); if (s_ != cudaSuccess) { \
    fprintf(stderr, "%s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(s_)); exit(1); } } while (0)

struct Iv { double lo, hi; };

__device__ __forceinline__ Iv iv_pt(double x) { Iv r; r.lo = x; r.hi = x; return r; }
__device__ __forceinline__ Iv iv_add(Iv a, Iv b) { Iv r; r.lo = __dadd_rd(a.lo, b.lo); r.hi = __dadd_ru(a.hi, b.hi); return r; }
__device__ __forceinline__ Iv iv_neg(Iv a) { Iv r; r.lo = -a.hi; r.hi = -a.lo; return r; }
__device__ __forceinline__ Iv iv_sub(Iv a, Iv b) { return iv_add(a, iv_neg(b)); }
__device__ __forceinline__ Iv iv_mul(Iv a, Iv b) {
    double l1 = __dmul_rd(a.lo, b.lo), l2 = __dmul_rd(a.lo, b.hi), l3 = __dmul_rd(a.hi, b.lo), l4 = __dmul_rd(a.hi, b.hi);
    double h1 = __dmul_ru(a.lo, b.lo), h2 = __dmul_ru(a.lo, b.hi), h3 = __dmul_ru(a.hi, b.lo), h4 = __dmul_ru(a.hi, b.hi);
    Iv r;
    r.lo = fmin(fmin(l1, l2), fmin(l3, l4));
    r.hi = fmax(fmax(h1, h2), fmax(h3, h4));
    return r;
}
// product of an interval p (any sign) with a nonnegative interval w (w.lo >= 0)
__device__ __forceinline__ Iv iv_mulpos(Iv p, Iv w) {
    Iv r;
    r.lo = (p.lo >= 0.0) ? __dmul_rd(p.lo, w.lo) : __dmul_rd(p.lo, w.hi);
    r.hi = (p.hi >= 0.0) ? __dmul_ru(p.hi, w.hi) : __dmul_ru(p.hi, w.lo);
    return r;
}

// ------------------------------------------------------------------ constant tables
__constant__ uint8_t c_state[2048];
__constant__ int8_t c_coef[2048];
__constant__ uint8_t c_m1[2048], c_m2[2048], c_m3[2048];
__constant__ int c_off[NS + 1];
__constant__ uint8_t c_ent_i[NENT], c_ent_j[NENT];

__device__ Iv d_node[NPOINT][4];
__device__ Iv d_mono[NPOINT][NMONO];

// ------------------------------------------------------------------ node table on the device
// phi = (1+sqrt5)/2, 1/phi = (sqrt5-1)/2; s_lo, s_hi bracket sqrt 5 rigorously (host passes them).
// Nodes: 8 signed axes, 16 half points, 96 even permutations of (0, +-1, +-phi, +-1/phi)/2.
__global__ void build_nodes(double s_lo, double s_hi) {
    int k = threadIdx.x;
    if (k >= NPOINT) return;
    Iv zero = iv_pt(0.0), one = iv_pt(1.0), half = iv_pt(0.5);
    Iv sq; sq.lo = s_lo; sq.hi = s_hi;
    Iv phi = iv_mul(iv_add(one, sq), half);                 // (1+s)/2, halving is exact
    Iv iphi = iv_mul(iv_sub(sq, one), half);                // (s-1)/2
    Iv ph2 = iv_mul(phi, half), ip2 = iv_mul(iphi, half);   // phi/2, 1/(2 phi)
    Iv c[4];
    if (k < 8) {
        int a = k / 2; double sg = (k & 1) ? 1.0 : -1.0;
        for (int i = 0; i < 4; ++i) c[i] = zero;
        c[a] = iv_pt(sg);
    } else if (k < 24) {
        int m = k - 8;
        for (int i = 0; i < 4; ++i) c[i] = iv_pt(((m >> i) & 1) ? -0.5 : 0.5);
    } else {
        int r = k - 24;                // 0..95
        int pi = r / 8, sg = r % 8;    // even permutation index 0..11, sign bits
        // enumerate the 12 even permutations of {0,1,2,3} in lexicographic order
        int cnt = 0; int perm[4] = {0, 0, 0, 0};
        bool found = false;
        for (int a = 0; a < 4 && !found; ++a) for (int b = 0; b < 4 && !found; ++b) {
            if (b == a) continue;
            for (int cc = 0; cc < 4 && !found; ++cc) {
                if (cc == a || cc == b) continue;
                int d = 6 - a - b - cc;
                int p[4] = {a, b, cc, d};
                int inv = 0;
                for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) if (p[i] > p[j]) ++inv;
                if (inv % 2) continue;
                if (cnt == pi) { for (int i = 0; i < 4; ++i) perm[i] = p[i]; found = true; }
                ++cnt;
            }
        }
        Iv base[4] = {zero, half, ph2, ip2};
        for (int kk = 0; kk < 4; ++kk) {
            Iv v = base[kk];
            if (kk >= 1 && ((sg >> (kk - 1)) & 1)) v = iv_neg(v);
            c[perm[kk]] = v;
        }
    }
    for (int i = 0; i < 4; ++i) d_node[k][i] = c[i];
}

__constant__ uint8_t c_exps[NMONO][4];
__device__ __forceinline__ Iv iv_pow(Iv x, int e) {
    Iv r = iv_pt(1.0);
    for (int i = 0; i < e; ++i) r = iv_mul(r, x);
    return r;
}
__global__ void build_mono() {
    int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= NPOINT) return;
    for (int m = 0; m < NMONO; ++m) {
        Iv v = iv_pt(1.0);
        for (int c = 0; c < 4; ++c) if (c_exps[m][c]) v = iv_mul(v, iv_pow(d_node[k][c], c_exps[m][c]));
        d_mono[k][m] = v;
    }
}

// ------------------------------------------------------------------ moments mode
__global__ void moments_kernel(const int* ex, Iv* out, int n) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= n) return;
    int e[4] = {ex[4 * t], ex[4 * t + 1], ex[4 * t + 2], ex[4 * t + 3]};
    Iv sum = iv_pt(0.0);
    for (int k = 0; k < NPOINT; ++k) {
        Iv v = iv_pt(1.0);
        for (int c = 0; c < 4; ++c) v = iv_mul(v, iv_pow(d_node[k][c], e[c]));
        sum = iv_add(sum, v);
    }
    Iv r; r.lo = __ddiv_rd(sum.lo, 120.0); r.hi = __ddiv_ru(sum.hi, 120.0);
    out[t] = r;
}

// ------------------------------------------------------------------ Gram mode kernels
// feature intervals for the tile: F[i * TILE + tau]
__global__ void feat_kernel(long long start, int count, double* Flo, double* Fhi) {
    int tau = blockIdx.x * blockDim.x + threadIdx.x;
    if (tau >= count) return;
    long long g = start + tau;
    int a = (int)(g / (NPOINT * NPOINT)), b = (int)((g / NPOINT) % NPOINT), c = (int)(g % NPOINT);
    for (int s = 0; s < NS; ++s) {
        Iv acc = iv_pt(0.0);
        for (int t = c_off[s]; t < c_off[s + 1]; ++t) {
            Iv v = iv_mul(iv_mul(d_mono[a][c_m1[t]], d_mono[b][c_m2[t]]), d_mono[c][c_m3[t]]);
            acc = iv_add(acc, iv_mul(iv_pt((double)c_coef[t]), v));
        }
        Flo[(size_t)s * TILE + tau] = acc.lo;
        Fhi[(size_t)s * TILE + tau] = acc.hi;
    }
}

// h(x)^2 for the tile, h = prod_k (1 + B (1 + q_k0)), B = beta/2
__global__ void hsq_kernel(long long start, int count, double Blo, double Bhi, double* Hlo, double* Hhi) {
    int tau = blockIdx.x * blockDim.x + threadIdx.x;
    if (tau >= count) return;
    long long g = start + tau;
    int idx[3] = {(int)(g / (NPOINT * NPOINT)), (int)((g / NPOINT) % NPOINT), (int)(g % NPOINT)};
    Iv B; B.lo = Blo; B.hi = Bhi;
    Iv one = iv_pt(1.0);
    Iv h = one;
    for (int k = 0; k < 3; ++k) {
        Iv t = iv_add(one, iv_mul(B, iv_add(one, d_node[idx[k]][0])));
        h = iv_mul(h, t);
    }
    Iv h2 = iv_mul(h, h);
    Hlo[tau] = h2.lo; Hhi[tau] = h2.hi;
}

// weights for every job: W[(job * NW + w) * TILE + tau]
__global__ void weight_kernel(int count, const double* Flo, const double* Fhi, const double* Hlo, const double* Hhi,
                              const double* jobvec, double* Wlo, double* Whi) {
    int tau = blockIdx.x * blockDim.x + threadIdx.x;
    int job = blockIdx.y;
    if (tau >= count) return;
    const double* jv = jobvec + (size_t)job * VECLEN;
    Iv hsq; hsq.lo = Hlo[tau]; hsq.hi = Hhi[tau];
    if (hsq.lo < 0.0) hsq.lo = 0.0;
    size_t base = (size_t)job * NW * TILE;
    Wlo[base + tau] = hsq.lo; Whi[base + tau] = hsq.hi;
    Iv F[NS];
    for (int i = 0; i < NS; ++i) { F[i].lo = Flo[(size_t)i * TILE + tau]; F[i].hi = Fhi[(size_t)i * TILE + tau]; }
    Iv two = iv_pt(2.0);
    for (int m = 0; m < 3; ++m) {
        const double* vn = jv + (2 * m) * NS * 2;
        const double* vd = jv + (2 * m + 1) * NS * 2;
        double kap = jv[6 * NS * 2 + m];
        Iv num = iv_pt(0.0), den = iv_pt(0.0);
        for (int i = 0; i < NS; ++i) {
            Iv cn; cn.lo = vn[2 * i]; cn.hi = vn[2 * i + 1];
            Iv cd; cd.lo = vd[2 * i]; cd.hi = vd[2 * i + 1];
            num = iv_add(num, iv_mul(cn, F[i]));
            den = iv_add(den, iv_mul(cd, F[i]));
        }
        Iv kk = iv_pt(kap);
        Iv p = iv_mul(kk, iv_sub(two, iv_mul(kk, den)));   // kappa (2 - kappa g)
        if (num.lo < 0.0) num.lo = 0.0;
        if (p.lo < 0.0) p.lo = 0.0;
        Iv w = iv_mul(iv_mul(hsq, num), p);
        if (w.lo < 0.0) w.lo = 0.0;
        Wlo[base + (size_t)(m + 1) * TILE + tau] = w.lo;
        Whi[base + (size_t)(m + 1) * TILE + tau] = w.hi;
    }
}

// Gram partial sums: one block per (slice, job); thread t owns entries t, t+256, ...
__global__ void __launch_bounds__(THREADS) gram_kernel(int count, const double* Flo, const double* Fhi,
                                                       const double* Wlo, const double* Whi, double* part) {
    __shared__ double sFlo[CH][NS + 1], sFhi[CH][NS + 1];
    __shared__ double sWlo[CH][NW], sWhi[CH][NW];
    int slice = blockIdx.x, job = blockIdx.y;
    int s0 = slice * SLICE;
    int tid = threadIdx.x;
    Iv acc[EPT][NW];
    for (int r = 0; r < EPT; ++r) for (int w = 0; w < NW; ++w) acc[r][w] = iv_pt(0.0);
    int ei[EPT], ej[EPT];
    for (int r = 0; r < EPT; ++r) {
        int e = tid + r * THREADS;
        if (e < NENT) { ei[r] = c_ent_i[e]; ej[r] = c_ent_j[e]; } else { ei[r] = -1; ej[r] = -1; }
    }
    size_t wbase = (size_t)job * NW * TILE;
    for (int cs = 0; cs < SLICE; cs += CH) {
        for (int idx = tid; idx < NS * CH; idx += THREADS) {
            int f = idx / CH, k = idx % CH;
            int tau = s0 + cs + k;
            double lo = 0.0, hi = 0.0;
            if (tau < count) { lo = Flo[(size_t)f * TILE + tau]; hi = Fhi[(size_t)f * TILE + tau]; }
            sFlo[k][f] = lo; sFhi[k][f] = hi;
        }
        for (int idx = tid; idx < NW * CH; idx += THREADS) {
            int w = idx / CH, k = idx % CH;
            int tau = s0 + cs + k;
            double lo = 0.0, hi = 0.0;
            if (tau < count) { lo = Wlo[wbase + (size_t)w * TILE + tau]; hi = Whi[wbase + (size_t)w * TILE + tau]; }
            sWlo[k][w] = lo; sWhi[k][w] = hi;
        }
        __syncthreads();
        for (int k = 0; k < CH; ++k) {
            #pragma unroll
            for (int r = 0; r < EPT; ++r) {
                if (ei[r] < 0) continue;
                Iv a; a.lo = sFlo[k][ei[r]]; a.hi = sFhi[k][ei[r]];
                Iv b; b.lo = sFlo[k][ej[r]]; b.hi = sFhi[k][ej[r]];
                Iv p = iv_mul(a, b);
                #pragma unroll
                for (int w = 0; w < NW; ++w) {
                    Iv ww; ww.lo = sWlo[k][w]; ww.hi = sWhi[k][w];
                    acc[r][w] = iv_add(acc[r][w], iv_mulpos(p, ww));
                }
            }
        }
        __syncthreads();
    }
    for (int r = 0; r < EPT; ++r) {
        int e = tid + r * THREADS;
        if (e >= NENT) continue;
        for (int w = 0; w < NW; ++w) {
            size_t o = ((((size_t)job * NSLICE + slice) * NW + w) * NENT + e) * 2;
            part[o] = acc[r][w].lo; part[o + 1] = acc[r][w].hi;
        }
    }
}

// running[job][w][e] += sum over slices in order
__global__ void reduce_kernel(int njobs, int nslices, const double* part, double* running) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= njobs * NW * NENT) return;
    int e = t % NENT, w = (t / NENT) % NW, job = t / (NENT * NW);
    Iv s; s.lo = running[(size_t)t * 2]; s.hi = running[(size_t)t * 2 + 1];
    for (int sl = 0; sl < nslices; ++sl) {
        size_t o = ((((size_t)job * NSLICE + sl) * NW + w) * NENT + e) * 2;
        Iv p; p.lo = part[o]; p.hi = part[o + 1];
        s = iv_add(s, p);
    }
    running[(size_t)t * 2] = s.lo; running[(size_t)t * 2 + 1] = s.hi;
}

// ------------------------------------------------------------------ host
static std::string hex(double x) {
    uint64_t u; memcpy(&u, &x, 8);
    char b[24]; snprintf(b, sizeof b, "%016llx", (unsigned long long)u);
    return b;
}
static double unhex(const std::string& s) {
    uint64_t u = strtoull(s.c_str(), nullptr, 16);
    double x; memcpy(&x, &u, 8);
    return x;
}

static void setup_common() {
    // sqrt 5 bracketed by the exact sign of s*s - 5 (a single fused operation, exact residual)
    double s = std::sqrt(5.0);
    double r = std::fma(s, s, -5.0);
    double lo = s, hi = s;
    if (r > 0) lo = std::nextafter(s, 0.0); else if (r < 0) hi = std::nextafter(s, 10.0);
    else { lo = std::nextafter(s, 0.0); hi = std::nextafter(s, 10.0); }
    // verify the bracket: lo^2 < 5 < hi^2 using exact fma residuals
    if (!(std::fma(lo, lo, -5.0) < 0 && std::fma(hi, hi, -5.0) > 0)) { fprintf(stderr, "sqrt5 bracket failed\n"); exit(1); }
    // monomial exponent table: all (a0..a3) with sum <= 2 in a fixed order
    uint8_t ex[NMONO][4]; int m = 0;
    for (int tot = 0; tot <= 2; ++tot)
        for (int a0 = tot; a0 >= 0; --a0)
            for (int a1 = tot - a0; a1 >= 0; --a1)
                for (int a2 = tot - a0 - a1; a2 >= 0; --a2) {
                    int a3 = tot - a0 - a1 - a2;
                    ex[m][0] = a0; ex[m][1] = a1; ex[m][2] = a2; ex[m][3] = a3; ++m;
                }
    if (m != NMONO) { fprintf(stderr, "monomial table size\n"); exit(1); }
    CHECK(cudaMemcpyToSymbol(c_exps, ex, sizeof ex));
    build_nodes<<<1, 128>>>(lo, hi);
    CHECK(cudaGetLastError());
    build_mono<<<1, 128>>>();
    CHECK(cudaGetLastError());
    CHECK(cudaDeviceSynchronize());
}

static int mono_index(int a0, int a1, int a2, int a3) {
    int tot = a0 + a1 + a2 + a3;
    int m = 0;
    for (int t = 0; t <= 2; ++t)
        for (int b0 = t; b0 >= 0; --b0)
            for (int b1 = t - b0; b1 >= 0; --b1)
                for (int b2 = t - b0 - b1; b2 >= 0; --b2) {
                    int b3 = t - b0 - b1 - b2;
                    if (b0 == a0 && b1 == a1 && b2 == a2 && b3 == a3 && t == tot) return m;
                    ++m;
                }
    return -1;
}

static void run_moments() {
    setup_common();
    std::vector<int> ex;
    for (int a = 0; a <= 11; ++a) for (int b = 0; a + b <= 11; ++b) for (int c = 0; a + b + c <= 11; ++c)
        for (int d = 0; a + b + c + d <= 11; ++d) { ex.push_back(a); ex.push_back(b); ex.push_back(c); ex.push_back(d); }
    int n = (int)ex.size() / 4;
    int* dex; Iv* dout;
    CHECK(cudaMalloc(&dex, ex.size() * sizeof(int)));
    CHECK(cudaMalloc(&dout, n * sizeof(Iv)));
    CHECK(cudaMemcpy(dex, ex.data(), ex.size() * sizeof(int), cudaMemcpyHostToDevice));
    moments_kernel<<<(n + 127) / 128, 128>>>(dex, dout, n);
    CHECK(cudaGetLastError());
    CHECK(cudaDeviceSynchronize());
    std::vector<Iv> out(n);
    CHECK(cudaMemcpy(out.data(), dout, n * sizeof(Iv), cudaMemcpyDeviceToHost));
    for (int t = 0; t < n; ++t)
        printf("mom %d %d %d %d %s %s\n", ex[4 * t], ex[4 * t + 1], ex[4 * t + 2], ex[4 * t + 3], hex(out[t].lo).c_str(), hex(out[t].hi).c_str());
}

static void run_gram(const char* features, const char* jobs_path) {
    // features
    std::vector<int> st, co, m1, m2, m3;
    {
        std::ifstream f(features);
        if (!f) { fprintf(stderr, "features\n"); exit(1); }
        std::string line; std::getline(f, line);
        while (std::getline(f, line)) {
            if (line.empty()) continue;
            std::stringstream ss(line); std::string a, b, c, d;
            std::getline(ss, a, ','); std::getline(ss, b, ','); std::getline(ss, c, ','); std::getline(ss, d, ',');
            if (b.size() != 12 || d != "0" || c.find('/') != std::string::npos) { fprintf(stderr, "bad feature row\n"); exit(1); }
            int e[12]; for (int i = 0; i < 12; ++i) e[i] = b[i] - '0';
            st.push_back(atoi(a.c_str())); co.push_back(atoi(c.c_str()));
            int mm[3];
            for (int k = 0; k < 3; ++k) {
                mm[k] = mono_index(e[4 * k], e[4 * k + 1], e[4 * k + 2], e[4 * k + 3]);
                if (mm[k] < 0) { fprintf(stderr, "bad exponent\n"); exit(1); }
            }
            m1.push_back(mm[0]); m2.push_back(mm[1]); m3.push_back(mm[2]);
        }
    }
    int nt = (int)st.size();
    if (nt > 2048) { fprintf(stderr, "too many terms\n"); exit(1); }
    std::vector<int> off(NS + 1, 0);
    for (int i = 0; i < nt; ++i) { if (i > 0 && st[i] < st[i - 1]) { fprintf(stderr, "terms not sorted\n"); exit(1); } off[st[i] + 1]++; }
    for (int s = 0; s < NS; ++s) off[s + 1] += off[s];
    std::vector<uint8_t> hs(nt), h1(nt), h2(nt), h3(nt); std::vector<int8_t> hc(nt);
    for (int i = 0; i < nt; ++i) { hs[i] = st[i]; hc[i] = (int8_t)co[i]; h1[i] = m1[i]; h2[i] = m2[i]; h3[i] = m3[i]; if (co[i] < -127 || co[i] > 127) { fprintf(stderr, "coef range\n"); exit(1); } }
    // jobs
    std::ifstream jf(jobs_path);
    if (!jf) { fprintf(stderr, "jobs\n"); exit(1); }
    std::string tok; long bn, bd; int njobs;
    jf >> tok >> bn >> bd; if (tok != "beta") { fprintf(stderr, "jobs header\n"); exit(1); }
    jf >> tok >> njobs; if (tok != "njobs") { fprintf(stderr, "jobs header\n"); exit(1); }
    std::vector<double> jobvec((size_t)njobs * VECLEN);
    std::vector<int> jid(njobs);
    for (int j = 0; j < njobs; ++j) {
        std::string name; int p;
        jf >> tok >> jid[j] >> p >> name; if (tok != "job") { fprintf(stderr, "job line\n"); exit(1); }
        jf >> tok; if (tok != "kappa") { fprintf(stderr, "kappa line\n"); exit(1); }
        for (int m = 0; m < 3; ++m) { std::string h; jf >> h; jobvec[(size_t)j * VECLEN + 6 * NS * 2 + m] = unhex(h); }
        for (int v = 0; v < 6; ++v) {
            int vi; jf >> tok >> vi; if (tok != "vec" || vi != v) { fprintf(stderr, "vec line\n"); exit(1); }
            std::vector<double> lo(NS), hi(NS);
            for (int i = 0; i < NS; ++i) { std::string h; jf >> h; lo[i] = unhex(h); }
            for (int i = 0; i < NS; ++i) { std::string h; jf >> h; hi[i] = unhex(h); }
            for (int i = 0; i < NS; ++i) { jobvec[(size_t)j * VECLEN + (v * NS + i) * 2] = lo[i]; jobvec[(size_t)j * VECLEN + (v * NS + i) * 2 + 1] = hi[i]; }
        }
    }
    if (!jf) { fprintf(stderr, "jobs parse\n"); exit(1); }
    // beta/2 as a directed interval on the host: exact for the registered couplings
    // (0, 1/20, 1/4): 1/20 is bracketed by division with exact FMA residual sign.
    double Blo, Bhi;
    {
        double num = (double)bn, den = 2.0 * (double)bd;
        double q = num / den; double r = std::fma(-q, den, num);
        Blo = q; Bhi = q;
        if (r > 0) Bhi = std::nextafter(q, 10.0); else if (r < 0) Blo = std::nextafter(q, -10.0);
    }
    uint8_t ei[NENT], ej[NENT]; { int e = 0; for (int i = 0; i < NS; ++i) for (int j = i; j < NS; ++j) { ei[e] = i; ej[e] = j; ++e; } }
    CHECK(cudaMemcpyToSymbol(c_state, hs.data(), nt));
    CHECK(cudaMemcpyToSymbol(c_coef, hc.data(), nt));
    CHECK(cudaMemcpyToSymbol(c_m1, h1.data(), nt));
    CHECK(cudaMemcpyToSymbol(c_m2, h2.data(), nt));
    CHECK(cudaMemcpyToSymbol(c_m3, h3.data(), nt));
    CHECK(cudaMemcpyToSymbol(c_off, off.data(), (NS + 1) * sizeof(int)));
    CHECK(cudaMemcpyToSymbol(c_ent_i, ei, NENT));
    CHECK(cudaMemcpyToSymbol(c_ent_j, ej, NENT));
    setup_common();
    double *Flo, *Fhi, *Hlo, *Hhi, *Wlo, *Whi, *part, *running, *djob;
    CHECK(cudaMalloc(&Flo, (size_t)NS * TILE * 8)); CHECK(cudaMalloc(&Fhi, (size_t)NS * TILE * 8));
    CHECK(cudaMalloc(&Hlo, (size_t)TILE * 8)); CHECK(cudaMalloc(&Hhi, (size_t)TILE * 8));
    CHECK(cudaMalloc(&Wlo, (size_t)njobs * NW * TILE * 8)); CHECK(cudaMalloc(&Whi, (size_t)njobs * NW * TILE * 8));
    CHECK(cudaMalloc(&part, (size_t)njobs * NSLICE * NW * NENT * 2 * 8));
    CHECK(cudaMalloc(&running, (size_t)njobs * NW * NENT * 2 * 8));
    CHECK(cudaMalloc(&djob, jobvec.size() * 8));
    CHECK(cudaMemset(running, 0, (size_t)njobs * NW * NENT * 2 * 8));
    CHECK(cudaMemcpy(djob, jobvec.data(), jobvec.size() * 8, cudaMemcpyHostToDevice));
    size_t freeb, totb; CHECK(cudaMemGetInfo(&freeb, &totb));
    fprintf(stderr, "device memory in use after allocation: %.1f MB; %d jobs, %d terms\n", (totb - freeb) / 1048576.0, njobs, nt);
    int ntiles = (NTRIPLE + TILE - 1) / TILE;
    for (int tile = 0; tile < ntiles; ++tile) {
        long long start = (long long)tile * TILE;
        int count = (int)std::min<long long>(TILE, NTRIPLE - start);
        feat_kernel<<<(count + 127) / 128, 128>>>(start, count, Flo, Fhi);
        hsq_kernel<<<(count + 127) / 128, 128>>>(start, count, Blo, Bhi, Hlo, Hhi);
        dim3 gw((count + 127) / 128, njobs);
        weight_kernel<<<gw, 128>>>(count, Flo, Fhi, Hlo, Hhi, djob, Wlo, Whi);
        int nslices = (count + SLICE - 1) / SLICE;
        dim3 gg(nslices, njobs);
        gram_kernel<<<gg, THREADS>>>(count, Flo, Fhi, Wlo, Whi, part);
        int nthr = njobs * NW * NENT;
        reduce_kernel<<<(nthr + 127) / 128, 128>>>(njobs, nslices, part, running);
        CHECK(cudaGetLastError());
        CHECK(cudaDeviceSynchronize());
        if (tile % 10 == 0) fprintf(stderr, "tile %d / %d\n", tile + 1, ntiles);
    }
    std::vector<double> out((size_t)njobs * NW * NENT * 2);
    CHECK(cudaMemcpy(out.data(), running, out.size() * 8, cudaMemcpyDeviceToHost));
    for (int j = 0; j < njobs; ++j)
        for (int w = 0; w < NW; ++w)
            for (int e = 0; e < NENT; ++e) {
                size_t o = (((size_t)j * NW + w) * NENT + e) * 2;
                printf("G %d %d %d %d %s %s\n", jid[j], w, (int)ei[e], (int)ej[e], hex(out[o]).c_str(), hex(out[o + 1]).c_str());
            }
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "moments") { run_moments(); return 0; }
    if (argc >= 4 && std::string(argv[1]) == "gram") { run_gram(argv[2], argv[3]); return 0; }
    fprintf(stderr, "usage: gram39c moments | gram FEATURES_CSV JOBS_TXT\n");
    return 2;
}

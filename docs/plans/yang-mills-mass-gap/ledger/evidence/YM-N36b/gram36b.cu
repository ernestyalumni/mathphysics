// YM-N36b CUDA kernels on the 600-cell (spherical 11-design, 120 equal weights per chord).
//   gram36b moments            exact modular moment table (kernel A): beta,tuple,prime,residue
//   gram36b nodal JOBS         double nodal Gram matrices (kernel B): tag,matrix,i,j,sum,abs
// Build: nvcc -O3 -std=c++17 -arch=sm_86 -fmad=false gram36b.cu -o gram36b
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>

constexpr int NPOINT = 120;
constexpr int NNODE = NPOINT * NPOINT * NPOINT;
constexpr int NF = 8;
constexpr int MAXR = 6;
constexpr int NPRIME = 3;
constexpr int NBETA = 3;
constexpr int TILE = 64;
constexpr int CHUNKS = 216;
constexpr int NODES_PER_CHUNK = NNODE / CHUNKS;
constexpr int THREADS = 256;
const uint32_t PRIMES[NPRIME] = {2147483629u, 2147483579u, 2147483549u};
const int BETA_N[NBETA] = {0, 1, 1};
const int BETA_D[NBETA] = {1, 10, 2};
const char* BETA_LABEL[NBETA] = {"0", "1/10", "1/2"};
const uint64_t LAMBDA_CHORD = 1920;

static void check(cudaError_t s, const char* what) {
    if (s != cudaSuccess) { fprintf(stderr, "%s: %s\n", what, cudaGetErrorString(s)); exit(1); }
}

// ---------------------------------------------------------------- host tables

static uint64_t mulmod_h(uint64_t a, uint64_t b, uint64_t p) { return (unsigned __int128)a * b % p; }
static uint64_t powmod_h(uint64_t a, uint64_t e, uint64_t p) {
    uint64_t r = 1; a %= p;
    while (e) { if (e & 1) r = mulmod_h(r, a, p); a = mulmod_h(a, a, p); e >>= 1; }
    return r;
}
static uint64_t sqrt_mod(uint64_t n, uint64_t p) {  // Tonelli-Shanks
    n %= p;
    if (powmod_h(n, (p - 1) / 2, p) != 1) { fprintf(stderr, "not a residue\n"); exit(1); }
    uint64_t q = p - 1; int s = 0;
    while (q % 2 == 0) { q /= 2; ++s; }
    uint64_t z = 2;
    while (powmod_h(z, (p - 1) / 2, p) != p - 1) ++z;
    uint64_t m = s, c = powmod_h(z, q, p), t = powmod_h(n, q, p), r = powmod_h(n, (q + 1) / 2, p);
    while (t != 1) {
        uint64_t i = 0, tt = t;
        while (tt != 1) { tt = mulmod_h(tt, tt, p); ++i; }
        uint64_t b = c;
        for (uint64_t k = 0; k + i + 1 < m; ++k) b = mulmod_h(b, b, p);
        m = i; c = mulmod_h(b, b, p); t = mulmod_h(t, c, p); r = mulmod_h(r, b, p);
    }
    return r;
}

// The 120 vertices of the 600-cell as signed multiples of {1, 1/2, phi/2, 1/(2 phi), 0}.
// kind: coordinates are given as 0 (zero), 1 (one), 2 (half), 3 (phi/2), 4 (1/(2phi)).
struct Pt { int kind[4]; int sign[4]; };
static std::vector<Pt> cell600() {
    std::vector<Pt> v;
    for (int a = 0; a < 4; ++a)
        for (int s = 0; s < 2; ++s) { Pt p{{0,0,0,0},{1,1,1,1}}; p.kind[a] = 1; p.sign[a] = s ? -1 : 1; v.push_back(p); }
    for (int m = 0; m < 16; ++m) { Pt p; for (int a = 0; a < 4; ++a) { p.kind[a] = 2; p.sign[a] = (m >> a & 1) ? -1 : 1; } v.push_back(p); }
    int perm[4] = {0, 1, 2, 3};
    do {
        int inv = 0;
        for (int i = 0; i < 4; ++i) for (int j = i + 1; j < 4; ++j) if (perm[i] > perm[j]) ++inv;
        if (inv % 2) continue;
        for (int m = 0; m < 8; ++m) {
            Pt p{{0,0,0,0},{1,1,1,1}};
            int base[4] = {3, 2, 4, 0};  // phi/2, 1/2, 1/(2 phi), 0
            for (int k = 0; k < 4; ++k) {
                p.kind[perm[k]] = base[k];
                p.sign[perm[k]] = (k < 3 && (m >> k & 1)) ? -1 : 1;
            }
            v.push_back(p);
        }
    } while (std::next_permutation(perm, perm + 4));
    if (v.size() != NPOINT) { fprintf(stderr, "bad vertex count %zu\n", v.size()); exit(1); }
    return v;
}

// ---------------------------------------------------------------- kernel A

__device__ __forceinline__ uint32_t mm(uint32_t a, uint32_t b, uint32_t p) { return (uint32_t)(((uint64_t)a * b) % p); }
__device__ __forceinline__ uint32_t am(uint32_t a, uint32_t b, uint32_t p) { uint32_t s = a + b; return s >= p ? s - p : s; }
__device__ __forceinline__ uint32_t sm(uint32_t a, uint32_t b, uint32_t p) { return a >= b ? a - b : a + p - b; }

struct QM { uint32_t a, b, c, d; };
__device__ QM qmul_m(QM x, QM y, uint32_t p) {
    QM r;
    r.a = sm(sm(sm(mm(x.a,y.a,p), mm(x.b,y.b,p), p), mm(x.c,y.c,p), p), mm(x.d,y.d,p), p);
    r.b = sm(am(am(mm(x.a,y.b,p), mm(x.b,y.a,p), p), mm(x.c,y.d,p), p), mm(x.d,y.c,p), p);
    r.c = am(am(sm(mm(x.a,y.c,p), mm(x.b,y.d,p), p), mm(x.c,y.a,p), p), mm(x.d,y.b,p), p);
    r.d = sm(am(am(mm(x.a,y.d,p), mm(x.b,y.c,p), p), mm(x.d,y.a,p), p), mm(x.c,y.b,p), p);
    return r;
}
__device__ QM qconj_m(QM x, uint32_t p) {
    return {x.a, x.b ? p - x.b : 0u, x.c ? p - x.c : 0u, x.d ? p - x.d : 0u};
}

__global__ void moments_kernel(const uint32_t* pts, const uint8_t* ms, int nms, uint32_t* partial) {
    int chunk = blockIdx.x, tile = blockIdx.y, bp = blockIdx.z;
    int beta = bp / NPRIME, pr = bp % NPRIME;
    uint32_t p = (pr == 0) ? 2147483629u : (pr == 1) ? 2147483579u : 2147483549u;
    const uint32_t* P = pts + pr * NPOINT * 4;
    int dd = (beta == 0) ? 1 : (beta == 1) ? 10 : 2;
    int nn = (beta == 0) ? 0 : 1;
    uint32_t acc[TILE];
    for (int m = 0; m < TILE; ++m) acc[m] = 0;
    for (int k = chunk * NODES_PER_CHUNK + threadIdx.x; k < (chunk + 1) * NODES_PER_CHUNK; k += THREADS) {
        int i1 = k / (NPOINT * NPOINT), i2 = (k / NPOINT) % NPOINT, i3 = k % NPOINT;
        QM q1 = {P[i1*4], P[i1*4+1], P[i1*4+2], P[i1*4+3]};
        QM q2 = {P[i2*4], P[i2*4+1], P[i2*4+2], P[i2*4+3]};
        QM q3 = {P[i3*4], P[i3*4+1], P[i3*4+2], P[i3*4+3]};
        QM c1 = qconj_m(q1, p), c2 = qconj_m(q2, p), c3 = qconj_m(q3, p);
        QM pair13 = qmul_m(c1, c3, p);
        uint32_t f[NF];
        f[0] = 1;
        f[1] = am(q1.a, q1.a, p);
        f[2] = am(q2.a, q2.a, p);
        QM t3 = qmul_m(q1, c2, p);  f[3] = am(t3.a, t3.a, p);
        f[4] = am(q3.a, q3.a, p);
        f[5] = am(pair13.a, pair13.a, p);
        QM t6 = qmul_m(c2, q3, p);  f[6] = am(t6.a, t6.a, p);
        QM t7 = qmul_m(pair13, q2, p); f[7] = am(t7.a, t7.a, p);
        uint32_t base = (uint32_t)((2 * dd + nn) % p);
        auto h2 = [&](uint32_t x0) { uint32_t v = am(base, mm((uint32_t)nn, x0, p), p); return mm(v, v, p); };
        uint32_t w = mm(mm(h2(q1.a), h2(q2.a), p), h2(q3.a), p);
        for (int m = 0; m < TILE; ++m) {
            int id = tile * TILE + m;
            if (id >= nms) break;
            uint32_t prod = w;
            for (int r = 0; r < MAXR; ++r) {
                uint8_t d = ms[id * 8 + r];
                if (d == 255) break;
                prod = mm(prod, f[d], p);
            }
            acc[m] = am(acc[m], prod, p);
        }
    }
    __shared__ uint32_t sh[32][THREADS];
    for (int half = 0; half < 2; ++half) {
        for (int m = 0; m < 32; ++m) sh[m][threadIdx.x] = acc[half * 32 + m];
        __syncthreads();
        for (int s = THREADS / 2; s > 0; s >>= 1) {
            if (threadIdx.x < s) for (int m = 0; m < 32; ++m) sh[m][threadIdx.x] = am(sh[m][threadIdx.x], sh[m][threadIdx.x + s], p);
            __syncthreads();
        }
        if (threadIdx.x < 32) {
            size_t idx = (((size_t)bp * gridDim.y + tile) * CHUNKS + chunk) * TILE + half * 32 + threadIdx.x;
            partial[idx] = sh[threadIdx.x][0];
        }
        __syncthreads();
    }
}

static void enumerate(int len, int start, std::vector<int>& cur, std::vector<std::vector<int>>& out) {
    if ((int)cur.size() == len) { out.push_back(cur); return; }
    for (int s = start; s < 8; ++s) { cur.push_back(s); enumerate(len, s, cur, out); cur.pop_back(); }
}

static int run_moments() {
    std::vector<std::vector<int>> sets;
    for (int len = 0; len <= MAXR; ++len) { std::vector<int> cur; enumerate(len, 1, cur, sets); }
    int nms = (int)sets.size();
    std::vector<uint8_t> ms(nms * 8, 255);
    for (int i = 0; i < nms; ++i) for (size_t r = 0; r < sets[i].size(); ++r) ms[i * 8 + r] = (uint8_t)sets[i][r];
    std::vector<Pt> cell = cell600();
    std::vector<uint32_t> pts(NPRIME * NPOINT * 4);
    for (int pr = 0; pr < NPRIME; ++pr) {
        uint64_t p = PRIMES[pr], r = sqrt_mod(5, p);
        if (mulmod_h(r, r, p) != 5) { fprintf(stderr, "sqrt5 failed\n"); exit(1); }
        uint64_t inv2 = (p + 1) / 2, inv4 = mulmod_h(inv2, inv2, p);
        uint64_t val[5] = {0, 1, inv2, mulmod_h((1 + r) % p, inv4, p), mulmod_h((r + p - 1) % p, inv4, p)};
        for (int i = 0; i < NPOINT; ++i) {
            for (int a = 0; a < 4; ++a) {
                uint64_t v = val[cell[i].kind[a]];
                if (cell[i].sign[a] < 0 && v) v = p - v;
                pts[(pr * NPOINT + i) * 4 + a] = (uint32_t)v;
            }
            uint64_t n = 0;  // unit norm check
            for (int a = 0; a < 4; ++a) n = (n + mulmod_h(pts[(pr*NPOINT+i)*4+a], pts[(pr*NPOINT+i)*4+a], p)) % p;
            if (n != 1) { fprintf(stderr, "vertex %d not unit mod p\n", i); exit(1); }
        }
    }
    uint32_t *dpts, *dpart; uint8_t* dms;
    int tiles = (nms + TILE - 1) / TILE;
    size_t npart = (size_t)NBETA * NPRIME * tiles * CHUNKS * TILE;
    check(cudaMalloc(&dpts, pts.size() * 4), "alloc pts");
    check(cudaMalloc(&dms, ms.size()), "alloc ms");
    check(cudaMalloc(&dpart, npart * 4), "alloc part");
    check(cudaMemcpy(dpts, pts.data(), pts.size() * 4, cudaMemcpyHostToDevice), "cp pts");
    check(cudaMemcpy(dms, ms.data(), ms.size(), cudaMemcpyHostToDevice), "cp ms");
    dim3 grid(CHUNKS, tiles, NBETA * NPRIME);
    moments_kernel<<<grid, THREADS>>>(dpts, dms, nms, dpart);
    check(cudaGetLastError(), "launch");
    check(cudaDeviceSynchronize(), "sync");
    std::vector<uint32_t> part(npart);
    check(cudaMemcpy(part.data(), dpart, npart * 4, cudaMemcpyDeviceToHost), "cp part");
    printf("beta,tuple,prime,residue\n");
    for (int b = 0; b < NBETA; ++b) {
        for (int i = 0; i < nms; ++i) {
            std::string label;
            if (sets[i].empty()) label = "-";
            for (size_t r = 0; r < sets[i].size(); ++r) label += (r ? "." : "") + std::to_string(sets[i][r]);
            for (int pr = 0; pr < NPRIME; ++pr) {
                uint64_t p = PRIMES[pr], sum = 0;
                int tile = i / TILE, m = i % TILE;
                size_t base = (((size_t)(b * NPRIME + pr)) * tiles + tile) * CHUNKS;
                for (int c = 0; c < CHUNKS; ++c) sum = (sum + part[(base + c) * TILE + m]) % p;
                uint64_t inv = powmod_h(powmod_h(NPOINT, 3, p), p - 2, p);
                uint64_t lam = powmod_h(LAMBDA_CHORD, 3, p);
                uint64_t res = mulmod_h(mulmod_h(sum, inv, p), lam, p);
                printf("%s,%s,%u,%llu\n", BETA_LABEL[b], label.c_str(), PRIMES[pr], (unsigned long long)res);
            }
        }
    }
    cudaFree(dpts); cudaFree(dms); cudaFree(dpart);
    return 0;
}

// ---------------------------------------------------------------- kernel B (double)

struct Job { char tag[96]; double n, d; int np[3]; double u[3][8], w[3][8], q[3][8]; };

__global__ void nodal_kernel(const double* pts, const Job* jobs, double* out) {
    int job = blockIdx.x / 3, mat = blockIdx.x % 3;
    const Job& J = jobs[job];
    const double* u = J.u[mat]; const double* w = J.w[mat]; const double* q = J.q[mat];
    int np = J.np[mat];
    double acc[36], ab[36];
    for (int i = 0; i < 36; ++i) { acc[i] = 0.0; ab[i] = 0.0; }
    double base = 2.0 * J.d + J.n, den = 2.0 * J.d;
    for (int k = threadIdx.x; k < NNODE; k += THREADS) {
        int i1 = k / (NPOINT * NPOINT), i2 = (k / NPOINT) % NPOINT, i3 = k % NPOINT;
        double a1 = pts[i1*4], b1 = pts[i1*4+1], c1 = pts[i1*4+2], d1 = pts[i1*4+3];
        double a2 = pts[i2*4], b2 = pts[i2*4+1], c2 = pts[i2*4+2], d2 = pts[i2*4+3];
        double a3 = pts[i3*4], b3 = pts[i3*4+1], c3 = pts[i3*4+2], d3 = pts[i3*4+3];
        // conj(q1) = (a1,-b1,-c1,-d1) etc.
        // p13 = conj(q1) * conj(q3)
        double x0 = a1*a3 - (-b1)*(-b3) - (-c1)*(-c3) - (-d1)*(-d3);
        double x1 = a1*(-b3) + (-b1)*a3 + (-c1)*(-d3) - (-d1)*(-c3);
        double x2 = a1*(-c3) - (-b1)*(-d3) + (-c1)*a3 + (-d1)*(-b3);
        double x3 = a1*(-d3) + (-b1)*(-c3) - (-c1)*(-b3) + (-d1)*a3;
        double f[8];
        f[0] = 1.0;
        f[1] = 2.0 * a1;
        f[2] = 2.0 * a2;
        f[3] = 2.0 * (a1*a2 + b1*b2 + c1*c2 + d1*d2);          // Re(q1 conj(q2))
        f[4] = 2.0 * a3;
        f[5] = 2.0 * x0;                                       // Re(conj(q1) conj(q3))
        f[6] = 2.0 * (a2*a3 + b2*b3 + c2*c3 + d2*d3);          // Re(conj(q2) q3)
        f[7] = 2.0 * (x0*a2 - x1*b2 - x2*c2 - x3*d2);          // Re((conj q1 conj q3) q2)
        double h1 = (base + J.n * a1) / den, h2 = (base + J.n * a2) / den, h3 = (base + J.n * a3) / den;
        double wt = (h1*h1) * (h2*h2) * (h3*h3);
        double gu = 0.0, gw = 0.0;
        for (int s = 0; s < 8; ++s) { gu = gu + u[s] * f[s]; gw = gw + w[s] * f[s]; }
        double pol = q[np - 1];
        for (int m = np - 2; m >= 0; --m) pol = pol * gw + q[m];
        double weight = wt * gu * pol;
        int idx = 0;
        for (int i = 0; i < 8; ++i)
            for (int j = i; j < 8; ++j) {
                double t = weight * f[i] * f[j];
                acc[idx] += t; ab[idx] += fabs(t); ++idx;
            }
    }
    __shared__ double sh[12][THREADS];
    for (int pass = 0; pass < 6; ++pass) {  // 72 values = acc[0..36), ab[0..36) in six passes of 12
        for (int m = 0; m < 12; ++m) {
            int g = pass * 12 + m;
            sh[m][threadIdx.x] = g < 36 ? acc[g] : ab[g - 36];
        }
        __syncthreads();
        for (int s = THREADS / 2; s > 0; s >>= 1) {
            if (threadIdx.x < s) for (int m = 0; m < 12; ++m) sh[m][threadIdx.x] += sh[m][threadIdx.x + s];
            __syncthreads();
        }
        if (threadIdx.x < 12) out[(size_t)blockIdx.x * 72 + pass * 12 + threadIdx.x] = sh[threadIdx.x][0];
        __syncthreads();
    }
}

static int run_nodal(const char* path) {
    std::ifstream in(path);
    std::vector<Job> jobs;
    std::string tag;
    while (in >> tag) {
        Job j; memset(&j, 0, sizeof(j));
        snprintf(j.tag, sizeof(j.tag), "%s", tag.c_str());
        std::string tok;
        in >> tok; j.n = std::stod(tok); in >> tok; j.d = std::stod(tok);
        for (int m = 0; m < 3; ++m) {
            in >> tok; j.np[m] = std::stoi(tok);
            for (int s = 0; s < 8; ++s) { in >> tok; j.u[m][s] = std::stod(tok); }
            for (int s = 0; s < 8; ++s) { in >> tok; j.w[m][s] = std::stod(tok); }
            for (int s = 0; s < j.np[m]; ++s) { in >> tok; j.q[m][s] = std::stod(tok); }
        }
        jobs.push_back(j);
    }
    std::vector<Pt> cell = cell600();
    double phi2 = (1.0 + sqrt(5.0)) / 4.0, iphi2 = (sqrt(5.0) - 1.0) / 4.0;
    double val[5] = {0.0, 1.0, 0.5, phi2, iphi2};
    std::vector<double> pts(NPOINT * 4);
    for (int i = 0; i < NPOINT; ++i) for (int a = 0; a < 4; ++a) pts[i*4+a] = cell[i].sign[a] * val[cell[i].kind[a]];
    double* dpts; Job* djobs; double* dout;
    size_t nout = jobs.size() * 3 * 72;
    check(cudaMalloc(&dpts, pts.size() * 8), "alloc pts");
    check(cudaMalloc(&djobs, jobs.size() * sizeof(Job)), "alloc jobs");
    check(cudaMalloc(&dout, nout * 8), "alloc out");
    check(cudaMemcpy(dpts, pts.data(), pts.size() * 8, cudaMemcpyHostToDevice), "cp pts");
    check(cudaMemcpy(djobs, jobs.data(), jobs.size() * sizeof(Job), cudaMemcpyHostToDevice), "cp jobs");
    nodal_kernel<<<(unsigned)(jobs.size() * 3), THREADS>>>(dpts, djobs, dout);
    check(cudaGetLastError(), "launch");
    check(cudaDeviceSynchronize(), "sync");
    std::vector<double> out(nout);
    check(cudaMemcpy(out.data(), dout, nout * 8, cudaMemcpyDeviceToHost), "cp out");
    for (size_t j = 0; j < jobs.size(); ++j)
        for (int m = 0; m < 3; ++m) {
            const double* o = &out[(j * 3 + m) * 72];
            int idx = 0;
            for (int i = 0; i < 8; ++i)
                for (int k = i; k < 8; ++k, ++idx)
                    printf("%s,%d,%d,%d,%.17e,%.17e\n", jobs[j].tag, m, i, k, o[idx] / (double)NNODE, o[36 + idx] / (double)NNODE);
        }
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::string(argv[1]) == "moments") return run_moments();
    if (argc >= 3 && std::string(argv[1]) == "nodal") return run_nodal(argv[2]);
    fprintf(stderr, "usage: gram36b moments | nodal JOBS\n");
    return 1;
}

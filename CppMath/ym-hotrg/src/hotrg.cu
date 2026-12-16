// YM-N23: FP64 higher-order tensor renormalization group (HOTRG) on the GPU for 2D Ising, O(2), O(3).
// Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N23/design.md.
//
// Tensor layout, row-major: T[x][x'][y][y'] (left, right, down, up); dims dx (horizontal legs),
// dy (vertical legs). A vertical merge stacks two tensors in the time (y) direction and truncates the
// merged horizontal legs with one isometry from the left Gram matrix; a horizontal merge is the
// vertical merge of the transposed tensor. After k merges in each direction the normalized tensor
// represents a p x p block, p = 2^k, and
//   M[(y1 y2),(y1' y2')] = sum_{x,x'} T[x][x'][y1][y1'] T[x'][x][y2][y2']
// is the transfer matrix over p time steps of the ring of width 2p.
//
// Build: nvcc -O3 -std=c++17 -arch=sm_86 hotrg.cu -lcublas -lcusolver -o hotrg
// Usage: hotrg <ising|o2|o3> <beta> <cutoff> <chi> <kmax>
//   cutoff: unused for ising; n_max for o2; l_max for o3.

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(2); } } while (0)
#define CB(x) do { cublasStatus_t e_ = (x); if (e_ != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cuBLAS %d at %s:%d\n", (int)e_, __FILE__, __LINE__); exit(2); } } while (0)
#define CS(x) do { cusolverStatus_t e_ = (x); if (e_ != CUSOLVER_STATUS_SUCCESS) { fprintf(stderr, "cuSOLVER %d at %s:%d\n", (int)e_, __FILE__, __LINE__); exit(2); } } while (0)

static cublasHandle_t g_cb;
static cusolverDnHandle_t g_cs;

// ---------------------------------------------------------------- device helpers
struct PermSpec { int nd; long long dims[6]; long long ostride[6]; };

__global__ void permute_kernel(const double* __restrict__ in, double* __restrict__ out, long long total, PermSpec p) {
    for (long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x; t < total; t += (long long)gridDim.x * blockDim.x) {
        long long r = t, o = 0;
        for (int k = p.nd - 1; k >= 0; --k) { long long ik = r % p.dims[k]; r /= p.dims[k]; o += ik * p.ostride[k]; }
        out[o] = in[t];
    }
}

// out axis j = in axis perm[j]
static void permute(const double* in, double* out, const std::vector<long long>& dims, const std::vector<int>& perm) {
    int nd = (int)dims.size();
    std::vector<long long> od(nd), os(nd);
    for (int j = 0; j < nd; ++j) od[j] = dims[perm[j]];
    os[nd - 1] = 1;
    for (int j = nd - 2; j >= 0; --j) os[j] = os[j + 1] * od[j + 1];
    PermSpec p; p.nd = nd;
    long long total = 1;
    for (int k = 0; k < nd; ++k) { p.dims[k] = dims[k]; total *= dims[k]; }
    for (int j = 0; j < nd; ++j) p.ostride[perm[j]] = os[j];
    int threads = 256; long long blocks = std::min<long long>((total + threads - 1) / threads, 65535LL * 8);
    permute_kernel<<<(unsigned)blocks, threads>>>(in, out, total, p);
    CK(cudaGetLastError());
}

// Row-major C(m x n) = op(A)(m x k) * op(B)(k x n) + beta C
static void gemm_rm(bool tA, bool tB, int m, int n, int k, const double* A, const double* B, double* C, double beta = 0.0) {
    const double one = 1.0;
    int lda = tA ? m : k, ldb = tB ? k : n;
    CB(cublasDgemm(g_cb, tB ? CUBLAS_OP_T : CUBLAS_OP_N, tA ? CUBLAS_OP_T : CUBLAS_OP_N, n, m, k, &one, B, ldb, A, lda, &beta, C, n));
}

__global__ void gather_isometry(const double* V, double* U, int n, int keep) {
    // U[r][c] = V(column-major)[r + n*(n-1-c)]  (eigenvectors of the largest eigenvalues first)
    long long total = (long long)n * keep;
    for (long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x; t < total; t += (long long)gridDim.x * blockDim.x) {
        long long r = t / keep, c = t % keep;
        U[t] = V[r + (long long)n * (n - 1 - c)];
    }
}

__global__ void gather_chunk(const double* U, double* A, int dx, int dxn, int x0, int c) {
    // A[((xc)*dx + x2)*dx + x1] = U[(x1*dx + x2)*dxn + x0 + xc]
    long long total = (long long)c * dx * dx;
    for (long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x; t < total; t += (long long)gridDim.x * blockDim.x) {
        long long x1 = t % dx, x2 = (t / dx) % dx, xc = t / ((long long)dx * dx);
        A[t] = U[(x1 * dx + x2) * dxn + x0 + xc];
    }
}

__global__ void diag_trace_kernel(const double* T, int dx, int dy, double* out) {
    // out[x*dy + y] = T[x][x][y][y]
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t < dx * dy) { int x = t / dy, y = t % dy; out[t] = T[(((long long)x * dx + x) * dy + y) * dy + y]; }
}

static unsigned nblocks(long long total) { return (unsigned)std::min<long long>((total + 255) / 256, 65535LL * 8); }

// ---------------------------------------------------------------- symmetric eigensolver
static void syevd(double* A, int n, std::vector<double>& w) {
    double* dW; int* dInfo; int lwork = 0;
    CK(cudaMalloc(&dW, sizeof(double) * n)); CK(cudaMalloc(&dInfo, sizeof(int)));
    CS(cusolverDnDsyevd_bufferSize(g_cs, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, A, n, dW, &lwork));
    double* work; CK(cudaMalloc(&work, sizeof(double) * (size_t)lwork));
    CS(cusolverDnDsyevd(g_cs, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, A, n, dW, work, lwork, dInfo));
    int info = 0; CK(cudaMemcpy(&info, dInfo, sizeof(int), cudaMemcpyDeviceToHost));
    if (info != 0) { fprintf(stderr, "syevd info %d\n", info); exit(3); }
    w.resize(n); CK(cudaMemcpy(w.data(), dW, sizeof(double) * n, cudaMemcpyDeviceToHost));
    CK(cudaFree(dW)); CK(cudaFree(dInfo)); CK(cudaFree(work));
}

// ---------------------------------------------------------------- workspace
struct Work { double *a, *b, *c, *d, *e; size_t cap; };

static double frob(const double* T, long long n) { double r = 0; CB(cublasDnrm2(g_cb, (int)n, T, 1, &r)); return r; }
static void scal(double* T, long long n, double s) { CB(cublasDscal(g_cb, (int)n, &s, T, 1)); }

struct StepInfo { int dx_in, dy, dxn; double discarded, asym; };

// Vertical merge: T[dx][dx][dy][dy] -> Tn[dxn][dxn][dy][dy]
static StepInfo merge_vertical(const double* T, int dx, int dy, int chi, double* Tn, int& dxn, Work& w) {
    StepInfo si{dx, dy, 0, 0.0, 0.0};
    long long n1 = (long long)dx * dy;
    // R = T[x1][x1'][y][i] -> [x1][i][x1'][y]; K1 = R R^T
    permute(T, w.a, {dx, dx, dy, dy}, {0, 3, 1, 2});
    gemm_rm(false, true, (int)n1, (int)n1, (int)n1, w.a, w.a, w.b);                      // K1[(x1 i),(z1 j)]
    permute(w.b, w.c, {dx, dy, dx, dy}, {0, 2, 1, 3});                                 // K1p[x1][z1][i][j]
    // R2 = T[x2][x2'][i][y'] -> [x2][i][x2'][y']; K2 = R2 R2^T
    permute(T, w.d, {dx, dx, dy, dy}, {0, 2, 1, 3});                                    // R2 (kept in w.d)
    gemm_rm(false, true, (int)n1, (int)n1, (int)n1, w.d, w.d, w.b);                      // K2[(x2 i),(z2 j)]
    permute(w.b, w.a, {dx, dy, dx, dy}, {0, 2, 1, 3});                                 // K2p[x2][z2][i][j]
    int nq = dx * dx;
    gemm_rm(false, true, nq, nq, dy * dy, w.c, w.a, w.b);                                // Q'[(x1 z1),(x2 z2)]
    permute(w.b, w.c, {dx, dx, dx, dx}, {0, 2, 1, 3});                                 // Q[(x1 x2),(z1 z2)]
    std::vector<double> ev;
    syevd(w.c, nq, ev);                                                                // ascending; vectors in w.c
    std::vector<double> desc(ev.rbegin(), ev.rend());
    double total = 0; for (double v : desc) total += std::max(v, 0.0);
    int keep = std::min(chi, nq);
    // do not split a degenerate multiplet (relative tolerance 1e-9), unless it is numerically zero
    int floor_keep = std::max(1, keep - 16);
    while (keep < nq && keep > floor_keep && desc[keep - 1] > 1e-12 * desc[0] && std::fabs(desc[keep - 1] - desc[keep]) <= 1e-9 * desc[0]) --keep;
    double disc = 0; for (int j = keep; j < nq; ++j) disc += std::max(desc[j], 0.0);
    si.discarded = total > 0 ? disc / total : 0.0;
    dxn = keep; si.dxn = keep;
    double* U = w.e;                                                                   // U[(x1 x2)][x]
    gather_isometry<<<nblocks((long long)nq * keep), 256>>>(w.c, U, nq, keep); CK(cudaGetLastError());
    // new tensor in chunks over the new left index x
    long long slab = (long long)dx * dy * dx * dy;                                     // per-x size of B1 and C
    int c = (int)std::max<long long>(1, std::min<long long>(dxn, (long long)(w.cap / 2) / std::max<long long>(1, slab)));
    for (int x0 = 0; x0 < dxn; x0 += c) {
        int cc = std::min(c, dxn - x0);
        // Ach[(xc x2), x1]
        gather_chunk<<<nblocks((long long)cc * dx * dx), 256>>>(U, w.b, dx, dxn, x0, cc); CK(cudaGetLastError());
        // B1[(xc x2),(x1' y i)] = Ach * T[x1][(x1' y i)]
        gemm_rm(false, false, cc * dx, dx * dy * dy, dx, w.b, T, w.a);
        // B1p[xc][x1'][y][x2][i]
        permute(w.a, w.c, {cc, dx, dx, dy, dy}, {0, 2, 3, 1, 4});
        // C[(xc x1' y),(x2' y')] = B1p * R2
        gemm_rm(false, false, cc * dx * dy, dx * dy, dx * dy, w.c, w.d, w.a);
        // Cp[xc][y][y'][x1'][x2']
        permute(w.a, w.c, {cc, dx, dy, dx, dy}, {0, 2, 4, 1, 3});
        // Dc[(xc y y'), x'] = Cp * U
        gemm_rm(false, false, cc * dy * dy, dxn, dx * dx, w.c, U, w.a);
        // Tn[x][x'][y][y'] for x in chunk
        permute(w.a, Tn + (long long)x0 * dxn * dy * dy, {cc, dy, dy, dxn}, {0, 3, 1, 2});
    }
    // reflection-asymmetry diagnostic: max |T[x][x'][y][y'] - T[x'][x][y][y']| / max|T|
    long long nt = (long long)dxn * dxn * dy * dy;
    permute(Tn, w.a, {dxn, dxn, dy, dy}, {1, 0, 2, 3});
    const double m1 = -1.0;
    CB(cublasDaxpy(g_cb, (int)nt, &m1, Tn, 1, w.a, 1));
    int imax = 0, jmax = 0; double vdiff = 0, vmax = 0;
    CB(cublasIdamax(g_cb, (int)nt, w.a, 1, &imax)); CK(cudaMemcpy(&vdiff, w.a + imax - 1, sizeof(double), cudaMemcpyDeviceToHost));
    CB(cublasIdamax(g_cb, (int)nt, Tn, 1, &jmax)); CK(cudaMemcpy(&vmax, Tn + jmax - 1, sizeof(double), cudaMemcpyDeviceToHost));
    si.asym = std::fabs(vdiff) / std::max(1e-300, std::fabs(vmax));
    return si;
}

// ---------------------------------------------------------------- initial tensors (host)
static double bessel_In(int n, double x) { double s = 0, t = std::pow(x / 2, n); for (int k = 1; k <= n; ++k) t /= k; for (int k = 0; k < 200; ++k) { s += t; t *= (x / 2) * (x / 2) / ((k + 1.0) * (k + 1.0 + n)); if (t < 1e-300) break; } return s; }
static double sph_in(int l, double x) { // modified spherical Bessel i_l(x) = sum_k x^{l+2k} / (2^k k! (2l+2k+1)!!)
    double df = 1; for (int j = 1; j <= 2 * l + 1; j += 2) df *= j;
    double t = std::pow(x, l) / df, s = 0;
    for (int k = 0; k < 200; ++k) { s += t; t *= x * x / (2.0 * (k + 1) * (2.0 * l + 2.0 * k + 3.0)); if (t < 1e-300) break; }
    return s;
}
static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n); w.resize(n);
    for (int i = 0; i < n; ++i) {
        double z = std::cos(M_PI * (i + 0.75) / (n + 0.5)), pp = 0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1, p2 = 0;
            for (int j = 1; j <= n; ++j) { double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1) * z * p2 - (j - 1.0) * p3) / j; }
            pp = n * (z * p1 - p2) / (z * z - 1); double z1 = z; z = z1 - p1 / pp; if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = z; w[i] = 2 / ((1 - z * z) * pp * pp);
    }
}

// Returns D and fills T0 (row-major [D][D][D][D]); also reports the orthonormality error of the basis.
static int build_initial(const std::string& model, double beta, int cutoff, std::vector<double>& T0, double& orth_err) {
    std::vector<std::vector<double>> f;  // f[a][node]
    std::vector<double> wq, lam;
    if (model == "ising") {
        wq = {1.0, 1.0}; lam = {std::cosh(beta), std::sinh(beta)};
        f = {{1.0, 1.0}, {1.0, -1.0}};
    } else if (model == "o2") {
        int nq = 4 * cutoff + 2;
        wq.assign(nq, 1.0 / nq);
        std::vector<double> th(nq); for (int q = 0; q < nq; ++q) th[q] = 2 * M_PI * q / nq;
        f.push_back(std::vector<double>(nq, 1.0)); lam.push_back(bessel_In(0, beta));
        for (int n = 1; n <= cutoff; ++n) {
            std::vector<double> c(nq), s(nq); for (int q = 0; q < nq; ++q) { c[q] = std::sqrt(2.0) * std::cos(n * th[q]); s[q] = std::sqrt(2.0) * std::sin(n * th[q]); }
            f.push_back(c); f.push_back(s); lam.push_back(bessel_In(n, beta)); lam.push_back(bessel_In(n, beta));
        }
    } else if (model == "o3") {
        int L = cutoff, nu = 2 * L + 2, nph = 4 * L + 2;
        std::vector<double> u, wu; gauss_legendre(nu, u, wu);
        for (int i = 0; i < nu; ++i) for (int j = 0; j < nph; ++j) wq.push_back(wu[i] / 2.0 / nph);
        for (int l = 0; l <= L; ++l) for (int m = -l; m <= l; ++m) {
            int am = std::abs(m);
            double fac = 1; for (int k = l - am + 1; k <= l + am; ++k) fac *= k;   // (l+m)!/(l-m)!
            double norm = std::sqrt((2.0 * l + 1) / fac) * (am ? std::sqrt(2.0) : 1.0);
            std::vector<double> fv;
            for (int i = 0; i < nu; ++i) {
                // associated Legendre P_l^am(u)
                double x = u[i], s = std::sqrt(std::max(0.0, 1 - x * x));
                double pmm = 1; for (int k = 1; k <= am; ++k) pmm *= (2.0 * k - 1) * s;
                double plm = pmm;
                if (l > am) { double p1 = x * (2.0 * am + 1) * pmm; double p0 = pmm; plm = p1;
                    for (int ll = am + 2; ll <= l; ++ll) { double p2 = ((2.0 * ll - 1) * x * p1 - (ll + am - 1.0) * p0) / (ll - am); p0 = p1; p1 = p2; plm = p2; } }
                for (int j = 0; j < nph; ++j) { double ph = 2 * M_PI * j / nph; double ang = m > 0 ? std::cos(am * ph) : (m < 0 ? std::sin(am * ph) : 1.0); fv.push_back(norm * plm * ang); }
            }
            f.push_back(fv); lam.push_back(sph_in(l, beta));
        }
    } else { fprintf(stderr, "unknown model\n"); exit(1); }
    int D = (int)f.size(), nn = (int)wq.size();
    orth_err = 0;
    if (model != "ising") for (int a = 0; a < D; ++a) for (int b = 0; b < D; ++b) { double g = 0; for (int q = 0; q < nn; ++q) g += wq[q] * f[a][q] * f[b][q]; orth_err = std::max(orth_err, std::fabs(g - (a == b))); }
    std::vector<std::vector<double>> g(D, std::vector<double>(nn));
    for (int a = 0; a < D; ++a) for (int q = 0; q < nn; ++q) g[a][q] = std::sqrt(lam[a]) * f[a][q];
    T0.assign((size_t)D * D * D * D, 0.0);
    for (int a = 0; a < D; ++a) for (int b = 0; b < D; ++b) for (int c = 0; c < D; ++c) for (int d = 0; d < D; ++d) {
        double s = 0; for (int q = 0; q < nn; ++q) s += wq[q] * g[a][q] * g[b][q] * g[c][q] * g[d][q];
        T0[(((size_t)a * D + b) * D + c) * D + d] = s;
    }
    return D;
}

// ---------------------------------------------------------------- observables at a square block
static void observables(const double* T, int dx, int dy, Work& w, double& diag, double& trM, double& trM2, double& masym, std::vector<double>& top) {
    // diag = sum_{x,y} T[x][x][y][y]
    diag_trace_kernel<<<(dx * dy + 255) / 256, 256>>>(T, dx, dy, w.e); CK(cudaGetLastError());
    std::vector<double> dv(dx * dy); CK(cudaMemcpy(dv.data(), w.e, sizeof(double) * dx * dy, cudaMemcpyDeviceToHost));
    diag = 0; for (double v : dv) diag += v;
    // B'[(x x'),(y2 y2')] = T[x'][x][y2][y2']; M4 = A^T B' with A = T as [(x x'),(y y')]
    permute(T, w.a, {dx, dx, dy, dy}, {1, 0, 2, 3});
    int n = dy * dy;
    gemm_rm(true, false, n, n, dx * dx, T, w.a, w.b);                    // M4[(y1 y1'),(y2 y2')]
    permute(w.b, w.c, {dy, dy, dy, dy}, {0, 2, 1, 3});                  // M[(y1 y2),(y1' y2')]
    // trace
    diag_trace_kernel<<<(n + 255) / 256, 256>>>(w.c, 1, n, w.e); CK(cudaGetLastError());   // with dx=1: entries M[a][a]
    std::vector<double> md(n); CK(cudaMemcpy(md.data(), w.e, sizeof(double) * n, cudaMemcpyDeviceToHost));
    trM = 0; for (double v : md) trM += v;
    // Tr M^2 = sum_ab M_ab M_ba
    permute(w.c, w.d, {n, n}, {1, 0});                                   // M^T
    CB(cublasDdot(g_cb, n * n, w.c, 1, w.d, 1, &trM2));
    // asymmetry and symmetrized eigenvalues
    const double m1 = -1.0, half = 0.5;
    CK(cudaMemcpy(w.a, w.d, sizeof(double) * (size_t)n * n, cudaMemcpyDeviceToDevice));
    CB(cublasDaxpy(g_cb, n * n, &m1, w.c, 1, w.a, 1));
    double dn = frob(w.a, (long long)n * n), mn = frob(w.c, (long long)n * n);
    masym = dn / std::max(1e-300, mn);
    const double one = 1.0;
    CB(cublasDaxpy(g_cb, n * n, &one, w.d, 1, w.c, 1));
    scal(w.c, (long long)n * n, half);
    std::vector<double> ev; syevd(w.c, n, ev);
    top.clear(); for (int j = 0; j < std::min(n, 12); ++j) top.push_back(ev[n - 1 - j]);
}

// Column transfer of height two blocks with periodic time (no self-loop):
//   C[(xa xb),(xa' xb')] = sum_{y,y''} T[xa][xa'][y][y''] T[xb][xb'][y''][y]
// Tr C^4 is the torus of 2 x 4 blocks (time 2p, space 4p); also returns the top eigenvalues of C.
static void column_observables(const double* T, int dx, int dy, Work& w, double& trC4, double& casym, std::vector<double>& top) {
    // P[(xb xb'),(y y'')] = T[xb][xb'][y''][y]  (swap the last two axes)
    permute(T, w.a, {dx, dx, dy, dy}, {0, 1, 3, 2});
    int n = dx * dx;
    gemm_rm(false, true, n, n, dy * dy, T, w.a, w.b);                    // C4[(xa xa'),(xb xb')] = T . P^T
    permute(w.b, w.c, {dx, dx, dx, dx}, {0, 2, 1, 3});                  // C[(xa xb),(xa' xb')]
    gemm_rm(false, false, n, n, n, w.c, w.c, w.d);                       // C^2
    permute(w.d, w.a, {n, n}, {1, 0});                                   // (C^2)^T
    CB(cublasDdot(g_cb, n * n, w.d, 1, w.a, 1, &trC4));                 // Tr C^4 = sum (C^2)_ab (C^2)_ba
    permute(w.c, w.d, {n, n}, {1, 0});                                   // C^T
    const double m1 = -1.0, one = 1.0, half = 0.5;
    CK(cudaMemcpy(w.a, w.d, sizeof(double) * (size_t)n * n, cudaMemcpyDeviceToDevice));
    CB(cublasDaxpy(g_cb, n * n, &m1, w.c, 1, w.a, 1));
    casym = frob(w.a, (long long)n * n) / std::max(1e-300, frob(w.c, (long long)n * n));
    CB(cublasDaxpy(g_cb, n * n, &one, w.d, 1, w.c, 1));
    scal(w.c, (long long)n * n, half);
    std::vector<double> ev; syevd(w.c, n, ev);
    top.clear(); for (int j = 0; j < std::min(n, 12); ++j) top.push_back(ev[n - 1 - j]);
}

int main(int argc, char** argv) {
    if (argc < 6) { fprintf(stderr, "usage: hotrg <ising|o2|o3> <beta> <cutoff> <chi> <kmax>\n"); return 1; }
    std::string model = argv[1]; double beta = atof(argv[2]); int cutoff = atoi(argv[3]), chi = atoi(argv[4]), kmax = atoi(argv[5]);
    CB(cublasCreate(&g_cb)); CS(cusolverDnCreate(&g_cs));
    cudaDeviceProp prop; int dev = 0; CK(cudaGetDevice(&dev)); CK(cudaGetDeviceProperties(&prop, dev));
    std::vector<double> T0; double orth = 0;
    int D = build_initial(model, beta, cutoff, T0, orth);
    // workspace: the largest object is a chunk of size cap; sizes up to max(chi, D)^4 * 2 plus the merged Gram
    long long dmax = std::max(chi, D);
    long long need = std::max<long long>(dmax * dmax * dmax * dmax, (long long)dmax * dmax * dmax * dmax);
    size_t freeb = 0, totalb = 0; CK(cudaMemGetInfo(&freeb, &totalb));
    size_t cap = std::max<size_t>((size_t)need * 2, std::min<size_t>((size_t)(freeb * 0.55 / 5 / sizeof(double)), (size_t)need * 16));
    Work w; w.cap = cap;
    CK(cudaMalloc(&w.a, cap * sizeof(double))); CK(cudaMalloc(&w.b, cap * sizeof(double))); CK(cudaMalloc(&w.c, cap * sizeof(double)));
    CK(cudaMalloc(&w.d, cap * sizeof(double))); CK(cudaMalloc(&w.e, (size_t)need * sizeof(double) + 4096));
    double *T, *Tn; CK(cudaMalloc(&T, (size_t)need * sizeof(double))); CK(cudaMalloc(&Tn, (size_t)need * sizeof(double)));
    CK(cudaMemcpy(T, T0.data(), sizeof(double) * T0.size(), cudaMemcpyHostToDevice));
    int dx = D, dy = D;
    printf("# YM-N23 hotrg model=%s beta=%.10g cutoff=%d chi=%d kmax=%d D0=%d device=\"%s\" cc=%d.%d basis_orth_err=%.3e workspace_doubles=%zu\n",
           model.c_str(), beta, cutoff, chi, kmax, D, prop.name, prop.major, prop.minor, orth, cap);
    std::vector<double> logc;
    double c0 = frob(T, (long long)dx * dx * dy * dy); scal(T, (long long)dx * dx * dy * dy, 1.0 / c0); logc.push_back(std::log(c0));
    int step = 0;
    for (int k = 0; k <= kmax; ++k) {
        if (k > 0) {
            for (int dir = 0; dir < 2; ++dir) {
                int newd = 0; StepInfo si;
                if (dir == 0) { si = merge_vertical(T, dx, dy, chi, Tn, newd, w); dx = newd; }
                else {
                    permute(T, w.d, {dx, dx, dy, dy}, {2, 3, 0, 1});                 // transpose roles
                    CK(cudaMemcpy(T, w.d, sizeof(double) * (size_t)dx * dx * dy * dy, cudaMemcpyDeviceToDevice));
                    si = merge_vertical(T, dy, dx, chi, Tn, newd, w);                // Tn[dyn][dyn][dx][dx]
                    permute(Tn, w.d, {newd, newd, dx, dx}, {2, 3, 0, 1});
                    CK(cudaMemcpy(Tn, w.d, sizeof(double) * (size_t)newd * newd * dx * dx, cudaMemcpyDeviceToDevice));
                    dy = newd;
                }
                long long nt = (long long)dx * dx * dy * dy;
                double cn = frob(Tn, nt); scal(Tn, nt, 1.0 / cn); logc.push_back(std::log(cn));
                std::swap(T, Tn);
                ++step;
                printf("step %d k %d dir %s in %d kept %d other %d discarded %.6e logc %.17g asym %.3e\n", step, k, dir == 0 ? "time" : "space", si.dx_in, si.dxn, si.dy, si.discarded, std::log(cn), si.asym);
            }
        }
        double diag, trM, trM2, masym; std::vector<double> top;
        observables(T, dx, dy, w, diag, trM, trM2, masym, top);
        long long p = 1LL << k;
        auto pref = [&](double N) { double s = 0; for (int s_ = 0; s_ <= step; ++s_) s += N / std::pow(2.0, s_) * logc[s_]; return s; };
        double lz_pp = pref((double)p * p) + std::log(diag);
        double lz_p2p = pref(2.0 * p * p) + std::log(trM);
        double lz_2p2p = pref(4.0 * p * p) + std::log(trM2);
        double kappa = 2 * std::log(trM) - std::log(trM2);
        printf("rec model %s beta %.10g cutoff %d chi %d k %d p %lld dx %d dy %d logZ_pxp %.17g logZ_px2p %.17g logZ_2px2p %.17g kappa %.17g trM %.17g trM2 %.17g Masym %.3e eig",
               model.c_str(), beta, cutoff, chi, k, p, dx, dy, lz_pp, lz_p2p, lz_2p2p, kappa, trM, trM2, masym);
        for (double v : top) printf(" %.17g", v);
        printf("\n");
        double trC4, casym; std::vector<double> ctop;
        column_observables(T, dx, dy, w, trC4, casym, ctop);
        double lz_2p4p = pref(8.0 * p * p) + std::log(trC4);
        printf("col model %s beta %.10g cutoff %d chi %d k %d p %lld logZ_2px4p %.17g trC4 %.17g Casym %.3e eig",
               model.c_str(), beta, cutoff, chi, k, p, lz_2p4p, trC4, casym);
        for (double v : ctop) printf(" %.17g", v);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}

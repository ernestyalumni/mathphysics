// YM-NA1: block energies of flowed gauge-invariant window tests in the Wilson law (statement (N) of YM-CMV7root).
//
// One source, two builds. nvcc compiles every body below as a CUDA kernel; g++ (-x c++) compiles the same bodies as
// serial loops, so that the arithmetic can be validated on a CPU. The C ABI is used by examples/ym_na1_window.rs.
//
// The update mirrors cuda/su2_update.cu, src/su2.rs, src/u1.rs and src/wilson.rs: Philox4x32-10 streams keyed by
// (seed, sweep, link, replica), the same staple order, Kennedy-Pendleton heat bath, reflection over-relaxation. With
// R = double it reproduces the crate's `Lattice` on the torus (check V1). U(1) is embedded as the quaternions
// (cos t, sin t, 0, 0) and uses the von Mises sampler of src/u1.rs. With R = float each updated link is renormalized
// and a uniform uses one 32-bit word instead of two. Compile with -fmad=false.
//
// Copies: copy 0 of the box is the equilibrium configuration, copy c >= 1 has the links based in one cube of side n
// resampled with everything else fixed. All copies then go through the same flow inside the open window.

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __CUDACC__
#include <cuda_runtime.h>
#define HD __host__ __device__
#else
#define HD
#endif

// ---- backend -----------------------------------------------------------------------------------------------------
#ifdef __CUDACC__
static int g_error = 0;
static void note(cudaError_t e) {
    if (e != cudaSuccess && !g_error) {
        g_error = (int)e;
        fprintf(stderr, "na1_corner: CUDA error %d: %s\n", (int)e, cudaGetErrorString(e));
    }
}
template <class F> __global__ void run_kernel(F f, long n) {
    long i = (long)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) f(i);
}
template <class F> static void launch(long n, const F &f, int block) {
    if (n <= 0) return;
    run_kernel<<<(unsigned)((n + block - 1) / block), block>>>(f, n);
    note(cudaGetLastError());
}
static void *dev_alloc(size_t bytes) { void *p = 0; note(cudaMalloc(&p, bytes ? bytes : 1)); return p; }
static void dev_free(void *p) { if (p) cudaFree(p); }
static void to_dev(void *d, const void *h, size_t b) { if (b) note(cudaMemcpy(d, h, b, cudaMemcpyHostToDevice)); }
static void to_host(void *h, const void *d, size_t b) { if (b) note(cudaMemcpy(h, d, b, cudaMemcpyDeviceToHost)); }
#else
static int g_error = 0;
template <class F> static void launch(long n, const F &f, int) { for (long i = 0; i < n; ++i) f(i); }
static void *dev_alloc(size_t bytes) { return malloc(bytes ? bytes : 1); }
static void dev_free(void *p) { free(p); }
static void to_dev(void *d, const void *h, size_t b) { memcpy(d, h, b); }
static void to_host(void *h, const void *d, size_t b) { memcpy(h, d, b); }
#endif

// ---- quaternions ---------------------------------------------------------------------------------------------------
template <class R> struct alignas(4 * sizeof(R)) Q { R a0, a1, a2, a3; };

template <class R> HD inline Q<R> qmul(Q<R> x, Q<R> y) {
    Q<R> r;
    r.a0 = x.a0 * y.a0 - x.a1 * y.a1 - x.a2 * y.a2 - x.a3 * y.a3;
    r.a1 = x.a0 * y.a1 + y.a0 * x.a1 - (x.a2 * y.a3 - x.a3 * y.a2);
    r.a2 = x.a0 * y.a2 + y.a0 * x.a2 - (x.a3 * y.a1 - x.a1 * y.a3);
    r.a3 = x.a0 * y.a3 + y.a0 * x.a3 - (x.a1 * y.a2 - x.a2 * y.a1);
    return r;
}
template <class R> HD inline Q<R> qconj(Q<R> x) { return Q<R>{x.a0, -x.a1, -x.a2, -x.a3}; }
template <class R> HD inline Q<R> qadd(Q<R> x, Q<R> y) { return Q<R>{x.a0 + y.a0, x.a1 + y.a1, x.a2 + y.a2, x.a3 + y.a3}; }
template <class R> HD inline Q<R> qscale(Q<R> x, R s) { return Q<R>{x.a0 * s, x.a1 * s, x.a2 * s, x.a3 * s}; }
template <class R> HD inline R qnorm_sq(Q<R> x) {
    R s = 0;
    s += x.a0 * x.a0; s += x.a1 * x.a1; s += x.a2 * x.a2; s += x.a3 * x.a3;
    return s;
}
template <class R> HD inline Q<R> qunit(Q<R> x) { return qscale(x, (R)1 / (R)sqrt(qnorm_sq(x))); }

// ---- Philox4x32-10 -------------------------------------------------------------------------------------------------
struct Stream { uint32_t key[2]; uint32_t ctr[4]; uint32_t buf[4]; int used; };

HD inline void philox(const uint32_t c_in[4], const uint32_t k_in[2], uint32_t out[4]) {
    uint32_t c0 = c_in[0], c1 = c_in[1], c2 = c_in[2], c3 = c_in[3];
    uint32_t k0 = k_in[0], k1 = k_in[1];
    for (int round = 0; round < 10; ++round) {
        if (round > 0) { k0 += 0x9E3779B9u; k1 += 0xBB67AE85u; }
        uint64_t p0 = (uint64_t)0xD2511F53u * c0, p1 = (uint64_t)0xCD9E8D57u * c2;
        uint32_t n0 = (uint32_t)(p1 >> 32) ^ c1 ^ k0, n2 = (uint32_t)(p0 >> 32) ^ c3 ^ k1;
        c0 = n0; c1 = (uint32_t)p1; c2 = n2; c3 = (uint32_t)p0;
    }
    out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}
HD inline void stream_init(Stream &s, uint64_t seed, uint32_t sweep, uint32_t link, uint32_t replica) {
    s.key[0] = (uint32_t)seed; s.key[1] = (uint32_t)(seed >> 32);
    s.ctr[0] = 0; s.ctr[1] = sweep; s.ctr[2] = link; s.ctr[3] = replica;
    s.used = 4;
}
HD inline uint32_t next_u32(Stream &s) {
    if (s.used == 4) { philox(s.ctr, s.key, s.buf); s.ctr[0] += 1; s.used = 0; }
    return s.buf[s.used++];
}
HD inline double uniform(Stream &s, double) {
    uint64_t hi = next_u32(s), lo = next_u32(s);
    uint64_t bits = ((hi << 32) | lo) >> 11;
    const double step = 1.0 / 9007199254740992.0;
    double u = ((double)bits + 0.5) * step;
    return u < 1.0 - step ? u : 1.0 - step;
}
HD inline float uniform(Stream &s, float) {
    const float step = 1.0f / 16777216.0f;
    float u = ((float)(next_u32(s) >> 8) + 0.5f) * step;
    return u < 1.0f - step ? u : 1.0f - step;
}
template <class R> HD inline R gaussian(Stream &s) {
    R r1 = uniform(s, (R)0), r2 = uniform(s, (R)0);
    return (R)sqrt((R)-2 * (R)log(r1)) * (R)cos((R)(2.0 * 3.141592653589793) * r2);
}

// ---- link updates ---------------------------------------------------------------------------------------------------
template <class R> HD inline Q<R> haar(Stream &s) {
    for (;;) {
        Q<R> q;
        q.a0 = gaussian<R>(s); q.a1 = gaussian<R>(s); q.a2 = gaussian<R>(s); q.a3 = gaussian<R>(s);
        R n = qnorm_sq(q);
        if (n > (R)1e-30) return qscale(q, (R)1 / (R)sqrt(n));
    }
}
template <class R> HD inline Q<R> heat_bath_su2(Q<R> staple, R beta, Stream &s) {
    R k = (R)sqrt(qnorm_sq(staple));
    R a = beta * k;
    if (a < (R)1e-12) return haar<R>(s);
    Q<R> v = qscale(staple, (R)1 / k);
    const R two_pi = (R)(2.0 * 3.141592653589793);
    R x0;
    for (;;) {
        R r1 = uniform(s, (R)0), r2 = uniform(s, (R)0), r3 = uniform(s, (R)0);
        R c = (R)cos(two_pi * r2);
        R lambda2 = -((R)log(r1) + c * c * (R)log(r3)) / ((R)2 * a);
        R r4 = uniform(s, (R)0);
        if (r4 * r4 <= (R)1 - lambda2) {
            x0 = (R)1 - (R)2 * lambda2;
            if (x0 < (R)-1) x0 = (R)-1;
            break;
        }
    }
    R rr = (R)1 - x0 * x0;
    R r = (R)sqrt(rr > 0 ? rr : (R)0);
    R cos_t = (R)2 * uniform(s, (R)0) - (R)1;
    R ss = (R)1 - cos_t * cos_t;
    R sin_t = (R)sqrt(ss > 0 ? ss : (R)0);
    R phi = two_pi * uniform(s, (R)0);
    Q<R> x{x0, r * sin_t * (R)cos(phi), r * sin_t * (R)sin(phi), r * cos_t};
    return qmul(x, qconj(v));
}
// Best and Fisher (1979), as in src/u1.rs.
template <class R> HD inline R von_mises(R kappa, Stream &s) {
    const R pi = (R)3.141592653589793;
    if (kappa < (R)1e-8) return pi * ((R)2 * uniform(s, (R)0) - (R)1);
    R tau = (R)1 + (R)sqrt((R)1 + (R)4 * kappa * kappa);
    R rho = (tau - (R)sqrt((R)2 * tau)) / ((R)2 * kappa);
    R r = ((R)1 + rho * rho) / ((R)2 * rho);
    for (;;) {
        R u1 = uniform(s, (R)0), u2 = uniform(s, (R)0), u3 = uniform(s, (R)0);
        R z = (R)cos(pi * u1);
        R f = ((R)1 + r * z) / (r + z);
        R c = kappa * (r - f);
        if (c * ((R)2 - c) - u2 > 0 || (R)log(c / u2) + (R)1 - c >= 0) {
            if (f > (R)1) f = (R)1;
            if (f < (R)-1) f = (R)-1;
            R x = (R)acos(f);
            return u3 > (R)0.5 ? x : -x;
        }
    }
}
template <class R> HD inline Q<R> heat_bath_u1(Q<R> staple, R beta, Stream &s) {
    R k = (R)sqrt(qnorm_sq(staple));
    R t = von_mises<R>(beta * k, s);
    Q<R> x{(R)cos(t), (R)sin(t), (R)0, (R)0};
    if (k < (R)1e-12) return x;
    return qmul(x, qconj(qscale(staple, (R)1 / k)));
}
template <class R> HD inline Q<R> overrelax(Q<R> u, Q<R> staple) {
    R n = qnorm_sq(staple);
    if (n < (R)1e-30) return u;
    Q<R> vd = qconj(qscale(staple, (R)1 / (R)sqrt(n)));
    return qmul(qmul(vd, qconj(u)), vd);
}

// ---- kernels --------------------------------------------------------------------------------------------------------
// nb[site * 8 + 2 * dir + forward] = neighbor site or -1; links[site * 4 + dir]
template <class R> HD inline void update_link(Q<R> *u, const int *nb, int site, int mu, int kind, int group, R beta,
                                              uint64_t seed, uint32_t sweep, uint32_t replica) {
    const int *here = nb + (long)site * 8;
    int x_mu = here[2 * mu + 1];
    const int *there = nb + (long)x_mu * 8;
    Q<R> w{(R)0, (R)0, (R)0, (R)0};
    for (int nu = 0; nu < 4; ++nu) {
        if (nu == mu) continue;
        int x_nu = here[2 * nu + 1], x_mnu = here[2 * nu], x_mu_mnu = there[2 * nu];
        Q<R> up = qmul(qmul(u[(long)x_mu * 4 + nu], qconj(u[(long)x_nu * 4 + mu])), qconj(u[(long)site * 4 + nu]));
        Q<R> down = qmul(qmul(qconj(u[(long)x_mu_mnu * 4 + nu]), qconj(u[(long)x_mnu * 4 + mu])), u[(long)x_mnu * 4 + nu]);
        w = qadd(qadd(w, up), down);
    }
    long link = (long)site * 4 + mu;
    Q<R> v;
    if (kind == 0) {
        Stream s;
        stream_init(s, seed, sweep, (uint32_t)link, replica);
        v = group == 2 ? heat_bath_su2<R>(w, beta, s) : heat_bath_u1<R>(w, beta, s);
    } else {
        v = overrelax<R>(u[link], w);
    }
    u[link] = sizeof(R) == 4 ? qunit(v) : v;
}

template <class R> struct TorusBody {
    Q<R> *links; const int *nb; const int *sites; int mu, kind, group;
    R beta; uint64_t seed; uint32_t sweep;
    HD void operator()(long i) const { update_link<R>(links, nb, sites[i], mu, kind, group, beta, seed, sweep, 0u); }
};

// Cube of copy c = 1 .. cubes: base sites corner[c - 1] + rel, one parity class of the box at a time.
template <class R> struct CubeBody {
    Q<R> *links; const int *nb; const int *corner; const int *corner_parity; const int *rel; int half, n_sites;
    int mu, parity, kind, group;
    R beta; uint64_t seed; uint32_t sweep, replica0;
    HD void operator()(long i) const {
        int c = (int)(i / half), k = (int)(i % half);
        int site = corner[c] + rel[((parity ^ corner_parity[c]) & 1) * half + k];
        update_link<R>(links + (long)(c + 1) * n_sites * 4, nb, site, mu, kind, group, beta, seed, sweep, replica0 + (uint32_t)c);
    }
};

// Reset every link based in each cube, including sites outside the flow window.
// Copy zero and all exterior links are untouched.
template <class R> struct ResetCubeBody {
    Q<R> *links; const int *corner; const int *rel; int cube_sites, box_sites;
    HD void operator()(long i) const {
        long c = i / cube_sites;
        int site = corner[c] + rel[i % cube_sites];
        Q<R> *u = links + ((c + 1) * box_sites + site) * 4;
        for (int mu = 0; mu < 4; ++mu) u[mu] = Q<R>{(R)1, (R)0, (R)0, (R)0};
    }
};

// Every copy starts from the same translate of the box in the periodic lattice.
template <class R> struct ExtractBody {
    const Q<R> *torus; Q<R> *links; int shift[4]; int side, box, n_sites;
    HD void operator()(long i) const {
        int site = (int)(i % n_sites), r = site;
        long src = 0, stride = 1;
        for (int m = 0; m < 4; ++m) {
            src += (long)((r % box + shift[m]) % side) * stride;
            r /= box;
            stride *= side;
        }
        for (int m = 0; m < 4; ++m) links[i * 4 + m] = torus[src * 4 + m];
    }
};

// Window sites are the box sites with coordinates n .. n + W - 1; wbox[x] is the box index of window site x.
template <class R> struct ColdBody {
    Q<R> *u;
    HD void operator()(long i) const { u[i] = Q<R>{(R)1, (R)0, (R)0, (R)0}; }
};
template <class R> struct WindowBody {
    const Q<R> *links; Q<R> *flow; const int *wbox; int n_sites, w_sites;
    HD void operator()(long i) const {
        long c = i / w_sites, x = i % w_sites;
        for (int m = 0; m < 4; ++m) flow[i * 4 + m] = links[(c * n_sites + wbox[x]) * 4 + m];
    }
};

// One smoothing step U -> unit(U + eps * (sum of staples)^+), using only plaquettes inside the open window.
template <class R> struct FlowBody {
    const Q<R> *src; Q<R> *dst; const int *wnb; int w_sites; R eps;
    HD void operator()(long i) const {
        long c = i / w_sites; int x = (int)(i % w_sites);
        const Q<R> *u = src + c * w_sites * 4;
        const int *here = wnb + (long)x * 8;
        for (int mu = 0; mu < 4; ++mu) {
            int x_mu = here[2 * mu + 1];
            if (x_mu < 0) { dst[i * 4 + mu] = u[(long)x * 4 + mu]; continue; }
            const int *there = wnb + (long)x_mu * 8;
            Q<R> w{(R)0, (R)0, (R)0, (R)0};
            for (int nu = 0; nu < 4; ++nu) {
                if (nu == mu) continue;
                int x_nu = here[2 * nu + 1], x_mnu = here[2 * nu];
                if (x_nu >= 0)
                    w = qadd(w, qmul(qmul(u[(long)x_mu * 4 + nu], qconj(u[(long)x_nu * 4 + mu])), qconj(u[(long)x * 4 + nu])));
                if (x_mnu >= 0)
                    w = qadd(w, qmul(qmul(qconj(u[(long)there[2 * nu] * 4 + nu]), qconj(u[(long)x_mnu * 4 + mu])), u[(long)x_mnu * 4 + nu]));
            }
            dst[i * 4 + mu] = qunit(qadd(u[(long)x * 4 + mu], qscale(qconj(w), eps)));
        }
    }
};

// Partial sums of weight[k][x] * e(x), e(x) = sum of 1 - a0 over the plaquettes of the window based at x.
template <class R> struct EnergyBody {
    const Q<R> *flow; const int *wnb; const double *weight; int w_sites, chunk, chunks, tests; double *part;
    HD void operator()(long i) const {
        long c = i / chunks, j = i % chunks;
        const Q<R> *u = flow + c * w_sites * 4;
        double *o = part + i * tests;
        for (int k = 0; k < tests; ++k) o[k] = 0.0;
        for (long x = j * chunk; x < (j + 1) * chunk && x < w_sites; ++x) {
            double e = 0.0;
            for (int m = 0; m < 4; ++m)
                for (int n = m + 1; n < 4; ++n) {
                    int xm = wnb[x * 8 + 2 * m + 1], xn = wnb[x * 8 + 2 * n + 1];
                    if (xm < 0 || xn < 0) continue;
                    Q<R> p = qmul(qmul(qmul(u[x * 4 + m], u[(long)xm * 4 + n]), qconj(u[(long)xn * 4 + m])), qconj(u[x * 4 + n]));
                    double v = (double)p.a1 * p.a1 + (double)p.a2 * p.a2 + (double)p.a3 * p.a3;
                    // 1 - a0 without cancellation near a0 = 1
                    e += p.a0 > 0 ? v / (1.0 + (double)p.a0) : 1.0 - (double)p.a0;
                }
            for (int k = 0; k < tests; ++k) o[k] += weight[(long)k * w_sites + x] * e;
        }
    }
};

template <class R> struct PlaquetteBody {
    const Q<R> *links; const int *nb; int n_sites, chunk; double *part;
    HD void operator()(long i) const {
        double s = 0.0;
        for (long x = i * chunk; x < (i + 1) * chunk && x < n_sites; ++x)
            for (int m = 0; m < 4; ++m)
                for (int n = m + 1; n < 4; ++n) {
                    int xm = nb[x * 8 + 2 * m + 1], xn = nb[x * 8 + 2 * n + 1];
                    s += (double)qmul(qmul(qmul(links[x * 4 + m], links[(long)xm * 4 + n]), qconj(links[(long)xn * 4 + m])), qconj(links[x * 4 + n])).a0;
                }
        part[i] = s;
    }
};

// ---- C ABI ----------------------------------------------------------------------------------------------------------
extern "C" struct Na1Setup {
    int real_bytes, group, cubes, torus_side, torus_sites, box_side, box_sites, window_sites;
    int half, tests, torus_count[2];
    const int *torus_nb, *box_nb, *window_nb, *window_box;
    const int *torus_list[2], *rel;
    const double *weight;
};

struct Base {
    virtual ~Base() {}
    virtual void cold() = 0;
    virtual void set_torus(const double *) = 0;
    virtual void get_torus(double *) = 0;
    virtual void sweep_torus(int kind, double beta, uint64_t seed, uint32_t sweep) = 0;
    virtual double plaquette() = 0;
    virtual void extract(const int *shift) = 0;
    virtual void set_box(const double *) = 0;
    virtual void get_box(double *) = 0;
    virtual void set_cubes(const int *corner, const int *parity) = 0;
    virtual void reset_cubes() = 0;
    virtual void sweep_cubes(int kind, double beta, uint64_t seed, uint32_t sweep, uint32_t replica0) = 0;
    virtual void measure(double eps, const int *steps, int levels, double *out) = 0;
};

template <class R> struct Sim : Base {
    Na1Setup s;
    Q<R> *torus, *links, *flow, *flow2;
    int *torus_nb, *box_nb, *window_nb, *window_box, *torus_list[2], *rel, *corner, *corner_parity;
    double *weight, *part;
    static const int CHUNK = 256;
    long torus_parts, window_parts, part_count;

    template <class T> static T *put(const T *h, size_t n) { T *d = (T *)dev_alloc(n * sizeof(T)); to_dev(d, h, n * sizeof(T)); return d; }
    long copies() const { return s.cubes + 1; }

    explicit Sim(const Na1Setup &in) : s(in) {
        torus = (Q<R> *)dev_alloc(sizeof(Q<R>) * 4 * (size_t)s.torus_sites);
        links = (Q<R> *)dev_alloc(sizeof(Q<R>) * 4 * copies() * s.box_sites);
        flow = (Q<R> *)dev_alloc(sizeof(Q<R>) * 4 * copies() * s.window_sites);
        flow2 = (Q<R> *)dev_alloc(sizeof(Q<R>) * 4 * copies() * s.window_sites);
        torus_nb = put(s.torus_nb, (size_t)s.torus_sites * 8);
        box_nb = put(s.box_nb, (size_t)s.box_sites * 8);
        window_nb = put(s.window_nb, (size_t)s.window_sites * 8);
        window_box = put(s.window_box, s.window_sites);
        for (int c = 0; c < 2; ++c) torus_list[c] = put(s.torus_list[c], s.torus_count[c]);
        rel = put(s.rel, 2 * (size_t)s.half);
        weight = put(s.weight, (size_t)s.tests * s.window_sites);
        corner = (int *)dev_alloc(sizeof(int) * s.cubes);
        corner_parity = (int *)dev_alloc(sizeof(int) * s.cubes);
        torus_parts = (s.torus_sites + CHUNK - 1) / CHUNK;
        window_parts = (s.window_sites + CHUNK - 1) / CHUNK;
        part_count = window_parts * copies() * s.tests;
        if (part_count < torus_parts) part_count = torus_parts;
        part = (double *)dev_alloc(sizeof(double) * part_count);
    }
    ~Sim() override {
        void *all[] = {torus, links, flow, flow2, torus_nb, box_nb, window_nb, window_box, torus_list[0], torus_list[1], rel, weight,
                       corner, corner_parity, part};
        for (void *p : all) dev_free(p);
    }
    void put_links(Q<R> *d, const double *h, long n) {
        Q<R> *t = (Q<R> *)malloc(sizeof(Q<R>) * n);
        for (long i = 0; i < n; ++i) t[i] = Q<R>{(R)h[4 * i], (R)h[4 * i + 1], (R)h[4 * i + 2], (R)h[4 * i + 3]};
        to_dev(d, t, sizeof(Q<R>) * n);
        free(t);
    }
    void get_links(double *h, const Q<R> *d, long n) {
        Q<R> *t = (Q<R> *)malloc(sizeof(Q<R>) * n);
        to_host(t, d, sizeof(Q<R>) * n);
        for (long i = 0; i < n; ++i) { h[4 * i] = t[i].a0; h[4 * i + 1] = t[i].a1; h[4 * i + 2] = t[i].a2; h[4 * i + 3] = t[i].a3; }
        free(t);
    }
    void cold() override { ColdBody<R> b{torus}; launch(4L * s.torus_sites, b, 256); }
    void set_torus(const double *h) override { put_links(torus, h, 4L * s.torus_sites); }
    void get_torus(double *h) override { get_links(h, torus, 4L * s.torus_sites); }
    void set_box(const double *h) override { put_links(links, h, 4L * copies() * s.box_sites); }
    void get_box(double *h) override { get_links(h, links, 4L * copies() * s.box_sites); }
    // class order of Lattice::sweep_with: direction, then parity
    void sweep_torus(int kind, double beta, uint64_t seed, uint32_t sw) override {
        for (int mu = 0; mu < 4; ++mu)
            for (int c = 0; c < 2; ++c) {
                TorusBody<R> b{torus, torus_nb, torus_list[c], mu, kind, s.group, (R)beta, seed, sw};
                launch(s.torus_count[c], b, 256);
            }
    }
    void set_cubes(const int *c, const int *p) override {
        to_dev(corner, c, sizeof(int) * s.cubes);
        to_dev(corner_parity, p, sizeof(int) * s.cubes);
    }
    void reset_cubes() override {
        ResetCubeBody<R> b{links, corner, rel, 2 * s.half, s.box_sites};
        launch((long)s.cubes * 2 * s.half, b, 128);
    }
    void sweep_cubes(int kind, double beta, uint64_t seed, uint32_t sw, uint32_t replica0) override {
        for (int mu = 0; mu < 4; ++mu)
            for (int c = 0; c < 2; ++c) {
                CubeBody<R> b{links, box_nb, corner, corner_parity, rel, s.half, s.box_sites, mu, c, kind, s.group, (R)beta, seed, sw, replica0};
                launch((long)s.cubes * s.half, b, 128);
            }
    }
    double plaquette() override {
        PlaquetteBody<R> b{torus, torus_nb, s.torus_sites, CHUNK, part};
        launch(torus_parts, b, 64);
        double *t = (double *)malloc(sizeof(double) * torus_parts), sum = 0.0;
        to_host(t, part, sizeof(double) * torus_parts);
        for (long i = 0; i < torus_parts; ++i) sum += t[i];
        free(t);
        return sum / (6.0 * s.torus_sites);
    }
    void extract(const int *h) override {
        ExtractBody<R> b{torus, links, {h[0], h[1], h[2], h[3]}, s.torus_side, s.box_side, s.box_sites};
        launch(copies() * s.box_sites, b, 256);
    }
    // out: [level][copy][test]; steps[level] = cumulative number of flow steps, increasing
    void measure(double eps, const int *steps, int levels, double *h) override {
        long W = s.window_sites;
        WindowBody<R> w{links, flow, window_box, s.box_sites, s.window_sites};
        launch(copies() * W, w, 256);
        double *t = (double *)malloc(sizeof(double) * window_parts * copies() * s.tests);
        int done = 0;
        for (int v = 0; v < levels; ++v) {
            for (; done < steps[v]; ++done) {
                FlowBody<R> f{flow, flow2, window_nb, s.window_sites, (R)eps};
                launch(copies() * W, f, 256);
                Q<R> *q = flow; flow = flow2; flow2 = q;
            }
            EnergyBody<R> e{flow, window_nb, weight, s.window_sites, CHUNK, (int)window_parts, s.tests, part};
            launch(copies() * window_parts, e, 64);
            to_host(t, part, sizeof(double) * window_parts * copies() * s.tests);
            for (long c = 0; c < copies(); ++c)
                for (int k = 0; k < s.tests; ++k) {
                    double sum = 0.0;
                    for (long j = 0; j < window_parts; ++j) sum += t[(c * window_parts + j) * s.tests + k];
                    h[(v * copies() + c) * s.tests + k] = sum;
                }
        }
        free(t);
    }
};

extern "C" {
void *na1_create(const Na1Setup *s, int device) {
    g_error = 0;
#ifdef __CUDACC__
    note(cudaSetDevice(device));
#else
    (void)device;
#endif
    return s->real_bytes == 8 ? (void *)(Base *)new Sim<double>(*s) : (void *)(Base *)new Sim<float>(*s);
}
int na1_is_gpu() {
#ifdef __CUDACC__
    return 1;
#else
    return 0;
#endif
}
int na1_status() { return g_error; }
void na1_free(void *h) { delete (Base *)h; }
void na1_cold(void *h) { ((Base *)h)->cold(); }
void na1_set_torus(void *h, const double *u) { ((Base *)h)->set_torus(u); }
void na1_get_torus(void *h, double *u) { ((Base *)h)->get_torus(u); }
void na1_sweep_torus(void *h, int kind, double beta, uint64_t seed, uint32_t sweep) { ((Base *)h)->sweep_torus(kind, beta, seed, sweep); }
double na1_plaquette(void *h) { return ((Base *)h)->plaquette(); }
void na1_extract(void *h, const int *shift) { ((Base *)h)->extract(shift); }
void na1_set_box(void *h, const double *u) { ((Base *)h)->set_box(u); }
void na1_get_box(void *h, double *u) { ((Base *)h)->get_box(u); }
void na1_set_cubes(void *h, const int *corner, const int *parity) { ((Base *)h)->set_cubes(corner, parity); }
void na1_reset_cubes(void *h) { ((Base *)h)->reset_cubes(); }
void na1_sweep_cubes(void *h, int kind, double beta, uint64_t seed, uint32_t sweep, uint32_t replica0) {
    ((Base *)h)->sweep_cubes(kind, beta, seed, sweep, replica0);
}
void na1_measure(void *h, double eps, const int *steps, int levels, double *out) { ((Base *)h)->measure(eps, steps, levels, out); }
}

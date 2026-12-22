// Influence of one exterior link on a block of links with pinned exterior, SU(2) Wilson action (packet YM-GLUE3).
// C ABI only; the driver is examples/ym_glue3.rs, which also builds the geometry and the transport tables.
//
// State: links u[0..nt) (the first nv belong to the block V, sorted by update class; the rest are pinned) and, for nr
// perturbations at once, a tangent field a: the second copy of the coupled pair is u' = exp(eps a) u, a in su(2) = R^3,
// to first order in eps. The perturbed exterior link carries a unit vector, all other exterior links carry zero.
//
// Heat-bath step for one link: u has the density exp(beta u.S), S the sum of the six opposite paths S_p, V = S/|S|, alpha = beta|S|.
// A change dS moves u along the vector field
//     du = beta [ -w (V.dS) T + h (n.dS) T + q (dS - V (V.dS) - n (n.dS)) ],
// u = cos(t) V + sin(t) n, T = -sin(t) V + cos(t) n, with functions w, h, q of (alpha, t) for which the field transports the law of u
// exactly to first order (tables made by the driver). The map a -> a_new is linear, so its eighteen 3x3 matrices are computed
// once per link and applied to all perturbations.
#include "su2_device.cuh"

struct V3 { float x, y, z; };
__device__ __forceinline__ V3 operator+(V3 a, V3 b) { return V3{a.x + b.x, a.y + b.y, a.z + b.z}; }
__device__ __forceinline__ V3 operator-(V3 a, V3 b) { return V3{a.x - b.x, a.y - b.y, a.z - b.z}; }
__device__ __forceinline__ V3 operator*(float s, V3 a) { return V3{s * a.x, s * a.y, s * a.z}; }
__device__ __forceinline__ float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

__device__ __forceinline__ double qdot(Q x, Q y) { return x.a0 * y.a0 + x.a1 * y.a1 + x.a2 * y.a2 + x.a3 * y.a3; }
__device__ __forceinline__ Q unit(int i) { return Q{0.0, i == 0 ? 1.0 : 0.0, i == 1 ? 1.0 : 0.0, i == 2 ? 1.0 : 0.0}; }

// r[3 i + j]: component i of u e_j u^dagger.
template <class T>
__device__ __forceinline__ void adjoint(Q u, T r[9]) {
    for (int j = 0; j < 3; ++j) {
        Q c = qmul(qmul(u, unit(j)), qconj(u));
        r[j] = (T)c.a1; r[3 + j] = (T)c.a2; r[6 + j] = (T)c.a3;
    }
}
__device__ __forceinline__ void mul3(const double *a, const double *b, double *c) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) c[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
}

// Opposite path S_p of staple j with links l1, l2, l3: u1 u2 u3^dagger (even j, forward side) or u1^dagger u2 u3 (odd j).
__device__ __forceinline__ Q path(const Q *u, const int *st, int j) {
    Q u1 = u[st[3 * j]], u2 = u[st[3 * j + 1]], u3 = u[st[3 * j + 2]];
    return j % 2 == 0 ? qmul(qmul(u1, u2), qconj(u3)) : qmul(qmul(qconj(u1), u2), u3);
}

struct Table { const float *f; int na, nth; double amax; };

__device__ void transport(const Table &tb, double alpha, double t, double &w, double &h, double &q) {
    if (alpha >= tb.amax) {  // leading order for large alpha: rotation, and scaling of the angle
        h = 1.0 / alpha; q = cos(t) / alpha; w = t / (2.0 * alpha);
        return;
    }
    double x = alpha / tb.amax * (tb.na - 1), y = t / 3.141592653589793 * tb.nth - 0.5;
    int i = min((int)x, tb.na - 2), j = max(0, min((int)floor(y), tb.nth - 2));
    double fx = x - i, fy = y - j, v[3];
    for (int k = 0; k < 3; ++k) {
        const float *g = tb.f + (size_t)k * tb.na * tb.nth;
        double lo = g[(size_t)i * tb.nth + j] * (1 - fy) + g[(size_t)i * tb.nth + j + 1] * fy;
        double hi = g[(size_t)(i + 1) * tb.nth + j] * (1 - fy) + g[(size_t)(i + 1) * tb.nth + j + 1] * fy;
        v[k] = (lo * (1 - fx) + hi * fx) / (3.0 + alpha);  // the tables hold (3 + alpha) times the function
    }
    w = v[0]; h = v[1]; q = v[2];
}

// kind 0: heat bath, 1: over-relaxation. With m != null (kind 0 only) the response matrices
// and the adjoint matrix ad[9 e..] of the new link are written. With given != null the new
// value is read from there instead of being sampled (replay of a stored history).
__global__ void update_links(Q *u, const int *staple, float *m, float *ad, Table tb, int first, int count, int kind, double beta,
                             uint64_t seed, uint32_t sweep, uint32_t replica, const Q *given) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    int e = first + i;
    const int *st = staple + (size_t)e * 18;
    Q p[6], s{0, 0, 0, 0};
    for (int j = 0; j < 6; ++j) { p[j] = path(u, st, j); s = qadd(s, p[j]); }
    Q w = qconj(s);
    if (kind == 1) {
        Q r = overrelax(u[e], w);
        u[e] = qscale(r, 1.0 / sqrt(qnorm_sq(r)));
        return;
    }
    Q x;
    if (given) {
        x = given[e];
    } else {
        Stream rng; stream_init(rng, seed, sweep, (uint32_t)e, replica);
        x = heat_bath(w, beta, rng);
        x = qscale(x, 1.0 / sqrt(qnorm_sq(x)));
    }
    u[e] = x;
    if (!m) return;
    adjoint(x, ad + (size_t)e * 9);
    double k = sqrt(qnorm_sq(s));
    Q v = k > 1e-12 ? qscale(s, 1.0 / k) : Q{1, 0, 0, 0};
    double c = fmin(1.0, fmax(-1.0, qdot(x, v)));
    Q n = qadd(x, qscale(v, -c));
    double sn = sqrt(qnorm_sq(n));
    if (sn > 1e-9) n = qscale(n, 1.0 / sn); else { n = qmul(unit(0), v); }
    Q T = qadd(qscale(v, -sn), qscale(n, c));
    double fw, fh, fq;
    transport(tb, beta * k, atan2(sn, c), fw, fh, fq);
    double b[3][4];
    for (int a = 0; a < 3; ++a) {
        Q ex = qmul(unit(a), x);
        double et = qdot(ex, T), ev = qdot(ex, v), en = qdot(ex, n);
        Q r = qadd(qadd(qscale(v, -fw * et - fq * ev), qscale(n, fh * et - fq * en)), qscale(ex, fq));
        b[a][0] = beta * r.a0; b[a][1] = beta * r.a1; b[a][2] = beta * r.a2; b[a][3] = beta * r.a3;
    }
    float *out = m + (size_t)i * 162;
    for (int j = 0; j < 6; ++j) {
        double kp[9], r1[9], r3[9], m1[9], m3[9];
        for (int a = 0; a < 3; ++a) {
            Q es = qmul(unit(a), p[j]);
            for (int d = 0; d < 3; ++d) kp[3 * d + a] = b[d][0] * es.a0 + b[d][1] * es.a1 + b[d][2] * es.a2 + b[d][3] * es.a3;
        }
        Q u1 = u[st[3 * j]], u3 = u[st[3 * j + 2]];
        bool up = j % 2 == 0;
        adjoint(up ? u1 : qconj(u1), r1);
        adjoint(up ? p[j] : qmul(p[j], qconj(u3)), r3);
        mul3(kp, r1, m1); mul3(kp, r3, m3);
        for (int a = 0; a < 9; ++a) {
            out[27 * j + a] = (float)(up ? kp[a] : -m1[a]);
            out[27 * j + 9 + a] = (float)m1[a];
            out[27 * j + 18 + a] = (float)(up ? -m3[a] : m3[a]);
        }
    }
}

// One block of threads per link, one thread per perturbation.
__global__ void apply_response(float *a, const int *staple, const float *m, int first, int nr) {
    size_t e = first + blockIdx.x; int r = threadIdx.x;
    const float *mm = m + (size_t)blockIdx.x * 162;
    const int *st = staple + e * 18;
    float x = 0, y = 0, z = 0;
    for (int j = 0; j < 18; ++j) {
        const float *p = a + (size_t)st[j] * 3 * nr + r, *q = mm + 9 * j;
        float p0 = p[0], p1 = p[nr], p2 = p[2 * nr];
        x += q[0] * p0 + q[1] * p1 + q[2] * p2;
        y += q[3] * p0 + q[4] * p1 + q[5] * p2;
        z += q[6] * p0 + q[7] * p1 + q[8] * p2;
    }
    float *o = a + e * 3 * nr + r;
    o[0] = x; o[nr] = y; o[2 * nr] = z;
}

__device__ __forceinline__ V3 load(const float *a, size_t e, int nr, int r) {
    const float *p = a + e * 3 * nr + r;
    return V3{p[0], p[nr], p[2 * nr]};
}
__device__ __forceinline__ void store(float *a, size_t e, int nr, int r, V3 v) {
    float *p = a + e * 3 * nr + r;
    p[0] = v.x; p[nr] = v.y; p[2 * nr] = v.z;
}
__device__ __forceinline__ V3 mv(const float *m, V3 v) {
    return V3{m[0] * v.x + m[1] * v.y + m[2] * v.z, m[3] * v.x + m[4] * v.y + m[5] * v.z, m[6] * v.x + m[7] * v.y + m[8] * v.z};
}
__device__ __forceinline__ V3 mtv(const float *m, V3 v) {
    return V3{m[0] * v.x + m[3] * v.y + m[6] * v.z, m[1] * v.x + m[4] * v.y + m[7] * v.z, m[2] * v.x + m[5] * v.y + m[8] * v.z};
}

// Gauge step at one interior site: a_e -> a_e + g on the four outgoing links, a_e -> a_e - Ad(u_e) g on the four incoming ones.
// mode 2: g minimizes the sum of squares; mode 1: a few Weiszfeld steps for the sum of sqrt(|.|^2 + delta^2).
__global__ void gauge_relax(float *a, const float *ad, const int *site_links, int first, int nr, int mode, float delta, float omega) {
    const int *sl = site_links + (size_t)(first + blockIdx.x) * 8;
    int r = threadIdx.x;
    V3 b[8];
    for (int i = 0; i < 4; ++i) b[i] = -1.0f * load(a, sl[i], nr, r);
    for (int i = 0; i < 4; ++i) {
        b[4 + i] = mtv(ad + (size_t)sl[4 + i] * 9, load(a, sl[4 + i], nr, r));
    }
    V3 g{0, 0, 0};
    if (mode == 2) {
        for (int i = 0; i < 8; ++i) g = g + b[i];
        g = 0.125f * g;
    } else {
        for (int it = 0; it < 4; ++it) {
            V3 num{0, 0, 0}; float den = 0;
            for (int i = 0; i < 8; ++i) {
                V3 d = g - b[i];
                float wt = 1.0f / sqrtf(dot(d, d) + delta * delta);
                num = num + wt * b[i]; den += wt;
            }
            g = (1.0f / den) * num;
        }
    }
    g = omega * g;
    for (int i = 0; i < 4; ++i) store(a, sl[i], nr, r, g - b[i]);
    for (int i = 0; i < 4; ++i) store(a, sl[4 + i], nr, r, load(a, sl[4 + i], nr, r) - mv(ad + (size_t)sl[4 + i] * 9, g));
}

// out[chunk * nr + r] = sum of |a_e| over the links of the chunk.
constexpr int CHUNK = 128;
__global__ void norms(const float *a, int nv, int nr, float *out) {
    int r = threadIdx.x, lo = blockIdx.x * CHUNK, hi = min(nv, lo + CHUNK);
    float s = 0;
    for (int e = lo; e < hi; ++e) { V3 v = load(a, e, nr, r); s += sqrtf(dot(v, v)); }
    out[(size_t)blockIdx.x * nr + r] = s;
}

// Running sums of the change of the link (four components) for the links that no interior gauge transformation touches.
__global__ void add_links(float *acc, const float *a, const Q *u, const int *surf, int nr) {
    int e = surf[blockIdx.x], r = threadIdx.x;
    V3 v = load(a, e, nr, r);
    Q x = u[e];
    float u0 = x.a0, u1 = x.a1, u2 = x.a2, u3 = x.a3;
    float *o = acc + (size_t)blockIdx.x * 4 * nr + r;  // (0, v) (u0, uvec)
    o[0] += -(v.x * u1 + v.y * u2 + v.z * u3);
    o[nr] += u0 * v.x - (v.y * u3 - v.z * u2);
    o[2 * nr] += u0 * v.y - (v.z * u1 - v.x * u3);
    o[3 * nr] += u0 * v.z - (v.x * u2 - v.y * u1);
}

// Running sums of the change of (1/2) tr u1 u2 u3^dagger u4^dagger.
__global__ void add_plaquettes(float *acc, const float *a, const Q *u, const int *plaq, int nr) {
    const int *l = plaq + (size_t)blockIdx.x * 4;
    int r = threadIdx.x;
    Q u1 = u[l[0]], u2 = u[l[1]], u3 = u[l[2]], u4 = u[l[3]];
    Q p = qmul(qmul(qmul(u1, u2), qconj(u3)), qconj(u4));
    // (1/2) tr (a p) = -a.p for imaginary a; the four insertions are moved to the base point of p.
    float r1[9], r3[9];
    adjoint(u1, r1);
    adjoint(qmul(qmul(u1, u2), qconj(u3)), r3);
    V3 c = load(a, l[0], nr, r) + mv(r1, load(a, l[1], nr, r)) - mv(r3, load(a, l[2], nr, r)) - load(a, l[3], nr, r);
    // u3^dagger -> u3^dagger (1 - a3): insertion after u3^dagger, before u4^dagger; u4^dagger -> u4^dagger (1 - a4) at the end,
    // which by cyclicity is an insertion in front of p.
    acc[(size_t)blockIdx.x * nr + r] += -(c.x * (float)p.a1 + c.y * (float)p.a2 + c.z * (float)p.a3);
}

// The source of perturbation r is on during the steps at lag lo[r] < t <= hi[r] before the end point.
__global__ void set_amplitude(float *a, const int *src, const float *dir, const int *lo, const int *hi, int t, int nr) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= nr) return;
    float on = (t > lo[r] && t <= hi[r]) ? 1.0f : 0.0f;
    for (int i = 0; i < 3; ++i) a[((size_t)src[r] * 3 + i) * nr + r] = on * dir[3 * r + i];
}

// sum += a, square += |a|^2 (all links of V, all perturbations).
__global__ void add_field(float *sum, float *square, const float *a, int nr) {
    size_t e = blockIdx.x; int r = threadIdx.x;
    V3 v = load(a, e, nr, r);
    store(sum, e, nr, r, load(sum, e, nr, r) + v);
    square[e * nr + r] += dot(v, v);
}

// Shell sums of the unbiased estimate (|sum|^2 - square) / (n (n - 1)) of the squared length of the conditional mean.
// where[8 e + i]: doubled midpoint of link e, then its direction and min(3, doubled distance of the midpoint from the faces of the box).
// Shell: 8 min(15, floor(|difference of doubled midpoints|)) + 4 (1 if the links are not parallel) + depth.
constexpr int SHELLS = 128;
__device__ __forceinline__ int shell(const signed char *x, const signed char *y) {
    int d2 = 0;
    for (int i = 0; i < 4; ++i) { int d = x[i] - y[i]; d2 += d * d; }
    return min(15, (int)sqrtf((float)d2 + 1e-3f)) * 8 + (x[4] != y[4]) * 4 + x[5];
}
__global__ void shells(double *out, const float *sum, const float *square, const signed char *where, const int *src, int nv, int nr, int n) {
    int r = threadIdx.x, lo = blockIdx.x * CHUNK, hi = min(nv, lo + CHUNK);
    float bin[SHELLS];
    for (int k = 0; k < SHELLS; ++k) bin[k] = 0;
    float f = 1.0f / ((float)n * (n - 1));
    for (int e = lo; e < hi; ++e) {
        V3 v = load(sum, e, nr, r);
        bin[shell(where + 8 * e, where + 8 * src[r])] += f * (dot(v, v) - square[(size_t)e * nr + r]);
    }
    for (int k = 0; k < SHELLS; ++k) if (bin[k] != 0) atomicAdd(out + (size_t)k * nr + r, (double)bin[k]);
}
__global__ void shell_count(int *out, const signed char *where, const int *src, int nv, int nr) {
    int r = threadIdx.x, lo = blockIdx.x * CHUNK, hi = min(nv, lo + CHUNK);
    for (int e = lo; e < hi; ++e) atomicAdd(out + (size_t)shell(where + 8 * e, where + 8 * src[r]) * nr + r, 1);
}
__global__ void load_mean(float *a, const float *sum, int nr, float f) {
    size_t e = blockIdx.x; int r = threadIdx.x;
    store(a, e, nr, r, f * load(sum, e, nr, r));
}

struct Block {
    int nv, nt, nclass, nr, nsite[2], nsurf, nplaq, maxclass;
    int *offsets, *staple, *site_links, *surf, *plaq;
    Q *u; float *a, *ad, *m, *table, *norm, *acc[2];
    Table tb;
    // averages over histories with a common end point
    int depth; Q *hist; float *sum, *square, *dir; int *src, *lo, *hi, *cnt; signed char *where; double *shell_sum;
};

static int finish() {
    cudaError_t e = cudaDeviceSynchronize(), f = cudaGetLastError();
    return (int)(e ? e : f);
}

template <class T>
static cudaError_t give(T **dst, const T *src, size_t n) {
    cudaError_t e = cudaMalloc(dst, sizeof(T) * (n ? n : 1));
    if (e) return e;
    if (src) return cudaMemcpy(*dst, src, sizeof(T) * n, cudaMemcpyHostToDevice);
    return cudaMemset(*dst, 0, sizeof(T) * (n ? n : 1));
}

extern "C" {

// Let the host thread sleep while the device works. Call before any other CUDA call.
int bi_blocking() { return (int)cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync); }

void bi_free(void *hp) {
    Block *b = (Block *)hp;
    if (!b) return;
    cudaFree(b->staple); cudaFree(b->site_links); cudaFree(b->surf); cudaFree(b->plaq); cudaFree(b->u); cudaFree(b->a);
    cudaFree(b->hist); cudaFree(b->sum); cudaFree(b->square); cudaFree(b->dir); cudaFree(b->src); cudaFree(b->lo); cudaFree(b->hi);
    cudaFree(b->cnt); cudaFree(b->where); cudaFree(b->shell_sum);
    cudaFree(b->ad); cudaFree(b->m); cudaFree(b->table); cudaFree(b->norm); cudaFree(b->acc[0]); cudaFree(b->acc[1]);
    free(b->offsets); free(b);
}

// table: 3 x na x nth floats (w, h, q); sum of the class sizes = nv; site_links: even sites first.
int bi_init(int nv, int nt, int nclass, const int *offsets, const int *staple, int nsite0, int nsite1, const int *site_links,
            int nsurf, const int *surf, int nplaq, const int *plaq, int nr, const float *table, int na, int nth, double amax, void **out) {
    Block *b = (Block *)calloc(1, sizeof(Block));
    if (!b) return (int)cudaErrorMemoryAllocation;
    b->nv = nv; b->nt = nt; b->nclass = nclass; b->nr = nr; b->nsite[0] = nsite0; b->nsite[1] = nsite1; b->nsurf = nsurf; b->nplaq = nplaq;
    b->offsets = (int *)malloc(sizeof(int) * (nclass + 1));
    for (int c = 0; c <= nclass; ++c) b->offsets[c] = offsets[c];
    for (int c = 0; c < nclass; ++c) b->maxclass = max(b->maxclass, offsets[c + 1] - offsets[c]);
    cudaError_t e;
    if ((e = give(&b->staple, staple, (size_t)nv * 18)) || (e = give(&b->site_links, site_links, (size_t)(nsite0 + nsite1) * 8)) ||
        (e = give(&b->surf, surf, nsurf)) || (e = give(&b->plaq, plaq, (size_t)nplaq * 4)) || (e = give<Q>(&b->u, nullptr, nt)) ||
        (e = give<float>(&b->a, nullptr, (size_t)nt * 3 * nr)) || (e = give<float>(&b->m, nullptr, (size_t)b->maxclass * 162)) || (e = give<float>(&b->ad, nullptr, (size_t)nv * 9)) ||
        (e = give(&b->table, table, (size_t)3 * na * nth)) || (e = give<float>(&b->norm, nullptr, (size_t)(nv / CHUNK + 1) * nr)) ||
        (e = give<float>(&b->acc[0], nullptr, (size_t)(4 * nsurf + nplaq) * nr)) ||
        (e = give<float>(&b->acc[1], nullptr, (size_t)(4 * nsurf + nplaq) * nr))) {
        bi_free(b);
        return (int)e;
    }
    b->tb = Table{b->table, na, nth, amax};
    *out = b;
    return 0;
}

int bi_set_links(void *hp, const double *u) {
    Block *b = (Block *)hp;
    return (int)cudaMemcpy(b->u, u, sizeof(Q) * b->nt, cudaMemcpyHostToDevice);
}
int bi_get_links(void *hp, double *u) {
    Block *b = (Block *)hp;
    return (int)cudaMemcpy(u, b->u, sizeof(Q) * b->nt, cudaMemcpyDeviceToHost);
}

// Zero tangent field and accumulators; perturbation r puts the vector dir[3 r..] on link src[r].
int bi_set_sources(void *hp, const int *src, const float *dir) {
    Block *b = (Block *)hp;
    size_t nr = b->nr;
    cudaError_t e;
    if ((e = cudaMemset(b->a, 0, sizeof(float) * b->nt * 3 * nr))) return (int)e;
    for (int h = 0; h < 2; ++h)
        if ((e = cudaMemset(b->acc[h], 0, sizeof(float) * (4 * (size_t)b->nsurf + b->nplaq) * nr))) return (int)e;
    for (size_t r = 0; r < nr; ++r)
        for (int i = 0; i < 3; ++i)
            if ((e = cudaMemcpy(b->a + ((size_t)src[r] * 3 + i) * nr + r, dir + 3 * r + i, sizeof(float), cudaMemcpyHostToDevice))) return (int)e;
    return 0;
}

// Tangent field of perturbation r, 3 nt floats; set != 0 writes it instead.
int bi_tangent(void *hp, int r, float *x, int set) {
    Block *b = (Block *)hp;
    size_t pitch = sizeof(float) * b->nr;
    if (set) return (int)cudaMemcpy2D(b->a + r, pitch, x, sizeof(float), sizeof(float), (size_t)b->nt * 3, cudaMemcpyHostToDevice);
    return (int)cudaMemcpy2D(x, sizeof(float), b->a + r, pitch, sizeof(float), (size_t)b->nt * 3, cudaMemcpyDeviceToHost);
}

int bi_sweep(void *hp, int kind, int tangent, double beta, uint64_t seed, uint32_t sweep, uint32_t replica) {
    Block *b = (Block *)hp;
    for (int c = 0; c < b->nclass; ++c) {
        int first = b->offsets[c], count = b->offsets[c + 1] - first;
        if (!count) continue;
        update_links<<<(count + 63) / 64, 64>>>(b->u, b->staple, tangent ? b->m : nullptr, b->ad, b->tb, first, count, kind, beta, seed, sweep, replica, nullptr);
        if (tangent) apply_response<<<count, b->nr>>>(b->a, b->staple, b->m, first, b->nr);
    }
    return finish();
}

int bi_gauge(void *hp, int mode, int sweeps, float delta, float omega) {
    Block *b = (Block *)hp;
    for (int s = 0; s < sweeps; ++s)
        for (int p = 0; p < 2; ++p)
            if (b->nsite[p]) gauge_relax<<<b->nsite[p], b->nr>>>(b->a, b->ad, b->site_links, p ? b->nsite[0] : 0, b->nr, mode, delta, omega);
    return finish();
}

int bi_norms(void *hp, double *out) {
    Block *b = (Block *)hp;
    int blocks = (b->nv + CHUNK - 1) / CHUNK;
    norms<<<blocks, b->nr>>>(b->a, b->nv, b->nr, b->norm);
    size_t n = (size_t)blocks * b->nr;
    float *h = (float *)malloc(sizeof(float) * n);
    cudaError_t e = cudaMemcpy(h, b->norm, sizeof(float) * n, cudaMemcpyDeviceToHost);
    for (int r = 0; r < b->nr; ++r) out[r] = 0;
    for (size_t i = 0; i < n; ++i) out[i % b->nr] += h[i];
    free(h);
    return (int)e;
}

int bi_accumulate(void *hp, int half) {
    Block *b = (Block *)hp;
    if (b->nsurf) add_links<<<b->nsurf, b->nr>>>(b->acc[half], b->a, b->u, b->surf, b->nr);
    if (b->nplaq) add_plaquettes<<<b->nplaq, b->nr>>>(b->acc[half] + (size_t)4 * b->nsurf * b->nr, b->a, b->u, b->plaq, b->nr);
    return finish();
}

// Accumulated sums of perturbation r: 4 nsurf + nplaq floats.
int bi_means(void *hp, int half, int r, float *out) {
    Block *b = (Block *)hp;
    return (int)cudaMemcpy2D(out, sizeof(float), b->acc[half] + r, sizeof(float) * b->nr, sizeof(float), (size_t)4 * b->nsurf + b->nplaq,
                             cudaMemcpyDeviceToHost);
}

// Storage for histories of `depth` sweeps and for averages over them. Perturbation r has the source link src[r], direction dir[3 r..]
// and is switched on at the lags lo[r] < t <= hi[r]. Clears the shell sums and the running link sums.
int bi_histories(void *hp, int depth, const int *src, const float *dir, const int *lo, const int *hi, const signed char *where) {
    Block *b = (Block *)hp;
    size_t nr = b->nr;
    cudaError_t e;
    if (!b->hist) {
        b->depth = depth;
        if ((e = give<Q>(&b->hist, nullptr, (size_t)(depth + 1) * b->nv)) || (e = give<float>(&b->sum, nullptr, (size_t)b->nv * 3 * nr)) ||
            (e = give<float>(&b->square, nullptr, (size_t)b->nv * nr)) || (e = give(&b->dir, dir, 3 * nr)) || (e = give(&b->src, src, nr)) ||
            (e = give(&b->lo, lo, nr)) || (e = give(&b->hi, hi, nr)) || (e = give(&b->where, where, (size_t)b->nt * 8)) ||
            (e = give<int>(&b->cnt, nullptr, SHELLS * nr)) || (e = give<double>(&b->shell_sum, nullptr, SHELLS * nr)))
            return (int)e;
    }
    if (depth != b->depth) return (int)cudaErrorInvalidValue;
    if ((e = cudaMemcpy(b->src, src, sizeof(int) * nr, cudaMemcpyHostToDevice)) || (e = cudaMemcpy(b->dir, dir, sizeof(float) * 3 * nr, cudaMemcpyHostToDevice)) ||
        (e = cudaMemcpy(b->lo, lo, sizeof(int) * nr, cudaMemcpyHostToDevice)) || (e = cudaMemcpy(b->hi, hi, sizeof(int) * nr, cudaMemcpyHostToDevice)) ||
        (e = cudaMemset(b->cnt, 0, sizeof(int) * SHELLS * nr)) || (e = cudaMemset(b->shell_sum, 0, sizeof(double) * SHELLS * nr)))
        return (int)e;
    for (int h = 0; h < 2; ++h)
        if ((e = cudaMemset(b->acc[h], 0, sizeof(float) * (4 * (size_t)b->nsurf + b->nplaq) * nr))) return (int)e;
    shell_count<<<(b->nv + CHUNK - 1) / CHUNK, b->nr>>>(b->cnt, b->where, b->src, b->nv, b->nr);
    return finish();
}

// One end point: the present links u. Repeats `count` times: draw a history of `depth` sweeps that ends in u (sweeps with the classes in
// reversed order, which is the time reversal of the heat bath), run the tangent field forward along it, gauge it (linear relaxation), add it.
// part: sums of |mean field| over V for the first quarter and the first half of the histories (2 x nr numbers).
// Then the shell sums of the cross products are updated and the mean field is loaded as the tangent field.
int bi_endpoint(void *hp, int count, double beta, uint64_t seed, uint32_t sweep, uint32_t replica, int relax, int final_relax, double *part) {
    Block *b = (Block *)hp;
    int nr = b->nr;
    cudaMemset(b->sum, 0, sizeof(float) * b->nv * 3 * (size_t)nr);
    cudaMemset(b->square, 0, sizeof(float) * b->nv * (size_t)nr);
    cudaMemcpy(b->hist, b->u, sizeof(Q) * b->nv, cudaMemcpyDeviceToDevice);
    for (int i = 0; i < count; ++i) {
        for (int t = 1; t <= b->depth; ++t) {
            for (int c = b->nclass - 1; c >= 0; --c) {
                int first = b->offsets[c], n = b->offsets[c + 1] - first;
                if (n) update_links<<<(n + 63) / 64, 64>>>(b->u, b->staple, nullptr, nullptr, b->tb, first, n, 0, beta, seed, sweep, replica, nullptr);
            }
            ++sweep;
            cudaMemcpy(b->hist + (size_t)t * b->nv, b->u, sizeof(Q) * b->nv, cudaMemcpyDeviceToDevice);
        }
        cudaMemset(b->a, 0, sizeof(float) * b->nt * 3 * (size_t)nr);
        for (int t = b->depth; t >= 1; --t) {
            set_amplitude<<<(nr + 63) / 64, 64>>>(b->a, b->src, b->dir, b->lo, b->hi, t, nr);
            for (int c = 0; c < b->nclass; ++c) {
                int first = b->offsets[c], n = b->offsets[c + 1] - first;
                if (!n) continue;
                update_links<<<(n + 63) / 64, 64>>>(b->u, b->staple, b->m, b->ad, b->tb, first, n, 0, beta, seed, 0, 0, b->hist + (size_t)(t - 1) * b->nv);
                apply_response<<<n, nr>>>(b->a, b->staple, b->m, first, nr);
            }
            int g = t == 1 ? final_relax : relax;
            for (int s = 0; s < g; ++s)
                for (int p = 0; p < 2; ++p)
                    if (b->nsite[p]) gauge_relax<<<b->nsite[p], nr>>>(b->a, b->ad, b->site_links, p ? b->nsite[0] : 0, nr, 2, 0.0f, 1.0f);
        }
        add_field<<<b->nv, nr>>>(b->sum, b->square, b->a, nr);
        for (int k = 0; k < 2; ++k) {
            if (4 * (i + 1) != (k + 1) * count) continue;  // mean over the first quarter and the first half
            load_mean<<<b->nv, nr>>>(b->a, b->sum, nr, 1.0f / (i + 1));
            int e = bi_norms(hp, part + (size_t)k * nr);
            if (e) return e;
        }
    }
    if (count > 1) shells<<<(b->nv + CHUNK - 1) / CHUNK, nr>>>(b->shell_sum, b->sum, b->square, b->where, b->src, b->nv, nr, count);
    load_mean<<<b->nv, nr>>>(b->a, b->sum, nr, 1.0f / count);
    return finish();
}

// Shell sums (over the end points since bi_histories) and numbers of links, SHELLS x nr each.
int bi_shells(void *hp, double *sums, int *counts) {
    Block *b = (Block *)hp;
    cudaError_t e = cudaMemcpy(sums, b->shell_sum, sizeof(double) * SHELLS * b->nr, cudaMemcpyDeviceToHost);
    if (e) return (int)e;
    return (int)cudaMemcpy(counts, b->cnt, sizeof(int) * SHELLS * b->nr, cudaMemcpyDeviceToHost);
}

}  // extern "C"

// SU(2) quaternions, the Philox4x32-10 stream and the one-link updates, shared by the CUDA files of this folder.
// Mirrors src/philox.rs and src/su2.rs operation for operation; compile with -fmad=false (see su2_update.cu).
#pragma once
#include <cuda_runtime.h>
#include <stdint.h>
#include <stdlib.h>

struct Q { double a0, a1, a2, a3; };

__device__ __forceinline__ Q qmul(Q x, Q y) {
    Q r;
    r.a0 = x.a0 * y.a0 - x.a1 * y.a1 - x.a2 * y.a2 - x.a3 * y.a3;
    r.a1 = x.a0 * y.a1 + y.a0 * x.a1 - (x.a2 * y.a3 - x.a3 * y.a2);
    r.a2 = x.a0 * y.a2 + y.a0 * x.a2 - (x.a3 * y.a1 - x.a1 * y.a3);
    r.a3 = x.a0 * y.a3 + y.a0 * x.a3 - (x.a1 * y.a2 - x.a2 * y.a1);
    return r;
}
__device__ __forceinline__ Q qconj(Q x) { return Q{x.a0, -x.a1, -x.a2, -x.a3}; }
__device__ __forceinline__ Q qadd(Q x, Q y) { return Q{x.a0 + y.a0, x.a1 + y.a1, x.a2 + y.a2, x.a3 + y.a3}; }
__device__ __forceinline__ Q qscale(Q x, double s) { return Q{x.a0 * s, x.a1 * s, x.a2 * s, x.a3 * s}; }
__device__ __forceinline__ double qnorm_sq(Q x) {
    // same left-to-right order as the Rust iterator sum
    double s = 0.0;
    s += x.a0 * x.a0; s += x.a1 * x.a1; s += x.a2 * x.a2; s += x.a3 * x.a3;
    return s;
}

// ---- Philox4x32-10 -------------------------------------------------------------------------------
struct Stream { uint32_t key[2]; uint32_t ctr[4]; uint32_t buf[4]; int used; };

__device__ inline void philox(const uint32_t c_in[4], const uint32_t k_in[2], uint32_t out[4]) {
    uint32_t c0 = c_in[0], c1 = c_in[1], c2 = c_in[2], c3 = c_in[3];
    uint32_t k0 = k_in[0], k1 = k_in[1];
    for (int round = 0; round < 10; ++round) {
        if (round > 0) { k0 += 0x9E3779B9u; k1 += 0xBB67AE85u; }
        uint32_t hi0 = __umulhi(0xD2511F53u, c0), lo0 = 0xD2511F53u * c0;
        uint32_t hi1 = __umulhi(0xCD9E8D57u, c2), lo1 = 0xCD9E8D57u * c2;
        uint32_t n0 = hi1 ^ c1 ^ k0, n2 = hi0 ^ c3 ^ k1;
        c0 = n0; c1 = lo1; c2 = n2; c3 = lo0;
    }
    out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}

__device__ inline void stream_init(Stream &s, uint64_t seed, uint32_t sweep, uint32_t link, uint32_t replica) {
    s.key[0] = (uint32_t)seed; s.key[1] = (uint32_t)(seed >> 32);
    s.ctr[0] = 0; s.ctr[1] = sweep; s.ctr[2] = link; s.ctr[3] = replica;
    s.used = 4;
}
__device__ inline uint32_t next_u32(Stream &s) {
    if (s.used == 4) { philox(s.ctr, s.key, s.buf); s.ctr[0] += 1; s.used = 0; }
    return s.buf[s.used++];
}
__device__ inline double next_open01(Stream &s) {
    uint64_t hi = next_u32(s), lo = next_u32(s);
    uint64_t bits = ((hi << 32) | lo) >> 11;
    constexpr double step = 1.0 / 9007199254740992.0;
    // Keep the highest rounded midpoint inside the same open interval as Rust.
    return fmin(((double)bits + 0.5) * step, 1.0 - step);
}
__device__ inline double next_gaussian(Stream &s) {
    double r1 = next_open01(s), r2 = next_open01(s);
    return sqrt(-2.0 * log(r1)) * cos(2.0 * 3.141592653589793 * r2);
}

// ---- SU(2) sampling ------------------------------------------------------------------------------
__device__ inline Q haar(Stream &s) {
    for (;;) {
        Q q{next_gaussian(s), next_gaussian(s), next_gaussian(s), next_gaussian(s)};
        double n = qnorm_sq(q);
        if (n > 1e-300) return qscale(q, 1.0 / sqrt(n));
    }
}

__device__ inline Q heat_bath(Q staple, double beta, Stream &s) {
    double k = sqrt(qnorm_sq(staple));
    double a = beta * k;
    if (a < 1e-12) return haar(s);
    Q v = qscale(staple, 1.0 / k);
    double x0;
    for (;;) {
        double r1 = next_open01(s), r2 = next_open01(s), r3 = next_open01(s);
        double c = cos(2.0 * 3.141592653589793 * r2);
        double lambda2 = -(log(r1) + c * c * log(r3)) / (2.0 * a);
        double r4 = next_open01(s);
        if (r4 * r4 <= 1.0 - lambda2) { x0 = fmax(1.0 - 2.0 * lambda2, -1.0); break; }
    }
    double r = sqrt(fmax(1.0 - x0 * x0, 0.0));
    double cos_t = 2.0 * next_open01(s) - 1.0;
    double sin_t = sqrt(fmax(1.0 - cos_t * cos_t, 0.0));
    double phi = 2.0 * 3.141592653589793 * next_open01(s);
    Q x{x0, r * sin_t * cos(phi), r * sin_t * sin(phi), r * cos_t};
    return qmul(x, qconj(v));
}

__device__ inline Q overrelax(Q u, Q staple) {
    double n = qnorm_sq(staple);
    if (n < 1e-300) return u;
    Q vd = qconj(qscale(staple, 1.0 / sqrt(n)));
    return qmul(qmul(vd, qconj(u)), vd);
}

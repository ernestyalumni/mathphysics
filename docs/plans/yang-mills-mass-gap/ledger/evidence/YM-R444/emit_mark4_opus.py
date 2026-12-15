#!/usr/bin/env python3
"""YM-R444 independent Fourier dual input emitter (blinded Opus author).

Sources read while writing: YM-R444/design.md; YM-R437b/design.md, emit_dual_opus.py, patch4_opus.cu;
YM-R437/patch_opus.py. No R444 primary source, output or log was read.

INVOCATION (binary words on stdout only, diagnostics on stderr, nothing written to disk):
  pilot (first prime; empty, even, fit; the reader prints 24 rows), about 3.8 MB of input:
      python3 -B emit_mark4_opus.py pilot | "$BUILD/mark4_opus" > pilot.rows
  full (14 primes; even, fit; the reader prints 224 rows), about 38 MB of input:
      python3 -B emit_mark4_opus.py full  | "$BUILD/mark4_opus" > full.rows
  --check-r437  (optional, slow) recompute the R437 tilt and require exact agreement of the dual second
                trace with R437's compressed trace, of D Tr(P T^2) with R437's kept trace, and of the
                full second trace with the R435 Z2 recomputed by patch_opus.

DECLARED REUSE: module patch_opus (sibling YM-R437 evidence directory) for the checked lattice, the
pivot-zero neutral chart (bits 0..12 = complement, bit 13 = w; the partner of i < 8192 is i + 8192),
sector states, d_x = 2^(24-|x|), r_x = sqrt(d_x d_{x^w}), patch patterns, the interacting magnetic kernel
m and the Walsh transform. The scaled operator and projection vectors follow the R437b Opus emitter.

OPERATOR. In one sector Delta = diag(d), M_xy = m(x^y), T = A = Delta^1/2 M Delta^1/2. A projection gives
bare vectors (u, v) on each pair (x, x^w), n = u^2 + v^2 (n = 1 for a zero vector), e = D/n, and
    B = Delta^1/2 (D P) Delta^1/2 = diag(U) + diag(V) S_w,
    U(x) = e u^2 d_x,  U(x^w) = e v^2 d_{x^w},  V(x) = V(x^w) = e u v r_x.
Since P^2 = P and the trace is cyclic,
    D^3 Lambda = D^3 Tr[(PAP)^2 P A^2 P] = D^3 Tr(P A P A P A A) = Tr(M B M B M B M Delta).
DUAL. F is the unnormalized Walsh matrix, F^2 = N I, N = 2^14. Then F X F / N carries products to products
and preserves traces, and
    F M F / N = diag(mhat),   F B F = K,  K(k,l) = K_{k13}(k^l),  K_0 = Uhat + Vhat, K_1 = Uhat - Vhat,
    F Delta F = U,  U(k,l) = dhat(k^l)          (the full electric Fourier channel, one per sector).
K is symmetric because Vhat vanishes on t13 = 1, and U is symmetric. Hence
    D^3 Lambda = N^-4 Tr(Mh K Mh K Mh K Mh U) = N^-4 sum_e sum_k mhat(k) mhat(k^e) G(k,k^e) H(k^e,k),
    G = K Mh K:  G(k,k^e) = (g * mhat)(k),  g(u) = K_a(u) K_b(u^e),
    H = K Mh U:  H(k^e,k) = (h * mhat)(k),  h(u) = K_b(u^e) dhat(u),
with a = k13, b = a ^ e13 and * the XOR convolution. The reader computes N G and N H as F(F g . F mhat) and
F(F h . F mhat), so it multiplies the band sum by N^-6. This file checks that identity exactly on a 32-state
toy against a direct matrix trace. It also checks the dual second trace D^2 Tr C^2, the kept trace
D Tr(P A^2) and the full Tr(A^2) against position-space formulas.

BINARY LAYOUT (little-endian uint32, no padding): header MAGIC "MRK4", N, NPRIME, NSECTOR = 8, NPROJ, then NPROJ
codes (0 empty, 1 even, 2 fit). Then, per prime in registered order: the prime, mhat mod p (N words); per
sector 0..7: full second trace mod p, dhat mod p (N); per projection in header order: second trace mod p,
kept trace mod p, K_0 mod p (N), K_1 mod p (N).
"""

import argparse
import os
import sys
from array import array
from fractions import Fraction
from math import gcd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "YM-R437"))
import patch_opus as po  # noqa: E402  (declared reuse, see docstring)

LOGN = 14
N = 1 << LOGN
HALF = N >> 1
MAGIC = 0x344B524D                                       # b"MRK4" little-endian
PRIMES = (998244353, 1004535809, 469762049, 167772161, 754974721,
          1224736769, 2013265921, 1811939329, 2113929217, 1000000007,
          1000000009, 1000000033, 1000000087, 1000000093)
BOUND_BITS = 397                                         # R437b ceiling; R444 needs D^3 2^305 < 2^374
REGISTERED_TILT = (15, 11, 11, 0, 11, 0, 0, -11)        # pivot-zero patterns 0, 2, ..., 14
REGISTERED_SCALE = {"empty": 1, "even": 2, "fit": 7141888}
CODE = {"empty": 0, "even": 1, "fit": 2}
R437_TABLE = {"empty": "p0", "even": "plain", "fit": "fit"}
RUNS = {"pilot": (PRIMES[:1], ("empty", "even", "fit")),
        "full": (PRIMES, ("even", "fit"))}
require, note = po.require, po.note


# ----------------------------------------------------------------------------- primes
def is_prime(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            return False
        f += 2
    return True


def check_primes():
    require(len(set(PRIMES)) == len(PRIMES), "registered primes repeat")
    product = 1
    for p in PRIMES:
        require(2 < p < 1 << 31 and is_prime(p), f"{p} is not an odd prime below 2^31")
        product *= p
    require(product > 1 << BOUND_BITS, "prime product does not exceed 2^397")
    require(product > max(REGISTERED_SCALE.values()) ** 3 << 305, "prime product below D^3 2^305")


# ----------------------------------------------------------------------------- projections
def bare_vector(kind, pattern):
    require(0 <= pattern < 16 and pattern & 1 == 0, f"pattern {pattern} is not pivot-zero")
    if kind == "empty":
        return (1, 0) if pattern == 0 else (0, 0)
    if kind == "even":
        return (1, 1)
    h = REGISTERED_TILT[pattern >> 1]
    return (po.TILT_SCALE + h, po.TILT_SCALE - h)


def norm(vector):
    u, v = vector
    return u * u + v * v or 1


def scale(kind):
    D = 1
    for pattern in po.REPS:
        n = norm(bare_vector(kind, pattern))
        D = D // gcd(D, n) * n
    require(D == REGISTERED_SCALE[kind], f"{kind}: lcm scale {D} != registered")
    return D


def scaled_operator(sec, kind, D):
    """B = diag(U) + diag(V) S_w on the 16384-state sector chart, exact integers."""
    U, V = [0] * N, [0] * N
    for i in range(HALF):
        u, v = bare_vector(kind, sec.pats[i])
        n = norm((u, v))
        require(D % n == 0, f"{kind}: D is not divisible by n = {n}")
        e, j = D // n, i + HALF
        U[i], U[j] = e * u * u * sec.d[i], e * v * v * sec.d[j]
        V[i] = V[j] = e * u * v * sec.r[i]
        require(U[i] * U[j] == V[i] * V[i], f"{kind}: pair block {i} is not rank one")
    return U, V


def dual_kernels(U, V, n=N):
    Uh, Vh = po.wht(U), po.wht(V)
    require(not any(Vh[n >> 1:]), "Vhat is nonzero at t_top = 1: w is not the top chart bit")
    return [a + b for a, b in zip(Uh, Vh)], [a - b for a, b in zip(Uh, Vh)]


# ----------------------------------------------------------------------------- dual and position traces
def xconv(fhat, g):
    """Exact XOR convolution f * g given fhat = F f."""
    return po.unwht([a * b for a, b in zip(fhat, po.wht(g))])


def dual_pair(left, right, mhat, fm, n=N):
    """N^-2 Tr(Mh X Mh Y) for symmetric X(k,l) = left[k_top](k^l), Y(k,l) = right[k_top](k^l), fm = F mhat."""
    half, total = n >> 1, 0
    for a in (0, 1):
        x = [p * q for p, q in zip(left[a], right[a])]
        T = po.wht([s * t for s, t in zip(po.wht(x), fm)])           # N (x * mhat)
        total += sum(mhat[k] * T[k] for k in range(a * half, (a + 1) * half))
    require(total % n ** 3 == 0, "dual pairing is not integral")
    return total // n ** 3


def band_trace(K, dh, mh, n):
    """Mirror of the CUDA band kernel: N^-4 Tr(Mh K Mh K Mh K Mh U) = R N^-6."""
    half, fm, R = n >> 1, po.wht(mh), 0
    for e in range(n):
        et = 1 if e & half else 0
        for a in (0, 1):
            left, right = K[a], K[a ^ et]
            G = po.wht([s * t for s, t in zip(po.wht([left[u] * right[u ^ e] for u in range(n)]), fm)])
            H = po.wht([s * t for s, t in zip(po.wht([right[u ^ e] * dh[u] for u in range(n)]), fm)])
            R += sum(mh[k] * mh[k ^ e] * G[k] * H[k] for k in range(a * half, (a + 1) * half))
    require(R % n ** 6 == 0, "toy band sum is not divisible by N^6")
    return R // n ** 6


def matmul(A, B):
    cols = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in A]


def toy_dual_check():
    """Exact check of the 8-factor dual identity, the N^-6 scale and dual_pair on 32 states."""
    n, top = 32, 16
    U = [(7 * x * x + 3 * x + 1) % 11 - 4 for x in range(n)]
    V = [((x % top) * 5 + 2) % 7 - 3 for x in range(n)]          # V(x) = V(x ^ top)
    d = [(3 * x + 1) % 5 + 1 for x in range(n)]
    m = [(x * x + 4) % 9 for x in range(n)]
    B = [[(U[x] if y == x else 0) + (V[x] if y == x ^ top else 0) for y in range(n)] for x in range(n)]
    M = [[m[x ^ y] for y in range(n)] for x in range(n)]
    Dg = [[d[x] if y == x else 0 for y in range(n)] for x in range(n)]
    trace = lambda X: sum(X[i][i] for i in range(n))                # noqa: E731
    P = M
    for X in (B, M, B, M, B, M, Dg):
        P = matmul(P, X)
    direct4 = trace(P)                                                # Tr(M B M B M B M Delta)
    direct2 = trace(matmul(matmul(B, M), matmul(B, M)))
    directk = trace(matmul(matmul(B, M), matmul(Dg, M)))
    mh, dh = po.wht(m), po.wht(d)
    K = dual_kernels(U, V, n)
    fm = po.wht(mh)
    require(band_trace(K, dh, mh, n) == direct4, "toy: dual band trace != direct Tr(MBMBMBM Delta)")
    require(dual_pair(K, K, mh, fm, n) == direct2, "toy: dual second trace != direct")
    require(dual_pair(K, (dh, dh), mh, fm, n) == directk, "toy: dual kept trace != direct")


# ----------------------------------------------------------------------------- geometry
def build():
    lat = po.Lattice().validate()
    w = lat.plaquette_mask(0, (po.X, po.Y))
    patch = sorted(link for link in range(lat.ne) if w >> link & 1)
    require(len(patch) == 4, "patch is not a four-link plaquette")
    po.check_r435_geometry(po.load_r435(), lat, w)
    chart = po.Chart(lat, w, patch[0])
    require(chart.wbit == HALF, "w is not the top chart bit")
    sectors = [po.Sector(lat, chart, s, patch) for s in po.SECTORS]
    require(all(len(sec.d) == N for sec in sectors), "sector dimension is not 16384")
    m = po.magnetic(lat, chart, "interacting")
    mhat = po.wht(m)
    require(mhat[0] == 4 ** len(lat.plaquettes), "mhat(0) != 4^24")
    require(all(x > 0 and x & (x - 1) == 0 for x in mhat), "mhat is not a positive power of two")
    return lat, chart, sectors, m, mhat


def write_words(out, values):
    words = array("I", values)
    require(words.itemsize == 4, "array('I') is not 32-bit on this platform")
    if sys.byteorder != "little":
        words.byteswap()
    out.write(words.tobytes())


def main(argv=None):
    parser = argparse.ArgumentParser(description="YM-R444 independent Fourier dual input emitter")
    parser.add_argument("run", choices=sorted(RUNS))
    parser.add_argument("--check-r437", action="store_true")
    args = parser.parse_args(argv)
    if sys.stdout.isatty():
        note("# refusing to write binary words to a terminal; pipe into mark4_opus")
        return 2
    primes, kinds = RUNS[args.run]
    try:
        check_primes()
        po.self_test_transforms()
        toy_dual_check()
        note("# toy 32-state dual identity: exact")
        lat, chart, sectors, m, mhat = build()
        fit = None
        if args.check_r437:
            fit = po.fit_coupling(lat, chart, sectors, "interacting", None)
            tilt = tuple(fit["H"][P] for P in po.REPS)
            require(tilt == REGISTERED_TILT, f"R437 tilt {tilt} != registered {REGISTERED_TILT}")
        fm = po.wht(mhat)
        m2h = po.wht([x * x for x in m])
        hh = po.wht([m[t] * m[t ^ HALF] for t in range(N)])
        m2wh = po.wht([m[t ^ HALF] ** 2 for t in range(N)])
        blocks = []
        for label, sec in zip(po.SECTORS, sectors):
            dh = po.wht(sec.d)
            electric = (dh, dh)
            m2d, hd = xconv(m2h, sec.d), xconv(hh, sec.d)
            full2 = dual_pair(electric, electric, mhat, fm)
            require(full2 > 0 and full2 == po.dot(sec.d, m2d), f"sector {label}: dual Tr A^2 != position")
            rec = fit["records"][label] if fit else None
            if rec is not None:
                require(full2 == rec["Z2"], f"sector {label}: dual Tr A^2 != R435 Z2")
            note(f"# full2 {label} {full2}")
            chans = []
            for kind in kinds:
                D = scale(kind)
                U, V = scaled_operator(sec, kind, D)
                K = dual_kernels(U, V)
                if kind == "empty":
                    require(K[0] == K[1], "empty projection has V != 0")
                second = dual_pair(K, K, mhat, fm)
                kept = dual_pair(K, electric, mhat, fm)
                pos2 = (po.dot(U, xconv(m2h, U)) + 2 * po.dot(U, xconv(hh, V))
                        + po.dot(V, xconv(m2wh, V)))
                require(second == pos2, f"sector {label} {kind}: dual second trace != position")
                require(kept == po.dot(U, m2d) + po.dot(V, hd),
                        f"sector {label} {kind}: dual kept trace != position")
                require(0 < second <= D * kept <= D * D * full2,
                        f"sector {label} {kind}: trace ordering 0 < D^2TrC^2 <= D^2Tr(PA^2) <= D^2TrA^2 fails")
                if rec is not None:
                    table = po.projector_table(R437_TABLE[kind], fit["H"])
                    hat, kept_r437 = po.repeated_trace(fit, sec, rec, table)
                    require(Fraction(second, D * D) == hat, f"sector {label} {kind}: second != R437")
                    require(Fraction(kept, D) == kept_r437, f"sector {label} {kind}: kept != R437")
                note(f"# second {label} {kind} D={D} {second}")
                note(f"# kept {label} {kind} D={D} {kept}")
                chans.append((second, kept, K))
            blocks.append((full2, dh, chans))
    except po.CheckFailure as err:
        note(f"# check failed: {err}")
        return 2
    out = sys.stdout.buffer
    write_words(out, (MAGIC, N, len(primes), len(po.SECTORS), len(kinds)) + tuple(CODE[k] for k in kinds))
    for p in primes:
        write_words(out, (p,))
        write_words(out, (x % p for x in mhat))
        for full2, dh, chans in blocks:
            write_words(out, (full2 % p,))
            write_words(out, (x % p for x in dh))
            for second, kept, (k0, k1) in chans:
                write_words(out, (second % p, kept % p))
                write_words(out, (x % p for x in k0))
                write_words(out, (x % p for x in k1))
    out.flush()
    note(f"# emitted {args.run}: {len(primes)} prime(s), {len(blocks)} sectors x {len(kinds)} projections")
    return 0


if __name__ == "__main__":
    sys.exit(main())

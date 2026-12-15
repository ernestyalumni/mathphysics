#!/usr/bin/env python3
"""YM-R437b independent dual input emitter (blinded Opus author).

Sources read while writing: YM-R437b/design.md; YM-R435/design-p4.md, dual_opus.cu, emit_dual.py,
integer_opus.py; YM-R437/design.md and the independent YM-R437/patch_opus.py. No primary R437 or
R437b source, output or log was read.

INVOCATION (binary words on stdout only, diagnostics on stderr, nothing written to disk):
  pilot (first prime; empty, even, fit; reader prints 24 rows), about 3.2 MB of input:
      python3 -B emit_patch4_opus.py pilot | "$BUILD/patch4_opus" > pilot.rows
  full (14 primes; even, fit; reader prints 224 rows), about 30.3 MB of input:
      python3 -B emit_patch4_opus.py full  | "$BUILD/patch4_opus" > full.rows
  --check-r437  (optional, slow) recompute the R437 tilt profile and the real-space compressed
                second traces with patch_opus, and require exact agreement with this file's dual
                second trace D^2 Tr C^2 for every emitted sector and projection.

DECLARED REUSE: module patch_opus (sibling YM-R437 evidence directory) for the checked lattice, the
pivot-zero neutral chart (bits 0..12 = complement, bit 13 = w; partner of i < 8192 is i + 8192),
sector states, d_x = 2^(24-|x|), r_x = sqrt(d_x d_{x^w}), patch patterns and the interacting
magnetic kernel m. patch_opus itself loads integer_opus (YM-R435) for a geometry cross-check.

OPERATOR. In one sector Delta = diag(d), M_xy = m(x^y), A = Delta^1/2 M Delta^1/2 (R435 scale).
A projection gives bare vectors f_p = (u, v) on each pair (x, x^w), x pivot-zero, with
n = u^2 + v^2 (n = 1 for a zero vector) and e = D / n. Then
    B = Delta^1/2 (D P) Delta^1/2 = diag(U) + diag(V) S_w,
    U(x) = e u^2 d_x,  U(x^w) = e v^2 d_{x^w},  V(x) = V(x^w) = e u v r_x,
is an integer matrix, rank one on each pair, and D^4 Tr C^4 = Tr((D P A)^4) = Tr((B M)^4).
DUAL. F is the unnormalized Walsh matrix with F^2 = N I and N = 2^14. Then F B F / N = K / N, with
    K(k, l) = Uhat(k^l) + (-1)^{l_13} Vhat(k^l).
Since V(y^w) = V(y), Vhat(t) = 0 whenever t_13 = 1. Hence K(k, l) = K_{k_13}(k^l), where
    K_0 = Uhat + Vhat,  K_1 = Uhat - Vhat   (equal on t_13 = 1, so K is symmetric),
and F M F / N = diag(mhat). Therefore Tr((BM)^4) = N^-4 Tr((K Mh)^4). The reader evaluates
    Tr((K Mh)^4) = sum_e sum_k mhat(k) mhat(k^e) G(k, k^e)^2,  G = K Mh K,
    G(k, k^e) = (g * mhat)(k),  g(u) = K_{k_13}(u) K_{(k^e)_13}(u^e).
This file evaluates the second trace Tr((BM)^2) = N^-2 Tr((K Mh)^2) exactly as a diagnostic.

BINARY LAYOUT (little-endian uint32, no padding): header N, NPRIME, NSECTOR=8, NPROJ, then NPROJ
projection codes (0 empty, 1 even, 2 fit). Then, per prime in registered order: the prime, mhat mod p
(N words), and for sector 0..7 and each projection in header order: K_0 mod p (N), K_1 mod p (N).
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
PRIMES = (998244353, 1004535809, 469762049, 167772161, 754974721,
          1224736769, 2013265921, 1811939329, 2113929217, 1000000007,
          1000000009, 1000000033, 1000000087, 1000000093)
TRACE_BOUND_BITS = 397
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
    require(product > 1 << TRACE_BOUND_BITS, "prime product does not exceed 2^397")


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
        e, j = D // n, i + HALF                          # j is the partner x ^ w
        U[i], U[j] = e * u * u * sec.d[i], e * v * v * sec.d[j]
        V[i] = V[j] = e * u * v * sec.r[i]
        require(U[i] * U[j] == V[i] * V[i], f"{kind}: pair block {i} is not rank one")
    return U, V


def dual_kernels(U, V):
    Uh, Vh = po.wht(U), po.wht(V)
    require(not any(Vh[HALF:]), "Vhat is nonzero at t_13 = 1: w is not chart bit 13")
    return [a + b for a, b in zip(Uh, Vh)], [a - b for a, b in zip(Uh, Vh)]


def second_trace(kernels, mhat, fm):
    """Tr((BM)^2) = N^-2 sum_k mhat(k) sum_j K_{k_13}(k^j)^2 mhat(j); fm = F mhat = N m."""
    total = 0
    for a, K in enumerate(kernels):
        T = po.wht([x * y for x, y in zip(po.wht([k * k for k in K]), fm)])  # N (K_a^2 * mhat)
        lo = a * HALF
        total += sum(mhat[k] * T[k] for k in range(lo, lo + HALF))
    require(total % N ** 3 == 0, "dual second trace is not integral")
    return total // N ** 3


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
    return lat, chart, sectors, mhat


def write_words(out, values):
    words = array("I", values)
    require(words.itemsize == 4, "array('I') is not 32-bit on this platform")
    if sys.byteorder != "little":
        words.byteswap()
    out.write(words.tobytes())


def main(argv=None):
    parser = argparse.ArgumentParser(description="YM-R437b independent dual input emitter")
    parser.add_argument("run", choices=sorted(RUNS))
    parser.add_argument("--check-r437", action="store_true")
    args = parser.parse_args(argv)
    if sys.stdout.isatty():
        note("# refusing to write binary words to a terminal; pipe into patch4_opus")
        return 2
    primes, kinds = RUNS[args.run]
    try:
        check_primes()
        lat, chart, sectors, mhat = build()
        fit = None
        if args.check_r437:
            fit = po.fit_coupling(lat, chart, sectors, "interacting", None)
            tilt = tuple(fit["H"][P] for P in po.REPS)
            require(tilt == REGISTERED_TILT, f"R437 tilt {tilt} != registered {REGISTERED_TILT}")
        fm = po.wht(mhat)
        channels = []
        for label, sec in zip(po.SECTORS, sectors):
            for kind in kinds:
                D = scale(kind)
                kernels = dual_kernels(*scaled_operator(sec, kind, D))
                if kind == "empty":
                    require(kernels[0] == kernels[1], "empty projection has V != 0")
                z2 = second_trace(kernels, mhat, fm)
                require(z2 > 0, f"sector {label} {kind}: second trace is not positive")
                if fit:
                    rec = fit["records"][label]
                    table = po.projector_table(R437_TABLE[kind], fit["H"])
                    hat, _ = po.repeated_trace(fit, sec, rec, table)
                    require(Fraction(z2, D * D) == hat,
                            f"sector {label} {kind}: dual second trace != R437 compressed trace")
                    require(z2 <= D * D * rec["Z2"], f"sector {label} {kind}: above D^2 Z2")
                note(f"# second {label} {kind} D={D} {z2}")
                channels.append(kernels)
    except po.CheckFailure as err:
        note(f"# check failed: {err}")
        return 2
    out = sys.stdout.buffer
    write_words(out, (N, len(primes), len(po.SECTORS), len(kinds)) + tuple(CODE[k] for k in kinds))
    for p in primes:
        write_words(out, (p,))
        write_words(out, (x % p for x in mhat))
        for k0, k1 in channels:
            write_words(out, (x % p for x in k0))
            write_words(out, (x % p for x in k1))
    out.flush()
    note(f"# emitted {args.run}: {len(primes)} prime(s), {len(channels)} channels")
    return 0


if __name__ == "__main__":
    sys.exit(main())

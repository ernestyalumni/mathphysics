#!/usr/bin/env python3
"""Independent CPU reader: SU(2) Haar character disk convolutions and block response R(beta).

Definitions (Wilson weight exp(beta*x), x = cos(theta); U ~ diag(e^{i theta}, e^{-i theta})):
    a_n(beta) = 2 I_{n+1}(beta) / beta,   d_n = n + 1,
    chi_n(theta) = sin((n+1) theta) / sin(theta) = U_n(cos theta)   (Chebyshev U),
    exp(beta cos theta) = sum_n d_n a_n chi_n,
    A_m = sum_n d_n a_n^m chi_n          (m-fold Haar convolution of the weight),
    Z   = sum_n d_n^2 a_n^6,   Var = Z''/Z - (Z'/Z)^2        (' = d/dbeta),
    D_m = (1/Z) int dHaar A_{6-m} (A_m'' - A_m'^2 / A_m),    m = 2, 3,
    R   = (3 D2 + 4 D3) / Var,
    norm2 = |int dHaar A2 A4 / Z - 1|,   norm3 = |int dHaar A3^2 / Z - 1|.
Haar class measure on [0, pi]: (2/pi) sin^2(theta) dtheta.

Method
  * Coefficients: exact rational partial sums (fractions.Fraction) of the power series
        a_n(beta) = sum_k (beta/2)^(2k+n) / (k! (k+n+1)!),
    differentiated term by term, with a rigorous geometric bound on the omitted terms.
    The float beta is converted exactly (binary value) to a Fraction.  At beta = 0 the
    values are exact, with no limits taken.
  * Independent cross-check of coefficients (beta > 0): scipy.special.iv / ivp.
  * Characters: Chebyshev-U three-term recurrence (no division by sin theta).
  * Integrals: scipy.integrate.quad on [0, pi]; cross-checks: Gauss-Legendre quadrature
    and character cutoff N = 64 vs N = 48.
  * Finite support: characters n = 0..N; the omitted modes are bounded using
    |chi_n| <= d_n on n = N+1..N+extra (estimate; beyond that a_n <= x^n e^{x^2}/(n+1)!).

Strict gates (exit code 2 on failure)
  * Z > 0, Var > 0, A_2(theta) > 0 and A_3(theta) > 0 at every evaluation point.
  * Series tail ratio < 1.
  * beta = 0 coefficients exactly: a0 = 1, a0'' = 1/4, a1' = 1/4, a2'' = 1/12, every other
    a_n, a_n', a_n'' zero.
  * beta = 0 outputs (hand derivation: Z = 1, Z' = 0, Z'' = 6/4; A_m = 1, A_m' = 0,
    A_2'' = 1/2 + chi_1/4, A_3'' = 3/4):  Var = 3/2 exactly, D2 = 1/2, D3 = 3/4, R = 3.
  * norm2, norm3 <= --norm-tol;  Bessel cross-check <= --bessel-tol.
Any Python warning (including scipy IntegrationWarning) is recorded and reported (exit 3).
Floating-point divide/overflow/invalid raise; underflow (tiny high-n coefficients) is ignored.

Outputs: CSV beta,Z,var,D2,D3,R,norm2,norm3 to stdout (or --out); diagnostics CSV to stderr
(or --diag).
"""

import argparse
import csv
import hashlib
import math
import sys
import warnings
from fractions import Fraction

import numpy as np
import scipy
from scipy import integrate, special

BETAS = (0.0, 0.01, 0.05, 0.1, 0.5, 1.0, 2.3898, 3.0, 4.0)
TWO_OVER_PI = 2.0 / math.pi
KEYS = ("norm2", "norm3", "D2", "D3")


class GateError(RuntimeError):
    """A strict gate failed (non-positive denominator, invalid tail bound, ...)."""


# --------------------------------------------------------------------------- coefficients
def series_a(n, beta, kmax):
    """Exact rational partial sums (k = 0..kmax) of a_n, a_n', a_n'' at beta >= 0.

    a_n = sum_k c_k x^p, x = beta/2, p = 2k+n, c_k = 1/(k! (k+n+1)!).
    d/dbeta x^p = (p/2) x^(p-1);  d^2/dbeta^2 x^p = p(p-1)/4 x^(p-2).
    Returns (a, a1, a2, (t0, t1, t2)); t_j rigorously bounds the omitted terms k > kmax of the
    j-th derivative series (all terms are non-negative for beta >= 0).
    """
    if kmax < 1:
        raise ValueError("kmax must be >= 1")
    if beta < 0:
        raise ValueError("beta must be >= 0")
    x = Fraction(beta) / 2
    c = Fraction(1, math.factorial(n + 1))  # c_0
    a = Fraction(0)
    a1 = Fraction(0)
    a2 = Fraction(0)
    for k in range(kmax + 1):
        p = 2 * k + n
        a += c * x ** p
        if p >= 1:
            a1 += c * Fraction(p, 2) * x ** (p - 1)
        if p >= 2:
            a2 += c * Fraction(p * (p - 1), 4) * x ** (p - 2)
        c /= (k + 1) * (k + n + 2)  # c_{k+1} = c_k / ((k+1)(k+n+2))
    # c is now c_{kmax+1}: first omitted term, then a geometric bound.
    k = kmax + 1
    p = 2 * k + n  # >= 4
    first = (
        c * x ** p,
        c * Fraction(p, 2) * x ** (p - 1),
        c * Fraction(p * (p - 1), 4) * x ** (p - 2),
    )
    # Ratio of consecutive omitted terms (k -> k+1, p -> p+2), largest for the second
    # derivative and decreasing in k, so its value at k = kmax+1 bounds every later ratio.
    r = x * x / ((k + 1) * (k + n + 2)) * Fraction((p + 2) * (p + 1), p * (p - 1))
    if r >= 1:
        raise GateError(f"series tail ratio {float(r)} >= 1 (n={n}, beta={beta}); raise kmax")
    tail = tuple(t / (1 - r) for t in first)
    return a, a1, a2, tail


def beta0_coefficient_gates(coeffs):
    expect = {
        (0, 0): Fraction(1),
        (0, 2): Fraction(1, 4),
        (1, 1): Fraction(1, 4),
        (2, 2): Fraction(1, 12),
    }
    fails = []
    for n, c in enumerate(coeffs):
        for j in range(3):
            want = expect.get((n, j), Fraction(0))
            if c[j] != want:
                fails.append(f"beta=0 coefficient gate: a_{n}^({j}) = {c[j]} != {want}")
    return fails


def bessel_crosscheck(coeffs, beta, N):
    """Max relative difference between series coefficients and SciPy Bessel forms (beta > 0)."""
    if beta == 0.0:
        return float("nan")
    worst = 0.0
    for n in range(N + 1):
        v = n + 1
        i0 = special.iv(v, beta)
        i1 = special.ivp(v, beta, 1)
        i2 = special.ivp(v, beta, 2)
        b = (
            2.0 * i0 / beta,
            2.0 * i1 / beta - 2.0 * i0 / beta ** 2,
            2.0 * i2 / beta - 4.0 * i1 / beta ** 2 + 4.0 * i0 / beta ** 3,
        )
        for j in range(3):
            s = float(coeffs[n][j])
            if abs(s) > 1e-200:
                worst = max(worst, abs(b[j] - s) / abs(s))
    return worst


# --------------------------------------------------------------------------- characters
def cheb_U(x, N):
    """U_0..U_N at x (scalar or array): chi_n(theta) = U_n(cos theta)."""
    x = np.asarray(x, dtype=float)
    U = np.empty((N + 1,) + x.shape)
    U[0] = 1.0
    if N >= 1:
        U[1] = 2.0 * x
    for n in range(1, N):
        U[n + 1] = 2.0 * x * U[n] - U[n - 1]
    return U


def char_coeffs(m, d, a, a1, a2):
    """Character coefficients of A_m, A_m', A_m'' (each includes the factor d_n). m >= 2.

    numpy gives 0.0**0 = 1.0, which is the correct value of a^(m-2) at a = 0 for m = 2.
    """
    c0 = d * a ** m
    c1 = d * (m * a ** (m - 1) * a1)
    c2 = d * (m * (m - 1) * a ** (m - 2) * a1 ** 2 + m * a ** (m - 1) * a2)
    return c0, c1, c2


def floats(coeffs, lo, hi, j):
    return np.array([float(c[j]) for c in coeffs[lo:hi]], dtype=float)


class Disk:
    def __init__(self, beta, coeffs, N):
        self.beta = beta
        self.N = N
        a = floats(coeffs, 0, N + 1, 0)
        a1 = floats(coeffs, 0, N + 1, 1)
        a2 = floats(coeffs, 0, N + 1, 2)
        d = np.arange(1, N + 2, dtype=float)
        self.c2 = char_coeffs(2, d, a, a1, a2)
        self.c3 = char_coeffs(3, d, a, a1, a2)
        self.c4 = char_coeffs(4, d, a, a1, a2)[0]
        dd = d * d
        self.Z = float(np.sum(dd * a ** 6))
        self.Z1 = float(np.sum(dd * 6.0 * a ** 5 * a1))
        self.Z2 = float(np.sum(dd * (30.0 * a ** 4 * a1 ** 2 + 6.0 * a ** 5 * a2)))
        self.minA = {2: math.inf, 3: math.inf}
        self.neval = 0

    def fields(self, theta):
        th = np.asarray(theta, dtype=float)
        U = cheb_U(np.cos(th), self.N)
        A2, A2p, A2pp = (c @ U for c in self.c2)
        A3, A3p, A3pp = (c @ U for c in self.c3)
        A4 = self.c4 @ U
        for m, A in ((2, A2), (3, A3)):
            amin = float(np.min(A))
            if not amin > 0.0:  # also catches NaN
                raise GateError(f"A_{m}(theta) = {amin} <= 0 (beta={self.beta}, N={self.N})")
            self.minA[m] = min(self.minA[m], amin)
        w = TWO_OVER_PI * np.sin(th) ** 2
        self.neval += th.size
        return {
            "norm2": A2 * A4 * w,
            "norm3": A3 * A3 * w,
            "D2": A4 * (A2pp - A2p * A2p / A2) * w,
            "D3": A3 * (A3pp - A3p * A3p / A3) * w,
        }


def integrate_quad(disk, epsabs, epsrel, limit):
    vals, errs = {}, {}
    for key in KEYS:
        def f(t, key=key):
            return float(disk.fields(t)[key])
        val, err = integrate.quad(f, 0.0, math.pi, epsabs=epsabs, epsrel=epsrel, limit=limit)
        vals[key], errs[key] = val, err
    return vals, errs


def integrate_gl(disk, M):
    xg, wg = np.polynomial.legendre.leggauss(M)
    th = 0.5 * math.pi * (xg + 1.0)
    wt = 0.5 * math.pi * wg
    F = disk.fields(th)
    return {k: float(wt @ F[k]) for k in KEYS}


def reduce(disk, I):
    Z = disk.Z
    if not Z > 0.0:
        raise GateError(f"Z = {Z} <= 0 (beta={disk.beta}, N={disk.N})")
    var = disk.Z2 / Z - (disk.Z1 / Z) ** 2
    if not var > 0.0:
        raise GateError(f"Var = {var} <= 0 (beta={disk.beta}, N={disk.N})")
    D2 = I["D2"] / Z
    D3 = I["D3"] / Z
    return {
        "Z": Z,
        "var": var,
        "D2": D2,
        "D3": D3,
        "R": (3.0 * D2 + 4.0 * D3) / var,
        "norm2": abs(I["norm2"] / Z - 1.0),
        "norm3": abs(I["norm3"] / Z - 1.0),
    }


def char_tail_estimate(coeffs, N, nmax):
    """sum_{n=N+1..nmax} d_n |c_n| over A_m, A_m', A_m'' (m = 2, 3, 4); |chi_n| <= d_n."""
    if nmax <= N:
        return float("nan")
    a = floats(coeffs, N + 1, nmax + 1, 0)
    a1 = floats(coeffs, N + 1, nmax + 1, 1)
    a2 = floats(coeffs, N + 1, nmax + 1, 2)
    d = np.arange(N + 2, nmax + 2, dtype=float)
    worst = 0.0
    for m in (2, 3, 4):
        for c in char_coeffs(m, d, a, a1, a2):
            worst = max(worst, float(np.sum(d * np.abs(c))))
    return worst


# --------------------------------------------------------------------------- driver
def fmt(v):
    return f"{v:.17g}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cutoff", type=int, default=64, help="character cutoff N (primary)")
    ap.add_argument("--cutoff-check", type=int, default=48, help="cross-check cutoff")
    ap.add_argument("--kmax", type=int, default=40, help="power-series terms k = 0..kmax")
    ap.add_argument("--char-tail-extra", type=int, default=40)
    ap.add_argument("--epsabs", type=float, default=1e-14)
    ap.add_argument("--epsrel", type=float, default=1e-12)
    ap.add_argument("--limit", type=int, default=200)
    ap.add_argument("--gl-nodes", type=int, default=256)
    ap.add_argument("--norm-tol", type=float, default=1e-9)
    ap.add_argument("--beta0-tol", type=float, default=1e-12)
    ap.add_argument("--bessel-tol", type=float, default=1e-6)
    ap.add_argument("--out", default=None, help="CSV output path (default stdout)")
    ap.add_argument("--diag", default=None, help="diagnostics CSV path (default stderr)")
    args = ap.parse_args(argv)

    with open(__file__, "rb") as fh:
        src_sha = hashlib.sha256(fh.read()).hexdigest()

    N, Nc = args.cutoff, args.cutoff_check
    nmax = max(N, Nc) + args.char_tail_extra
    rows, diags, fails = [], [], []
    fatal = None

    with warnings.catch_warnings(record=True) as caught, \
            np.errstate(divide="raise", over="raise", invalid="raise", under="ignore"):
        warnings.simplefilter("always")
        try:
            for beta in BETAS:
                coeffs = [series_a(n, beta, args.kmax) for n in range(nmax + 1)]
                if beta == 0.0:
                    fails += beta0_coefficient_gates(coeffs)
                series_tail = max(float(t) for c in coeffs[: N + 1] for t in c[3])
                bes = bessel_crosscheck(coeffs, beta, N)
                if beta > 0.0 and not bes <= args.bessel_tol:
                    fails.append(f"beta={beta}: Bessel cross-check {bes} > {args.bessel_tol}")

                disk = Disk(beta, coeffs, N)
                Iq, Ierr = integrate_quad(disk, args.epsabs, args.epsrel, args.limit)
                res = reduce(disk, Iq)
                res_gl = reduce(disk, integrate_gl(disk, args.gl_nodes))

                disk_c = Disk(beta, coeffs, Nc)
                res_c = reduce(disk_c, integrate_quad(disk_c, args.epsabs, args.epsrel,
                                                      args.limit)[0])

                for key in ("norm2", "norm3"):
                    if not res[key] <= args.norm_tol:
                        fails.append(f"beta={beta}: {key} = {res[key]} > {args.norm_tol}")
                if beta == 0.0:
                    if res["var"] != 1.5:
                        fails.append(f"beta=0: Var = {res['var']!r} != 1.5 exactly")
                    for key, want in (("D2", 0.5), ("D3", 0.75), ("R", 3.0)):
                        if not abs(res[key] - want) <= args.beta0_tol:
                            fails.append(f"beta=0: {key} = {res[key]!r}, expected {want}")

                rows.append([beta] + [res[k] for k in ("Z", "var", "D2", "D3", "R",
                                                       "norm2", "norm3")])
                diags.append({
                    "beta": beta,
                    "N": N,
                    "N_check": Nc,
                    "kmax": args.kmax,
                    "series_tail_bound_max": series_tail,
                    "bessel_maxrel": bes,
                    "char_tail_est": char_tail_estimate(coeffs, N, nmax),
                    "Zp": disk.Z1,
                    "Zpp": disk.Z2,
                    "minA2": disk.minA[2],
                    "minA3": disk.minA[3],
                    "quad_abserr_max": max(Ierr.values()),
                    "quad_evals": disk.neval,
                    "dR_gl": abs(res["R"] - res_gl["R"]),
                    "dD2_gl": abs(res["D2"] - res_gl["D2"]),
                    "dD3_gl": abs(res["D3"] - res_gl["D3"]),
                    "dR_cutoff": abs(res["R"] - res_c["R"]),
                    "dD2_cutoff": abs(res["D2"] - res_c["D2"]),
                    "dD3_cutoff": abs(res["D3"] - res_c["D3"]),
                    "dZ_cutoff": abs(res["Z"] - res_c["Z"]),
                })
        except (GateError, FloatingPointError) as exc:
            fatal = f"{type(exc).__name__}: {exc}"
        recorded = list(caught)

    out = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        w = csv.writer(out)
        w.writerow(["beta", "Z", "var", "D2", "D3", "R", "norm2", "norm3"])
        for r in rows:
            w.writerow([fmt(v) for v in r])
    finally:
        if args.out:
            out.close()

    dg = open(args.diag, "w", newline="") if args.diag else sys.stderr
    try:
        dg.write(f"# source_sha256={src_sha} python={sys.version.split()[0]} "
                 f"numpy={np.__version__} scipy={scipy.__version__}\n")
        if diags:
            w = csv.DictWriter(dg, fieldnames=list(diags[0].keys()))
            w.writeheader()
            for d in diags:
                w.writerow({k: (fmt(v) if isinstance(v, float) else v) for k, v in d.items()})
        dg.write(f"# warnings={len(recorded)} gate_failures={len(fails)} "
                 f"fatal={'yes' if fatal else 'no'}\n")
        for rec in recorded:
            dg.write(f"# WARNING {rec.category.__name__}: {rec.message} "
                     f"({rec.filename}:{rec.lineno})\n")
        for f in fails:
            dg.write(f"# GATE FAIL {f}\n")
        if fatal:
            dg.write(f"# FATAL {fatal}\n")
    finally:
        if args.diag:
            dg.close()

    if fatal or fails:
        return 2
    if recorded:
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""YM-R702 calibration: sharp-cutoff Gaussian cMERA for the free massive scalar in 1+1 dimensions.

Reproduces, on the CPU with numpy only, the variational Gaussian cMERA of
Nozaki, Ryu and Takayanagi (arXiv:1208.3469, Sec. 3, Eqs. (26), (33), (38)-(43)):
reference state (sqrt(M) phi + i pi / sqrt(M)) |Omega> = 0 with M = sqrt(Lambda^2 + m^2),
sharp cutoff Gamma(x) = theta(1 - |x|), entangler strength chi(u). The resulting
Gaussian state has <phi_k phi_-k> = exp(-2 f(k)) / (2 M) with
f(k) = -int_{log(|k|/Lambda)}^0 chi(s) ds for |k| < Lambda and f(k) = 0 above.

Checks (units m = 1):
  A. the closed-form optimum chi(u) of Eq. (43) integrates to f = (1/2) log(eps_k / M);
  B. a convex Newton minimisation over piecewise-constant chi recovers the optimum,
     with the energy excess over the exact vacuum (modes |k| < Lambda) tending to zero;
  C. equal-time two-point function <phi(0) phi(x)> of the cMERA against the exact
     K_0(m x) / (2 pi), each computed by two independent quadratures;
  D. energy density excess of the modes above Lambda inside a hard regulator K
     (quadrature against closed form);
  E. log-fidelity density between the cMERA and the exact vacuum inside K.

Nothing here concerns Yang-Mills; it calibrates continuum tensor-network machinery
against an exactly solvable model. Run:  python3 gaussian_cmera.py [--check]
"""
import math
import os
import sys

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from numpy.polynomial.legendre import leggauss  # noqa: E402

MASS = 1.0
LAMBDA = 10.0
S_IR = -8.0
EULER_GAMMA = 0.57721566490153286061


def eps(k, m=MASS):
    return np.sqrt(np.asarray(k, dtype=float) ** 2 + m * m)


def big_m(lam=LAMBDA, m=MASS):
    return math.sqrt(lam * lam + m * m)


def chi_opt(u, lam=LAMBDA, m=MASS):
    """Eq. (43) of arXiv:1208.3469."""
    e2u = np.exp(2.0 * np.asarray(u, dtype=float))
    return 0.5 * e2u / (e2u + (m / lam) ** 2)


_LEG = {}


def _leg(n):
    if n not in _LEG:
        _LEG[n] = leggauss(n)
    return _LEG[n]


def gauss(a, b, n, panel=32):
    """Composite Gauss-Legendre: ceil(n/panel) equal panels of a cached rule (one panel if n <= panel)."""
    if n <= panel:
        x, w = _leg(n)
        return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w
    npan = -(-n // panel)
    x, w = _leg(panel)
    edges = np.linspace(a, b, npan + 1)
    lo, hi = edges[:-1, None], edges[1:, None]
    return (0.5 * (hi - lo) * x + 0.5 * (hi + lo)).ravel(), (0.5 * (hi - lo) * w).ravel()


# ---------------------------------------------------------------- A
def f_quadrature(k, lam=LAMBDA, m=MASS, n=400):
    s0 = math.log(k / lam)
    s, w = gauss(s0, 0.0, n)
    return -float(np.dot(w, chi_opt(s, lam, m)))


def f_closed(k, lam=LAMBDA, m=MASS):
    return 0.5 * math.log(float(eps(k, m)) / big_m(lam, m))


def part_a(lam=LAMBDA, m=MASS):
    ks = [1e-3, 0.1, 0.5, 1.0, 2.0, 5.0, 9.0, 9.99]
    return max(abs(f_quadrature(k, lam, m) - f_closed(k, lam, m)) for k in ks)


# ---------------------------------------------------------------- B
def _nodes(nbins, lam, m, s_ir=S_IR, nq=24):
    """Quadrature nodes in k on (0, Lambda) and the linear map chi -> f at each node."""
    h = -s_ir / nbins
    edges = s_ir + h * np.arange(nbins + 1)
    ks, ws, rows = [], [], []
    xs, xw = _leg(nq)
    for i in range(nbins):
        a, b = edges[i], edges[i + 1]
        s = 0.5 * (b - a) * xs + 0.5 * (b + a)
        w = 0.5 * (b - a) * xw
        k = lam * np.exp(s)
        for sj, kj, wj in zip(s, k, w):
            row = np.zeros(nbins)
            row[i + 1:] = h
            row[i] = b - sj
            ks.append(kj)
            ws.append(wj * kj)  # dk = k ds
            rows.append(-row)
    kir, wir = gauss(0.0, lam * math.exp(s_ir), nq)
    for kj, wj in zip(kir, wir):
        ks.append(kj)
        ws.append(wj)
        rows.append(-h * np.ones(nbins))
    return np.array(ks), np.array(ws), np.array(rows), edges


def energy_excess(f, k, w, lam=LAMBDA, m=MASS):
    """(1/pi) int_0^Lambda dk (1/4)[M e^{2f} + eps^2 e^{-2f}/M - 2 eps]  (both signs of k)."""
    mm = big_m(lam, m)
    e = eps(k, m)
    g = 0.25 * (mm * np.exp(2 * f) + e * e * np.exp(-2 * f) / mm - 2 * e)
    return float(np.dot(w, g)) / math.pi


def optimise(nbins, lam=LAMBDA, m=MASS, tol=1e-15, maxit=100):
    k, w, a, edges = _nodes(nbins, lam, m)
    mm = big_m(lam, m)
    e = eps(k, m)
    chi = np.zeros(nbins)

    def value(c):
        return energy_excess(a @ c, k, w, lam, m)

    val = value(chi)
    for _ in range(maxit):
        f = a @ chi
        g1 = 0.5 * (mm * np.exp(2 * f) - e * e * np.exp(-2 * f) / mm)
        g2 = mm * np.exp(2 * f) + e * e * np.exp(-2 * f) / mm
        grad = a.T @ (w * g1) / math.pi
        hess = a.T @ ((w * g2)[:, None] * a) / math.pi
        step = np.linalg.solve(hess, -grad)
        t = 1.0
        while t > 1e-12:
            trial = chi + t * step
            tv = value(trial)
            if tv <= val:
                break
            t *= 0.5
        chi, dv, val = trial, val - tv, tv
        if float(np.max(np.abs(t * step))) < 1e-13 or dv <= tol * max(val, 1e-300):
            break
    exact_bin_avg = np.array([chi_integral(edges[i], edges[i + 1], lam, m) / (edges[i + 1] - edges[i])
                              for i in range(nbins)])
    return val, chi, exact_bin_avg


def chi_integral(a, b, lam=LAMBDA, m=MASS):
    """Closed form of int_a^b chi_opt(s) ds = (1/4) log((e^{2b} + r^2) / (e^{2a} + r^2)), r = m/Lambda."""
    r2 = (m / lam) ** 2
    return 0.25 * math.log((math.exp(2 * b) + r2) / (math.exp(2 * a) + r2))


def exact_chi_excess(nbins=64, lam=LAMBDA, m=MASS):
    """Energy excess of the closed-form optimum on the same quadrature (should vanish up to the IR tail)."""
    k, w, _, _ = _nodes(nbins, lam, m)
    kir = lam * math.exp(S_IR)
    f = np.array([-chi_integral(math.log(x / lam), 0.0, lam, m) if x > kir else -chi_integral(S_IR, 0.0, lam, m)
                  for x in k])
    return energy_excess(f, k, w, lam, m)


def low_mode_energy(lam=LAMBDA, m=MASS):
    """Exact vacuum energy density of modes |k| < Lambda: (1/2pi) int_{-L}^{L} eps/2 dk."""
    return (lam * big_m(lam, m) + m * m * math.asinh(lam / m)) / (4 * math.pi)


# ---------------------------------------------------------------- C
def k0_integral(z, n=4000):
    """K_0(z) = int_0^inf exp(-z cosh t) dt."""
    tmax = math.acosh(max(1.0, 60.0 / z)) + 1.0
    t, w = gauss(0.0, tmax, n)
    return float(np.dot(w, np.exp(-z * np.cosh(t))))


def k0_series(z, terms=80):
    """K_0(z) = -(ln(z/2)+gamma) I_0(z) + sum_k (z^2/4)^k / (k!)^2 H_k."""
    q = z * z / 4.0
    term, i0, s, h = 1.0, 1.0, 0.0, 0.0
    for kk in range(1, terms):
        term *= q / (kk * kk)
        h += 1.0 / kk
        i0 += term
        s += term * h
    return -(math.log(z / 2.0) + EULER_GAMMA) * i0 + s


def k0_asymptotic(z, terms=30):
    """K_0(z) ~ sqrt(pi/2z) e^{-z} sum_k a_k / z^k, a_k = prod_{j<=k} (-(2j-1)^2) / (k! 8^k); stop at the smallest term."""
    total, term = 1.0, 1.0
    for kk in range(1, terms):
        nxt = term * (-(2 * kk - 1) ** 2) / (kk * 8.0 * z)
        if abs(nxt) > abs(term):
            break
        term = nxt
        total += term
    return math.sqrt(math.pi / (2 * z)) * math.exp(-z) * total


def g_exact(x, m=MASS, method="integral"):
    """K_0(m x)/(2 pi). Second method: power series for m x <= 4, asymptotic series above."""
    z = m * x
    if method == "integral":
        val = k0_integral(z)
    else:
        val = k0_series(z) if z <= 4.0 else k0_asymptotic(z)
    return val / (2 * math.pi)


def g_cmera(x, lam=LAMBDA, m=MASS, method="k"):
    """<phi(0)phi(x)>, x > 0: (1/2pi) int_0^Lambda cos(kx)/eps dk - sin(Lambda x)/(2 pi M x)."""
    mm = big_m(lam, m)
    if method == "k":
        k, w = gauss(0.0, lam, 4000)
        low = float(np.dot(w, np.cos(k * x) / eps(k, m)))
    else:  # k = m sinh t
        t, w = gauss(0.0, math.asinh(lam / m), 4000)
        low = float(np.dot(w, np.cos(m * x * np.sinh(t))))
    return low / (2 * math.pi) - math.sin(lam * x) / (2 * math.pi * mm * x)


def tail_prediction(x, lam=LAMBDA, m=MASS):
    """Leading large-x term of G_cMERA - G_exact by two integrations by parts: -cos(Lambda x) Lambda / (2 pi x^2 M^3)."""
    mm = big_m(lam, m)
    return -math.cos(lam * x) * lam / (2 * math.pi * x * x * mm ** 3)


# ---------------------------------------------------------------- D
def uv_excess_quad(kcut, lam=LAMBDA, m=MASS, n=4000):
    mm = big_m(lam, m)
    k, w = gauss(lam, kcut, n)
    return float(np.dot(w, (eps(k, m) - mm) ** 2)) / (4 * math.pi * mm)


def uv_excess_closed(kcut, lam=LAMBDA, m=MASS):
    mm = big_m(lam, m)

    def prim(k):
        e = math.sqrt(k * k + m * m)
        return k ** 3 / 3 + (m * m + mm * mm) * k - mm * (k * e + m * m * math.asinh(k / m))

    return (prim(kcut) - prim(lam)) / (4 * math.pi * mm)


# ---------------------------------------------------------------- E
def log_fidelity_density(kcut, lam=LAMBDA, m=MASS, n=4000, substitution=False):
    """-(1/L) log|<cMERA|vac>| = (1/2pi) int_Lambda^K -log(2 sqrt(a b)/(a+b)) dk, a = eps, b = M."""
    mm = big_m(lam, m)
    if substitution:  # k = Lambda e^s
        s, w = gauss(0.0, math.log(kcut / lam), n)
        k = lam * np.exp(s)
        w = w * k
    else:
        k, w = gauss(lam, kcut, n)
    a = eps(k, m)
    return float(np.dot(w, -np.log(2 * np.sqrt(a * mm) / (a + mm)))) / (2 * math.pi)


# ---------------------------------------------------------------- report
def run(lam=LAMBDA, m=MASS):
    out = {}
    out["A"] = part_a(lam, m)
    out["B_exact"] = exact_chi_excess(64, lam, m)
    out["E_low"] = low_mode_energy(lam, m)
    out["B"] = []
    for nb in (2, 4, 8, 16, 32, 64):
        val, chi, avg = optimise(nb, lam, m)
        out["B"].append((nb, val, float(np.max(np.abs(chi - avg)))))
    out["C"] = []
    for x in (0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
        ge1, ge2 = g_exact(x, m, "integral"), g_exact(x, m, "series")
        gc1, gc2 = g_cmera(x, lam, m, "k"), g_cmera(x, lam, m, "t")
        out["C"].append((x, ge1, ge2, gc1, gc2, tail_prediction(x, lam, m)))
    out["D"] = [(K, uv_excess_quad(K, lam, m), uv_excess_closed(K, lam, m)) for K in (2 * lam, 4 * lam, 8 * lam)]
    out["E"] = [(K, log_fidelity_density(K, lam, m), log_fidelity_density(K, lam, m, substitution=True))
                for K in (2 * lam, 10 * lam, 100 * lam)]
    return out


def report(out, lam=LAMBDA, m=MASS):
    print("YM-R702 Gaussian cMERA calibration, free scalar in 1+1D, m = %g, Lambda = %g, M = %.12f"
          % (m, lam, big_m(lam, m)))
    print("A. max |f_quadrature - (1/2)log(eps/M)| over 8 momenta: %.3e" % out["A"])
    print("B. energy excess over exact vacuum, modes |k| < Lambda (exact low-mode energy %.12f)" % out["E_low"])
    print("   closed-form chi on the same quadrature: %.3e" % out["B_exact"])
    for nb, val, dchi in out["B"]:
        print("   bins %3d  excess %.6e  relative %.3e  max|chi_opt - bin avg of Eq.(43)| %.3e"
              % (nb, val, val / out["E_low"], dchi))
    print("C. <phi(0)phi(x)>: exact (cosh integral, series/asymptotic) vs cMERA (k grid, sinh grid);")
    print("   tail = leading large-x prediction -cos(Lambda x) Lambda / (2 pi x^2 M^3) for the difference")
    for x, ge1, ge2, gc1, gc2, tp in out["C"]:
        print("   x = %4.1f  exact %.9e %.9e  cMERA %.9e %.9e  diff %+.4e  tail %+.4e  rel.diff %+.4e"
              % (x, ge1, ge2, gc1, gc2, gc1 - ge1, tp, (gc1 - ge1) / ge1))
    print("D. UV energy excess of modes Lambda < |k| < K (quadrature, closed form)")
    for K, q, c in out["D"]:
        print("   K = %5.0f  %.10f  %.10f" % (K, q, c))
    print("E. log-fidelity density -(1/L) log|<cMERA|vac>| with regulator K (two grids)")
    for K, a, b in out["E"]:
        print("   K = %6.0f  %.10f  %.10f" % (K, a, b))


def check(out):
    ok = out["A"] < 1e-12 and abs(out["B_exact"]) < 1e-9
    vals = [v for _, v, _ in out["B"]]
    ok &= all(v >= -1e-14 for v in vals)
    ok &= all(vals[i + 1] < vals[i] for i in range(len(vals) - 1))
    ok &= vals[-1] / out["E_low"] < 1e-6
    for x, ge1, ge2, gc1, gc2, _ in out["C"]:
        ok &= abs(ge1 - ge2) < 1e-10 * max(1.0, ge1) + 1e-6 * ge1 and abs(gc1 - gc2) < 1e-9
    for _, q, c in out["D"]:
        ok &= abs(q - c) < 1e-8 * max(1.0, abs(c))
    for _, a, b in out["E"]:
        ok &= abs(a - b) < 1e-8 * max(1.0, abs(b))
    return bool(ok)


if __name__ == "__main__":
    result = run()
    report(result)
    if "--check" in sys.argv:
        good = check(result)
        print("CHECK", "pass" if good else "FAIL")
        sys.exit(0 if good else 1)

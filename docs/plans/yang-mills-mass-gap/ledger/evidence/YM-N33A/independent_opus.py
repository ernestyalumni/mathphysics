#!/usr/bin/env python3
"""Independent CPU quadrature reader: SU(2) pinned root-star normalized partition A.

Registration implemented (taken from the request text only):

  alpha, gamma in [0, pi], each with density 2 sin^2(angle) / pi.
  a = 2 cos(alpha/2), b = 2 cos(gamma/2).
  Scaled angular factor  G(x) = 2 ive(1, x) / x,  x = beta*a*b,  G(0) = 1.
  Exponent residual
      bad : -beta * (4 - b^2 + (a - b)^2 / 2)
      good: -beta * (8 - (a + b)^2 / 2)
  A(pin, beta) = int int rho(alpha) rho(gamma) G(beta a b) exp(residual) dalpha dgamma.

Stable trig forms (u = (alpha+gamma)/4, v = (alpha-gamma)/4):
      4 - b^2          = 4 sin^2(gamma/2)
      (a - b)^2 / 2    = 8 sin^2(u) sin^2(v)
      8 - (a + b)^2/2  = 8 (sin^2(u) + cos^2(u) sin^2(v))

Corner resolution for beta >= 1 (substitution over the FULL angle range):
      bad : alpha = beta^(-1/4) s, gamma = beta^(-1/2) t, integral scaled by beta^(15/4)
      good: alpha = beta^(-1/2) s, gamma = beta^(-1/2) t, integral scaled by beta^(9/2)
  The scaled variables run over [0, pi*beta^(1/4)] or [0, pi*beta^(1/2)], split
  piecewise at 0.5, 1, 2, 4, ... .  For beta < 1 no substitution or scaling is used.

Floating-point quadrature benchmark; not a directed enclosure.  Integration
warnings are never suppressed: they are shown on stderr and counted in the CSV.
The reported outer_abserr is the outer quad estimate only (inner errors are
reported separately as their maximum, and are not propagated).
"""

import argparse
import csv
import math
import sys
import warnings

from scipy import integrate, special

BETAS = (0.0, 1.0 / 16.0, 1.0, 4.0, 16.0, 64.0, 256.0, 1024.0, 4096.0)
PINS = ("good", "bad")


def density(theta):
    s = math.sin(theta)
    return 2.0 * s * s / math.pi


def angular(x):
    """Scaled angular factor 2 ive(1, x) / x with limit 1 at x = 0."""
    if x <= 0.0:
        return 1.0
    return 2.0 * float(special.ive(1, x)) / x


def residual_rate(pin, alpha, gamma):
    """Nonnegative R with residual exponent = -beta * R, in stable trig form."""
    u = 0.25 * (alpha + gamma)
    v = 0.25 * (alpha - gamma)
    su = math.sin(u)
    sv = math.sin(v)
    if pin == "bad":
        sg = math.sin(0.5 * gamma)
        return 4.0 * sg * sg + 8.0 * (su * sv) ** 2
    if pin == "good":
        cu = math.cos(u)
        return 8.0 * (su * su + (cu * sv) ** 2)
    raise ValueError(f"unknown pin {pin!r}")


def substitution(pin, beta):
    """Return (c_alpha, c_gamma, scale_exponent) with alpha = c_alpha*s, gamma = c_gamma*t."""
    if beta < 1.0:
        return 1.0, 1.0, 0.0
    if pin == "bad":
        return beta ** -0.25, beta ** -0.5, 15.0 / 4.0
    return beta ** -0.5, beta ** -0.5, 9.0 / 2.0


def breakpoints(upper):
    pts = [0.0]
    x = 0.5
    while x < upper:
        pts.append(x)
        x *= 2.0
    pts.append(upper)
    return pts


def piecewise_quad(f, pts, epsabs, epsrel, limit):
    total = 0.0
    err = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        val, ab = integrate.quad(f, lo, hi, epsabs=epsabs, epsrel=epsrel, limit=limit)
        total += val
        err += ab
    return total, err


class WarningCounter:
    """Counts warnings while still displaying every one of them."""

    def __init__(self):
        self.count = 0
        self._orig = None

    def __enter__(self):
        self._orig = warnings.showwarning

        def show(*args, **kwargs):
            self.count += 1
            self._orig(*args, **kwargs)

        warnings.showwarning = show
        return self

    def __exit__(self, *exc):
        warnings.showwarning = self._orig
        return False


def partition(pin, beta, opts):
    c_a, c_g, p = substitution(pin, beta)
    scale = beta ** p if p > 0.0 else 1.0
    pref = scale * c_a * c_g
    s_upper = math.pi / c_a
    t_upper = math.pi / c_g
    s_pts = breakpoints(s_upper)
    t_pts = breakpoints(t_upper)
    inner_err_max = [0.0]

    def inner(s):
        alpha = c_a * s
        rho_a = density(alpha)
        if rho_a == 0.0:
            return 0.0
        a = 2.0 * math.cos(0.5 * alpha)

        def f(t):
            gamma = c_g * t
            rho_g = density(gamma)
            if rho_g == 0.0:
                return 0.0
            b = 2.0 * math.cos(0.5 * gamma)
            return (pref * rho_a * rho_g * angular(beta * a * b)
                    * math.exp(-beta * residual_rate(pin, alpha, gamma)))

        val, ab = piecewise_quad(f, t_pts, opts.inner_epsabs, opts.inner_epsrel, opts.limit)
        if ab > inner_err_max[0]:
            inner_err_max[0] = ab
        return val

    with WarningCounter() as wc:
        scaled, outer_err = piecewise_quad(inner, s_pts, opts.epsabs, opts.epsrel, opts.limit)
    return {
        "scaled": scaled,
        "scale_exponent": p,
        "partition": scaled / scale,
        "outer_abserr": outer_err / scale,
        "inner_abserr_max_scaled": inner_err_max[0],
        "n_warnings": wc.count,
        "n_outer_pieces": len(s_pts) - 1,
        "n_inner_pieces": len(t_pts) - 1,
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="-", help="CSV path, '-' for stdout (default)")
    ap.add_argument("--epsabs", type=float, default=1e-13)
    ap.add_argument("--epsrel", type=float, default=1e-10)
    ap.add_argument("--inner-epsabs", type=float, default=1e-14)
    ap.add_argument("--inner-epsrel", type=float, default=1e-11)
    ap.add_argument("--limit", type=int, default=200)
    opts = ap.parse_args(argv)

    warnings.simplefilter("always")

    fields = ["pin", "beta", "partition", "quadrature_value", "scale_exponent",
              "scaled_integral", "outer_abserr", "inner_abserr_max_scaled",
              "n_warnings", "n_outer_pieces", "n_inner_pieces"]
    fh = sys.stdout if opts.out == "-" else open(opts.out, "w", newline="")
    total_warnings = 0
    try:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for pin in PINS:
            for beta in BETAS:
                r = partition(pin, beta, opts)
                total_warnings += r["n_warnings"]
                # beta = 0: exact value 1 (densities are normalized); the
                # quadrature value is kept alongside as a numerical check.
                part = 1.0 if beta == 0.0 else r["partition"]
                w.writerow({
                    "pin": pin,
                    "beta": repr(beta),
                    "partition": repr(part),
                    "quadrature_value": repr(r["partition"]),
                    "scale_exponent": repr(r["scale_exponent"]),
                    "scaled_integral": repr(r["scaled"]),
                    "outer_abserr": repr(r["outer_abserr"]),
                    "inner_abserr_max_scaled": repr(r["inner_abserr_max_scaled"]),
                    "n_warnings": r["n_warnings"],
                    "n_outer_pieces": r["n_outer_pieces"],
                    "n_inner_pieces": r["n_inner_pieces"],
                })
                fh.flush()
    finally:
        if fh is not sys.stdout:
            fh.close()
    print(f"total integration warnings: {total_warnings}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

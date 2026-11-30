#!/usr/bin/env python3
"""Continuum estimate of the two bands of YM-N07 (a model, not a measurement).

Box: short side l, three long sides 2l, x = l*sqrt(sigma). Scalar glueball of mass m = mu*sqrt(sigma) with
E = sqrt(m^2 + p^2), p = pi*k/l, k in Z^3. Torelon of length 2l in each of three directions with rest energy
E_T = 2*sigma*l - pi/(6l) (Nambu-Goto with the Luescher term) and transverse momentum q in Z^2.
s(x) = sum_k exp(-l E_G(k)) + 3 sum_q exp(-l E_T(q)). Prints the x where s = s*.
Standard library only.
"""
import math

S_STAR = 0.0062895
K = 14


def s(x, mu):
    g = sum(math.exp(-math.sqrt((mu * x) ** 2 + math.pi ** 2 * (a * a + b * b + c * c)))
            for a in range(-K, K + 1) for b in range(-K, K + 1) for c in range(-K, K + 1))
    e = 2 * x * x - math.pi / 6
    t = 3 * sum(math.exp(-math.sqrt(e * e + math.pi ** 2 * (a * a + b * b))) for a in range(-K, K + 1) for b in range(-K, K + 1))
    return g, t


for mu in (3.4, 3.6, 3.74, 3.9):
    lo, hi = 1.5, 3.5
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if sum(s(mid, mu)) > S_STAR else (lo, mid)
    g, t = s(lo, mu)
    g0, t0 = math.exp(-mu * lo), 3 * math.exp(-(2 * lo * lo - math.pi / 6))
    print(f"m/sqrt(sigma) = {mu}: s = s* at x = {lo:.3f}; glueball band {g:.5f} ({g / g0:.1f} x rest), torelon band {t:.5f} ({t / t0:.1f} x rest)")

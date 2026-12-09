#!/usr/bin/env python3
"""Certified enclosures of kappa_G(n; 2n, l3, l4) by interval arithmetic (mpmath.iv, 60 digits).

kappa_G = -2 sum_{c} sum_{p in P_c} log tanh(n omega(p)/2),  cosh omega = C(p) = 1 + sum_{j=2,3,4} (1 - cos p_j).
With y = C + sqrt(C^2 - 1) = e^omega:  -log tanh(n omega/2) = log((y^n + 1)/(y^n - 1)).
Every operation below is on intervals, so the printed [lower, upper] contains the exact value
(assuming mpmath's interval arithmetic is correct). Run: uv run --with mpmath python kappa_gauss_interval.py
"""
import mpmath
from mpmath import iv
iv.dps = 60
mpmath.mp.dps = 60

def momenta(L, antiperiodic):
    # 2 pi (k + 1/2 or 0) / L as intervals
    return [2 * iv.pi * (iv.mpf(2 * k + (1 if antiperiodic else 0)) / (2 * L)) for k in range(L)]

def kappa(n, L2, l3, l4):
    total = iv.mpf(0)
    for (a3, a4) in ((False, True), (True, False), (True, True)):
        for p2 in momenta(L2, False):
            for p3 in momenta(l3, a3):
                for p4 in momenta(l4, a4):
                    C = 1 + (1 - iv.cos(p2)) + (1 - iv.cos(p3)) + (1 - iv.cos(p4))
                    y = C + iv.sqrt(C * C - 1)
                    yn = y ** n
                    total += iv.log((yn + 1) / (yn - 1))
    return 2 * total

threshold = iv.mpf(1) / 19

def outward(x, upper, digits=30):
    """decimal string of an endpoint, rounded downward (lower endpoint) or upward (upper endpoint)"""
    scaled = mpmath.mpf(x) * mpmath.mpf(10) ** digits
    n = int(mpmath.ceil(scaled)) if upper else int(mpmath.floor(scaled))
    sign = "-" if n < 0 else ""
    n = abs(n)
    return "%s%d.%0*d" % (sign, n // 10 ** digits, digits, n % 10 ** digits)

print("threshold 1/19 = 0.0526315789...")
for (n, l) in ((4, 1), (5, 1), (6, 2), (7, 2), (8, 3), (9, 3), (9, 4), (10, 4), (12, 5), (14, 6)):
    k = kappa(n, 2 * n, l, l)
    print("n=%2d l=%d  kappa_G in [%s, %s]  width %s  certified < 1/19: %s" % (n, l, outward(k.a, False), outward(k.b, True), mpmath.nstr(mpmath.mpf(k.b) - mpmath.mpf(k.a), 3), k.b < threshold.a))
# the two boxes used in the Monte Carlo integration (no threshold)
for (n, l) in ((2, 2), (4, 2)):
    k = kappa(n, 2 * n, l, l)
    print("n=%2d l=%d  kappa_G in [%s, %s]" % (n, l, outward(k.a, False), outward(k.b, True)))

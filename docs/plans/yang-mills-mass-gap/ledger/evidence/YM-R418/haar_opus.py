#!/usr/bin/env python3
# Exact SU(2) one-site calibration oracle: E[psi^2 C^m], m = 0..6.
#
# Method:
#   q_i = (a_i, v_i) is Haar-uniform on S^3. The scalar part a_i and the direction
#   u_i = v_i/|v_i| are independent, u_i is uniform on S^2, and |v_i|^2 = s_i = 1 - a_i^2.
#   Write x = u0.u1, y = u0.u2, z = u1.u2. Then
#     C = sum_{i<j} [(vi.vi)(vj.vj) - (vi.vj)^2]
#       = s0 s1 (1 - x^2) + s0 s2 (1 - y^2) + s1 s2 (1 - z^2)
#     det(v0,v1,v2)^2 = s0 s1 s2 * det(Gram(u)) = s0 s1 s2 (1 + 2xyz - x^2 - y^2 - z^2)
#   Scalar moments on S^3 come from the Gaussian identity
#     E[a^{2n}] = (2n-1)!! / (4*6*...*(2n+2)).
#   Unit-vector Gram moments E[x^p y^q z^r] come from Gaussian 3-vectors (Wick /
#   Bartlett decomposition). Dividing by the chi_3 radial moments, (2k+1)!!, gives
#   the values on the sphere.
from fractions import Fraction
from math import comb, factorial
from functools import lru_cache


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


@lru_cache(maxsize=None)
def mu(n):
    # E[a^{2n}] for a = one coordinate of a uniform point on S^3 in R^4
    return Fraction(dfact(2 * n - 1), factorial(n + 1) * 2 ** n)


@lru_cache(maxsize=None)
def M(j, k):
    # E[t^j s^k] with t = a^2 and s = 1 - a^2
    return sum((Fraction((-1) ** l * comb(k, l)) * mu(j + l) for l in range(k + 1)),
               Fraction(0))


def normal_mom(n):
    return 0 if n % 2 else dfact(n - 1)


def chi2_mom(n):
    return 0 if n % 2 else 2 ** (n // 2) * factorial(n // 2)


def chi3_mom(n):
    return 0 if n % 2 else dfact(n + 1)


@lru_cache(maxsize=None)
def W(p, q, r):
    # E[(u0.u1)^p (u0.u2)^q (u1.u2)^r] for iid uniform unit vectors in R^3.
    # Bartlett decomposition: g0 = (L11,0,0), g1 = (L21,L22,0), g2 = (L31,L32,L33),
    # with L11 ~ chi_3, L22 ~ chi_2, L33 ~ chi_1 and the off-diagonal entries N(0,1).
    if (p + q) % 2 or (p + r) % 2 or (q + r) % 2:
        return Fraction(0)
    g = 0
    for k in range(r + 1):
        g += (comb(r, k) * normal_mom(p + k) * normal_mom(q + k)
              * chi2_mom(r - k) * normal_mom(r - k))
    g *= chi3_mom(p + q)
    return Fraction(g, chi3_mom(p + q) * chi3_mom(p + r) * chi3_mom(q + r))


# Monomial key layout: (t0, t1, t2, s0, s1, s2, x, y, z) exponents
def key(t=(0, 0, 0), s=(0, 0, 0), xyz=(0, 0, 0)):
    return tuple(t) + tuple(s) + tuple(xyz)


def mul(A, B):
    R = {}
    for ka, ca in A.items():
        for kb, cb in B.items():
            kk = tuple(i + j for i, j in zip(ka, kb))
            R[kk] = R.get(kk, 0) + ca * cb
    return {k: v for k, v in R.items() if v != 0}


def expect(P):
    tot = Fraction(0)
    for k, c in P.items():
        t0, t1, t2, s0, s1, s2, p, q, r = k
        w = W(p, q, r)
        if w == 0:
            continue
        tot += c * M(t0, s0) * M(t1, s1) * M(t2, s2) * w
    return tot


ONE = Fraction(1)
C = {
    key(s=(1, 1, 0)): ONE, key(s=(1, 1, 0), xyz=(2, 0, 0)): -ONE,
    key(s=(1, 0, 1)): ONE, key(s=(1, 0, 1), xyz=(0, 2, 0)): -ONE,
    key(s=(0, 1, 1)): ONE, key(s=(0, 1, 1), xyz=(0, 0, 2)): -ONE,
}

tri = Fraction(32, 3)  # (8/sqrt(6))^2 = 64/6
states = [
    ("vacuum", {key(): ONE}),
    ("scalar1", {key(t=(1, 0, 0)): Fraction(4)}),
    ("scalar2", {key(t=(1, 1, 0)): Fraction(16)}),
    ("pair2", {key(s=(1, 1, 0), xyz=(2, 0, 0)): Fraction(16, 3)}),
    ("scalar3", {key(t=(1, 1, 1)): Fraction(64)}),
    ("pair3", {key(t=(0, 0, 1), s=(1, 1, 0), xyz=(2, 0, 0)): Fraction(64, 3)}),
    ("triple3", {
        key(s=(1, 1, 1)): tri,
        key(s=(1, 1, 1), xyz=(1, 1, 1)): 2 * tri,
        key(s=(1, 1, 1), xyz=(2, 0, 0)): -tri,
        key(s=(1, 1, 1), xyz=(0, 2, 0)): -tri,
        key(s=(1, 1, 1), xyz=(0, 0, 2)): -tri,
    }),
]

Cpow = [{key(): ONE}]
for _ in range(6):
    Cpow.append(mul(Cpow[-1], C))

rows = []
for label, psi2 in states:
    for m in range(7):
        v = expect(mul(psi2, Cpow[m]))
        if m == 0:
            assert v == 1, (label, v)
        rows.append((label, m, v))

for label, m, v in rows:
    print(f"{label},{m},{v.numerator},{v.denominator}")

#!/usr/bin/env python3
"""Independent Cartesian two-rim cap-two moments, using pair Gram reduction."""

import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path

NVAR = 8
ZERO = (0,) * NVAR
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
REGIMES = (("haar", "haar", "haar"),
           ("formal-haar", "temporal", "haar"),
           ("formal-formal", "temporal", "magnetic"))


class Poly:
    """Sparse exact polynomial in g and g'."""

    def __init__(self, value=0):
        self.terms = value if isinstance(value, dict) else (
            {ZERO: F(value)} if value else {})

    @staticmethod
    def variable(i):
        powers = [0] * NVAR
        powers[i] = 1
        return Poly({tuple(powers): F(1)})

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Poly) else Poly(value)

    def __add__(self, other):
        terms = self.terms.copy()
        for key, value in self.coerce(other).terms.items():
            terms[key] = terms.get(key, F(0)) + value
        return Poly({key: value for key, value in terms.items() if value})

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -value for key, value in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) + (-self)

    def __mul__(self, other):
        terms = {}
        for x, a in self.terms.items():
            for y, b in self.coerce(other).terms.items():
                key = tuple(i + j for i, j in zip(x, y))
                terms[key] = terms.get(key, F(0)) + a * b
        return Poly({key: value for key, value in terms.items() if value})

    __rmul__ = __mul__

    def squared(self):
        return self * self


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def coefficient(law, spin):
    if spin == 0:
        return F(1)
    if law == "haar":
        return F(0)
    if law == "temporal":
        return F(1, (spin + 1)**2)
    if law == "magnetic":
        return F(1, 2*spin + 1)
    raise ValueError("Unknown central moment regime")


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@lru_cache(maxsize=None)
def scalar_moment(law, degree):
    return sum((binomial(degree, (degree-n)//2) -
                binomial(degree, (degree-n)//2-1)) *
               (n+1) * coefficient(law, n)
               for n in range(degree % 2, degree+1, 2)) / 2**degree


@lru_cache(maxsize=None)
def central_moment(law, powers):
    scalar, *vector = powers
    if any(n % 2 for n in vector):
        return F(0)
    half_degree = sum(vector)//2
    direction = F(prod(prod(range(1, n, 2)) for n in vector),
                  prod(3 + 2*j for j in range(half_degree)))
    radial = sum((-1)**j * comb(half_degree, j) *
                 scalar_moment(law, scalar+2*j)
                 for j in range(half_degree+1))
    return direction * radial


def expect(p, law):
    return sum(value * central_moment(law, powers[:4]) *
               central_moment(law, powers[4:])
               for powers, value in Poly.coerce(p).terms.items())


def rim_coefficients(cap, law):
    alpha1, alpha2 = coefficient(law, 1), coefficient(law, 2)
    second = 3 * alpha2**3 if cap == 2 else F(0)
    return 1 - second, 4*alpha1**3, 4*second


def output_moments(magnetic):
    m1, m2, m3, m4 = (scalar_moment(magnetic, k) for k in range(1, 5))
    q2 = (1-m2)/3
    q31 = (m1-m3)/3
    q42 = (m2-m4)/3
    q44 = (1-2*m2+m4)/15
    return m1, m2, m3, m4, q2, q31, q42, q44


def mean_factor(a, coeffs, y):
    c0, c1, c2 = coeffs
    m1, m2, _, _, q2, _, _, _ = y
    a2 = a.squared()
    return c0 + c1*m1*a + c2*(m2*a2 + q2*(1-a2))


def pair_gram_coefficients(a, b, coeffs, y):
    """Shared-Y Gram = g0 + g1*C + g2*C^2, C = h_vec dot h'_vec."""
    c0, c1, c2 = coeffs
    m1, m2, m3, m4, q2, q31, q42, q44 = y
    a2, b2 = a.squared(), b.squared()
    A, B = 1-a2, 1-b2
    ab = a*b
    g0 = (c0*c0
          + c0*c1*m1*(a+b)
          + c0*c2*(m2*(a2+b2) + q2*(A+B))
          + c1*c1*m2*ab
          + c1*c2*(m3*(a2*b+a*b2) + q31*(b*A+a*B))
          + c2*c2*(m4*a2*b2 + q42*(a2*B+b2*A) + q44*A*B))
    g1 = c1*c1*q2 + 2*c1*c2*q31*(a+b) + 4*c2*c2*q42*ab
    g2 = 2*c2*c2*q44
    return g0, g1, g2


def unrotated_product(a, b, gamma, grams):
    factors = []
    for ai, bi, (g0, g1, g2) in zip(a, b, grams):
        c = gamma - ai*bi
        factors.append(g0 + g1*c + g2*c.squared())
    return factors[0]*factors[1]


def rotated_product(a, b, active, grams, separate=False):
    # R is ONE Haar SO(3) rotation acting on both second-output rims.
    # Its moments are ordinary isotropic sphere moments conditional on R v1.
    A = [1-ai.squared() for ai in a]
    B = [1-bi.squared() for bi in b]
    du = dot(*active) - a[0]*a[1]
    dv = dot(*active) - b[0]*b[1]
    c11 = F(1, 3)*du*dv
    c2 = [F(1, 3)*Ai*Bi for Ai, Bi in zip(A, B)]
    c22 = (c2[0]*c2[1] + F(1, 5) *
           (du.squared() - F(1, 3)*A[0]*A[1]) *
           (dv.squared() - F(1, 3)*B[0]*B[1]))
    g01, g11, g21 = grams[0]
    g02, g12, g22 = grams[1]
    if separate:
        return (g01+g21*c2[0])*(g02+g22*c2[1])
    return (g01*g02 + g21*g02*c2[0] + g01*g22*c2[1] +
            g11*g12*c11 + g21*g22*c22)


@lru_cache(maxsize=None)
def row(cap, active, temporal, magnetic, separate=False):
    # h_i=g^{-1}x_i, h'_i=g'^{-1}x_i; their scalar components are
    # Euclidean scalar products, and h_i dot h'_i = g dot g'.
    g = [Poly.variable(i) for i in range(4)]
    gp = [Poly.variable(i) for i in range(4, 8)]
    a = [dot(g, x) for x in active]
    coeffs = rim_coefficients(cap, temporal)
    y = output_moments(magnetic)
    m = prod(mean_factor(ai, coeffs, y) for ai in a)
    M, Z = expect(m, temporal), expect(m.squared(), temporal)
    result = [M, Z]
    rotated = []
    for same in (False, True):
        b = a if same else [dot(gp, x) for x in active]
        gamma = 1 if same else dot(g, gp)
        grams = [pair_gram_coefficients(ai, bi, coeffs, y)
                 for ai, bi in zip(a, b)]
        result.append(expect(unrotated_product(a, b, gamma, grams), temporal))
        rotated.append(expect(rotated_product(a, b, active, grams, separate),
                              temporal))
    return tuple(result + rotated)


ONE = (F(1), F(0), F(0), F(0))
I = (F(0), F(1), F(0), F(0))
J = (F(0), F(0), F(1), F(0))
Q = tuple(F(x, 5) for x in (1, 2, 2, 4))
P = tuple(F(x, 5) for x in (2, 1, -4, 2))
FIXTURES = (("flat", (ONE, ONE)), ("crossed", (I, J)), ("rational", (Q, P)))


def conjugate_i(q):
    return (q[0], q[1], -q[2], -q[3])


def controls():
    # Check the rotation formula in two elementary unit-vector cases and
    # the previously registered K=1 shared-frame controls.
    d = F(1, 3)
    fourth_same = d*d + F(1, 5)*(1-d)**2
    fourth_perpendicular = d*d + F(1, 5)*(-d)**2
    assert fourth_same == F(1, 5) and fourth_perpendicular == F(2, 15)
    alpha1, alpha2 = F(1, 4), F(1, 9)
    flat = row(1, (ONE, ONE), "temporal", "haar")
    missing_j2 = 1 + 8*alpha1**8 + 4*alpha1**12
    assert flat[4] == missing_j2+12*alpha1**12*alpha2**2
    col = row(1, (I, I), "temporal", "haar")[4]
    crossed = row(1, (I, J), "temporal", "haar")[4]
    assert col-crossed == 4*alpha1**12 + F(4, 3)*alpha1**12*alpha2**2
    col_mutant = row(1, (I, I), "temporal", "haar", True)[4]
    crossed_mutant = row(1, (I, J), "temporal", "haar", True)[4]
    # Separate rotations retain the common scalar-frame correlation.
    assert crossed_mutant == 1
    assert col_mutant - crossed_mutant == alpha1**12 * (1-alpha2)**2
    assert col_mutant - crossed_mutant != col - crossed
    for _, temporal, magnetic in REGIMES:
        for fixture, active in FIXTURES:
            assert all(dot(x, x) == 1 for x in active)
            values = row(2, active, temporal, magnetic)
            if temporal == "haar":
                assert values == (F(1),)*6
            if magnetic == "haar":
                assert values[:2] == (F(1),)*2
            assert values == row(2, active[::-1], temporal, magnetic), fixture
            rotated = tuple(conjugate_i(q) for q in active)
            assert values == row(2, rotated, temporal, magnetic), fixture


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    for regime, temporal, magnetic in REGIMES:
        for fixture, active in FIXTURES:
            values = row(2, active, temporal, magnetic)
            rows.extend((2, regime, "12-13", fixture, moment,
                         value.numerator, value.denominator)
                        for moment, value in zip(MOMENTS, values))
    assert len(rows) == 54
    with args.output.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("K", "regime", "subset", "fixture", "moment",
                         "numerator", "denominator"))
        writer.writerows(rows)
    controls()
    print("54 exact common rows; all Haar, central rotation, detour swap, "
          "K1 shared-channel and independent-rotation mutation controls pass")


if __name__ == "__main__":
    main()

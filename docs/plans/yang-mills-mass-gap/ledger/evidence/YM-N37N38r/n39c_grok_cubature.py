#!/usr/bin/env python3
"""Exact Q(sqrt(5)) verification of the 600-cell as a spherical 11-design on S^3."""

from fractions import Fraction
from itertools import permutations, product


class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a + o.a, self.b + o.b)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        if isinstance(o, Q5):
            n = o.a * o.a - 5 * o.b * o.b
            return self * Q5(o.a / n, -o.b / n)
        return Q5(self.a / o, self.b / o)

    def __pow__(self, n):
        r, x, k = Q5(1), self, n
        while k:
            if k & 1:
                r = r * x
            x = x * x
            k >>= 1
        return r

    def __eq__(self, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def key(self):
        return (self.a, self.b)

    def is_zero(self):
        return self.a == 0 and self.b == 0


def parity(p):
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return inv % 2


def pochhammer(a, k):
    r = Fraction(1)
    for i in range(k):
        r *= a + i
    return r


def haar_s3(exps):
    if any(e % 2 for e in exps):
        return Fraction(0)
    half = [e // 2 for e in exps]
    num = Fraction(1)
    for h in half:
        num *= pochhammer(Fraction(1, 2), h)
    return num / pochhammer(Fraction(2), sum(half))


def monomials_upto(max_deg, nvar=4):
    out = []

    def rec(i, left, cur):
        if i == nvar - 1:
            out.append(tuple(cur + [left]))
            return
        for e in range(left + 1):
            rec(i + 1, left - e, cur + [e])

    for d in range(max_deg + 1):
        rec(0, d, [])
    return out


phi = Q5(Fraction(1, 2), Fraction(1, 2))
phi_inv = Q5(Fraction(-1, 2), Fraction(1, 2))
half = Q5(Fraction(1, 2))
vals96 = [Q5(0), half, phi / 2, phi_inv / 2]

points = []
for i in range(4):
    for s in (1, -1):
        p = [Q5(0)] * 4
        p[i] = Q5(s)
        points.append(tuple(p))
for signs in product((1, -1), repeat=4):
    points.append(tuple(Q5(Fraction(s, 2)) for s in signs))
for perm in permutations(range(4)):
    if parity(perm) != 0:
        continue
    base = [vals96[perm[i]] for i in range(4)]
    nz = [i for i in range(4) if not base[i].is_zero()]
    for signs in product((1, -1), repeat=3):
        p = list(base)
        for j, s in zip(nz, signs):
            p[j] = p[j] * s
        points.append(tuple(p))

n = len(points)
keys = {tuple(c.key() for c in p) for p in points}
norm_ok = 0
for p in points:
    nrm = p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3]
    if nrm == 1:
        norm_ok += 1

monos = monomials_upto(11)
matches = 0
mismatches = []
for exps in monos:
    acc = Q5(0)
    for p in points:
        term = Q5(1)
        for i, e in enumerate(exps):
            if e:
                term = term * (p[i] ** e)
        acc = acc + term
    avg = acc / n
    target = haar_s3(exps)
    if avg == target:
        matches += 1
    else:
        mismatches.append((exps, avg.a, avg.b, target))

print("nodes", n)
print("distinct", len(keys))
print("norm_ok", norm_ok)
print("monomials", len(monos))
print("matches", matches)
if n != 120 or len(keys) != 120 or norm_ok != 120 or matches != len(monos) or mismatches:
    raise SystemExit("FAIL: " + repr(mismatches[:5]))
print("exact match")

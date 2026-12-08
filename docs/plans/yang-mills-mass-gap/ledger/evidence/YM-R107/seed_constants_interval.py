"""Certified constants of YM-R107b (interval arithmetic, mpmath.iv, 40 digits).

c(k) = -log(exp(k) - 1) - (34/25) k is decreasing in k > 0, so the value at the
largest admissible k is a lower bound for all smaller k.

Run: uv run --with mpmath python3 seed_constants_interval.py
"""
from fractions import Fraction

from mpmath import iv, mp

mp.dps = 40
iv.dps = 40


def c(k):
    return -iv.log(iv.exp(k) - 1) - iv.mpf(34) / 25 * k


def show(label, x):
    print(f"{label}: [{mp.nstr(mp.mpf(x.a), 30)}, {mp.nstr(mp.mpf(x.b), 30)}]")


k45 = iv.mpf(1) / 45
k38 = iv.mpf(1) / 38

rho0 = iv.exp(k45) - 1
show("exp(1/45) - 1", rho0)
assert rho0.b < mp.mpf(1) / 44

c45 = c(k45)
show("c(1/45) = -log(exp(1/45)-1) - 34/1125", c45)
assert c45.a >= mp.mpf(15) / 4

flux = c45 - iv.mpf(2) / 45
show("c(1/45) - 2/45", flux)
assert flux.a >= mp.mpf(37) / 10

u = iv.exp(iv.mpf(2) / 45)
pref = 4 * (1 + u) * u
show("4 (1 + exp(2/45)) exp(2/45)", pref)
assert pref.b <= 9

x = u * iv.exp(-iv.mpf(15) / 4)
show("exp(2/45) exp(-15/4)", x)
assert x.b < 1

c38 = c(k38)
show("c(1/38)", c38)
assert c38.a >= mp.mpf(179) / 50

# Theorem 2 for every kappa <= 1/38: 1 + u_0 <= exp(2 kappa) <= exp(1/19)
w = iv.exp(iv.mpf(1) / 19)
pref38 = 4 * (1 + w) * w
show("4 (1 + exp(1/19)) exp(1/19)", pref38)
assert pref38.b <= 9
x38 = w * iv.exp(-c38)
show("exp(1/19) exp(-c(1/38))", x38)
assert x38.b < 1

# hypotheses of YMR107.area_law_seed at the largest admissible k = 1/38, in exact rationals
assert 2 * Fraction(1, 38) <= Fraction(1, 19) and Fraction(24, 5) * Fraction(1, 38) <= Fraction(12, 95)
print("all assertions hold")

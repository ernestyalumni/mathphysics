"""Certified constants of YM-R107b (interval arithmetic, mpmath.iv, 40 digits).

c(k) = log(2/y) - log(1 + y^2) - (17/25) k,  y = exp(k) - 1,
is decreasing in k > 0 (each of its three terms is), so the value at the largest admissible k
is a lower bound for all smaller k.

Run: uv run --with mpmath python3 seed_constants_interval.py
"""
from fractions import Fraction

from mpmath import iv, mp

mp.dps = 40
iv.dps = 40


def c(k):
    y = iv.exp(k) - 1
    return iv.log(2 / y) - iv.log(1 + y * y) - iv.mpf(17) / 25 * k


def outward(x, upper, digits=30):
    """decimal string of an endpoint, rounded downward (lower endpoint) or upward (upper endpoint)"""
    scaled = mp.mpf(x) * mp.mpf(10) ** digits
    n = int(mp.ceil(scaled)) if upper else int(mp.floor(scaled))
    sign = "-" if n < 0 else ""
    n = abs(n)
    return "%s%d.%0*d" % (sign, n // 10 ** digits, digits, n % 10 ** digits)


def show(label, x):
    print(f"{label}: [{outward(x.a, False)}, {outward(x.b, True)}]")


k45 = iv.mpf(1) / 45
k19 = iv.mpf(1) / 19

c45 = c(k45)
show("c(1/45)", c45)
assert c45.a >= mp.mpf(447) / 100

flux45 = c45 - k45
show("c(1/45) - 1/45", flux45)
assert flux45.a >= mp.mpf(445) / 100 and flux45.a >= mp.mpf(22) / 5

c19 = c(k19)
show("c(1/19)", c19)
assert c19.a >= mp.mpf(357) / 100

# Theorem 2 for every kappa <= 1/19: 1 + u_0 <= exp(kappa) <= exp(1/19)
w = iv.exp(k19)
pref = 4 * (1 + w) * w
show("4 (1 + exp(1/19)) exp(1/19)", pref)
assert pref.b <= 9
x = w * iv.exp(-c19)
show("exp(1/19) exp(-c(1/19))", x)
assert x.b < 1

# the one-plane necessary condition of YM-N09 at kappa = 1/45: 1 - r <= 1 - sqrt(2 exp(-kappa) - 1)
t = 1 - iv.sqrt(2 * iv.exp(-k45) - 1)
show("1 - sqrt(2 exp(-1/45) - 1)", t)

# YMR107.area_law_seed is used with kappa/2 in the place of its parameter
assert Fraction(1, 19) / 2 == Fraction(1, 38) and Fraction(34, 25) / 2 == Fraction(17, 25)
print("all assertions hold")

"""Exact controls for the independent rectangular-width review."""
from fractions import Fraction
from itertools import combinations, permutations
from math import prod


def matrix_trace(s, length):
    # tr(B_s^k) obeys the order-two Cayley-Hamilton recurrence.
    a = Fraction(1, 128)
    off = a**s
    bottom = 4 * (a * a / 2)**s
    tr, det = 1 + bottom, bottom - off * off
    prev, curr = 2, tr
    for exponent in range(2, 2 * length + 1):
        prev, curr = curr, tr * curr - det * prev
    return curr


def pair(s, t):
    return matrix_trace(s, t) * matrix_trace(t, s)


def partition(shape):
    ans = 1
    for i, j in combinations(range(4), 2):
        copies = prod(n for k, n in enumerate(shape) if k != i and k != j)
        ans *= pair(shape[i], shape[j])**copies
    return ans


def cost_ratio(shape, axis):
    doubled = list(shape)
    doubled[axis] *= 2
    return partition(shape)**2 / partition(doubled)


small = pair(1, 2)**2 / pair(2, 2)
assert 0 < 12 * (small - 1) < Fraction(1, 80)
for axis in range(4):
    seed = [2] * 4
    seed[axis] = 1
    assert cost_ratio(seed, axis) == small**12
shape = (2, 3, 4, 5)
values = {partition(permutation) for permutation in permutations(shape)}
assert len(values) == 1
print("rational trace recurrence: 4 short-axis ratios and 24 distinct tuples agree")

for y in (3, 4, 5, 6):
    pair_quotient = (pair(2, y)**2 / pair(4, y))**2 / (pair(2, 2)**2 / pair(4, 2))**y
    full_quotient = cost_ratio((2, 4, y, 2), 0)**2 / cost_ratio((2, 4, 2, 2), 0)**y
    assert full_quotient == pair_quotient**8 > 1
    bits = (pair_quotient.numerator - pair_quotient.denominator).bit_length()
    print(f"width {y}: strict, full/pair relation exact, numerator difference {bits} bits")

# log(1+x) > x/(1+x) for x>0. Apply to x=2u^2/(1+u^4).
u = Fraction(1, 1280)
assert (1 + u*u)**2 < 2 and 8 * 16384 * u*u > Fraction(9, 160)
print("gas: 8L u^2 exceeds 9/160 on the registered box")

# The majorant exp(1/80) < 161/159 comes from YM-R120 section 10.
assert 159 * 6689**2 > 161 * 43046977
print("sum-of-sides example (3,2,1): cost exceeds 1/80")

# A nonintegral weight above one with a trivial vacuum and positive charge.
n, z, c = 2, Fraction(1, 128), Fraction(3, 2)
r = c*z
eta = (1 + r)**2 / (1 + c*z*z) - 1
assert 0 < eta < Fraction(1, 19) and 0 < r < 1
assert 2*r <= eta * (1+r*r) and 2*r <= eta * (1+eta*eta)
for x, y in ((2, 4), (3, 5), (5, 4), (11, 7)):
    d, area = 2*n*n, x*y
    # rho(x,y)^d = c^d z^(xy) <= r^(xy) <= r_star^(xy).
    assert c**d * z**area <= r**area
print("weight 3/2: seed floor and four exact oriented comparisons agree")

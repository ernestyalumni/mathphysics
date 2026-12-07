"""Exact Maxwell and shell normalizations for the undecorated stress stencil."""

from fractions import Fraction as Q
from itertools import combinations
from math import exp, factorial, pi


axes = range(4)
faces = tuple(combinations(axes, 2))
time = 3
# Hessian of the scalar propagator at unit time, multiplied by pi squared.
hessian = [Q(-1, 2)] * 3 + [Q(3, 2)]


def curvature(a, b, c, d):
    def h(i, j):
        return hessian[i] if i == j else 0

    return ((b == c) * h(a, d) - (b == d) * h(a, c)
            - (a == c) * h(b, d) + (a == d) * h(b, c))


coeff = {face: Q(-1 if time in face else 1, 2) for face in faces}
wick = sum(2 * coeff[f] * coeff[g] * curvature(*f, *g)**2
           for f in faces for g in faces)
assert wick == 3
assert {curvature(*f, *f) for f in faces} == {-1, 1}
assert all(curvature(*f, *g) == 0 for f in faces for g in faces if f != g)

times = (1, 2, 4)
weights = (1, -65, 64)


def stencil(power):
    return Q(64, 63) * sum(a * Q(1, t)**power for a, t in zip(weights, times))


assert stencil(0) == stencil(6) == 0
assert stencil(8) == Q(85, 112)
assert sum(map(abs, weights)) == 130
# For d sigma = ds the energy density divided by pi is 4 E^7/7.
laplace = Q(4, 7) * factorial(7)
assert laplace == 2880
assert 3*wick / laplace == Q(1, 320)

kappa = 120*pi*64/63*exp(-3)*(1-exp(-3))*(1-exp(-3/8))
assert 5.66 < kappa < 5.67
print(f"One-color Wick coefficient times pi^4 = {wick}.")
print(f"Constant, null-shell, Maxwell stencil coefficients = {stencil(0)}, {stencil(6)}, {stencil(8)}.")
print(f"SU(2) high-mass density coefficient times pi^5 = {3*wick/laplace}.")
print(f"Explicit compact-window factor = {kappa:.12f} (display approximation).")

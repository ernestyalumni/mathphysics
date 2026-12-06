"""Enumerate complete periodic paths for the t=4 transfer control, independently of matrix products."""
import itertools
from fractions import Fraction

def chi(x, m):
    return (-1) ** ((x & m).bit_count())

def moments(b, n):
    jump = [(32 + 8 * chi(x, 1) + b * (chi(x, 2) + chi(x, 3))) // 4 for x in range(4)]
    sign = [chi(x, 1) for x in range(4)]
    z = d = dd = 0
    for path in itertools.product(range(4), repeat=n):
        weight = 1
        field = 0
        prev = path[-1]
        for x in path:
            weight *= jump[prev ^ x]
            field += sign[x]
            prev = x
        z += weight
        d += weight * field
        dd += weight * field**2
    assert d == 0
    return Fraction(dd, z)

for b in [2, 16]:
    curvature = 2 * moments(b, 4) - moments(b, 8)
    print(f"t=4 b={b}/32 exact={curvature} curvature={float(curvature):.10f}")

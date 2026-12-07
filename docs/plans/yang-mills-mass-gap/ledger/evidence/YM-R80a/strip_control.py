"""Exact checks for the two-face Gaussian limit. Python standard library."""
from fractions import Fraction as Q
from math import isqrt


def determinant(rows):
    a = [list(map(Q, row)) for row in rows]
    det = Q(1)
    for k in range(len(a)):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return Q(0)
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            det = -det
        d = a[k][k]
        det *= d
        for i in range(k + 1, len(a)):
            ratio = a[i][k] / d
            for j in range(k + 1, len(a)):
                a[i][j] -= ratio * a[k][j]
    return det


def twisted_determinant(n, mu, cosine, sine):
    identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    rotation = [[cosine, -sine, 0], [sine, cosine, 0], [0, 0, 1]]
    dim = 3 * n
    hessian = [[mu * int(i == j) for j in range(dim)] for i in range(dim)]
    for t in range(n):
        twist = rotation if t == n - 1 else identity
        for a in range(3):
            row = [0] * dim
            row[3*t + a] = -1
            for b in range(3):
                row[3*((t+1) % n) + b] += twist[a][b]
            for i, u in enumerate(row):
                for j, v in enumerate(row):
                    hessian[i][j] += u * v
    prev, curr = 2, 2 + mu
    for _ in range(1, n):
        prev, curr = curr, (2 + mu) * curr - prev
    assert determinant(hessian) == (curr - 2) * (curr - 2*cosine)**2


def oscillator_ratio(mu):
    rad = (2+mu)**2 - 4
    unit = 10**12
    lo = isqrt(rad * unit**2)
    return (Q((2+mu)*unit-lo-1, 2*unit), Q((2+mu)*unit-lo, 2*unit))


def h2_bounds(a, b):
    x = [a**4, (a*b)**2, b**4]
    # 2x <= log((1+x)/(1-x)) <= 2x/(1-x^2).
    return 2*sum(x), 2*sum(u/(1-u*u) for u in x)


def outward(x, digits, upper=False):
    unit = 10**digits
    q = x.numerator*unit
    k = (q+x.denominator-1)//x.denominator if upper else q//x.denominator
    return f"{k//unit}.{k%unit:0{digits}d}"


for n in (2, 3, 4, 5):
    for mu in (3, 5):
        for c, s in [(1, 0), (Q(3, 5), Q(4, 5)), (-1, 0)]:
            twisted_determinant(n, mu, c, s)
print("24 twisted Gaussian Hessian determinants agree exactly")

for i in range(10):
    for j in range(10):
        spins_i = set(range(i, -1, -2))
        spins_j = set(range(j, -1, -2))
        generators = sum((i-k) % 2 == (j-k) % 2 == 0 for k in range(min(i, j)+1))
        assert generators == len(spins_i & spins_j)
print("100 singlet bidegrees agree with the three invariant generators")

a_lo, a_hi = oscillator_ratio(3)
b_lo, b_hi = oscillator_ratio(5)
h_lo = h2_bounds(a_lo, b_lo)[0]
h_hi = h2_bounds(a_hi, b_hi)[1]
assert h_hi < Q(7, 1000)
tail_sq = 1/((1-a_hi**4)*(1-(a_hi*b_hi)**2)*(1-b_hi**4))-1
assert tail_sq < Q(6, 100)**2 and a_hi**2 < Q(44, 1000)
print("limiting H2 in ["+outward(h_lo, 8)+", "+outward(h_hi, 8, True)+"]")
print("limiting first excited ratio in ["+outward(a_lo**2, 8)+", "+outward(a_hi**2, 8, True)+"]")
print("limiting squared relative excited Hilbert-Schmidt norm below "+outward(tail_sq, 8, True))

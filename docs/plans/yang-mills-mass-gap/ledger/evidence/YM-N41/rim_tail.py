"""N41 Stage C0: positive two-character sums and uniform product tail."""
import csv
from fractions import Fraction as F
from math import factorial, isqrt
import sys

BETA = F(11949, 5000)
X = BETA / 2
Q = 2**80
N = 10
CAPS = (2, 3, 4, 5)


def grid_floor(v):
    scaled = v * Q
    return F(scaled.numerator // scaled.denominator, Q)


def grid_ceil(v):
    scaled = v * Q
    return F(-(-scaled.numerator // scaled.denominator), Q)


def bessel_series(n):
    term = X**n / factorial(n+1)
    lower = term
    for k in range(1, 49):
        term *= X*X / (k*(k+n+1))
        lower += term
    first = term * X*X / (49*(50+n))
    ratio = X*X / (50*(51+n))
    return lower, lower + first / (1-ratio)


def coefficients():
    denlo, denhi = bessel_series(0)
    result = [(F(1), F(1))]
    for n in range(1, 2*N+1):
        lo, hi = bessel_series(n)
        result.append((grid_floor(lo/denhi), grid_ceil(hi/denlo)))
    return result


def omitted_weight():
    # n=N+1 is first omitted. The successor ratio simplifies
    # from the dimension squared times factorial majorant.
    n = N+1
    first = (n+1)**2 * (X**n / factorial(n+1))**2
    ratio = (X/(n+1))**2
    return first / (1-ratio)


def pair_bounds(a, b, coeff, infinite):
    endpoints = []
    for side in (0, 1):
        ws = [(n+1) * coeff[n][side]**2 for n in range(a, b+1)]
        total = F(0)
        for n, wn in zip(range(a, b+1), ws):
            for m, wm in zip(range(a, b+1), ws):
                central = sum((r+1)*coeff[r][side]
                              for r in range(abs(n-m), n+m+1, 2))
                total += wn*wm*central
        endpoints.append(total)
    if infinite:
        if b != N:
            raise ValueError("infinite pair sums must use full outer cap")
        retained = sum((n+1)**2*coeff[n][1]**2 for n in range(a, b+1))
        u = omitted_weight()
        endpoints[1] += 2*retained*u + u*u
    return tuple(endpoints)


def sqrt_upper(v):
    scaled = v*Q*Q
    integer = -(-scaled.numerator // scaled.denominator)
    root = isqrt(integer)
    if root*root < integer:
        root += 1
    return F(root, Q)


def run(fp):
    writer = csv.writer(fp)
    writer.writerow(("cap", "L2_lo", "L2_hi", "LK2_lo", "LK2_hi",
                     "delta2_lo", "delta2_hi", "loss_hi"))
    coeff = coefficients()
    full = pair_bounds(0, N, coeff, True)
    L = sqrt_upper(full[1])
    last = None
    passed = True
    for cap in CAPS:
        kept = pair_bounds(0, cap, coeff, False)
        omitted = pair_bounds(cap+1, N, coeff, True)
        delta = sqrt_upper(omitted[1])
        loss = 6*delta*L**5
        writer.writerow((cap, *map(str, full+kept+omitted+(loss,))))
        if last is not None and loss >= last:
            passed = False
        last = loss
    return passed


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: rim_tail.py OUTPUT_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        passed = run(fp)
    sys.exit(0 if passed else 1)

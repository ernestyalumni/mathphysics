"""Exact Haar and Wilson transfer checks for the one-word shell criterion."""
from fractions import Fraction as Q
from math import comb, log


def character(d):
    """Chebyshev character chi_d in x = tr U."""
    previous, current = [], [1]
    for _ in range(1, d):
        shifted = [0] + current
        for i, coefficient in enumerate(previous):
            shifted[i] -= coefficient
        previous, current = current, shifted
    return current


def haar_pair(d, e, polynomial):
    terms = 0
    for i, a in enumerate(character(d)):
        for j, b in enumerate(character(e)):
            for k, c in enumerate(polynomial):
                power = i + j + k
                if power % 2 == 0:
                    half = power // 2
                    terms += a * b * c * (comb(power, half) // (half + 1))
    return terms


def radial_series(n):
    """Enclose n! 2^n I_n(1) by a positive sum and geometric tail."""
    term = total = Q(1)
    for k in range(1, 12):
        term /= 4 * k * (n + k)
        total += term
    ratio = Q(1, 4 * 12 * (n + 12))
    return total, total + term * ratio / (1 - ratio)


def weight_ratio(d):
    lower, upper = radial_series(d + 2)
    left, right = radial_series(d), radial_series(d + 4)
    leading = Q((d + 4) * (d + 3), (d + 2) * (d + 1))
    return leading * lower**2 / (left[1] * right[1]), leading * upper**2 / (left[0] * right[0])


def main():
    eu, eu2 = Q(3, 4)**2, Q(5, 8)**2
    mean = 1 - 2 * eu * Q(2, 3)
    square = 1 - 4 * eu * Q(2, 3) + 4 * eu2 * Q(8, 15)
    weight = 2 * (Q(1, 8) - Q(1, 4)**2)
    residual = square - mean**2 - weight
    assert (mean, square, weight, residual) == (Q(1, 4), Q(1, 3), Q(1, 8), Q(7, 48))
    print("Haar mean, second moment, one-adjoint and pair masses:", mean, square, weight, residual)
    for d in (3, 5, 9, 17, 33):
        left = haar_pair(d + 2, d, [4, 0, -1])
        right = haar_pair(d + 2, d + 4, [4, 0, -1])
        off_diagonal = -Q(left * right, 12)
        assert off_diagonal == -Q(1, 12)
        assert haar_pair(d, d, [1]) == 1
        print("separately central Haar matrix element", d, off_diagonal)
    for d in (3, 9, 33, 99, 999, 9999):
        lo, hi = weight_ratio(d)
        assert 1 < lo <= hi and hi - lo < Q(1, 10**24)
        print(f"d={d}  upward eigenvalue ratio={float(lo):.10f}  d*log(ratio)={d * log(float(lo)):.9f}")
    for x in (Q(2, 7), Q(8, 9), Q(999, 1000)):
        for s in (2, 4, 12):
            period, n = 2 * (s + 2), 2
            def pair(j):
                return x**j + x**(period - j)
            actual = (pair(n + 1) - pair(n + 2)) / (pair(n) - pair(n + 1))
            prediction = x * (1 - x**(2 * s - 3)) / (1 - x**(2 * s - 1))
            assert actual == prediction
            if s == 2:
                assert actual < Q(1, 3)
    print("nine rational forward/backward thermal ratios agree; distance two from midpoint gives ratio below 1/3")


if __name__ == "__main__":
    main()

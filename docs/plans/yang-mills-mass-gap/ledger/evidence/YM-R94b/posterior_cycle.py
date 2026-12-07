"""Check the normalized high-frequency plaquette contrast without quadrature."""

from fractions import Fraction
from math import factorial


def haar_cosine(n):
    # SU(2) class Haar is (1-cos(2 theta)) dtheta/pi.
    return {0: Fraction(1), 2: Fraction(-1, 2)}.get(abs(n), Fraction(0))


def inner_cosines(n, m):
    return (haar_cosine(n + m) + haar_cosine(n - m)) / 2


def character_frequencies(d):
    return range(1 - d, d, 2)


def pair_characters(d, e):
    # Both characters are real. Haar weights on exponential frequencies after
    # symmetrization have the same constant and +/-2 cosine moments.
    return sum(haar_cosine(n - m) for n in character_frequencies(d)
               for m in character_frequencies(e))


for k in range(3, 32):
    assert haar_cosine(k) == 0 and inner_cosines(k, k) == Fraction(1, 2)
    assert pair_characters(k + 1, k - 1) == 0
    for d in (k - 1, k + 1):
        assert pair_characters(d, d) == 1

# Gamma=1, c=1/2, order 8, four distinct edges. Series upper bound
# for each Bessel ratio has no quadrature or asymptotic error.
upper = sum((Fraction(1, 2)**(d - 1) / factorial(d))**8 for d in (7, 9)) / 8
assert 0 < upper < Fraction(1, 10**44)
print("All 29 plaquette cosine masses, second moments and character pairings agree.")
print(f"At gamma=1, n=8, c=1/2, contrast=1/4, 0<T2<{float(upper):.6g} (rational bound).")

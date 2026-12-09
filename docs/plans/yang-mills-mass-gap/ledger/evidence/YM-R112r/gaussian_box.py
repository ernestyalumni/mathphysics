"""Integer comparison of doubling costs for an isotropic massive Gaussian field."""

from collections import Counter
from decimal import Decimal, getcontext
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import prod


# Eigenvalues of the periodic cycle Laplacian as (a, b) for a + b sqrt(2).
CYCLE = {
    1: [(0, 0)],
    2: [(0, 0), (4, 0)],
    4: [(0, 0), (2, 0), (2, 0), (4, 0)],
    8: [(0, 0), (2, -1), (2, 0), (2, 1), (4, 0), (2, 1), (2, 0), (2, -1)],
}


@lru_cache(maxsize=None)
def determinant(sides, mass_squared):
    spectrum = Counter()
    for mode in product(*(CYCLE[length] for length in sides)):
        a, b = map(sum, zip(*mode))
        spectrum[a + mass_squared, b] += 1
    result = 1
    for (a, b), multiplicity in spectrum.items():
        if b == 0:
            result *= a ** multiplicity
        if b > 0:
            assert spectrum[a, -b] == multiplicity
            result *= (a * a - 2 * b * b) ** multiplicity
    return result


def position_determinant(sides, mass_squared):
    """Independent real-space check by fraction-free elimination on the torus."""
    sites = list(product(*(range(length) for length in sides)))
    index = {site: i for i, site in enumerate(sites)}
    size = len(sites)
    matrix = [[0] * size for _ in sites]
    for i, site in enumerate(sites):
        matrix[i][i] += mass_squared
        for axis, length in enumerate(sides):
            neighbor = list(site)
            neighbor[axis] = (neighbor[axis] + 1) % length
            j = index[tuple(neighbor)]
            matrix[i][i] += 1
            matrix[j][j] += 1
            matrix[i][j] -= 1
            matrix[j][i] -= 1
    previous = 1
    for k in range(size - 1):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                value = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], remainder = divmod(value, previous)
                assert remainder == 0
        previous = pivot
    return matrix[-1][-1]


def cost_ratio(n, third, fourth, mass_squared):
    base = (n, 2 * n, third, fourth)
    doubled = (2 * n, *base[1:])
    return Fraction(determinant(doubled, mass_squared),
                    determinant(base, mass_squared) ** 2)


def strip_determinant(short_sides, length, mass_squared):
    """Cycle determinant in one long direction by the two-root recurrence."""
    result = 1
    for mode in product(*(CYCLE[side] for side in short_sides)):
        a, b = map(sum, zip(*mode))
        assert b == 0
        trace = 2 + mass_squared + a
        previous, current = 2, trace
        for _ in range(1, length):
            previous, current = current, trace * current - previous
        result *= current - 2
    return result


def half_log(ratio):
    return (Decimal(ratio.numerator) / Decimal(ratio.denominator)).ln() / 2


def main():
    getcontext().prec = 60
    cases = cross_checks = 0
    print("mass^2 n a b Q(a,b) bound Q/bound")
    for mass_squared in (1, 2048):
        for n in (1, 2, 4):
            base = cost_ratio(n, 2 * n, 2 * n, mass_squared)
            transverse = [length for length in CYCLE if length >= 2 * n]
            for third, fourth in product(transverse, repeat=2):
                ratio = cost_ratio(n, third, fourth, mass_squared)
                factor = (third // n - 1) * (fourth // n - 1)
                assert 1 < ratio <= base ** factor
                q, bound = half_log(ratio), factor * half_log(base)
                a = (third // (2 * n)).bit_length() - 1
                b = (fourth // (2 * n)).bit_length() - 1
                print(f"{mass_squared:4} {n} {a} {b} {q:.9e} {bound:.9e} {q/bound:.8f}")
                cases += 1
        for sides in ((1, 2, 2, 2), (2, 2, 2, 2), (1, 2, 4, 8), (2, 4, 2, 4)):
            assert prod(sides) <= 64
            assert position_determinant(sides, mass_squared) == determinant(sides, mass_squared)
            cross_checks += 1
    print(f"{cases} exact inequalities passed; {cross_checks} position determinants matched.")
    # Keep the narrow side at two sites, so the only admissible seed scale is one.
    base = cost_ratio(1, 2, 2, 2048)
    wide = Fraction(position_determinant((2, 2, 2, 16), 2048),
                    position_determinant((1, 2, 2, 16), 2048) ** 2)
    assert 1 < wide <= base ** 15
    # 1 + 1/40 < exp(2/80), and exp(2/19) < 1/(1 - 2/19).
    assert base < Fraction(41, 40) and wide > Fraction(19, 17)
    q, bound = half_log(wide), 15 * half_log(base)
    print(f"2048 1 0 3 {q:.9e} {bound:.9e} {q/bound:.8f}")
    print("Elongated box: seed below 1/80, rectangular cost above 1/19.")
    for short_sides in ((1, 2, 2), (2, 2, 2)):
        direct = position_determinant((*short_sides, 16), 2048)
        assert strip_determinant(short_sides, 16, 2048) == direct
    # The review's repair freezes the third side at two sites while n doubles.
    repaired = Fraction(strip_determinant((4, 4, 2), 16, 2048),
                        strip_determinant((2, 4, 2), 16, 2048) ** 2)
    # At n=2, theta=1/2, the new bound is 7 * (1/2)^2 / 40 = 7/160.
    assert 1 < repaired <= 1 + 2 * Fraction(7, 160)
    print(f"At n=2 with the same transverse sides, cost={half_log(repaired):.9e}, bound=7/160.")


if __name__ == "__main__":
    main()

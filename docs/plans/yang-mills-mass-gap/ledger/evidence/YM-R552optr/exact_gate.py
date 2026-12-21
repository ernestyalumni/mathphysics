#!/usr/bin/env python3
"""Exact finite-section gate for the four-dimensional axis symbol."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod


def orbit(point, side):
    return tuple(sorted(min(i, side - 1 - i) for i in point))


def symbol_coefficient(offset):
    if max(map(abs, offset)) > 1:
        return Fraction(0)
    count = sum(x != 0 for x in offset)
    return {
        0: Fraction(1),
        1: Fraction(1, 4),
        3: Fraction(-1, 16),
        4: Fraction(-1, 16),
    }.get(count, Fraction(0))


def solve(matrix, rhs):
    rows = [row[:] + [value] for row, value in zip(matrix, rhs)]
    n = len(rows)
    for col in range(n):
        pivot = next(i for i in range(col, n) if rows[i][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        weight = rows[col][col]
        rows[col] = [x / weight for x in rows[col]]
        for i in range(n):
            if i != col:
                weight = rows[i][col]
                rows[i] = [x - weight * y for x, y in zip(rows[i], rows[col])]
    return [row[-1] for row in rows]


def gate(side):
    points = list(product(range(side), repeat=4))
    orbit_sizes = Counter(orbit(p, side) for p in points)
    keys = sorted(orbit_sizes)
    index = {key: i for i, key in enumerate(keys)}
    representatives = {
        orbit(p, side): p for p in reversed(points)
    }
    size = len(keys)
    matrix = [[Fraction(0) for _ in keys] for _ in keys]
    offsets = [
        (offset, symbol_coefficient(offset))
        for offset in product((-1, 0, 1), repeat=4)
        if symbol_coefficient(offset)
    ]
    for i, key in enumerate(keys):
        rep = representatives[key]
        for offset, coeff in offsets:
            other = tuple(a + b for a, b in zip(rep, offset))
            if all(0 <= x < side for x in other):
                j = index[orbit(other, side)]
                matrix[i][j] += coeff
    for i in range(size):
        for j in range(size):
            assert orbit_sizes[keys[i]] * matrix[i][j] == orbit_sizes[keys[j]] * matrix[j][i]
    assert sum(orbit_sizes.values()) == side**4
    x = solve(matrix, [Fraction(1)] * size)
    assert all(sum(a * b for a, b in zip(row, x)) == 1 for row in matrix)
    return Fraction(side**4) / sum(orbit_sizes[key] * y for key, y in zip(keys, x))


def check_coefficients():
    by_class = {}
    far = []
    for d in product(range(-4, 5), repeat=4):
        c = prod(Fraction(max(0, 4 - abs(i)), 4) for i in d)
        sigma = (-1) ** (sum(d) % 2)
        rho = 1 - Fraction(32, 21) * c - Fraction(1, 7) * sigma
        if not any(d):
            assert Fraction(32, 21) + Fraction(1, 7) - Fraction(2, 3) == 1
        elif max(map(abs, d)) == 1:
            by_class.setdefault(sum(i != 0 for i in d), set()).add(rho)
        else:
            far.append(rho)
    assert by_class == {1: {0}, 2: {0}, 3: {Fraction(1, 2)}, 4: {Fraction(3, 8)}}
    assert min(far) == Fraction(2, 21)
    # Beyond cube support the only coefficients are 1 +/- 1/7.
    assert Fraction(6, 7) > min(far)
    print("coefficient_classes", "0,0,1/2,3/8", "far_min", min(far))


def main():
    print("r,gamma,ge_one")
    result = {}
    for side in range(1, 7):
        value = gate(side)
        result[side] = value
        print(f"{side},{value},{int(value >= 1)}")
    assert result[2] == Fraction(27, 16)
    assert result[3] == Fraction(567, 376)
    assert result[4] == Fraction(625, 501)
    assert all(result[r] >= 1 for r in range(1, 6))
    assert result[6] < 1
    check_coefficients()


if __name__ == "__main__":
    main()

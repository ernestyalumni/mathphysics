#!/usr/bin/env python3
"""Compare the two exact readers and apply the registered decisions."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json
import sys

from orbit import Sqrt41 as Q


def require(condition, label):
    if not condition:
        raise ValueError(label)


def sign(number):
    return (number > 0) - (number < 0)


def qsign(number):
    a, b = number.rational, number.radical
    if a == 0:
        return sign(b)
    if b == 0 or sign(a) == sign(b):
        return sign(a)
    return sign(a) * sign(a * a - 41 * b * b)


def load(path):
    rows = [json.loads(line) for line in Path(path).read_text().splitlines()]
    table = {tuple(row[:-1]): row[-1] for row in rows}
    require(len(table) == len(rows) == 74, "expected 74 distinct rows")
    return rows, table


def test_traces(table):
    centers = tuple(product((0, 1), repeat=3))
    require(all(table["dimension", *bits] == 4 for bits in centers), "center dimensions")
    for period in (1, 2, 6):
        parts = [F(table["sector", *bits, period]) for bits in centers]
        require(all(part > 0 for part in parts), "positive sector traces")
        require(sum(parts) == F(table["full", period]), "full trace sector sum")


def reading(values, coefficient):
    first, second, third = values
    return coefficient * (first - second) - (second - third)


def calibration(q):
    return q / (1 + q + q * q)


def test_raw(table):
    def sequence(label):
        return tuple(F(table["raw", label, k]) for k in (1, 2, 3))

    neutral, winding = sequence("ex"), sequence("z")
    for values, coefficients in (
        (neutral, (calibration(F(1, 8)), F(64, 561), calibration(F(1, 5)))),
        (winding, tuple(map(calibration, (F(1, 5), F(1, 4), F(1, 2))))),
    ):
        require(values[0] > values[1], "positive first difference")
        require(tuple(sign(reading(values, b)) for b in coefficients) == (-1, 0, 1),
                "calibrated paired signs")
    require(reading(neutral, F(1, 8)) > 0, "neutral ordinary false pass")
    require(winding == tuple(F(n, 4097) for n in (1028, 272, 128)), "winding traces")
    b = calibration(F(1, 5))
    require(reading(winding, b) == F(-684, 31 * 4097), "winding calibrated value")
    require(reading(winding, F(1, 5)) == F(36, 5 * 4097), "winding ordinary false pass")
    mixed = sequence("mixed")
    require(mixed == tuple(e + z / 16 for e, z in zip(neutral, winding)),
            "mixed-center cancellation")
    require(reading(mixed, b) > 0, "mixed sign hides the slow transition")
    reverse, adjoint = sequence("reverse"), sequence("reverse_adjoint")
    require(reading(reverse, b) > 0, "one-direction false pass")
    require(tuple(r + a for r, a in zip(reverse, adjoint)) == winding, "adjoint pairing")


def moment(table, label, power, i=0, k=0):
    return Q(*(F(value) for value in table["moment", label, power, i, k]))


def plus(*numbers):
    return sum(numbers, Q())


def subtract(a, b):
    return a + b.scale(-1)


def power(value, exponent):
    result = Q(1)
    for _ in range(exponent):
        result *= value
    return result


def forms(q, m):
    return (
        plus(m[0].scale(q), m[1].scale(-(q + 1)), m[2]),
        plus(m[0].scale(q), m[1].scale(-(2 * q + 1)), m[2].scale(q + 2), m[3].scale(-1)),
    )


def interval(q, m, y):
    d0, d1 = subtract(m[0], m[1]), subtract(m[1], m[2])
    y2 = y * y
    lower = plus(d0.scale(q), d1.scale(-(q + 1)), (y * d1).scale(2), (y2 * d0).scale(-1))
    upper = plus(m[0].scale(q), m[1].scale(-(2 * q + 1)), m[2].scale(q + 2),
                 (y * m[2]).scale(-2), y2 * m[1])
    return lower, upper


def enclosed(value, bounds):
    lower, upper = bounds
    return qsign(subtract(value, lower)) >= 0 and qsign(subtract(upper, value)) >= 0


def test_moments(table):
    one, a = Q(1), Q(F(497, 128), -F(75, 128))
    d = a * a
    lam = Q(F(25, 64), F(3, 64))
    norm = power(Q(82, -8), 2)
    mixed = tuple(moment(table, "mixed", j) for j in range(4))
    for j in range(4):
        a_entry, d_entry = moment(table, "both", j), moment(table, "both", j, 1, 1)
        require((a_entry, d_entry) == (norm * power(a, j), norm * power(d, j)),
                "independent eigenvector moments")
        require(moment(table, "both", j, 1, 0) == moment(table, "both", j, 0, 1) == Q(),
                "orthogonal two-column moments")
        require(mixed[j] == a_entry + d_entry and moment(table, "d_only", j) == d_entry,
                "shared dictionary identities")
    grid = (F(1, 16), F(7, 100), F(1, 12))
    y = (a + d).scale(F(1, 2))
    residual = plus(mixed[2], (y * mixed[1]).scale(-2), y * y * mixed[0])
    gap_gram = plus(mixed[0], mixed[1].scale(-2), mixed[2])
    require(qsign(subtract(gap_gram.scale(F(1, 250)), residual)) > 0, "relative width")
    expected = ((-1, -1, -1, -1), (-1, 1, -1, 1), (1, 1, 1, 1))
    for q, signs in zip(grid, expected):
        f3, f4 = forms(q, mixed)
        lower, upper = interval(q, mixed, y)
        require(enclosed(f4, (lower, upper)), "cubic enclosure")
        require(subtract(upper, lower) == residual, "residual identity")
        require(tuple(map(qsign, (f3, f4, lower, upper))) == signs, "restricted signs")
    for k, ratio in enumerate((a, d)):
        moments = tuple(moment(table, "both", j, k, k) for j in range(4))
        f3, f4 = forms(F(7, 100), moments)
        require(interval(F(7, 100), moments, ratio) == (f4, f4), "zero width on eigenvectors")
        require(qsign(f3) == qsign(f4) == (-1 if k == 0 else 1), "enriched signs")
    for label, expected_sign in (("d_only", 1), ("both", -1)):
        moments = tuple(moment(table, label, n) for n in range(4))
        require(qsign(forms(F(1, 10), moments)[1]) == expected_sign, "hidden neutral mode")
    require(qsign(subtract(Q(F(1, 2)), a)) > 0
            and qsign(subtract(lam.reciprocal().scale(F(1, 2)), Q(F(1, 2)))) > 0,
            "neutral versus charged ordering")
    test_normalization(lam * lam, mixed, grid)


def test_normalization(vacuum, exact, grid):
    scale = 10 ** 12
    numerator = isqrt(41 * scale * scale)
    root_lower, root_upper = F(numerator, scale), F(numerator + 1, scale)
    require(root_lower ** 2 < 41 < root_upper ** 2, "directed square root")
    vlo, vhi = ((F(25, 64) + 3 * root / 64) ** 2 for root in (root_lower, root_upper))
    require(enclosed(vacuum, (Q(vlo), Q(vhi))), "vacuum normalizer enclosure")
    scaled = tuple(power(vacuum.scale(1 / vhi), j) * value for j, value in enumerate(exact))
    for q, expected in zip(grid, ((-1, -1), (-1, 1), (1, 1))):
        pad = (1 + 2 * q) * (1 - vlo / vhi)
        require(pad <= F(1, 10 ** 7), "normalization tolerance")
        lower, upper = interval(q, scaled, Q(F(37, 500)))
        lower = subtract(lower, exact[0].scale(pad))
        upper = upper + exact[0].scale(pad)
        require((qsign(lower), qsign(upper)) == expected, "directed signs")
        require(enclosed(forms(q, exact)[1], (lower, upper)), "normalization enclosure")


def main(left, right):
    rows, table = load(left)
    require(rows == load(right)[0], "independent table mismatch")
    test_traces(table)
    test_raw(table)
    test_moments(table)
    print("74 matching rows, eight sectors and all registered decisions passed")


if __name__ == "__main__":
    main(*sys.argv[1:])

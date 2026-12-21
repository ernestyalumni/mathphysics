#!/usr/bin/env python3
"""Directed physical coefficients and cap-one Cartesian moment enclosures."""

import argparse
import csv
from fractions import Fraction as F
from math import factorial
from pathlib import Path

from d0_cartesian_cap1 import MOMENTS, moment_row as subset_reader
from d0_cartesian_full_cap1 import FIXTURES, HEADER, moment_row


BETA = F(11949, 5000)
SCALE = 10 ** 20
DELTA = F(2, SCALE)
EPSILON = 6 * 8 * DELTA * 5 ** 5 + 5 ** 6 * ((1 + 285 * DELTA) ** 11 - 1)
COEFFICIENT_HEADER = ("n", "lower_num", "lower_den", "upper_num", "upper_den",
                      "rounded_num", "rounded_den")
RATIO_HEADER = ("K", "regime", "subset", "fixture", "quantity",
                "lower_num", "lower_den", "upper_num", "upper_den")


def bessel_interval(n):
    """Positive factored series for I_(n+1)(beta)/(beta/2)."""
    x = BETA / 2
    w = x ** 2
    term = F(1)
    total = term
    for k in range(1, 49):
        term *= w / (k * (n + k + 1))
        total += term
    first_omitted = term * w / (49 * (n + 50))
    successor_ratio = w / (50 * (n + 51))
    prefactor = x ** n / factorial(n + 1)
    return prefactor * total, prefactor * (total + first_omitted / (1 - successor_ratio))


def coefficient_intervals():
    denominator_lower, denominator_upper = bessel_interval(0)
    rows = [(0, F(1), F(1), F(1))]
    for n in range(1, 9):
        lower, upper = bessel_interval(n)
        lower /= denominator_upper
        upper /= denominator_lower
        rounded = F((SCALE * lower.numerator) // lower.denominator, SCALE)
        rows.append((n, lower, upper, rounded))
    return rows


def fraction_fields(*values):
    return tuple(component for value in values for component in (value.numerator, value.denominator))


def moment_rows(law):
    for subset, fixture, active in FIXTURES:
        for name, value in zip(MOMENTS, moment_row(active, law, law)):
            yield (1, "physical", subset, fixture, name, *fraction_fields(value))


def interval_sum(*intervals):
    return (sum((lo for lo, _ in intervals), F(0)),
            sum((hi for _, hi in intervals), F(0)))


def interval_negate(interval):
    return -interval[1], -interval[0]


def interval_divide(numerator, denominator):
    assert denominator[0] > 0
    endpoints = [a / b for a in numerator for b in denominator]
    return min(endpoints), max(endpoints)


def table(rows):
    return {(subset, fixture, name): F(numerator, denominator)
            for _, _, subset, fixture, name, numerator, denominator in rows}


def ratio_rows(raw_rows, mean_floor):
    raw = table(raw_rows)
    one = (F(1), F(1))
    for subset, fixture, _ in FIXTURES:
        intervals = {name: (raw[subset, fixture, name] - EPSILON,
                            raw[subset, fixture, name] + EPSILON) for name in MOMENTS}
        M = (max(mean_floor, intervals["M"][0]), intervals["M"][1])
        assert M[0] <= M[1]
        M2 = (M[0] ** 2, M[1] ** 2)
        U, V = intervals["U"], intervals["V"]
        U0, V0, Z = intervals["U0"], intervals["V0"], intervals["Z"]
        values = {
            "M": M,
            "M2": M2,
            "e_open": interval_sum(interval_divide(U, M2), interval_negate(one)),
            "e_closed": interval_sum(interval_divide(U0, M2), interval_negate(one)),
            "u": interval_sum(interval_divide(Z, M2), interval_negate(one)),
            "w_total": interval_sum(interval_divide(interval_sum(V, interval_negate(U),
                                                                  interval_negate(Z)), M2), one),
            "w_invariant": interval_sum(interval_divide(interval_sum(V0, interval_negate(U0),
                                                                      interval_negate(Z)), M2), one),
            "t": interval_divide(interval_sum(V, interval_negate(U)), M2),
        }
        for name, interval in values.items():
            yield (1, "physical", subset, fixture, name, *fraction_fields(*interval))


def write_csv(path, header, rows):
    with path.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run_controls(coefficients, raw_rows, ratios, law, mean_floor):
    assert len(coefficients) == 9
    for n, lower, upper, rounded in coefficients:
        assert 0 <= rounded <= lower <= upper <= 1, n
        assert upper - lower < F(1, SCALE), n
        assert upper - rounded <= DELTA, n
    assert EPSILON < F(1, 10 ** 12)
    assert mean_floor > F(1, 8)
    raw = table(raw_rows)
    assert len(raw) == len(raw_rows) == 60
    for subset, fixture, active in FIXTURES:
        if subset == "12-13":
            # Three exact two-rim checks through the older independently
            # factored Cartesian path, using the same rounded coefficient list.
            assert tuple(raw[subset, fixture, name] for name in MOMENTS) == subset_reader(active, law, law)
        if fixture.endswith("-conj") or fixture.endswith("-swap"):
            assert all(raw[subset, fixture, name] == raw[subset, fixture[:-5], name]
                       for name in MOMENTS)
    widths = [F(upper_num, upper_den) - F(lower_num, lower_den)
              for _, _, _, _, _, lower_num, lower_den, upper_num, upper_den in ratios]
    assert len(widths) == 80 and all(0 <= width < F(1, 10 ** 6) for width in widths)
    return max(widths)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coefficients", type=Path, required=True)
    parser.add_argument("--moments", type=Path, required=True)
    parser.add_argument("--ratios", type=Path, required=True)
    arguments = parser.parse_args()
    coefficients = coefficient_intervals()
    law = tuple(row[3] for row in coefficients)
    raw = list(moment_rows(law))
    # Integrate each Y at fixed frames: 1+4 alpha_1^2 beta_1 tau >=
    # 1-4 alpha_1^2 beta_1. At isotropy beta_1=alpha_1, and there are
    # at most three active rims. This is a positive physical bound.
    mean_floor = (1 - 4 * coefficients[1][2] ** 3) ** 3
    ratios = list(ratio_rows(raw, mean_floor))
    write_csv(arguments.coefficients, COEFFICIENT_HEADER,
              [(n, *fraction_fields(lower, upper, rounded))
               for n, lower, upper, rounded in coefficients])
    write_csv(arguments.moments, HEADER, raw)
    write_csv(arguments.ratios, RATIO_HEADER, ratios)
    maximum_width = run_controls(coefficients, raw, ratios, law, mean_floor)
    print(f"9 directed coefficients, {len(raw)} rational moments, {len(ratios)} directed intervals; "
          "all coefficient, mean-floor, two-rim, invariance and width assertions pass")
    print("Certified epsilon < 1e-12; maximal interval width < 1e-6.")
    print(f"epsilon={EPSILON}")
    print(f"maximum_ratio_width={maximum_width}")


if __name__ == "__main__":
    main()

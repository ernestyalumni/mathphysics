#!/usr/bin/env python3
"""Directed rational full-spin SU(2) purity on the registered two-site grid."""

import argparse
import hashlib
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial, isqrt, lcm
from pathlib import Path
from typing import NamedTuple


R441_SHA256 = "699a068f4834a5b2d6c8cd08d52febeacd2d4d94096492b45a4645a30ec324b5"
RANKS = (7, 6, 6, 6, 34, 24, 24, 18)
CATALAN = (1, 1, 2, 5)
R419_COEFFICIENTS = (
    (1, 0, 2, 0, 4, 0, 0),
    (0, 2, 0, 4, 0, 0, 0),
    (0, 2, 0, 4, 0, 0, 0),
    (0, 0, 6, 0, 0, 0, 0),
    (0, 0, 1, 0, 8, 0, 25),
    (0, 0, 0, 4, 0, 20, 0),
    (0, 0, 0, 4, 0, 20, 0),
    (0, 0, 0, 0, 18, 0, 0),
)
TEMPORAL = ("0.15", "0.18", "0.24", "2.3898")
SPATIAL = ("0", "0.002", "0.005", "0.01")
PERIODS = (2, 4)
ELECTRIC_CAP = 8
INTERNAL_PLACES = 36
DISPLAY_PLACES = 12
SCALE = 10 ** INTERNAL_PLACES
SERIES_DEGREE = 40


class Enclosure(NamedTuple):
    lower: Fraction
    upper: Fraction


class MagneticSector(NamedTuple):
    weights: tuple
    first: list
    second: list


class IntegerSector(NamedTuple):
    weights: tuple
    matrix: list
    divisor: int


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(*fields):
    print("audit", *fields, file=sys.stderr)


def round_scaled(value, scale, upward):
    quotient, residual = divmod(value.numerator * scale, value.denominator)
    return quotient + int(upward and residual != 0)


def decimal_endpoint(value, places, upward):
    scale = 10 ** places
    units = round_scaled(value, scale, upward)
    require(units >= 0, "decimal endpoint outside the positive convention")
    whole, decimal = divmod(units, scale)
    return f"{whole}.{decimal:0{places}d}"


def format_bounds(interval, places=DISPLAY_PLACES):
    return (
        decimal_endpoint(interval.lower, places, False),
        decimal_endpoint(interval.upper, places, True),
    )


def sqrt_upper(value):
    require(value >= 0, "negative squared norm in the leakage bound")
    radicand = value.numerator * SCALE * SCALE
    root = isqrt(radicand // value.denominator)
    if value.denominator * root * root != radicand:
        root += 1
    return Fraction(root, SCALE)


def positive_series(first, term_ratio):
    term, partial = first, first
    for degree in range(1, SERIES_DEGREE + 1):
        term *= term_ratio(degree)
        partial += term
    next_term = term * term_ratio(SERIES_DEGREE + 1)
    later_ratio = term_ratio(SERIES_DEGREE + 2)
    require(0 <= later_ratio < 1, "geometric series remainder does not converge")
    return Enclosure(partial, partial + next_term / (1 - later_ratio))


def exp_bounds(value):
    require(value >= 0, "positive exponential rule needs a nonnegative argument")
    series = positive_series(Fraction(1), lambda degree: value / degree)
    return Enclosure(
        Fraction(round_scaled(series.lower, SCALE, False), SCALE),
        Fraction(round_scaled(series.upper, SCALE, True), SCALE),
    )


def bessel_bounds(order, half_t):
    first = half_t ** order / factorial(order)
    return positive_series(
        first, lambda degree: half_t ** 2 / (degree * (degree + order))
    )


def electric_ratio_units(t):
    half_t = t / 2
    normalizer = bessel_bounds(1, half_t)
    lower, upper = [SCALE], [SCALE]
    for label in range(1, ELECTRIC_CAP + 1):
        bessel = bessel_bounds(label + 1, half_t)
        lo = round_scaled(bessel.lower / normalizer.upper, SCALE, False)
        hi = round_scaled(bessel.upper / normalizer.lower, SCALE, True)
        require(0 < lo <= hi <= lower[-1], "electric ratio interval is not ordered")
        lower.append(lo)
        upper.append(hi)
    return lower, upper


def factorial_tail(t, period):
    first = ELECTRIC_CAP + 1
    half_t = t / 2
    first_term = (first + 1) ** 2 * (half_t ** first / factorial(first + 1)) ** period
    ratio = half_t ** period / ((first + 1) ** 2 * (first + 2) ** (period - 2))
    require(0 <= ratio < 1, "factorial tail ratio did not close")
    tail = 6 * first_term / (1 - ratio)
    require(tail < 1, "tagged-link tail does not bound the full electric trace")
    return tail


def support_masks():
    sectors = [[] for _ in RANKS]
    for support in range(64):
        x0, y0, z0, x1, y1, z1 = ((support >> edge) & 1 for edge in range(6))
        z = z0 + z1
        if z % 2:
            continue
        count = CATALAN[x0 + y0 + z // 2] * CATALAN[x1 + y1 + z // 2]
        sector = (x0 ^ x1) + 2 * (y0 ^ y1) + 4 * z1
        sectors[sector].extend([support] * count)
    require(tuple(map(len, sectors)) == RANKS, "basis support ranks differ from R441")
    for supports, reference in zip(sectors, R419_COEFFICIENTS):
        counts = Counter(mask.bit_count() for mask in supports)
        require(tuple(counts[degree] for degree in range(7)) == reference,
                "R441 support enumeration differs from an R419 sector polynomial")
    return sectors


def read_matrices(path):
    raw = path.read_bytes()
    actual_digest = hashlib.sha256(raw).hexdigest()
    require(actual_digest == R441_SHA256, f"R441 input digest mismatch ({actual_digest})")
    lines = raw.decode("ascii").splitlines()
    expected_lines = len(RANKS) + 3 * sum(rank * (rank + 1) // 2 for rank in RANKS)
    require(len(lines) == expected_lines, "R441 input is not the complete matrix table")
    for sector, rank in enumerate(RANKS):
        require(lines[sector].split() == ["rank", str(sector), str(rank)],
                f"unexpected R441 rank row for sector {sector}")

    cursor = len(RANKS)
    matrices = []
    for order in range(3):
        sectors = []
        for sector, rank in enumerate(RANKS):
            matrix = [[Fraction(0)] * rank for _ in range(rank)]
            for i in range(rank):
                for j in range(i, rank):
                    row = lines[cursor].split()
                    cursor += 1
                    prefix = ["entry", str(order), str(sector), str(i), str(j)]
                    require(len(row) == 6 and row[:5] == prefix,
                            f"unexpected R441 entry order at line {cursor}")
                    value = Fraction(row[5])
                    require(str(value) == row[5] and abs(value) <= 6 ** order,
                            f"invalid R441 entry magnitude or encoding at line {cursor}")
                    matrix[i][j] = matrix[j][i] = value
            sectors.append(matrix)
        matrices.append(sectors)
    audit("seal", actual_digest, expected_lines)
    return matrices


def inverse_gram(gram):
    rank = len(gram)
    rows = [
        list(source) + [Fraction(int(i == j)) for j in range(rank)]
        for i, source in enumerate(gram)
    ]
    for i in range(rank):
        pivot = rows[i][i]
        require(pivot > 0, "nonpositive leading pivot in an R441 Gram block")
        rows[i] = [value / pivot for value in rows[i]]
        for j in range(rank):
            factor = rows[j][i]
            if j != i and factor:
                rows[j] = [value - factor * reference
                           for value, reference in zip(rows[j], rows[i])]
    return [row[rank:] for row in rows]


def rational_product(left, right):
    columns = list(zip(*right))
    return [
        [sum(a * b for a, b in zip(row, column) if a and b) for column in columns]
        for row in left
    ]


def magnetic_coordinates(matrices, supports):
    grams, firsts, seconds = matrices
    magnetic = []
    variance = [Fraction(0) for _ in range(7)]
    support_counts = [0] * 7
    for sector, (masks, gram, first, second) in enumerate(zip(supports, grams, firsts, seconds)):
        rank = len(masks)
        for matrix in (gram, first, second):
            require(all(matrix[i][j] == matrix[j][i] for i in range(rank) for j in range(i)),
                    f"nonsymmetric R441 block in sector {sector}")
        require(all(gram[i][i] == 1 for i in range(rank)), "nonunit R441 Gram diagonal")
        require(all(masks[i] == masks[j] or gram[i][j] == 0
                    for i in range(rank) for j in range(i)),
                "R441 Gram mixes electric supports")

        inverse = inverse_gram(gram)
        first_coordinates = rational_product(inverse, first)
        second_coordinates = rational_product(inverse, second)
        weights = tuple(mask.bit_count() for mask in masks)
        for i, weight in enumerate(weights):
            square_diagonal = sum(first_coordinates[i][j] * first_coordinates[j][i]
                                  for j in range(rank))
            variance[weight] += second_coordinates[i][i] - square_diagonal
            support_counts[weight] += 1
        magnetic.append(MagneticSector(weights, first_coordinates, second_coordinates))

    require(all(term >= 0 for term in variance) and any(term > 0 for term in variance),
            "magnetic leakage coefficients failed their positivity gate")
    audit("variance-by-electric-degree", *(str(term) for term in variance))
    return magnetic, variance, support_counts


def vertex_multiplicity(h, k, b, c):
    if (b + c) % 2:
        return 0
    total = 0
    for u in range(0, 2 * h + 1, 2):
        for v in range(0, 2 * k + 1, 2):
            lower = max(abs(u - v), abs(b - c))
            upper = min(u + v, b + c)
            total += max(0, (upper - lower) // 2 + 1)
    return total


def check_fundamental_fusion():
    counts = [[0] * 7 for _ in RANKS]
    for h0, k0, b, h1, k1, c in product(range(2), repeat=6):
        multiplicity = vertex_multiplicity(h0, k0, b, c) * vertex_multiplicity(h1, k1, b, c)
        sector = (h0 ^ h1) + 2 * (k0 ^ k1) + 4 * c
        counts[sector][h0 + k0 + b + h1 + k1 + c] += multiplicity
    require(tuple(map(tuple, counts)) == R419_COEFFICIENTS,
            "cap-one spin fusion differs from the eight R419 polynomials")
    audit("R419", "eight retained polynomials match fusion and the R441 support degrees")


def fusion_table(cap):
    labels = tuple(product(range(cap + 1), repeat=2))
    pairs = [
        (b, c, tuple(vertex_multiplicity(h, k, b, c) for h, k in labels))
        for b, c in labels
    ]
    return labels, pairs


def capped_electric_trace(weights, period, table):
    labels, pairs = table
    powers = [value ** period for value in weights]
    loop_weights = [powers[h] * powers[k] for h, k in labels]
    numerator = 0
    for b, c, multiplicities in pairs:
        one_site = sum(weight * size for weight, size in zip(loop_weights, multiplicities))
        numerator += powers[b] * powers[c] * one_site ** 2
    return Fraction(numerator, SCALE ** (6 * period))


def electric_enclosures(t, ratios, cap_one, cap_eight):
    lower_ratios, upper_ratios = ratios
    full, retained, omitted = {}, {}, {}
    for period in PERIODS:
        factor = factorial_tail(t, period)
        lo_small = capped_electric_trace(lower_ratios, period, cap_one)
        hi_small = capped_electric_trace(upper_ratios, period, cap_one)
        lo_big = capped_electric_trace(lower_ratios, period, cap_eight)
        hi_big = capped_electric_trace(upper_ratios, period, cap_eight)
        retained[period] = Enclosure(lo_small, hi_small)
        full[period] = Enclosure(lo_big, hi_big / (1 - factor))
        omitted[period] = Enclosure(
            max(Fraction(0), full[period].lower - hi_small),
            full[period].upper - lo_small,
        )
        require(0 <= omitted[period].lower <= omitted[period].upper,
                "invalid omitted electric trace")
    return full, retained, omitted


def quadratic_trace(matrix):
    return sum(
        row[i] * row[i] + 2 * sum(row[j] * matrix[j][i] for j in range(i))
        for i, row in enumerate(matrix)
    )


def sparse_integer_square(matrix):
    sparse = [[(j, value) for j, value in enumerate(row) if value] for row in matrix]
    squared = []
    for row in sparse:
        out = [0] * len(matrix)
        for k, left in row:
            for j, right in sparse[k]:
                out[j] += left * right
        squared.append(out)
    return squared


def trace_moments(matrix, divisor):
    second = quadratic_trace(matrix)
    fourth = quadratic_trace(sparse_integer_square(matrix))
    return Fraction(second, divisor ** 2), Fraction(fourth, divisor ** 4)


def compression_polynomial(s, coordinates):
    polynomial = []
    for weights, first, second in coordinates:
        matrices = [
            [int(i == j) + s * a + s * s * b / 2
             for j, (a, b) in enumerate(zip(first_row, second_row))]
            for i, (first_row, second_row) in enumerate(zip(first, second))
        ]
        divisor = lcm(*(value.denominator for row in matrices for value in row))
        integers = [[value.numerator * (divisor // value.denominator) for value in row]
                    for row in matrices]
        polynomial.append(IntegerSector(weights, integers, divisor))
    return polynomial


def compressed_moments(ratio_units, compressed):
    row_factors = [ratio_units ** degree * SCALE ** (6 - degree) for degree in range(7)]
    total_second, total_fourth = Fraction(0), Fraction(0)
    for weights, matrix, divisor in compressed:
        electric_product = [
            [row_factors[degree] * value for value in row]
            for degree, row in zip(weights, matrix)
        ]
        second, fourth = trace_moments(electric_product, divisor * SCALE ** 6)
        total_second += second
        total_fourth += fourth
    return total_second, total_fourth


def retained_enclosures(lower_ratio, upper_ratio, compressed, delta_three):
    low = compressed_moments(lower_ratio, compressed)
    high = compressed_moments(upper_ratio, compressed)
    stretch = 2 * delta_three
    require(0 <= stretch < 1, "magnetic polynomial relative remainder is too large")
    require(all(0 < a <= b for a, b in zip(low, high)),
            "retained electric trace monotonicity check failed")
    return {
        period: Enclosure((1 - stretch) ** period * a, (1 + stretch) ** period * b)
        for period, a, b in zip(PERIODS, low, high)
    }


def leakage_bound(s, delta_two, upper_ratios, variance, counts):
    a = Fraction(upper_ratios[1], SCALE)
    a2 = Fraction(upper_ratios[2], SCALE)
    variance_trace = sum(coefficient * a ** degree for degree, coefficient in enumerate(variance))
    electric_trace = sum(count * a ** degree for degree, count in enumerate(counts))
    return a2 * (abs(s) * sqrt_upper(variance_trace) + delta_two * sqrt_upper(electric_trace)) ** 2


def assemble_traces(retained, omitted, b, e_star, leakage):
    norm_loss = b * b + e_star * e_star + (b + e_star) ** 2
    fourth_loss = 2 * leakage * leakage + 2 * norm_loss * leakage
    losses = {2: 2 * leakage, 4: fourth_loss}
    return {
        period: Enclosure(
            retained[period].lower + omitted[period].lower / b ** period,
            retained[period].upper + omitted[period].upper * b ** period + losses[period],
        )
        for period in PERIODS
    }


def purity(traces):
    second, fourth = traces[2], traces[4]
    require(second.lower > 0, "zero lower second trace")
    interval = Enclosure(
        max(Fraction(0), fourth.lower / second.upper ** 2),
        min(Fraction(1), fourth.upper / second.lower ** 2),
    )
    require(interval.lower <= interval.upper, "empty purity interval")
    return interval


def check_matrix_control():
    matrix = [[4, 1], [1, 1]]
    second, fourth = trace_moments(matrix, 4)
    direct = {period: sum(product_entries(matrix, walk)
                          for walk in product(range(2), repeat=period))
              for period in PERIODS}
    require(second == Fraction(direct[2], 16) == Fraction(19, 16),
            "hand matrix second trace mismatch")
    require(fourth == Fraction(direct[4], 256) == Fraction(343, 256),
            "hand matrix fourth trace mismatch")
    b, e_star, leakage = Fraction(1), Fraction(1, 4), Fraction(1, 16)
    retained = {period: Enclosure(b ** period, b ** period) for period in PERIODS}
    # Here assemble_traces needs the true E moments and no magnetic scaling.
    omitted = {period: Enclosure(e_star ** period, e_star ** period) for period in PERIODS}
    mixed = assemble_traces(retained, omitted, b, e_star, leakage)
    require(mixed[2].upper == second and mixed[4].upper == fourth,
            "nonzero-leakage block control failed")
    audit("matrix-leakage-control", second, fourth)


def product_entries(matrix, walk):
    value = 1
    for i, left in enumerate(walk):
        value *= matrix[left][walk[(i + 1) % len(walk)]]
    return value


def threshold_interval(denominator):
    positive = exp_bounds(Fraction(1, denominator))
    return Enclosure(1 / positive.upper, 1 / positive.lower)


def threshold_decision(interval, threshold):
    if interval.lower > threshold.upper:
        return "pass"
    if interval.upper < threshold.lower:
        return "exclude"
    return "unresolved"


def report_grid(coordinates, variance, support_counts):
    cap_one, cap_eight = fusion_table(1), fusion_table(ELECTRIC_CAP)
    thresholds = [threshold_interval(n) for n in (45, 80)]
    displayed_thresholds = [Enclosure(*(Fraction(x) for x in format_bounds(interval)))
                            for interval in thresholds]
    for denominator, threshold in zip((45, 80), thresholds):
        audit("threshold", denominator, *format_bounds(threshold, INTERNAL_PLACES))
    spatial_data = [(label, Fraction(label), compression_polynomial(Fraction(label), coordinates))
                    for label in SPATIAL]
    changed = []
    predicted = (("pass", "pass"), ("pass", "exclude"), ("exclude", "exclude"),
                 ("exclude", "exclude"))
    prediction_differences = []
    display_sensitive = []
    for t_index, t_label in enumerate(TEMPORAL):
        t = Fraction(t_label)
        ratios = electric_ratio_units(t)
        lower, upper = ratios
        electric, electric_retained, omitted = electric_enclosures(t, ratios, cap_one, cap_eight)
        for label in (1, 2):
            ratio = Enclosure(Fraction(lower[label], SCALE), Fraction(upper[label], SCALE))
            audit("bessel", t_label, label, *format_bounds(ratio, INTERNAL_PLACES))
        for period in PERIODS:
            audit("factorial-tail", t_label, period, str(factorial_tail(t, period)))
        for s_label, s, polynomial in spatial_data:
            x = 6 * abs(s)
            b = exp_bounds(x).upper
            delta_two, delta_three = b * x * x / 2, b * x ** 3 / 6
            retained = retained_enclosures(lower[1], upper[1], polynomial, delta_three)
            leakage = leakage_bound(s, delta_two, upper, variance, support_counts)
            e_star = b * Fraction(upper[2], SCALE)
            traces = assemble_traces(retained, omitted, b, e_star, leakage)
            if s == 0:
                require(leakage == 0 and retained == electric_retained,
                        "zero-spatial retained electric polynomial or leakage mismatch")
                for period in PERIODS:
                    require(traces[period].lower <= electric[period].lower
                            <= electric[period].upper <= traces[period].upper,
                            "zero-spatial block interval misses independent electric interval")

            enclosure = purity(traces)
            low_only = purity(retained)
            if low_only.upper < enclosure.lower or enclosure.upper < low_only.lower:
                changed.append((t_label, s_label, low_only, enclosure))
            decisions = tuple(threshold_decision(enclosure, threshold) for threshold in thresholds)
            if s <= Fraction(1, 200) and decisions != predicted[t_index]:
                prediction_differences.append((t_label, s_label, *decisions))

            printed = format_bounds(enclosure)
            displayed = Enclosure(*(Fraction(value) for value in printed))
            display_decisions = tuple(threshold_decision(displayed, threshold)
                                      for threshold in displayed_thresholds)
            if display_decisions != decisions:
                display_sensitive.append((t_label, s_label, *decisions, *display_decisions))
            for period in PERIODS:
                print("trace", t_label, s_label, period, *format_bounds(traces[period]), sep="\t")
            print("purity", t_label, s_label, *printed, *decisions, sep="\t")

    require(changed, "registered B-only versus all-spin control did not resolve")
    t_label, s_label, low_only, enclosure = changed[0]
    audit("B-only-control", t_label, s_label, *format_bounds(low_only), *format_bounds(enclosure))
    audit("zero-spatial", "all four block enclosures contain their independent electric intervals")
    audit("display-sensitive-count", len(display_sensitive))
    for discrepancy in display_sensitive:
        audit("display-sensitive", *discrepancy)
    if prediction_differences:
        for discrepancy in prediction_differences:
            audit("prediction-difference", *discrepancy)
    else:
        audit("predictions", "all twelve registered cells agree")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sealed_matrix", type=Path)
    args = parser.parse_args()

    matrices = read_matrices(args.sealed_matrix)
    check_matrix_control()
    check_fundamental_fusion()
    coordinates, variance, counts = magnetic_coordinates(matrices, support_masks())
    report_grid(coordinates, variance, counts)


if __name__ == "__main__":
    main()

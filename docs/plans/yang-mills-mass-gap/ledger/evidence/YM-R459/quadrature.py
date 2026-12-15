#!/usr/bin/env python3
"""R459 exact four-period Gauss and Lobatto purity enclosures."""

import argparse
import hashlib
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import NamedTuple


INPUT_SHA256 = "01ed3a83ea8822024bb861afc69ee0086f37269c17689c994406c908ea1049fb"
CASES = ("A", "B", "C", "Z")
PERIODS = (1, 2, 3, 4, 8)
SECTORS = range(8)
TAGS = range(9)
EPSILONS = tuple(Fraction(x) for x in ("0", "1/10000", "1/1000", "1/100", "1/20"))
SUPPORT_SCALE = 1 << 40
OUTPUT_SCALE = 10 ** 12
BISECTION_STEPS = 100
ZERO = Fraction(0)
ONE = Fraction(1)


class Interval(NamedTuple):
    lower: Fraction
    upper: Fraction


class Witness(NamedTuple):
    moments: tuple
    gaussian: tuple
    lobatto: tuple


class Result(NamedTuple):
    plain: Interval
    best: Interval
    lower_search: Interval
    upper_search: Interval


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(*fields):
    print("audit", *fields, file=sys.stderr)


def read_stream(path):
    raw = path.read_bytes()
    actual_digest = hashlib.sha256(raw).hexdigest()
    require(actual_digest == INPUT_SHA256, f"R454 table seal mismatch ({actual_digest})")
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 160, "expected the complete 160-row R454 table")
    center = {}
    held_out = {}
    cursor = 0
    for case in CASES:
        central_rows = []
        for period in PERIODS:
            values = []
            for sector in SECTORS:
                fields = lines[cursor].split()
                cursor += 1
                prefix = [case, str(period), str(sector)]
                require(len(fields) == 4 and fields[:3] == prefix,
                        f"unexpected R454 row key at line {cursor}")
                value = int(fields[-1])
                require(value >= 0 and str(value) == fields[-1] and (case == "Z" or value > 0),
                        f"invalid R454 integer at line {cursor}")
                values.append(value)
            if period == 8:
                held_out[case] = sum(values)
            else:
                central_rows.append(tuple(values))
        center[case] = tuple(central_rows)
    audit("seal", actual_digest, cursor)
    return center, held_out


def grouping(tag):
    if tag == 0:
        return (tuple(SECTORS),)
    if tag == 8:
        return tuple((sector,) for sector in SECTORS)
    return tuple(
        tuple(sector for sector in SECTORS if (tag & sector).bit_count() % 2 == parity)
        for parity in (0, 1)
    )


def normalized_groups(central_rows, tag):
    scale = sum(central_rows[0])
    require(scale > 0, "zero normalizer in ordinary period one")
    return tuple(
        tuple(Fraction(sum(row[sector] for sector in group), scale ** period)
              for period, row in enumerate(central_rows, start=1))
        for group in grouping(tag)
    )


def polynomial_product(left, right):
    coefficients = [ZERO] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    return tuple(coefficients)


def seventh_remainder(divisor):
    require(len(divisor) == 5 and divisor[-1] == 1, "quadrature divisor must be monic quartic")
    remainder = [ZERO] * 7 + [ONE]
    for degree in range(7, 3, -1):
        coefficient = remainder[degree]
        for i, term in enumerate(divisor):
            remainder[degree - 4 + i] -= coefficient * term
    require(all(value == 0 for value in remainder[4:]), "inexact polynomial remainder")
    return tuple(remainder[:4])


def gaussian_witness(center):
    m0, m1, m2, m3 = center
    require(all(value > 0 for value in center), "nonzero group has a vanishing positive moment")
    determinant = m0 * m2 - m1 * m1
    require(determinant >= 0, "Gaussian moment determinant is negative")
    if determinant == 0:
        mean = m1 / m0
        require(m2 == m0 * mean ** 2 and m3 == m0 * mean ** 3,
                "exact one-node moments are inconsistent")
        linear = (-mean, ONE)
        quadratic = polynomial_product(linear, linear)
    else:
        u = (m0 * m3 - m1 * m2) / determinant
        v = (m1 * m3 - m2 * m2) / determinant
        require(u >= 0 and v >= 0 and u * u >= 4 * v,
                "Gaussian polynomial does not have real nonnegative roots")
        quadratic = (v, -u, ONE)
    return seventh_remainder(polynomial_product(quadratic, quadratic))


def upper_support(moment_upper):
    require(moment_upper > 0, "positive group has no fourth-period support bound")
    numerator = moment_upper.numerator * SUPPORT_SCALE ** 4
    denominator = moment_upper.denominator
    units = isqrt(isqrt(numerator // denominator))
    if units ** 4 * denominator != numerator:
        units += 1
    require((units - 1) ** 4 * denominator < numerator <= units ** 4 * denominator,
            "support endpoint is not the least dyadic fourth-root upper bound")
    return Fraction(units, SUPPORT_SCALE)


def lobatto_witness(center, fourth_upper):
    _, m1, m2, m3 = center
    support = upper_support(fourth_upper)
    denominator = support * m1 - m2
    require(denominator >= 0, "Lobatto interior-node denominator is negative")
    middle = (support * m2 - m3) / denominator if denominator else support / 2
    require(0 <= middle <= support, "Lobatto interior node is outside support")
    endpoints = polynomial_product((ZERO, ONE), (-support, ONE))
    middle_linear = (-middle, ONE)
    middle_double = polynomial_product(middle_linear, middle_linear)
    return seventh_remainder(polynomial_product(endpoints, middle_double))


def witnesses(groups, epsilon):
    factor = ONE + epsilon
    result = []
    for central in groups:
        if central[0] == 0:
            require(all(value == 0 for value in central), "zero group has a nonzero moment")
            continue
        intervals = tuple(Interval(value / factor, value * factor) for value in central)
        result.append(Witness(
            intervals, gaussian_witness(central), lobatto_witness(central, intervals[3].upper)
        ))
    require(result, "ordinary trace has no nonzero groups")
    return result


def signed_endpoint(coefficient, interval, upward):
    endpoint = interval.upper if (coefficient >= 0) == upward else interval.lower
    return coefficient * endpoint


def coefficients_for(witness, upward):
    return witness.lobatto if upward else witness.gaussian


def signed_sum(terms, upward, stop):
    return sum(
        signed_endpoint(coefficient, bound, upward)
        for witness in terms
        for coefficient, bound in zip(coefficients_for(witness, upward)[:stop], witness.moments[:stop])
    )


def binary_certificate(predicate, upward):
    lower, upper = ZERO, ONE
    for _ in range(BISECTION_STEPS):
        middle = (lower + upper) / 2
        if predicate(middle) == upward:
            upper = middle
        else:
            lower = middle
    return Interval(lower, upper)


def shared_search(terms, b_interval, exact_b, upward):
    first_three = signed_sum(terms, upward, 3)
    fourth = [(coefficients_for(witness, upward)[3], witness.moments[3]) for witness in terms]
    if upward:
        slope, offset = 2 * exact_b, exact_b * exact_b
        require(slope * b_interval.lower > offset,
                "chosen fourth-moment tangent is not positive on the input interval")
    else:
        slope = b_interval.lower + b_interval.upper
        offset = b_interval.lower * b_interval.upper

    def certifies(candidate):
        endpoint = first_three + candidate * offset
        for coefficient, moment in fourth:
            endpoint += signed_endpoint(coefficient - candidate * slope, moment, upward)
        return endpoint <= 0 if upward else endpoint >= 0

    return binary_certificate(certifies, upward)


def estimate(groups, epsilon):
    terms = witnesses(groups, epsilon)
    exact_b = sum(group[3] for group in groups)
    b_interval = Interval(sum(witness.moments[3].lower for witness in terms),
                          sum(witness.moments[3].upper for witness in terms))
    require(b_interval.lower > 0 and b_interval.lower <= exact_b <= b_interval.upper,
            "ordinary fourth-period trace has no positive interval")

    lower_numerator = signed_sum(terms, False, 4)
    upper_numerator = signed_sum(terms, True, 4)
    plain = Interval(max(ZERO, lower_numerator / b_interval.upper ** 2),
                     min(ONE, upper_numerator / b_interval.lower ** 2))
    require(0 <= plain.lower <= plain.upper <= 1, "empty interval-division purity enclosure")

    lower = shared_search(terms, b_interval, exact_b, False)
    upper = shared_search(terms, b_interval, exact_b, True)
    lower = Interval(max(plain.lower, lower.lower), max(plain.lower, lower.upper))
    upper = Interval(min(plain.upper, upper.lower), min(plain.upper, upper.upper))
    best = Interval(lower.lower, upper.upper)
    require(plain.lower <= best.lower <= best.upper <= plain.upper,
            "linear correlation bounds are inconsistent")
    return Result(plain, best, lower, upper)


def units(value, upward):
    numerator = value.numerator * OUTPUT_SCALE
    quotient, remainder = divmod(numerator, value.denominator)
    return quotient + int(upward and remainder != 0)


def output_row(case, epsilon, tag, result):
    printed = (
        units(result.plain.lower, False), units(result.plain.upper, True),
        units(result.best.lower, False), units(result.best.upper, True),
    )
    print("QUAD", case, epsilon, tag, *printed)
    for label, bracket, upward in (
        ("lower", result.lower_search, False), ("upper", result.upper_search, True)
    ):
        if units(bracket.lower, upward) != units(bracket.upper, upward):
            audit("decimal-boundary", case, epsilon, tag, label, bracket.lower, bracket.upper)
    return printed


def contains_held_out(result, printed, actual):
    return (
        result.plain.lower <= actual <= result.plain.upper
        and result.best.lower <= actual <= result.best.upper
        and printed[0] <= actual * OUTPUT_SCALE <= printed[1]
        and printed[2] <= actual * OUTPUT_SCALE <= printed[3]
    )


def synthetic_control():
    eigenvalues = (ONE, Fraction(8, 25))
    scale = sum(eigenvalues)
    normalized = tuple(value / scale for value in eigenvalues)
    moments = tuple(sum(value ** period for value in normalized) for period in range(1, 5))
    actual = sum(value ** 8 for value in normalized) / moments[3] ** 2
    result = estimate((moments,), ZERO)
    printed = output_row("S", ZERO, 0, result)
    require(result.plain.lower == actual and contains_held_out(result, printed, actual),
            "two-distinct-eigenvalue Gaussian equality control failed")
    audit("two-eigenvalue-control", actual, "exact Gaussian lower endpoint")


def run(center, held):
    improves = 0
    improves_displayed = 0
    failures = []
    for case in CASES:
        gaussian_exact = {}
        case_rows = []
        for epsilon in EPSILONS:
            for tag in TAGS:
                groups = normalized_groups(center[case], tag)
                result = estimate(groups, epsilon)
                printed = output_row(case, epsilon, tag, result)
                case_rows.append((epsilon, tag, result, printed))
                if epsilon == 0:
                    gaussian_exact[tag] = result.plain.lower
                if epsilon > 0 and case != "Z":
                    improves += int(result.best.lower > result.plain.lower)
                    improves_displayed += int(printed[2] > printed[0])
        if gaussian_exact[8] < max(gaussian_exact[tag] for tag in range(8)):
            failures.append(("exact-Gaussian-grouping", case))
        ordinary_fourth = sum(center[case][3])
        require(ordinary_fourth > 0 and held[case] > 0, "zero held-out ordinary trace")
        actual = Fraction(held[case], ordinary_fourth ** 2)
        require(0 < actual <= 1, "held-out trace violates purity normalization")
        for epsilon, tag, result, printed in case_rows:
            if not contains_held_out(result, printed, actual):
                failures.append(("held-out", case, epsilon, tag, actual))
        audit("held-out", case, actual)
    synthetic_control()
    audit("strict-shared-lower-improvements", improves, "displayed", improves_displayed)
    if improves == 0:
        failures.append(("no strict nonzero-error shared lower improvement",))
    for failure in failures:
        audit("failure", *failure)
    require(not failures, "one or more registered numerical comparisons failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sealed_r454_rows", type=Path)
    args = parser.parse_args()
    center, held_out = read_stream(args.sealed_r454_rows)
    run(center, held_out)


if __name__ == "__main__":
    main()

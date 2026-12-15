#!/usr/bin/env python3
"""R462 exact purity certificates from shared primitive electric-twist intervals."""

import argparse
import hashlib
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from types import ModuleType


QUADRATURE_SHA256 = "10574ed0d4533bb8d195502b741a191a9ff4b372c679ece272e19b2cc59deec2"
DEFAULT_QUADRATURE = Path(__file__).resolve().parent.with_name("YM-R459") / "quadrature.py"
VARIANTS = ("box", "combined", "feas")
MINIMUM_GAIN = Fraction(1, 10 ** 6)


def load_quadrature(path):
    source = path.read_bytes()
    digest = hashlib.sha256(source).hexdigest()
    if digest != QUADRATURE_SHA256:
        raise ValueError(f"R459 helper SHA-256 mismatch ({digest})")
    module = ModuleType("_ym_r459_sealed_quadrature")
    module.__file__ = str(path)
    sys.modules[module.__name__] = module
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


def character(charge, twist):
    return 1 - 2 * ((charge & twist).bit_count() & 1)


def primitive_center(quadrature, central_rows):
    scale = sum(central_rows[0])
    quadrature.require(scale > 0, "ordinary first-period normalization is zero")
    traces = tuple(
        tuple(Fraction(sum(character(e, z) * weight for e, weight in enumerate(row)),
                       scale ** period)
              for z in quadrature.SECTORS)
        for period, row in enumerate(central_rows, start=1)
    )
    quadrature.require(all(0 <= value <= row[0] for row in traces for value in row),
                       "central primitive traces violate the positive-transfer domain")
    return traces


def group_transform(quadrature, tag):
    rows = tuple(
        tuple(Fraction(sum(character(e, z) for e in group), len(quadrature.SECTORS))
              for z in quadrature.SECTORS)
        for group in quadrature.grouping(tag)
    )
    quadrature.require(all(sum(row[z] for row in rows) == int(z == 0)
                           for z in quadrature.SECTORS),
                       "electric group coefficients do not partition the ordinary trace")
    return rows


def linear_endpoint(quadrature, coefficients, intervals, upward):
    return sum(
        quadrature.signed_endpoint(coefficient, interval, upward)
        for coefficient, interval in zip(coefficients, intervals)
        if coefficient
    )


def primitive_intervals(quadrature, center, epsilon):
    factor = 1 + epsilon
    return tuple(tuple(quadrature.Interval(value / factor, value * factor) for value in row)
                 for row in center)


def grouped_intervals(quadrature, transform, primitive):
    boxes = []
    for row in primitive:
        group_bounds = []
        for coefficients in transform:
            lower = max(Fraction(0), linear_endpoint(quadrature, coefficients, row, False))
            upper = linear_endpoint(quadrature, coefficients, row, True)
            quadrature.require(0 <= lower <= upper, "empty clipped group moment interval")
            group_bounds.append(quadrature.Interval(lower, upper))
        boxes.append(tuple(group_bounds))
    return tuple(boxes)


def verify_central_groups(quadrature, transform, central_primitive, central_groups, boxes):
    for index, coefficients in enumerate(transform):
        for period, primitive in enumerate(central_primitive):
            value = sum(a * b for a, b in zip(coefficients, primitive))
            interval = boxes[period][index]
            quadrature.require(value == central_groups[index][period]
                               and interval.lower <= value <= interval.upper,
                               "group Walsh transform or clipped interval misses its center")


def witness_columns(quadrature, center, boxes, ordinary_upper):
    gaussian, lobatto = [], []
    for group, moments in enumerate(center):
        fourth_upper = min(boxes[3][group].upper, ordinary_upper)
        zero = (quadrature.ZERO,) * 4
        if moments[0] == 0:
            quadrature.require(all(value == 0 for value in moments),
                               "empty central group has a positive moment")
            support = quadrature.upper_support(fourth_upper) if fourth_upper else quadrature.ZERO
            gaussian.append(zero)
            lobatto.append((*zero[:3], support ** 4))
        else:
            quadrature.require(fourth_upper >= moments[3] > 0,
                               "group fourth-period support does not cover its center")
            gaussian.append(quadrature.gaussian_witness(moments))
            lobatto.append(quadrature.lobatto_witness(moments, fourth_upper))
    return tuple(zip(*gaussian)), tuple(zip(*lobatto))


def adjoint(quadrature, coefficients, transform):
    return tuple(
        sum(coefficient * vector[z] for coefficient, vector in zip(coefficients, transform)
            if vector[z])
        for z in quadrature.SECTORS
    )


def triangle_vertices(quadrature, ordinary, twisted):
    candidates = {(x, y) for x in ordinary for y in twisted}
    candidates.update((x, sign * x) for x in ordinary for sign in (-1, 1))
    candidates.update((sign * y, y) for y in twisted for sign in (-1, 1))
    candidates.add((Fraction(0), Fraction(0)))
    vertices = tuple(sorted(
        (x, y) for x, y in candidates
        if ordinary.lower <= x <= ordinary.upper
        and twisted.lower <= y <= twisted.upper
        and abs(y) <= x
    ))
    quadrature.require(vertices, "empty primitive ordinary/twisted feasibility triangle")
    return vertices


def triangle_endpoint(coefficients, vertices, tag, upward):
    endpoint = max if upward else min
    return endpoint(coefficients[0] * ordinary + coefficients[tag] * twisted
                    for ordinary, twisted in vertices)


def make_endpoint(quadrature, polynomials, group_boxes, primitive, transform,
                  b_central, vertices, tag, upward):
    # The fourth-period coefficient varies with the candidate purity.
    # Earlier periods contribute a fixed term in each interval method.
    first_three_primitive = tuple(adjoint(quadrature, coeffs, transform)
                                  for coeffs in polynomials[:3])
    group_fixed = sum(
        linear_endpoint(quadrature, coeffs, group_boxes[period], upward)
        for period, coeffs in enumerate(polynomials[:3])
    )
    primitive_fixed = sum(
        linear_endpoint(quadrature, coeffs, primitive[period], upward)
        for period, coeffs in enumerate(first_three_primitive)
    )
    triangle_fixed = (sum(triangle_endpoint(coeffs, vertices[period], tag, upward)
                          for period, coeffs in enumerate(first_three_primitive))
                      if vertices else None)

    b_interval = primitive[3][0]
    quadrature.require(0 < b_interval.lower <= b_central <= b_interval.upper,
                       "ordinary fourth-period primitive interval is not positive")
    if upward:
        slope, offset = 2 * b_central, b_central ** 2
        quadrature.require(slope * b_interval.lower > offset,
                           "ordinary fourth-period tangent loses monotonicity")
    else:
        slope = b_interval.lower + b_interval.upper
        offset = b_interval.lower * b_interval.upper
    relaxed_b_lower = sum(interval.lower for interval in group_boxes[3])
    quadrature.require(slope * relaxed_b_lower > offset,
                       "shared line loses bisection monotonicity in the independent group box")
    tighter = min if upward else max

    @lru_cache(maxsize=None)
    def endpoints(candidate):
        shared = candidate * slope
        constant = candidate * offset
        adjusted = tuple(coefficient - shared for coefficient in polynomials[3])
        box = group_fixed + linear_endpoint(quadrature, adjusted, group_boxes[3], upward)
        walsh = adjoint(quadrature, adjusted, transform)
        primitive_bound = primitive_fixed + linear_endpoint(quadrature, walsh, primitive[3], upward)
        combined = tighter(box, primitive_bound)
        feasible = combined
        if triangle_fixed is not None:
            triangle = triangle_fixed + triangle_endpoint(walsh, vertices[3], tag, upward)
            feasible = tighter(combined, triangle)
        return box + constant, combined + constant, feasible + constant

    return endpoints


def run_search(quadrature, endpoint, tag, upward):
    def certifies(candidate, variant):
        value = endpoint(candidate)[variant]
        return value <= 0 if upward else value >= 0

    box = quadrature.binary_certificate(lambda candidate: certifies(candidate, 0), upward)
    combined = quadrature.binary_certificate(lambda candidate: certifies(candidate, 1), upward)
    feasible = (quadrature.binary_certificate(lambda candidate: certifies(candidate, 2), upward)
                if 1 <= tag <= 7 else combined)
    return box, combined, feasible


def one_fixture(quadrature, central_rows, center, primitive, tag):
    groups = quadrature.normalized_groups(central_rows, tag)
    transform = group_transform(quadrature, tag)
    boxes = grouped_intervals(quadrature, transform, primitive)
    verify_central_groups(quadrature, transform, center, groups, boxes)
    vertices = ()
    if 1 <= tag <= 7:
        vertices = tuple(triangle_vertices(quadrature, row[0], row[tag]) for row in primitive)
    gaussian, lobatto = witness_columns(quadrature, groups, boxes, primitive[3][0].upper)
    lower = run_search(
        quadrature,
        make_endpoint(quadrature, gaussian, boxes, primitive, transform, center[3][0],
                      vertices, tag, False),
        tag, False,
    )
    upper = run_search(
        quadrature,
        make_endpoint(quadrature, lobatto, boxes, primitive, transform, center[3][0],
                      vertices, tag, True),
        tag, True,
    )
    return groups, tuple(zip(lower, upper))


def finalize_fixture(quadrature, case, epsilon, tag, groups, searches):
    if epsilon == 0:
        reference = quadrature.estimate(groups, quadrature.ZERO).best
        for lower, upper in searches:
            quadrature.require(
                lower.lower <= reference.lower <= lower.upper
                and upper.lower <= reference.upper <= upper.upper,
                "zero-error primitive quadrature differs from exact R459",
            )
        intervals = (reference,) * len(VARIANTS)
    else:
        intervals = tuple(quadrature.Interval(lo.lower, hi.upper) for lo, hi in searches)
        for variant, (lower, upper) in zip(VARIANTS, searches):
            for bound, bracket, upward in (("lower", lower, False), ("upper", upper, True)):
                if quadrature.units(bracket.lower, upward) != quadrature.units(bracket.upper, upward):
                    quadrature.audit("decimal-boundary", case, epsilon, tag, variant, bound,
                                     bracket.lower, bracket.upper)
    box, combined, feasible = intervals
    quadrature.require(0 <= box.lower <= combined.lower <= feasible.lower <= feasible.upper
                       <= combined.upper <= box.upper <= 1, "inconsistent primitive purity bounds")
    if tag == 0:
        quadrature.require(box == combined == feasible, "scalar Walsh calibration changed its domain")
    return intervals


def run(quadrature, center_rows, held_rows):
    failures = []
    lower_gain = Fraction(0)
    upper_gain = Fraction(0)
    for case in quadrature.CASES:
        center = primitive_center(quadrature, center_rows[case])
        case_results = []
        for epsilon in quadrature.EPSILONS:
            primitive = primitive_intervals(quadrature, center, epsilon)
            for tag in quadrature.TAGS:
                groups, searches = one_fixture(quadrature, center_rows[case], center, primitive, tag)
                intervals = finalize_fixture(quadrature, case, epsilon, tag, groups, searches)
                printed = tuple(value for interval in intervals for value in
                                (quadrature.units(interval.lower, False),
                                 quadrature.units(interval.upper, True)))
                print("WALSH", case, epsilon, tag, *printed)
                case_results.append((epsilon, tag, intervals, printed))
                if epsilon > 0 and case != "Z":
                    box, combined, _ = intervals
                    lower_gain = max(lower_gain, combined.lower - box.lower)
                    upper_gain = max(upper_gain, box.upper - combined.upper)

        actual = Fraction(held_rows[case], sum(center_rows[case][3]) ** 2)
        quadrature.require(0 < actual <= 1, "invalid held-out normalized purity")
        for epsilon, tag, intervals, printed in case_results:
            if not all(interval.lower <= actual <= interval.upper for interval in intervals):
                failures.append((case, epsilon, tag, "exact interval misses held-out", actual))
            actual_units = actual * quadrature.OUTPUT_SCALE
            if not all(lo <= actual_units <= hi for lo, hi in zip(printed[::2], printed[1::2])):
                failures.append((case, epsilon, tag, "rendered interval misses held-out", actual))
        quadrature.audit("held-out", case, actual)

    quadrature.audit("maximum-combined-lower-gain", lower_gain)
    quadrature.audit("maximum-combined-upper-gain", upper_gain)
    if max(lower_gain, upper_gain) < MINIMUM_GAIN:
        quadrature.audit("prediction-difference", "no combined endpoint gain at least 1/1000000")
    for failure in failures:
        quadrature.audit("failure", *failure)
    quadrature.require(not failures, "one or more purity intervals missed the held-out result")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sealed_rows", type=Path)
    parser.add_argument("--quadrature", type=Path, default=DEFAULT_QUADRATURE)
    args = parser.parse_args()
    quadrature = load_quadrature(args.quadrature)
    center, held = quadrature.read_stream(args.sealed_rows)
    run(quadrature, center, held)


if __name__ == "__main__":
    main()

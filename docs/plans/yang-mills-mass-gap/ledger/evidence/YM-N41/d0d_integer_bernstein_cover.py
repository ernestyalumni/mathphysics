#!/usr/bin/env python3
"""Prospective exact integer Bernstein cap-one signed-cover generator."""

import argparse
import csv
import hashlib
import json
from fractions import Fraction as F
from itertools import product
from math import comb, lcm
from pathlib import Path

from d0d_rank_selector import BASIS, rational_chart, rational_row
from d0d_cartesian_extract import INVARIANT_HEADER, apply_polynomials
from d0_cartesian_cap1 import MOMENTS
from d0_cartesian_physical_cap1 import EPSILON


ZERO = (0,) * 6
ONE = {ZERO: 1}
AXES = ("s", "u", "v", "w", "z", "h")
BOUNDS = ((F(0), F(1)), (F(-1), F(1)), (F(0), F(1)),
          (F(-1), F(1)), (F(-1), F(1)), (F(-1), F(1)))
CHARTS = tuple("".join(signs) for signs in product("+-", repeat=3))
TARGETS = ("closed", "open", "u", "w0", "w")
BUDGETS = {
    "D0d": dict(zip(TARGETS, map(F, (".03", ".04", ".06", ".025", ".10")))),
    "N38k": dict(zip(TARGETS, map(F, (".045", ".09", ".05", ".07", ".22")))),
}
DEGREE = 4
SIDE = DEGREE + 1
SIZE = SIDE ** 6
STRIDES = tuple(SIDE ** (5 - axis) for axis in range(6))


def constant(value):
    return {ZERO: value} if value else {}


def variable(axis):
    powers = list(ZERO)
    powers[axis] = 1
    return {tuple(powers): 1}


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for powers, value in polynomial.items():
            result[powers] = result.get(powers, 0) + value
    return {powers: value for powers, value in result.items() if value}


def scale(polynomial, factor):
    return {powers: value * factor for powers, value in polynomial.items() if value * factor}


def multiply(first, second):
    result = {}
    for a, x in first.items():
        for b, y in second.items():
            powers = tuple(i + j for i, j in zip(a, b))
            result[powers] = result.get(powers, 0) + x * y
    return {powers: value for powers, value in result.items() if value}


def multiply_all(polynomials):
    result = ONE
    for polynomial in polynomials:
        result = multiply(result, polynomial)
    return result


def power_table(polynomial):
    return (ONE, polynomial, multiply(polynomial, polynomial))


def chart_data(chart):
    s, u, v, w, z, h = tuple(variable(axis) for axis in range(6))
    squared_groups = (multiply(s, s), add(multiply(u, u), multiply(v, v)),
                      add(multiply(w, w), multiply(z, z), multiply(h, h)))
    denominators = tuple(add(ONE, group) for group in squared_groups)
    scalars = tuple(scale(add(ONE, scale(group, -1)), 1 if sign == "+" else -1)
                    for group, sign in zip(squared_groups, chart))
    pair_p = scale(multiply(s, u), 4)
    pair_q = scale(multiply(s, w), 4)
    pair_r = scale(add(multiply(u, w), multiply(v, z)), 4)
    volume = scale(multiply_all((s, v, h)), 8)
    invariants = tuple(power_table(poly) for poly in (*scalars, pair_p, pair_q, pair_r, volume))
    denominator_powers = tuple(power_table(poly) for poly in denominators)
    return invariants, denominator_powers


def chart_numerator(coefficients, data, maximum_degree):
    invariant_powers, denominator_powers = data
    result = {}
    for exponents, coefficient in zip(BASIS, coefficients):
        if not coefficient:
            continue
        i, j, k, l, m, n, o = exponents
        degrees = (i + l + m + o, j + l + n + o, k + m + n + o)
        assert max(degrees) <= maximum_degree
        factors = [table[e] for e, table in zip(exponents, invariant_powers)]
        factors.extend(table[maximum_degree - degree]
                       for degree, table in zip(degrees, denominator_powers))
        term = multiply_all(factors)
        for powers, value in term.items():
            result[powers] = result.get(powers, F(0)) + coefficient * value
    return {powers: value for powers, value in result.items() if value}


def read_coefficients(path, expected_hash):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == expected_hash
    with path.open(newline="") as source:
        reader = csv.reader(source)
        assert tuple(next(reader)) == INVARIANT_HEADER
        rows = list(reader)
    expected = [(column, *exponents, moment) for column, exponents in enumerate(BASIS) for moment in MOMENTS]
    assert [(*map(int, row[:8]), row[8]) for row in rows] == expected
    values = [F(int(row[-2]), int(row[-1])) for row in rows]
    return tuple(tuple(values[i:i + 6]) for i in range(0, len(values), 6))


def signed_chart_polynomial(coefficients, chart, budget, target):
    data = chart_data(chart)
    by_moment = dict(zip(MOMENTS, zip(*coefficients)))
    threshold = BUDGETS[budget][target]
    denominator = multiply_all(table[1] for table in data[1])
    denominator_squared = multiply(denominator, denominator)
    mean = chart_numerator(by_moment["M"], data, 1)
    error_on_mean = scale(denominator, EPSILON)
    error_on_raw = scale(denominator_squared, EPSILON)
    if target in ("closed", "open", "u"):
        name = {"closed": "U0", "open": "U", "u": "Z"}[target]
        mean_lower = add(mean, scale(error_on_mean, -1))
        raw_upper = add(chart_numerator(by_moment[name], data, 2), error_on_raw)
        return add(scale(multiply(mean_lower, mean_lower), 1 + threshold), scale(raw_upper, -1))
    u_name, v_name = ("U0", "V0") if target == "w0" else ("U", "V")
    mean_upper = add(mean, error_on_mean)
    return add(chart_numerator(by_moment[u_name], data, 2),
               chart_numerator(by_moment["Z"], data, 2),
               scale(chart_numerator(by_moment[v_name], data, 2), -1),
               scale(error_on_raw, -3),
               scale(multiply(mean_upper, mean_upper), -(1 - threshold)))


def signed_at_point(coefficients, chart, budget, target, parameters, upper):
    signs = tuple(1 if sign == "+" else -1 for sign in chart)
    quaternions = rational_chart(parameters, signs)
    M, Z, U, V, U0, V0 = apply_polynomials(coefficients, rational_row(quaternions))
    threshold = BUDGETS[budget][target]
    if target in ("closed", "open", "u"):
        raw = {"closed": U0, "open": U, "u": Z}[target]
        error = EPSILON if upper else -EPSILON
        value = (1 + threshold) * (M + error) ** 2 - raw + error
    else:
        first, second = (U0, V0) if target == "w0" else (U, V)
        error = EPSILON if upper else -EPSILON
        value = first + Z - second + 3 * error - (1 - threshold) * (M - error) ** 2
    return value, quaternions


def scaled_root_transform(lower, upper):
    """Integer matrix 12 times degree-four monomial-to-Bernstein transform."""
    assert lower.denominator == upper.denominator == 1
    lo, width = int(lower), int(upper - lower)
    return tuple(tuple(sum(comb(m, k) * lo ** (m - k) * width ** k * comb(nu, k)
                           * (12 // comb(DEGREE, k)) for k in range(min(m, nu) + 1))
                       for m in range(SIDE)) for nu in range(SIDE))


def root_bernstein(polynomial):
    """Return integer Bernstein controls with a common positive scaling."""
    denominator = lcm(*(F(value).denominator for value in polynomial.values()))
    data = {powers: int(F(value) * denominator) for powers, value in polynomial.items()}
    for axis, (lower, upper) in enumerate(BOUNDS):
        transform = scaled_root_transform(lower, upper)
        next_data = {}
        for powers, value in data.items():
            m = powers[axis]
            for nu in range(SIDE):
                factor = transform[nu][m]
                if factor:
                    new_powers = (*powers[:axis], nu, *powers[axis + 1:])
                    next_data[new_powers] = next_data.get(new_powers, 0) + factor * value
        data = {powers: value for powers, value in next_data.items() if value}
    result = [0] * SIZE
    for powers, value in data.items():
        index = sum(power * stride for power, stride in zip(powers, STRIDES))
        result[index] = value
    return result, denominator * 12 ** 6


def split_axis(controls, depth_by_axis):
    # Favor the largest variation of adjacent coefficients along an axis.
    # Ties go to the least subdivided normalized side, then fixed axis order.
    scores = []
    for axis, stride in enumerate(STRIDES):
        variation = 0
        for base in range(0, SIZE, SIDE * stride):
            for offset in range(stride):
                start = base + offset
                variation = max(variation, *(abs(controls[start + (i + 1) * stride]
                                                   - controls[start + i * stride]) for i in range(DEGREE)))
        scores.append((variation, -depth_by_axis[axis], -axis))
    return max(range(6), key=scores.__getitem__)


def bisect_controls(controls, axis):
    """Exact midpoint de Casteljau with both children scaled by 2^4."""
    stride = STRIDES[axis]
    left, right = [0] * SIZE, [0] * SIZE
    for base in range(0, SIZE, SIDE * stride):
        for offset in range(stride):
            start = base + offset
            line = [controls[start + i * stride] for i in range(SIDE)]
            for i in range(SIDE):
                left[start + i * stride] = (sum(comb(i, j) * line[j] for j in range(i + 1))
                                             << (DEGREE - i))
                right[start + i * stride] = (sum(comb(DEGREE - i, j) * line[i + j]
                                                 for j in range(DEGREE - i + 1)) << i)
    return left, right


def bisect_box(box, axis):
    lower, upper = box[axis]
    midpoint = (lower + upper) / 2
    return ((*box[:axis], (lower, midpoint), *box[axis + 1:]),
            (*box[:axis], (midpoint, upper), *box[axis + 1:]))


def evaluate_polynomial(polynomial, point):
    return sum((F(coefficient) * power_product(point, powers)
                for powers, coefficient in polynomial.items()), F(0))


def power_product(point, powers):
    result = F(1)
    for value, exponent in zip(point, powers):
        result *= value ** exponent
    return result


def verify_scaled_controls(polynomial, controls, common_scale, coefficients, chart, budget, target):
    """Check chart algebra and the root Bernstein conversion at exact points."""
    midpoint = tuple((lo + hi) / 2 for lo, hi in BOUNDS)
    held_out = (F(1, 3), F(-1, 3), F(1, 5), F(2, 5), F(-1, 7), F(1, 4))
    for point in (midpoint, held_out):
        s, u, v, w, z, h = point
        denominator = ((1 + s * s) * (1 + u * u + v * v) * (1 + w * w + z * z + h * h)) ** 2
        lower, _ = signed_at_point(coefficients, chart, budget, target, point, upper=False)
        assert evaluate_polynomial(polynomial, point) == lower * denominator
    weighted = 0
    for value, index in zip(controls, product(range(SIDE), repeat=6)):
        weight = 1
        for degree in index:
            weight *= comb(DEGREE, degree)
        weighted += value * weight
    assert F(weighted, common_scale * 2 ** (DEGREE * 6)) == evaluate_polynomial(polynomial, midpoint)


def synthetic_controls():
    unit_controls, unit_scale = root_bernstein(ONE)
    assert all(value == unit_scale for value in unit_controls)
    controls, common_scale = root_bernstein(variable(0))
    left, right = bisect_controls(controls, 0)
    for index, value in enumerate(controls):
        nu = index // STRIDES[0]
        assert F(value, common_scale) == F(nu, 4)
        assert F(left[index], 16 * common_scale) == F(nu, 8)
        assert F(right[index], 16 * common_scale) == F(1, 2) + F(nu, 8)
    controls, common_scale = root_bernstein(variable(1))
    for index, value in enumerate(controls):
        nu = (index // STRIDES[1]) % SIDE
        assert F(value, common_scale) == -1 + F(nu, 2)


def cover(coefficients, chart, budget, target, max_nodes, max_depth, persist):
    tape = []
    visited = certified = unresolved = deepest = 0
    pending = 1
    witness = None

    def checkpoint():
        missing = unresolved + pending
        record = {"budget": budget, "target": target, "chart": chart,
                  "tape": "".join(tape) + "?" * pending,
                  "status": "FAIL" if witness else "UNRESOLVED" if missing else "PASS",
                  "witness": witness, "nodes": visited, "certified_leaves": certified,
                  "unresolved_leaves": missing, "max_depth": deepest}
        persist(record)
        return record

    checkpoint()
    synthetic_controls()
    polynomial = signed_chart_polynomial(coefficients, chart, budget, target)
    assert all(max(powers) <= DEGREE and powers[0] <= 4 and powers[1] + powers[2] <= 4
               and sum(powers[3:]) <= 4 for powers in polynomial)
    controls, common_scale = root_bernstein(polynomial)
    verify_scaled_controls(polynomial, controls, common_scale, coefficients, chart, budget, target)

    def visit(current, box, depth_by_axis):
        nonlocal visited, certified, unresolved, deepest, pending, witness
        depth = sum(depth_by_axis)
        deepest = max(deepest, depth)
        pending -= 1
        if witness is not None or visited >= max_nodes:
            tape.append("?")
            unresolved += 1
            checkpoint()
            return
        visited += 1
        if min(current) >= 0:
            tape.append("P")
            certified += 1
            checkpoint()
            return
        midpoint = tuple((lower + upper) / 2 for lower, upper in box)
        upper_value, quaternions = signed_at_point(coefficients, chart, budget, target, midpoint, upper=True)
        if upper_value < 0:
            witness = {"parameters": list(map(str, midpoint)), "upper_signed": str(upper_value),
                       "quaternions": [list(map(str, q)) for q in quaternions]}
            tape.append("?")
            unresolved += 1
            checkpoint()
            return
        if depth >= max_depth or visited >= max_nodes:
            tape.append("?")
            unresolved += 1
            checkpoint()
            return
        axis = split_axis(current, depth_by_axis)
        tape.append(str(axis))
        pending += 2
        checkpoint()
        left, right = bisect_controls(current, axis)
        left_box, right_box = bisect_box(box, axis)
        next_depth = list(depth_by_axis)
        next_depth[axis] += 1
        visit(left, left_box, tuple(next_depth))
        visit(right, right_box, tuple(next_depth))

    visit(controls, BOUNDS, (0,) * 6)
    assert pending == 0
    return checkpoint()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coefficients", type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--budget", choices=BUDGETS, required=True)
    parser.add_argument("--target", choices=TARGETS, required=True)
    parser.add_argument("--chart", choices=CHARTS, required=True)
    parser.add_argument("--max-nodes", type=int, required=True)
    parser.add_argument("--max-depth", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    arguments = parser.parse_args()
    assert arguments.max_nodes == 1024 and arguments.max_depth == 24
    coefficients = read_coefficients(arguments.coefficients, arguments.sha256)
    first_write = True

    def persist(record):
        nonlocal first_write
        if first_write:
            path = arguments.output
            first_write = False
            mode = "x"
        else:
            path = arguments.output.with_name(arguments.output.name + ".checkpoint.tmp")
            mode = "w"
        with path.open(mode) as output:
            json.dump(record, output, indent=2)
            output.write("\n")
        if path != arguments.output:
            path.replace(arguments.output)

    record = cover(coefficients, arguments.chart, arguments.budget, arguments.target,
                   arguments.max_nodes, arguments.max_depth, persist)
    print(f"{record['budget']} {record['target']} {record['chart']}: {record['status']}, "
          f"nodes={record['nodes']}, accepted={record['certified_leaves']}, "
          f"unresolved={record['unresolved_leaves']}")


if __name__ == "__main__":
    main()

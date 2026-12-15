#!/usr/bin/env python3
"""Synchronous, directed two-sided ordinary purity lift for YM-R452."""

import argparse
import hashlib
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from math import isqrt, prod
from pathlib import Path
from typing import NamedTuple


CASES = ("A", "B", "Z")
POLICIES = ("scalar", "one", "sectors")
VARIANTS = ("full", "no-backward", "no-charge")
AXES = range(4)
PLANES = tuple(combinations(AXES, 2))
PLANE_INDEX = {plane: bit for bit, plane in enumerate(PLANES)}
SORTED_BASIC = ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (2, 2, 2, 2))
GRID = 10 ** 40
DISPLAY_PLACES = 15
DISPLAY_SCALE = 10 ** DISPLAY_PLACES
MAX_SWEEPS = 64


class Interval(NamedTuple):
    lo: int
    hi: int


class Grid(NamedTuple):
    edges: tuple
    index: dict
    longitudinal: tuple
    mixed: tuple


class Closure(NamedTuple):
    intervals: tuple
    sweeps: int
    narrowed: int
    stable: bool


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(*message):
    print("audit", *message, file=sys.stderr)


def ceil_div(numerator, denominator):
    return -(-numerator // denominator)


def grid_interval(lower, upper):
    require(0 <= lower <= upper <= 1 and upper > 0, "invalid initial exact interval")
    return Interval(
        GRID * lower.numerator // lower.denominator,
        ceil_div(GRID * upper.numerator, upper.denominator),
    )


def decimal_endpoint(units, upward):
    numerator = DISPLAY_SCALE * units
    shown = ceil_div(numerator, GRID) if upward else numerator // GRID
    whole, decimal = divmod(shown, DISPLAY_SCALE)
    return f"{whole}.{decimal:0{DISPLAY_PLACES}d}"


def doubled(shape, axis):
    return tuple(2 * length if i == axis else length for i, length in enumerate(shape))


def build_grid():
    shapes = tuple(product((1, 2, 4), repeat=4))
    edges = tuple((shape, i) for shape in shapes for i in AXES if shape[i] < 4)
    index = {edge: n for n, edge in enumerate(edges)}
    longitudinal = tuple(
        (index[shape, i], index[doubled(shape, i), i])
        for shape in shapes for i in AXES if shape[i] == 1
    )
    mixed = tuple(
        (
            index[doubled(shape, j), i], index[shape, j],
            index[shape, i], index[doubled(shape, i), j],
        )
        for shape in shapes for i, j in PLANES if max(shape[i], shape[j]) < 4
    )
    require(len(edges) == len(mixed) == 216 and len(longitudinal) == 108,
            "grid omitted an ordinary transfer identity")
    return Grid(edges, index, longitudinal, mixed)


def parse_rows(path, digest):
    require(len(digest) == 64 and all(c in "0123456789abcdef" for c in digest),
            "SHA-256 must be 64 lowercase hexadecimal characters")
    raw = path.read_bytes()
    actual = hashlib.sha256(raw).hexdigest()
    require(actual == digest, f"R447 bytes do not match seal {actual}")
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 960, "R447 input is not the complete 960-row table")
    table = {}
    offset = 0
    for case in CASES:
        for shape in SORTED_BASIC:
            values = []
            for mask in range(64):
                fields = lines[offset].split()
                offset += 1
                expected = [case, *(str(length) for length in shape), str(mask)]
                require(len(fields) == 7 and fields[:6] == expected,
                        f"wrong R447 shape, case, or twist at row {offset}")
                value = int(fields[-1])
                require(value > 0 and str(value) == fields[-1],
                        f"wrong R447 integer encoding at row {offset}")
                values.append(value)
            if case == "Z":
                require(all(value == 2 ** (6 * prod(shape)) for value in values),
                        "constant-weight R447 partition is not constant over twists")
            table[case, shape] = tuple(values)
    audit("seal", actual, len(lines))
    return table


def oriented_partition(table, case, shape, time):
    # The input is sorted by length. Break ties by the original axis.
    axes = sorted(AXES, key=lambda i: (shape[i], i))
    sorted_shape = tuple(shape[i] for i in axes)
    sorted_axis = {axis: position for position, axis in enumerate(axes)}
    temporal_bits = tuple(
        1 << PLANE_INDEX[tuple(sorted((sorted_axis[time], sorted_axis[i])))]
        for i in AXES if i != time
    )
    values = table[case, sorted_shape]
    return tuple(
        values[sum(bit for k, bit in enumerate(temporal_bits) if local_mask & (1 << k))]
        for local_mask in range(8)
    )


def bit_character(charge, twist):
    return 1 - 2 * ((charge & twist).bit_count() & 1)


def sector_weights(temporal):
    weights = []
    for charge in range(8):
        signed = sum(bit_character(charge, twist) * value
                     for twist, value in enumerate(temporal))
        weight, remainder = divmod(signed, 8)
        require(weight >= 0 and remainder == 0, "invalid electric Fourier coefficient")
        weights.append(weight)
    require(sum(weights) == temporal[0], "electric sectors miss the untwisted trace")
    return tuple(weights)


def block_lower(first, second):
    require(first >= 0 and 0 <= second <= first * first
            and (first == 0) == (second == 0), "invalid positive-transfer block weights")
    if first == 0:
        return Fraction(0)
    return max(Fraction(0), second * second - Fraction((first * first - second) ** 2, 2),
               Fraction(second ** 3, first * first))


def sector_pair_bound(first, second, twist):
    a, b = sum(first), sum(second)
    plus_a = sum(value for charge, value in enumerate(first)
                 if bit_character(charge, twist) == 1)
    plus_b = sum(value for charge, value in enumerate(second)
                 if bit_character(charge, twist) == 1)
    return (
        block_lower(plus_a, plus_b) + block_lower(a - plus_a, b - plus_b),
        plus_b ** 2 + (b - plus_b) ** 2,
    )


def second_basic(short, long):
    first, second = sector_weights(short), sector_weights(long)
    a, b = sum(first), sum(second)
    require(a > 0 and b > 0, "ordinary basic partition is zero")
    b_sq = b * b
    scalar = block_lower(a, b), b_sq
    pairs = [sector_pair_bound(first, second, twist) for twist in range(1, 8)]
    one = max(pair[0] for pair in pairs), min(pair[1] for pair in pairs)
    sectors = sum(block_lower(x, y) for x, y in zip(first, second)), sum(x * x for x in second)
    require(0 <= scalar[0] <= one[0] <= sectors[0] <= sectors[1] <= one[1] <= scalar[1],
            "second-basic intervals fail electric-sector refinement")
    ordinary = Fraction(b, a * a)
    bounds = {policy: (Fraction(lo, b_sq), Fraction(hi, b_sq))
              for policy, (lo, hi) in zip(POLICIES, (scalar, one, sectors))}
    return ordinary, bounds


def initialize(table, case, grid):
    basic = {}
    second = {}
    for shape in product((1, 2), repeat=4):
        for i in AXES:
            if shape[i] != 1:
                continue
            child = doubled(shape, i)
            short = oriented_partition(table, case, shape, i)
            long = oriented_partition(table, case, child, i)
            ordinary, grouped = second_basic(short, long)
            basic[grid.index[shape, i]] = grid_interval(ordinary, ordinary)
            second[grid.index[child, i]] = grouped

    require(len(basic) == len(second) == 32, "missing basic directional initialization")
    initial = {}
    for policy in POLICIES:
        ordinary_grid = [Interval(0, GRID)] * len(grid.edges)
        for index, interval in basic.items():
            ordinary_grid[index] = interval
        charged_grid = list(ordinary_grid)
        for index, grouped in second.items():
            lo, hi = grouped[policy]
            ordinary_grid[index] = grid_interval(lo, Fraction(1))
            charged_grid[index] = grid_interval(lo, hi)
        validate_intervals(charged_grid, grid, "charged initialization")
        validate_intervals(ordinary_grid, grid, "no-charge initialization")
        initial[policy] = tuple(charged_grid), tuple(ordinary_grid)
    return initial


def validate_intervals(values, grid, context):
    for edge, interval in zip(grid.edges, values):
        require(0 <= interval.lo <= interval.hi <= GRID and interval.hi > 0,
                f"{context}: inconsistent interval at {edge}: {interval}")


def quotient_squared_denominator(p, q, r):
    """Bounds on p^2 q / r^2, where arguments are scaled intervals."""
    lower = p.lo ** 2 * q.lo // r.hi ** 2
    upper = ceil_div(p.hi ** 2 * q.hi, r.lo ** 2) if r.lo else GRID
    return Interval(lower, upper)


def quotient_square_root(p, q, r):
    """Bounds on p sqrt(q/r), snapping only the completed endpoint."""
    lower = isqrt((p.lo ** 2 * q.lo) // r.hi)
    if not r.lo:
        return Interval(lower, GRID)
    numerator = p.hi ** 2 * q.hi
    upper = isqrt(numerator // r.lo)
    if upper ** 2 * r.lo != numerator:
        upper += 1
    return Interval(lower, upper)


def mixed_updates(a, b, c, d):
    """Solve a b^2 = c^2 d for each of its four nonnegative variables."""
    return (
        quotient_squared_denominator(c, d, b),
        quotient_square_root(c, d, a),
        quotient_square_root(b, a, d),
        quotient_squared_denominator(b, a, c),
    )


def forward_longitudinal(parent):
    if parent == 0:
        return 0
    two_square = 2 * parent ** 2
    collision = GRID * (two_square - (GRID - parent) ** 2) // two_square
    return max(parent, collision)


def backward_longitudinal(child):
    root_floor = isqrt(2 * GRID * (GRID - child))
    return min(child, ceil_div(GRID ** 2, GRID + root_floor))


def intersection(original, candidate):
    return Interval(max(original.lo, candidate.lo), min(original.hi, candidate.hi))


def sweep(previous, grid, use_backward):
    proposed = list(previous)
    for equation in grid.mixed:
        candidates = mixed_updates(*(previous[index] for index in equation))
        for index, candidate in zip(equation, candidates):
            proposed[index] = intersection(proposed[index], candidate)
    for early, late in grid.longitudinal:
        forward = forward_longitudinal(previous[early].lo)
        proposed[late] = intersection(proposed[late], Interval(forward, GRID))
        if use_backward:
            backward = backward_longitudinal(previous[late].hi)
            proposed[early] = intersection(proposed[early], Interval(0, backward))

    result = tuple(proposed)
    validate_intervals(result, grid, "synchronous sweep")
    for edge, old, new in zip(grid.edges, previous, result):
        require(old.lo <= new.lo and new.hi <= old.hi,
                f"synchronous sweep widened the interval at {edge}")
    return result


def solve(initial, grid, use_backward):
    current = initial
    stable = False
    for completed in range(1, MAX_SWEEPS + 1):
        updated = sweep(current, grid, use_backward)
        if updated == current:
            stable = True
            break
        current = updated
    narrowed = sum(original != final for original, final in zip(initial, current))
    return Closure(current, completed, narrowed, stable)


def includes(interval, value):
    return interval.lo <= value * GRID <= interval.hi


def check_mock_controls():
    a, b, c, d = Fraction(16, 27), Fraction(9, 10), Fraction(4, 5), Fraction(3, 4)
    exact = (a, b, c, d)
    require(a * b * b == c * c * d, "inconsistent registered mixed control")
    tight = tuple(grid_interval(value, value) for value in exact)
    for broad_lo in product((False, True), repeat=4):
        sample = tuple(Interval(0 if loose else interval.lo, interval.hi)
                       for interval, loose in zip(tight, broad_lo))
        for update, true in zip(mixed_updates(*sample), exact):
            require(includes(update, true), "mixed propagation lost a feasible mock")

    initial = Fraction(4, 5)
    first = Fraction(31, 32)
    later = Fraction(1921, 1922)
    for parent, child in ((initial, first), (first, later)):
        require(child == 1 - (1 / parent - 1) ** 2 / 2, "wrong attained collision control")
        parent_interval = grid_interval(parent, parent)
        child_interval = grid_interval(child, child)
        forward = forward_longitudinal(parent_interval.lo)
        backward = backward_longitudinal(child_interval.hi)
        require(forward == child_interval.lo and parent * GRID <= backward,
                "longitudinal inverse or forward bound lost a feasible mock")
        if child_interval.lo == child_interval.hi:
            require(backward == parent_interval.hi, "exact attained inverse control is not exact")
    audit("controls", "mixed lower/upper through all zero-lower patterns", "longitudinal two levels")


def narrower(tight, loose):
    return all(a.lo >= b.lo and a.hi <= b.hi for a, b in zip(tight.intervals, loose.intervals))


def best_cube_and_legs(grid, closure):
    best_product = -1
    best_path = None
    for path in permutations(AXES):
        shape = (2, 2, 2, 2)
        product_units = 1
        for leg, axis in enumerate(path):
            index = grid.index[shape, axis]
            product_units *= closure.intervals[index].lo ** (1 << (3 - leg))
            shape = doubled(shape, axis)
        if product_units > best_product:
            best_product, best_path = product_units, path
    legs = tuple(closure.intervals[grid.index[tuple(2 if i == axis else 4 for i in AXES), axis]]
                 for axis in AXES)
    return best_product // GRID ** 14, "".join(map(str, best_path)), legs


def exact_threshold():
    x = Fraction(1, 45)
    term = partial = Fraction(1)
    for degree in range(1, 41):
        term *= x / degree
        partial += term
    remainder = (term * x / 41) / (1 - x / 42)
    return 1 / (partial + remainder), 1 / partial


def compare_threshold(lower, upper, threshold):
    if Fraction(lower, GRID) >= threshold[1]:
        return "CERTIFIES"
    if upper is not None and Fraction(upper, GRID) < threshold[0]:
        return "EXCLUDES"
    return "INCONCLUSIVE"


def emit_case(table, case, grid, threshold):
    initial = initialize(table, case, grid)
    results = {}
    for policy in POLICIES:
        charged, no_charge = initial[policy]
        for variant in VARIANTS:
            start = no_charge if variant == "no-charge" else charged
            results[policy, variant] = solve(start, grid, variant != "no-backward")

    for variant in VARIANTS:
        scalar, one, sectors = (results[policy, variant] for policy in POLICIES)
        require(narrower(sectors, one) and narrower(one, scalar),
                f"{case} {variant}: closed policy refinement failed")
    for policy in POLICIES:
        full = results[policy, "full"]
        for variant in ("no-backward", "no-charge"):
            require(narrower(full, results[policy, variant]),
                    f"{case} {policy}: omitting a bound made an interval tighter")
    require(results["scalar", "full"] == results["scalar", "no-charge"],
            f"{case}: scalar unexpectedly depends on charge upper bounds")

    for policy in POLICIES:
        for variant in VARIANTS:
            result = results[policy, variant]
            cube, path, legs = best_cube_and_legs(grid, result)
            fields = [decimal_endpoint(cube, False), path]
            for lower, upper in legs:
                fields.extend((decimal_endpoint(lower, False), decimal_endpoint(upper, True)))
            print("summary", case, policy, variant, result.sweeps, result.narrowed, *fields)
            audit("threshold", case, policy, variant,
                  compare_threshold(cube, None, threshold),
                  *(compare_threshold(lo, hi, threshold) for lo, hi in legs))
            audit("closure", case, policy, variant, "stable" if result.stable else "sweep-cap")
            if case == "Z":
                require(cube == GRID and all(leg == Interval(GRID, GRID) for leg in legs),
                        "constant-weight control is not unity at its final edges")

    if case == "A":
        charged, one_sided = initial["sectors"]
        full = results["sectors", "full"]
        charge_upper_gain = sum(a.hi < b.hi for a, b in zip(charged, one_sided))
        nonbasic_narrowed = sum(before != after and max(shape) == 4
                                for (shape, _), before, after
                                in zip(grid.edges, charged, full.intervals))
        audit("A-predictions", "basic-charge-uppers", charge_upper_gain,
              "narrowed-nonbasic", nonbasic_narrowed)
        if not charge_upper_gain or not nonbasic_narrowed:
            audit("prediction-difference", case, "a predicted gain is absent")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sealed_rows", type=Path)
    parser.add_argument("--sha256", required=True)
    arguments = parser.parse_args()

    table = parse_rows(arguments.sealed_rows, arguments.sha256)
    grid = build_grid()
    check_mock_controls()
    threshold = exact_threshold()
    for case in CASES:
        emit_case(table, case, grid, threshold)


if __name__ == "__main__":
    main()

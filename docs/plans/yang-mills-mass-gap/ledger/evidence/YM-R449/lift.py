#!/usr/bin/env python3
"""Exact ordinary four-dimensional lift with grouped electric sectors."""

import argparse
import hashlib
import sys
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path


CASES = ("A", "B", "Z")
AXES = range(4)
PLANES = tuple(combinations(AXES, 2))
PLANE_INDEX = {pair: i for i, pair in enumerate(PLANES)}
SORTED_SHAPES = ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (2, 2, 2, 2))
BASIC_SHAPES = tuple(product((1, 2), repeat=4))
LEVEL = {1: 0, 2: 1, 4: 2}
GRID = 10 ** 50
DISPLAY_PLACES = 15
DISPLAY_SCALE = 10 ** DISPLAY_PLACES
POLICIES = ("scalar", "one", "sectors")
AUDIT_POLICIES = ("coordinate", "collision")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(*fields):
    print("audit", *fields, file=sys.stderr)


def doubled(shape, axis):
    return tuple(2 * side if i == axis else side for i, side in enumerate(shape))


def halved(shape, axis):
    return tuple(side // 2 if i == axis else side for i, side in enumerate(shape))


def grid_floor(value):
    require(0 <= value <= 1, f"invalid unrounded lower endpoint {value}")
    return (GRID * value.numerator) // value.denominator


def display(units):
    displayed = (units * DISPLAY_SCALE) // GRID
    whole, tail = divmod(displayed, DISPLAY_SCALE)
    return f"{whole}.{tail:0{DISPLAY_PLACES}d}"


def remap_mask(mask, source_axis_positions):
    remapped = 0
    for bit, (i, j) in enumerate(PLANES):
        if mask & (1 << bit):
            pair = tuple(sorted((source_axis_positions[i], source_axis_positions[j])))
            remapped |= 1 << PLANE_INDEX[pair]
    return remapped


def check_shape_symmetry(shape, values):
    for i in range(3):
        if shape[i] != shape[i + 1]:
            continue
        positions = list(AXES)
        positions[i], positions[i + 1] = i + 1, i
        require(all(value == values[remap_mask(mask, positions)]
                    for mask, value in enumerate(values)),
                f"R447 row table fails equal-side axis symmetry at {shape}")


def load_partitions(path, expected_digest):
    require(len(expected_digest) == 64 and all(c in "0123456789abcdef" for c in expected_digest),
            "expected SHA-256 must be 64 lowercase hexadecimal characters")
    raw = path.read_bytes()
    actual_digest = hashlib.sha256(raw).hexdigest()
    require(actual_digest == expected_digest, f"R447 seal mismatch ({actual_digest})")
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 960, "expected a complete 960-row R447 table")
    parsed = {}
    cursor = 0
    for case in CASES:
        for shape in SORTED_SHAPES:
            values = []
            for mask in range(64):
                prefix = [case, *(str(side) for side in shape), str(mask)]
                fields = lines[cursor].split()
                cursor += 1
                require(len(fields) == 7 and fields[:6] == prefix,
                        f"unexpected R447 key at line {cursor}")
                value = int(fields[6])
                require(value > 0 and str(value) == fields[6],
                        f"noncanonical positive R447 partition at line {cursor}")
                values.append(value)
            check_shape_symmetry(shape, values)
            if case == "Z":
                require(all(value == 2 ** (6 * prod(shape)) for value in values),
                        "wrong constant-weight R447 row")
            parsed[case, shape] = values
    audit("seal", actual_digest, cursor)
    return parsed


def oriented_lookup(table, case, shape):
    order = sorted(AXES, key=lambda axis: (shape[axis], axis))
    source_shape = tuple(shape[axis] for axis in order)
    source_positions = [0] * 4
    for index, axis in enumerate(order):
        source_positions[axis] = index
    stored = table[case, source_shape]
    return tuple(stored[remap_mask(mask, source_positions)] for mask in range(64))


def electric_slice(partitions, time):
    time_planes = tuple(PLANE_INDEX[tuple(sorted((time, axis)))] for axis in AXES if axis != time)
    return tuple(
        partitions[sum(1 << plane for i, plane in enumerate(time_planes) if twist & (1 << i))]
        for twist in range(8)
    )


def charge_char(left, right):
    return -1 if (left & right).bit_count() & 1 else 1


def extract_sectors(twists):
    sectors = []
    for charge in range(8):
        raw = sum(charge_char(charge, twist) * value for twist, value in enumerate(twists))
        require(raw >= 0 and raw % 8 == 0, "R447 electric Fourier coefficient is not nonnegative integral")
        sectors.append(raw // 8)
    require(sum(sectors) == twists[0], "electric sectors do not sum to the ordinary trace")
    return tuple(sectors)


def collision(a, b):
    return Fraction(b * b) - Fraction((a * a - b) ** 2, 2)


def block_endpoint(a, b):
    require(a >= 0 and 0 <= b <= a * a and (a == 0) == (b == 0),
            "sector trace outside its positive-transfer domain")
    if a == 0:
        return Fraction(0)
    return max(Fraction(0), collision(a, b), Fraction(b ** 3, a * a))


def grouped_endpoint(first, second, twist):
    positive_a = sum(a for e, a in enumerate(first) if charge_char(e, twist) == 1)
    positive_b = sum(b for e, b in enumerate(second) if charge_char(e, twist) == 1)
    return (
        block_endpoint(positive_a, positive_b)
        + block_endpoint(sum(first) - positive_a, sum(second) - positive_b)
    )


def basic_edge(short_twists, long_twists):
    first, second = extract_sectors(short_twists), extract_sectors(long_twists)
    a, b = sum(first), sum(second)
    require(a > 0 and b > 0, "ordinary basic trace vanished")
    b_sq = b * b
    singles = {}
    for twist in range(1, 8):
        singles[twist] = grouped_endpoint(first, second, twist) / b_sq
        for twist_rows, sectors in ((short_twists, first), (long_twists, second)):
            positive = sum(value for e, value in enumerate(sectors) if charge_char(e, twist) == 1)
            require(2 * positive == twist_rows[0] + twist_rows[twist],
                    "one-involution block disagrees with the direct signed trace")
    scalar = block_endpoint(a, b) / b_sq
    one = max(singles.values())
    coordinate = max(singles[twist] for twist in (1, 2, 4))
    full = sum(block_endpoint(x, y) for x, y in zip(first, second)) / b_sq
    require(0 <= scalar <= coordinate <= one <= full <= 1,
            "basic purity endpoints fail sector refinement")
    winning_coordinates = tuple(bit for bit in (1, 2, 4) if singles[bit] == one)
    return Fraction(b, a * a), winning_coordinates, {
        "scalar": scalar,
        "one": one,
        "sectors": full,
        "coordinate": coordinate,
        "collision": max(Fraction(0), collision(a, b) / b_sq),
    }


def case_bases(table, case):
    shapes = {shape: oriented_lookup(table, case, shape) for shape in BASIC_SHAPES}
    ordinary = {}
    seeds = {policy: {} for policy in POLICIES + AUDIT_POLICIES}
    statistics = {"full-over-scalar": 0, "full-over-one": 0,
                  "coordinate-equals-one": 0, "base-interpolation-gain": 0}
    common_seams = {axis: set(AXES) - {axis} for axis in AXES}
    for shape in BASIC_SHAPES:
        for axis in AXES:
            if shape[axis] != 1:
                continue
            child = doubled(shape, axis)
            first = electric_slice(shapes[shape], axis)
            second = electric_slice(shapes[child], axis)
            purity, winning_coordinates, raw = basic_edge(first, second)
            transverse_axes = tuple(i for i in AXES if i != axis)
            common_seams[axis].intersection_update(
                transverse_axes[bit.bit_length() - 1] for bit in winning_coordinates
            )
            ordinary[shape, axis] = grid_floor(purity)
            for policy, bound in raw.items():
                seeds[policy][child, axis] = grid_floor(bound)
            statistics["full-over-scalar"] += int(raw["sectors"] > raw["scalar"])
            statistics["full-over-one"] += int(raw["sectors"] > raw["one"])
            statistics["coordinate-equals-one"] += int(raw["coordinate"] == raw["one"])
            statistics["base-interpolation-gain"] += int(raw["scalar"] > raw["collision"])
            print("base", case, *shape, axis, *(display(seeds[p][child, axis]) for p in POLICIES))
    require(len(ordinary) == 32 and all(len(lowers) == 32 for lowers in seeds.values()),
            "incorrect number of oriented basic edges")
    for axis, winners in common_seams.items():
        audit("fixed-coordinate-winners", case, axis, *sorted(winners))
    return ordinary, seeds, statistics


def longitudinal(lower, interpolation):
    if lower == 0:
        return 0
    twice_square = 2 * lower ** 2
    numerator = twice_square - (GRID - lower) ** 2
    collision_units = max(0, GRID * numerator // twice_square)
    return max(collision_units, lower) if interpolation else collision_units


def lift_grid(ordinary, seed, interpolation):
    bounds = {**ordinary, **seed}
    boxes = sorted(product((1, 2, 4), repeat=4), key=lambda x: (sum(LEVEL[s] for s in x), x))
    for shape in boxes:
        if max(shape) < 4:
            continue
        for axis in AXES:
            if shape[axis] == 4:
                continue
            candidate = 0
            if shape[axis] == 2:
                candidate = longitudinal(bounds[halved(shape, axis), axis], interpolation)
            for transverse in AXES:
                if shape[transverse] != 4:
                    continue
                parent = halved(shape, transverse)
                first = bounds[parent, axis]
                crossed = doubled(parent, axis)
                if max(crossed) < 4:
                    second = seed[crossed, transverse]
                else:
                    # The apparent same-level directional input is certified by its
                    # longitudinal lower bound from an earlier box, without recursion.
                    earlier = halved(crossed, transverse)
                    second = longitudinal(bounds[earlier, transverse], interpolation)
                candidate = max(candidate, (first * first * second) // (GRID * GRID))
            bounds[shape, axis] = candidate
    return bounds


def check_grid_refinement(all_bounds):
    scalar, one, sectors, coordinate, collision_only = (
        all_bounds[policy] for policy in POLICIES + AUDIT_POLICIES
    )
    require(all(bounds.keys() == scalar.keys() for bounds in all_bounds.values()),
            "propagated policy grids differ")
    for edge in scalar:
        require(0 <= collision_only[edge] <= scalar[edge] <= coordinate[edge]
                <= one[edge] <= sectors[edge] <= GRID,
                f"propagated policy refinement failed at {edge}")


def path_product(path, bounds):
    shape = (2, 2, 2, 2)
    numerator = 1
    for index, axis in enumerate(path):
        numerator *= bounds[shape, axis] ** (1 << (3 - index))
        shape = doubled(shape, axis)
    return numerator // GRID ** 14


def final_endpoints(bounds):
    paths = [(path_product(path, bounds), path) for path in permutations(AXES)]
    best = max(cube for cube, _ in paths)
    best_path = next(path for cube, path in paths if cube == best)
    legs = tuple(bounds[tuple(2 if axis == i else 4 for axis in AXES), i] for i in AXES)
    return best, legs, best_path


def exp_negative_bracket(value):
    term, positive = Fraction(1), Fraction(1)
    for degree in range(1, 41):
        term *= value / degree
        positive += term
    first_tail = term * value / 41
    bound = positive + first_tail / (1 - value / 42)
    return 1 / bound, 1 / positive


def threshold_decision(units, bracket):
    value = Fraction(units, GRID)
    if value >= bracket[1]:
        return "certified"
    if value < bracket[0]:
        return "uncertified"
    return "threshold-bracket-overlap"


def hand_control(threshold):
    ungrouped = block_endpoint(50, 1954) / 1954 ** 2
    grouped = (block_endpoint(44, 44 ** 2) + block_endpoint(6, 18)) / 1954 ** 2
    require(ungrouped == 1 - Fraction(546, 1954) ** 2 / 2, "wrong scalar (44,3,3) control")
    require(grouped == Fraction(44 ** 4 + 2 * 3 ** 4, 1954 ** 2), "wrong grouped (44,3,3) control")
    require(ungrouped < threshold[0] < threshold[1] < grouped,
            "the one-involution hand control does not separate the threshold")
    audit("hand-control-44-3-3", ungrouped, grouped)


def emit_case(table, case, threshold):
    ordinary, seeds, stats = case_bases(table, case)
    all_bounds = {
        policy: lift_grid(ordinary, seed, policy != "collision")
        for policy, seed in seeds.items()
    }
    check_grid_refinement(all_bounds)
    audit("base-counts", case, *(f"{key}={value}" for key, value in stats.items()))
    active = sum(all_bounds["scalar"][edge] > all_bounds["collision"][edge]
                 for edge in all_bounds["scalar"])
    audit("interpolation-grid-gain", case, active)

    results = {}
    for policy in POLICIES + AUDIT_POLICIES:
        cube, legs, path = final_endpoints(all_bounds[policy])
        results[policy] = (cube, legs)
        endpoints = (cube, *legs)
        decimals = tuple(display(value) for value in endpoints)
        if policy in POLICIES:
            print("final", case, policy, *decimals)
        else:
            audit("comparator", case, policy, *decimals)
        audit("path", case, policy, *(str(axis) for axis in path))
        audit("threshold-1-45", case, policy,
              *(threshold_decision(value, threshold) for value in endpoints))
        audit("zero-grid-endpoints", case, policy,
              sum(value == 0 for value in all_bounds[policy].values()))
    for stronger, weaker in (("one", "scalar"), ("sectors", "one"), ("sectors", "scalar")):
        better_cube, better_legs = results[stronger]
        other_cube, other_legs = results[weaker]
        audit("target-gain", case, stronger, weaker, int(better_cube > other_cube),
              *(int(better > other) for better, other in zip(better_legs, other_legs)))
    if case == "Z":
        require(all(all(value == GRID for value in bounds.values())
                    for bounds in all_bounds.values()),
                "constant-weight case did not give unity throughout")

    if case in ("A", "B") and stats["full-over-one"] == 0:
        audit("prediction-difference", case, "no basic strict gain over best single involution")
    if case == "A":
        full_cube, full_legs = results["sectors"]
        one_cube, one_legs = results["one"]
        any_gain = full_cube > one_cube or any(a > b for a, b in zip(full_legs, one_legs))
        if not any_gain:
            audit("prediction-difference", case, "no strict complete-sector target gain")
        if not any(threshold_decision(leg, threshold) == "certified" for leg in full_legs):
            audit("prediction-difference", case, "no certified complete-sector last leg")
    audit("coordinate-only-final-equality", case,
          "yes" if results["coordinate"] == results["one"] else "no")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sealed_rows", type=Path)
    parser.add_argument("--sha256", required=True)
    args = parser.parse_args()

    table = load_partitions(args.sealed_rows, args.sha256)
    threshold = exp_negative_bracket(Fraction(1, 45))
    hand_control(threshold)
    for case in CASES:
        emit_case(table, case, threshold)


if __name__ == "__main__":
    main()

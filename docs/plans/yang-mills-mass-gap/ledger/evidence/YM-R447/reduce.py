#!/usr/bin/env python3
"""Validate two exact R447 row files and apply the directed rational lift."""

import argparse
import sys
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod
from time import perf_counter


CASES = {"A": (16, 1), "B": (3, 1), "Z": (2, 0)}
SHAPES = tuple(sorted({tuple(sorted(shape)) for shape in product((1, 2), repeat=4)}))
PILOT_SHAPES = (SHAPES[0], SHAPES[-1])
TARGET_SHAPE = (1, 1, 2, 2)
AXES = tuple(range(4))
PLANES = tuple(combinations(AXES, 2))
PLANE_INDEX = {plane: index for index, plane in enumerate(PLANES)}
MASKS = tuple(range(1 << len(PLANES)))
SIZE = len(MASKS)
E_MASK = tuple(sum(1 << k for k, pair in enumerate(PLANES) if i in pair) for i in AXES)
M_MASK = tuple((SIZE - 1) ^ mask for mask in E_MASK)
MAGNETIC = tuple(tuple(mask for mask in MASKS if not mask & ~bits) for bits in M_MASK)
Q = len(MAGNETIC[0])
GRID = 10**50
BASIC = tuple(product(range(2), repeat=4))
BOXES = tuple(sorted(product(range(3), repeat=4), key=lambda box: (sum(box), box)))
CORE = (1, 1, 1, 1)
CONSTANT_MODES = tuple(Fraction(mask == 0) for mask in MASKS)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def decimal_integer(token):
    return token.isascii() and token.isdecimal()


def read_rows(path, shapes):
    data = {}
    with open(path, encoding="ascii") as source:
        line_no = 0
        for case, shape in product(CASES, shapes):
            values = []
            for mask in MASKS:
                line_no += 1
                fields = source.readline().split()
                key = (case, *(str(side) for side in shape), str(mask))
                require(len(fields) == 7 and tuple(fields[:6]) == key,
                        f"{path}:{line_no}: expected row key {' '.join(key)}")
                token = fields[6]
                require(decimal_integer(token) and int(token) > 0,
                        f"{path}:{line_no}: partition must be a positive decimal integer")
                values.append(int(token))
            data[case, shape] = tuple(values)
        require(not source.read().strip(), f"{path}: extra data after row {line_no}")
    return data


def walsh(values):
    return tuple(
        sum(-value if (mask & row).bit_count() & 1 else value
            for row, value in enumerate(values))
        for mask in range(len(values))
    )


def remap_mask(mask, mapping):
    """Map each original axis to the corresponding axis of the destination shape."""
    remapped = 0
    for bit, (i, j) in enumerate(PLANES):
        if mask & (1 << bit):
            pair = tuple(sorted((mapping[i], mapping[j])))
            remapped |= 1 << PLANE_INDEX[pair]
    return remapped


def oriented_rows(data, case, box):
    lengths = sides(box)
    order = tuple(sorted(AXES, key=lambda axis: (lengths[axis], axis)))
    original_to_sorted = tuple(order.index(axis) for axis in AXES)
    values = data[case, tuple(lengths[axis] for axis in order)]
    return tuple(values[remap_mask(mask, original_to_sorted)] for mask in MASKS)


def sides(box):
    return tuple(1 << exponent for exponent in box)


def step(box, axis, amount=1):
    return tuple(exponent + (amount if i == axis else 0) for i, exponent in enumerate(box))


def require_exact_controls(data, shapes):
    for case, (c0, c1) in CASES.items():
        first = data[case, SHAPES[0]]
        expected = tuple((c0 + c1)**(6 - mask.bit_count()) * (c0 - c1)**mask.bit_count()
                         for mask in MASKS)
        require(first == expected, f"case {case}: collapsed one-site formula failed")
        for shape in shapes:
            values = data[case, shape]
            require(all(value <= values[0] for value in values),
                    f"case {case}, {shape}: a twisted partition exceeds mask zero")
            if case == "Z":
                require(all(value == 2**(6 * prod(shape)) for value in values),
                        f"case Z, {shape}: constant-weight formula failed")
            if case != "Z" and shape == TARGET_SHAPE:
                require(values[1] < values[1 << 5],
                        f"case {case}: inequivalent 01 and 23 twists have wrong order")
            transform = walsh(values)
            for axes in E_MASK:
                require(all(abs(transform[mask]) <= transform[mask & axes] for mask in MASKS),
                        f"case {case}, {shape}: electric-charge domination failed")
            for permutation in permutations(AXES):
                if tuple(shape[axis] for axis in permutation) == shape:
                    require(all(values[mask] == values[remap_mask(mask, permutation)]
                                for mask in MASKS),
                            f"case {case}, {shape}: equal-axis permutation check failed")


def swap_twist_bits(mask):
    return mask ^ (((mask & 1) ^ ((mask >> 5) & 1)) * ((1 << 5) | 1))


def check_mutant(data, mutant):
    counts = {}
    for (case, shape), values in data.items():
        expected = values
        if shape == TARGET_SHAPE:
            expected = tuple(values[swap_twist_bits(mask)] for mask in MASKS)
        observed = mutant[case, shape]
        require(observed == expected,
                f"case {case}, {shape}: negative-control file is not the registered permutation")
        if shape == TARGET_SHAPE:
            counts[case] = sum(a != b for a, b in zip(observed, values))
            if case != "Z":
                require(counts[case] > 0 and observed[1] > observed[1 << 5],
                        f"case {case}: swapped 01 and 23 plane labels were not rejected")
            else:
                require(counts[case] == 0, "case Z: swapped constant weights no longer agree")
    return counts


def check_untouched():
    weights = tuple(Fraction(7 if mask & 1 else 9, 8) for mask in range(Q))
    fourier = tuple(value / Q for value in walsh(weights))
    squares = tuple(value**2 for value in weights)
    energy = sum(squares) / Q
    updated = walsh(squares)[1] / (Q * energy)
    convolution = sum(fourier[mask] * fourier[1 ^ mask] for mask in range(Q)) / energy
    false_bound = Q * fourier[1]**2 / energy
    require(fourier[1] == Fraction(1, 8) and energy == Fraction(65, 64)
            and updated == convolution == Fraction(16, 65) and updated > false_bound,
            "untouched-mode fixture failed")
    return fourier[1], updated, false_bound


def down(value):
    return Fraction(value.numerator * GRID // value.denominator, GRID)


def up(value):
    return -down(-value)


def lower_text(value, digits=14):
    if value is None:
        return "unavailable"
    scale = 10**digits
    whole = value.numerator * scale // value.denominator
    sign = "-" if whole < 0 else ""
    integer, tail = divmod(abs(whole), scale)
    return f"{sign}{integer}.{tail:0{digits}d}"


@dataclass(frozen=True)
class Basic:
    mean: Fraction
    ordinary: int
    imbalance: Fraction
    modes: tuple


def basic_inputs(data, case):
    inputs = {}
    for box in BASIC:
        values = oriented_rows(data, case, box)
        total = sum(values)
        coefficients = walsh(values)
        signed_modes = tuple(Fraction(value, total) for value in coefficients)
        imbalance = Fraction(SIZE * values[0], total) - 1
        require(imbalance == sum(signed_modes[1:]) and imbalance >= 0,
                f"case {case}, {sides(box)}: ordinary return identity failed")
        require(all(abs(value) <= min(1, imbalance) for value in signed_modes[1:]),
                f"case {case}, {sides(box)}: return-only mode bound failed")
        inputs[box] = Basic(Fraction(total, SIZE), values[0], imbalance, signed_modes)

    for box in BASIC:
        left = inputs[box]
        for axis in AXES:
            if box[axis] != 0:
                continue
            right = inputs[step(box, axis)]
            energy = right.mean / left.mean**2
            j_squared = sum(left.modes[mask]**2 for mask in MAGNETIC[axis] if mask)
            require(0 < energy <= 1 + j_squared, f"case {case}, {sides(box)}: (2) failed on axis {axis}")
            require(0 < Fraction(right.ordinary, left.ordinary**2) <= 1,
                    f"case {case}, {sides(box)}: ordinary purity failed on axis {axis}")
    return inputs


def round_modes(values):
    return tuple(Fraction(1) if not mask else min(Fraction(1), up(value))
                 for mask, value in enumerate(values))


@dataclass(frozen=True)
class Stop:
    stage: str
    box: tuple
    axis: int
    lower: Fraction

    def text(self):
        lengths = sides(self.box)
        return (f"{self.stage}:box={'x'.join(map(str, lengths))},axis={self.axis},"
                f"time={lengths[self.axis]},lo={lower_text(self.lower)}")


class Lift:
    def __init__(self, inputs, kind):
        self.inputs = inputs
        self.kind = kind
        self.q = 1 if kind == "ordinary-baseline" else Q
        self.upper = {}
        self.lower = {}
        self.repeats = {}
        self.stops = []

    def basic_modes(self, box):
        value = self.inputs[box]
        if self.q == 1:
            return CONSTANT_MODES
        if self.kind == "resolved":
            return round_modes(tuple(abs(mode) for mode in value.modes))
        return round_modes((Fraction(1),) + (value.imbalance,) * (SIZE - 1))

    def basic_energy(self, box, axis):
        a, b = self.inputs[box], self.inputs[step(box, axis)]
        if self.q == 1:
            return Fraction(b.ordinary, a.ordinary**2)
        return b.mean / a.mean**2

    def magnetic_mass_upper(self, box, axis):
        if self.q == 1:
            return Fraction(1)
        upper = self.upper.get(box)
        if upper is None:
            return None
        return 1 + sum(upper[mask]**2 for mask in MAGNETIC[axis] if mask)

    def positive(self, value, stage, box, axis):
        endpoint = down(value)
        if endpoint <= 0:
            self.stops.append(Stop(stage, box, axis, endpoint))
            return None
        return endpoint

    def repeat(self, box, axis):
        """Equation (3), based at box, for the next purity at step(box, axis)."""
        key = box, axis
        if key not in self.repeats:
            previous = self.lower.get(key)
            mass = self.magnetic_mass_upper(box, axis)
            endpoint = None
            if previous is not None and mass is not None:
                relative = max(mass / previous - 1, Fraction(0))
                value = 1 - Fraction(self.q, 2) * relative**2
                endpoint = self.positive(value, "repeat", step(box, axis), axis)
            self.repeats[key] = endpoint
        return self.repeats[key]

    def with_parent(self, box, axis):
        """Equation (6), based at a lower-grid parent, for each Fourier mode."""
        previous = self.lower.get((box, axis))
        upper = self.upper.get(box)
        if previous is None or upper is None:
            return None
        mass = self.magnetic_mass_upper(box, axis)
        defect = mass - previous
        require(defect >= 0, f"internal inconsistency at {sides(box)} axis {axis}")
        values = [Fraction(1)]
        for mask in MASKS[1:]:
            electric = mask & E_MASK[axis]
            if electric:
                bound = Q * upper[electric]**2
            else:
                bound = defect + sum(upper[h] * upper[mask ^ h] for h in MAGNETIC[axis])
            values.append(bound / previous)
        return round_modes(values)

    def crossing(self, parent, target_axis, lift_axis):
        """Equation (7), using (3) for its potentially same-level intermediate."""
        previous = self.lower.get((parent, target_axis))
        denominator = self.magnetic_mass_upper(parent, lift_axis)
        lower_grid = step(step(parent, target_axis), lift_axis, -1)
        if previous is None or denominator is None:
            return None
        other = self.repeat(lower_grid, lift_axis)
        if other is None:
            return None
        value = previous**2 * other / denominator**2
        return self.positive(value, "cross", step(parent, lift_axis), target_axis)

    def run(self):
        for box in BOXES:
            parents = tuple((step(box, axis, -1), axis) for axis in AXES if box[axis] == 2)
            if not parents:
                self.upper[box] = self.basic_modes(box)
            elif self.q == 1:
                self.upper[box] = CONSTANT_MODES
            else:
                proposals = [result for parent, axis in parents
                             if (result := self.with_parent(parent, axis)) is not None]
                if proposals:
                    self.upper[box] = tuple(min(column) for column in zip(*proposals))

            for axis in AXES:
                if box[axis] == 2:
                    continue
                options = []
                if not parents and box[axis] == 0:
                    value = self.basic_energy(box, axis)
                    options.append(self.positive(value, "input", box, axis))
                if box[axis] == 1:
                    options.append(self.repeat(step(box, axis, -1), axis))
                options.extend(self.crossing(parent, axis, lifted_axis)
                               for parent, lifted_axis in parents)
                valid = [value for value in options if value is not None]
                if valid:
                    self.lower[box, axis] = max(valid)
        return self

    def cube_endpoint(self):
        """Try every directed ordering of the four lifts in equation (8)."""
        best = None
        valid_paths = 0
        imbalance = Fraction(0) if self.q == 1 else self.inputs[CORE].imbalance
        for path in permutations(AXES):
            box = CORE
            bound = Fraction(1)
            for index, axis in enumerate(path):
                purity = self.lower.get((box, axis))
                if purity is None:
                    break
                bound *= purity**(2**(3 - index))
                box = step(box, axis)
            else:
                valid_paths += 1
                bound /= (1 + imbalance)**16
                if best is None or bound > best[0]:
                    best = (bound, path)
        return best, valid_paths

    def last_leg_endpoint(self, axis):
        box = tuple(1 if i == axis else 2 for i in AXES)
        purity = self.lower.get((box, axis))
        upper = self.upper.get(box)
        if purity is None or upper is None:
            return None
        return purity / (1 + sum(upper[1:]))**2

    def check_unit_case(self):
        modes_are_zero = len(self.upper) == len(BOXES) and all(
            modes == CONSTANT_MODES for modes in self.upper.values()
        )
        ratios_are_one = len(self.lower) == 4 * 2 * 3**3 and all(
            bound == 1 for bound in self.lower.values()
        )
        cube, path_count = self.cube_endpoint()
        targets_are_one = (
            cube is not None and cube[0] == 1 and path_count == 24
            and all(self.last_leg_endpoint(axis) == 1 for axis in AXES)
        )
        require(modes_are_zero and ratios_are_one and targets_are_one and not self.stops,
                f"case Z {self.kind}: the rational lift did not preserve the unit ratios")


def threshold_endpoints():
    """Exact alternating bounds on exp(-1/45)."""
    term = Fraction(1)
    total = term
    for order in range(1, 32):
        term *= Fraction(-1, 45 * order)
        total += term
    return total, total + term * Fraction(-1, 45 * 32)


def report(case, lift):
    best, path_count = lift.cube_endpoint()
    value, path = best if best is not None else (None, ())
    last = tuple(lift.last_leg_endpoint(axis) for axis in AXES)
    require(all(endpoint is None or 0 < endpoint <= 1 for endpoint in (value, *last)),
            f"case {case} {lift.kind}: an ordinary lower bound is outside (0,1]")
    threshold_low, threshold_high = threshold_endpoints()
    if value is not None and value >= threshold_high:
        decision = "certified"
    elif value is not None and value > threshold_low:
        decision = "rounding-undecided"
    else:
        decision = "uncertified"
    first = next(iter(sorted(lift.stops, key=lambda stop: (sum(stop.box), stop.box, stop.axis))),
                 None)
    route = "".join(map(str, path)) if path else "-"
    print(f"case={case} variant={lift.kind} cube_lower={lower_text(value)} "
          f"route={route} paths={path_count}/24 seed_1_over_45={decision} "
          f"last_leg_axis_0_1_2_3={','.join(map(lower_text, last))} "
          f"first_nonpositive={first.text() if first else 'none'} stops={len(lift.stops)}")
    return value, decision


def report_baseline(data, case):
    short = data[case, (1, 2, 2, 2)][0]
    double = data[case, (2, 2, 2, 2)][0]
    value = Fraction(double, short**2)
    print(f"case={case} variant=ordinary-baseline short_time=1 spatial_sides=2,2,2 "
          f"purity_exact={value} purity_lower={lower_text(value)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", help="sorted exact rows from the electric reader")
    parser.add_argument("second", help="sorted exact rows from the independent reader")
    parser.add_argument("--pilot", action="store_true", help="compare the two registered pilot shapes only")
    parser.add_argument("--mutant", help="full registered swapped-plane output to validate and reject")
    parser.add_argument("--timings", action="store_true", help="report reducer wall times on stderr")
    args = parser.parse_args()
    if args.pilot and args.mutant:
        parser.error("--mutant requires full row files")
    shapes = PILOT_SHAPES if args.pilot else SHAPES
    started = perf_counter()
    first = read_rows(args.first, shapes)
    second = read_rows(args.second, shapes)
    for key, values in first.items():
        for mask, (a, b) in enumerate(zip(values, second[key])):
            require(a == b, f"readers disagree on case {key[0]}, shape {key[1]}, mask {mask}")
    require_exact_controls(first, shapes)
    before, after, false = check_untouched()
    print(f"rows={len(CASES) * len(shapes) * SIZE} mode={'pilot' if args.pilot else 'full'} "
          f"readers=equal collapsed=pass constant_rows=pass untouched={before}->{after} "
          f"quadratic_shortcut={false}:rejected")
    if args.mutant:
        counts = check_mutant(first, read_rows(args.mutant, SHAPES))
        print(f"mutant=swap-01-23 rejected=A,B differing_rows_A={counts['A']} "
              f"differing_rows_B={counts['B']} constant_rows_Z={counts['Z']}")
    if args.timings:
        print(f"time inputs {perf_counter() - started:.6f}", file=sys.stderr)
    if args.pilot:
        print("lift=unavailable reason=pilot_lacks_intermediate_shapes")
        return

    for case in CASES:
        report_baseline(first, case)
        inputs = basic_inputs(first, case)
        for kind in ("resolved", "coarse-return-only", "ordinary-baseline"):
            stage = perf_counter()
            lift = Lift(inputs, kind).run()
            if case == "Z":
                lift.check_unit_case()
            value, decision = report(case, lift)
            if case == "A" and kind == "resolved":
                passed = value is not None and value >= Fraction(99, 100)
                print(f"prediction=A_resolved_cube_at_least_0.99 outcome={'pass' if passed else 'fail'}")
            if case == "B" and kind == "resolved":
                passed = decision == "uncertified"
                outcome = "pass" if passed else "fail" if decision == "certified" else "undecided"
                print(f"prediction=B_no_seed_certificate outcome={outcome}")
            if args.timings:
                print(f"time {case} {kind} {perf_counter() - stage:.6f}", file=sys.stderr)
    print("constant_lift_Z=pass")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error

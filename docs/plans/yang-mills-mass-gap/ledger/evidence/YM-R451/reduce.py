#!/usr/bin/env python3
"""Compare registered R451 exact rows and bound the squared-period excited weight."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys


COUPLINGS = (2, 4, 15)
FILTERS = (0, 1, 2, 4)
DEGREES = range(12)
DIMENSION = 1 << 17
SCALE_SPACE = 4**24
SEED_THRESHOLD = Fraction(1, 90)
DIGITS = 30
GRID = 10**DIGITS
R435_SHA256 = "109e4575e13c1ac8bb4075996e1d518761b4e0d4e268a576128e8898842237aa"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unsigned(value):
    return value.isascii() and value.isdecimal()


def positive_integer(value):
    if not unsigned(value) or int(value) == 0:
        raise argparse.ArgumentTypeError("expected a positive decimal integer")
    return int(value)


@dataclass(frozen=True)
class Data:
    trace: int
    moments: tuple


def read_rows(path, couplings):
    results = {}
    with path.open(encoding="ascii") as source:
        line_no = 0

        def value_at(key):
            nonlocal line_no
            line_no += 1
            row = source.readline().split()
            require(tuple(row[:-1]) == key and unsigned(row[-1]),
                    f"{path}:{line_no}: expected {' '.join(key)} and an unsigned integer")
            value = int(row[-1])
            require(value > 0, f"{path}:{line_no}: expected a positive exact entry")
            return value

        for q in couplings:
            trace = value_at(("trace2", str(q)))
            moments = tuple(value_at(("vector", str(q), str(degree))) for degree in DEGREES)
            results[q] = Data(trace, moments)
        require(not source.readline(), f"{path}:{line_no + 1}: extra row")
    return results


def compare_readers(first, independently):
    for q, base in first.items():
        check = independently[q]
        require(base.trace == check.trace, f"q={q} trace2: readers disagree")
        for ell, (a, b) in enumerate(zip(base.moments, check.moments)):
            require(a == b, f"q={q}, degree={ell}: readers disagree")


def read_r435(path):
    contents = path.read_bytes()
    require(sha256(contents).hexdigest() == R435_SHA256,
            f"{path}: previous integer table failed the public R435 SHA-256 pin")
    rows = contents.decode("ascii").splitlines()
    keys = tuple(product(("two-site", "cube"), ("free", "interacting"), range(8)))
    require(len(rows) == len(keys), "R435 table must have all 32 integer sector records")
    total = 0
    for line, (geometry, coupling, sector) in zip(rows, keys):
        fields = line.split()
        key = ("sector", geometry, coupling, str(sector), "integer")
        require(len(fields) == 11 and tuple(fields[:5]) == key and all(map(unsigned, fields[5:])),
                f"unexpected R435 row for {geometry}, {coupling}, sector {sector}")
        dimension, _, trace2, *_ = map(int, fields[5:])
        require(dimension == (DIMENSION // 8 if geometry == "cube" else 4)
                and trace2 > 0, f"invalid R435 dimensions or trace at {key}")
        if geometry == "cube" and coupling == "interacting":
            total += trace2
    return total


@dataclass(frozen=True)
class Bounds:
    b: Fraction
    eta: Fraction
    rho: Fraction
    residual2: Fraction
    full_at_b: Fraction
    full_at_rho: Fraction
    schur_at_rho: Fraction


def excitation_bounds(trace, b, c, d, label):
    require(min(b, c, d) > 0, f"{label}: vector scalars must be positive")
    eta = c / b
    rho = d / c
    require(b <= eta <= rho and rho**2 <= trace,
            f"{label}: vector moment ordering or full trace lower test failed")
    residual2 = trace - 2 * d / b + eta**2
    full_at_b = (trace - b**2) / b**2
    full_at_rho = (trace - rho**2) / rho**2
    schur_at_rho = residual2 / rho**2
    require(residual2 >= 0 and 0 <= full_at_rho <= schur_at_rho <= full_at_b,
            f"{label}: exact excitation-bound order failed")
    projected_upper = trace - 2 * c + b**2 - (c - b**2)**2 / b**2
    require(residual2 - (trace - rho**2) == (rho - eta)**2
            and residual2 <= projected_upper == trace - eta**2,
            f"{label}: exact rho numerator or projected-complement check failed")
    return Bounds(b, eta, rho, residual2, full_at_b, full_at_rho, schur_at_rho)


def gauge_bounds(q, data):
    scale = q**24 * SCALE_SPACE
    raw = data.moments
    require(raw[0] == 1 and 0 < data.trace <= DIMENSION * scale**2,
            f"q={q}: bad vector normalization or full second trace")
    require(all(following <= scale * current for current, following in zip(raw, raw[1:])),
            f"q={q}: vector moments exceed the common operator norm scale")
    require(all(b**2 <= a * c for a, b, c in zip(raw, raw[1:], raw[2:])),
            f"q={q}: vector moments are not log-convex")
    results = {}
    for k in FILTERS:
        norm, first, second, third = raw[2 * k:2 * k + 4]
        bounds = excitation_bounds(data.trace, Fraction(first, norm), Fraction(second, norm),
                                   Fraction(third, norm), f"q={q}, k={k}")
        results[k] = bounds
    require(all(results[a].full_at_b >= results[b].full_at_b
                and results[a].full_at_rho >= results[b].full_at_rho
                for a, b in zip(FILTERS, FILTERS[1:])),
            f"q={q}: filtered full-trace Rayleigh bounds did not decrease")
    return scale, results


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def multiply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def squared_hs(matrix):
    return sum(dot(row, row) for row in matrix)


def rank_one_positive(matrix):
    if len(matrix) == 1:
        return matrix[0][0] > 0
    a, b = matrix[0]
    c, d = matrix[1]
    return b == c and a >= 0 and d >= 0 and a + d > 0 and a * d == b * c


def operator_fixture(matrix, v, label):
    require(dot(v, v) == 1, f"{label}: trial is not normalized")
    a = multiply(matrix, v)
    b = dot(v, a)
    c = dot(a, a)
    d = dot(a, multiply(matrix, a))
    result = excitation_bounds(squared_hs(matrix), b, c, d, label)
    count = len(v)
    rank_one = tuple(tuple(a[i] * a[j] / b for j in range(count)) for i in range(count))
    residual = tuple(tuple(matrix[i][j] - rank_one[i][j] for j in range(count)) for i in range(count))
    require(rank_one_positive(rank_one) and multiply(residual, v) == (0,) * count
            and squared_hs(residual) == result.residual2,
            f"{label}: direct Schur direction/residual check failed")

    # Direct expansion of Q K Q with Q the projection orthogonal to v.
    qkq = tuple(tuple(matrix[i][j] - v[i] * a[j] - a[i] * v[j] + b * v[i] * v[j]
                      for j in range(count)) for i in range(count))
    qkv = tuple(a[i] - b * v[i] for i in range(count))
    alternative = squared_hs(qkq) - (dot(qkv, qkv) / b)**2
    require(dot(qkv, qkv) == c - b**2 and result.residual2 <= alternative,
            f"{label}: the projected-form residual upper bound failed")
    return result, a, residual


def weighted_kernel_fixture(matrix, v, a, bounds):
    # Use masses rather than densities. Normalized counting measure on two
    # points uses kernel 2*K and functions sqrt(2)*v. Those factors cancel
    # in J/(mu mu) and a/v when converting to these masses.
    require(all(value > 0 for value in v) and all(value > 0 for value in a),
            "weighted kernel fixture requires positive densities")
    dim = len(v)
    joint = tuple(tuple(v[i] * matrix[i][j] * v[j] / bounds.b for j in range(dim))
                  for i in range(dim))
    marginal = tuple(v[i] * a[i] / bounds.b for i in range(dim))
    require(all(value > 0 for row in joint for value in row)
            and tuple(sum(row) for row in joint) == marginal and sum(marginal) == 1,
            "weighted kernel fixture does not have the predicted probability laws")
    residual = sum(
        a[i] / v[i] * (a[j] / v[j]) * (joint[i][j] / (marginal[i] * marginal[j]) - 1)**2
        * marginal[i] * marginal[j]
        for i, j in product(range(dim), repeat=2)
    )
    require(residual == bounds.residual2 == Fraction(25, 85264),
            "probability-normalized weighted residual disagrees with the matrix fixture")
    return residual


def fixtures():
    matrix = ((Fraction(1), Fraction(1, 5)), (Fraction(1, 5), Fraction(1, 20)))
    zero_trial, _, residual = operator_fixture(matrix, (Fraction(1), Fraction(0)), "two-state e0")
    require(residual == ((0, 0), (0, Fraction(1, 100))) and rank_one_positive(residual)
            and zero_trial.schur_at_rho <= SEED_THRESHOLD < zero_trial.full_at_b,
            "unfiltered two-state Schur threshold control failed")
    positive_trial = Fraction(3, 5), Fraction(4, 5)
    positive, a, residual = operator_fixture(matrix, positive_trial, "two-state positive trial")
    require(rank_one_positive(residual), "positive-trial residual is not positive rank one")
    weighted = weighted_kernel_fixture(matrix, positive_trial, a, positive)
    one, _, _ = operator_fixture(((Fraction(7, 3),),), (Fraction(1),), "one state")
    require(one.residual2 == one.full_at_b == one.full_at_rho == one.schur_at_rho == 0,
            "one-state excitation weight did not vanish")
    print(f"fixture=two-state-e0 full_b={zero_trial.full_at_b} "
          f"full_rho={zero_trial.full_at_rho} schur_rho={zero_trial.schur_at_rho} "
          f"residual2={zero_trial.residual2} schur_passes_b_does_not=true")
    print(f"fixture=two-state-positive weighted_residual2={weighted} "
          f"schur_rho={positive.schur_at_rho} one_state_zero=true")


def floor_to_grid(value):
    return Fraction(value.numerator * GRID // value.denominator, GRID)


def fixed_text(value, upper=False):
    units = -((-value.numerator * GRID) // value.denominator) if upper else (
        value.numerator * GRID // value.denominator
    )
    sign = "-" if units < 0 else ""
    whole, tail = divmod(abs(units), GRID)
    return f"{sign}{whole}.{tail:0{DIGITS}d}"


def passing(value):
    return "pass" if value <= SEED_THRESHOLD else "uncertified"


def report_bound(q, k, trace, scale, bound, exact):
    b, eta, rho = bound.b / scale, bound.eta / scale, bound.rho / scale
    print(f"q={q} k={k} full_b_upper={fixed_text(bound.full_at_b, True)}:{passing(bound.full_at_b)} "
          f"full_rho_upper={fixed_text(bound.full_at_rho, True)}:{passing(bound.full_at_rho)} "
          f"schur_rho_upper={fixed_text(bound.schur_at_rho, True)}:{passing(bound.schur_at_rho)}")
    trace_scaled = Fraction(trace, scale**2)
    exact_deficit = trace_scaled - rho**2
    rounded_rho = floor_to_grid(rho)
    rounding = "unavailable"
    if rounded_rho > 0:
        rounded_deficit = trace_scaled - rounded_rho**2
        rounded_weight = rounded_deficit / rounded_rho**2
        require(rounded_weight >= bound.full_at_rho, "directed lambda-floor control failed")
        rounding = (f"rounded_rho_lower={fixed_text(rounded_rho)} "
                    f"rounded_deficit_upper={fixed_text(rounded_deficit, True)} "
                    f"rounded_weight_upper={fixed_text(rounded_weight, True)} "
                    f"added_rounding_upper={fixed_text(rounded_weight - bound.full_at_rho, True)}")
    print(f"lambda_subtraction q={q} k={k} "
          f"exact_deficit_upper={fixed_text(exact_deficit, True)} {rounding}")
    if exact:
        print(f"exact q={q} k={k} b_scaled={b} eta_scaled={eta} rho_scaled={rho} "
              f"trace2_scaled={trace_scaled} residual2_scaled={bound.residual2 / scale**2} "
              f"full_b={bound.full_at_b} full_rho={bound.full_at_rho} schur_rho={bound.schur_at_rho}")


def predictions(q, bounds):
    if q == 4:
        print("prediction q=4 diagnostic=true")
        return
    for name in ("full_at_b", "full_at_rho", "schur_at_rho"):
        passes_at = [k for k in FILTERS if getattr(bounds[k], name) <= SEED_THRESHOLD]
        by_one = bool(passes_at and passes_at[0] <= 1)
        expected = q == 15
        first = str(passes_at[0]) if passes_at else "none"
        print(f"prediction q={q} bound={name} expected_pass_by_k1={str(expected).lower()} "
              f"first_passing_k={first} outcome={'match' if expected == by_one else 'miss'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path, help="first registered exact row file")
    parser.add_argument("second", type=Path, help="independently generated exact row file")
    old = parser.add_mutually_exclusive_group(required=True)
    old.add_argument("--r435-integers", type=Path, help="authenticated old Stage I integer table")
    old.add_argument("--r435-q2-trace", type=positive_integer, help="externally verified old full integer trace")
    parser.add_argument("--pilot", nargs=2, metavar=("Q1", "Q2"), type=int, choices=COUPLINGS,
                        help="compare two explicitly selected registered cases instead of all three")
    parser.add_argument("--exact", action="store_true", help="also print the exact normalized Rayleigh quantities")
    args = parser.parse_args()
    couplings = tuple(args.pilot) if args.pilot else COUPLINGS
    require(tuple(sorted(set(couplings))) == couplings, "pilot cases must be distinct and in registered order")

    first = read_rows(args.first, couplings)
    second = read_rows(args.second, couplings)
    compare_readers(first, second)
    if args.r435_integers is not None:
        previous = read_r435(args.r435_integers)
        previous_source = "authenticated_table"
    else:
        previous = args.r435_q2_trace
        previous_source = "supplied_pinned_scalar"
    if 2 in first:
        require(first[2].trace == previous, "q=2 all-sector integer trace differs from the R435 pin")

    print(f"rows={len(couplings) * (1 + len(DEGREES))} readers=equal "
          f"r435_q2={'agrees' if 2 in first else 'not_in_pilot'} "
          f"r435_source={previous_source} r435_trace2={previous}")
    fixtures()
    for q in couplings:
        trace = first[q].trace
        scale, bounds = gauge_bounds(q, first[q])
        print(f"q={q} trace2={trace} scale={scale}")
        for k, value in bounds.items():
            report_bound(q, k, trace, scale, value, args.exact)
        predictions(q, bounds)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error

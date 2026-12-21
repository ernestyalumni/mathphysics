#!/usr/bin/env python3
"""D0d independent cap-one Cartesian evaluation and exact coefficient solve."""

import argparse
import csv
import hashlib
from fractions import Fraction as F
from math import lcm
from pathlib import Path

from d0_cartesian_cap1 import MOMENTS, I, J
from d0_cartesian_full_cap1 import FIXTURES, K, moment_row
from d0_cartesian_physical_cap1 import COEFFICIENT_HEADER
from d0d_rank_selector import (BASIS, BASIS_HEADER, POINTS_HEADER, bareiss_solve,
                                clear_row, rational_chart, rational_row, dot, NODES)


RAW_HEADER = ("row_id", "moment", "numerator", "denominator")
INVARIANT_HEADER = (*BASIS_HEADER, "moment", "numerator", "denominator")
HELD_OUT_HEADER = ("fixture", "moment", "numerator", "denominator")
BATCHES = ((0, 33), (33, 66), (66, 99))
COEFFICIENT_SHA = "004bf076ca7a9ee851ae30eae41a0337df189a04eaf5626270df25c9e987220a"
D0C_RAW_SHA = "4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7"
POINTS_SHA = "21df3f3090b429c8ad83efe59d043f1bdcd02734b3397be9ff1184d22484e96c"
BASIS_SHA = "3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c"
MATRIX_SHA = "f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70"


def read_csv(path, header):
    with path.open(newline="") as source:
        reader = csv.reader(source)
        assert tuple(next(reader)) == header, path
        return list(reader)


def coefficient_law(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == COEFFICIENT_SHA
    rows = read_csv(path, COEFFICIENT_HEADER)
    assert [int(row[0]) for row in rows] == list(range(9))
    return tuple(F(int(row[-2]), int(row[-1])) for row in rows)


def load_points(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == POINTS_SHA
    rows = read_csv(path, POINTS_HEADER)
    result = []
    grid_indices = []
    for expected_id, row in enumerate(rows):
        assert int(row[0]) == expected_id
        grid_index = int(row[1])
        parameters = tuple(F(value) for value in row[2:8])
        expected_grid = 0
        for value, nodes in zip(parameters, NODES):
            expected_grid = 5 * expected_grid + nodes.index(value)
        assert grid_index == expected_grid
        quaternions = tuple(tuple(F(value) for value in row[start:start + 4])
                            for start in (8, 12, 16))
        assert quaternions == rational_chart(parameters)
        assert all(dot(q, q) == 1 for q in quaternions)
        result.append(quaternions)
        grid_indices.append(grid_index)
    assert len(result) == 99
    assert grid_indices == sorted(set(grid_indices))
    return result


def load_matrix(basis_path, matrix_path, points):
    assert hashlib.sha256(basis_path.read_bytes()).hexdigest() == BASIS_SHA
    assert hashlib.sha256(matrix_path.read_bytes()).hexdigest() == MATRIX_SHA
    basis_rows = read_csv(basis_path, BASIS_HEADER)
    assert [(int(row[0]), tuple(map(int, row[1:]))) for row in basis_rows] == list(enumerate(BASIS))
    matrix_header = ("row_id", *(f"c{column:03d}" for column in range(len(BASIS))))
    rows = read_csv(matrix_path, matrix_header)
    assert len(rows) == len(points)
    matrix = []
    for expected_id, (row, point) in enumerate(zip(rows, points)):
        assert int(row[0]) == expected_id
        values = tuple(F(value) for value in row[1:])
        assert values == rational_row(point)
        matrix.append(values)
    return matrix


def evaluate(arguments):
    points = load_points(arguments.points)
    law = coefficient_law(arguments.coefficients)
    assert (arguments.first, arguments.last) in BATCHES
    with arguments.output.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(RAW_HEADER)
        for row_id in range(arguments.first, arguments.last):
            values = moment_row(points[row_id], law, law)
            for moment, value in zip(MOMENTS, values):
                writer.writerow((row_id, moment, value.numerator, value.denominator))
            output.flush()
    print(f"Rows [{arguments.first},{arguments.last}) complete, {6 * (arguments.last - arguments.first)} exact moments.")


def read_raw_batches(paths):
    moments = {}
    assert len(paths) == len(BATCHES)
    for path, (first, last) in zip(paths, BATCHES):
        rows = read_csv(path, RAW_HEADER)
        expected = [(row_id, moment) for row_id in range(first, last) for moment in MOMENTS]
        assert [(int(row[0]), row[1]) for row in rows] == expected, path
        for row_id, moment, numerator, denominator in rows:
            key = (int(row_id), moment)
            assert key not in moments
            moments[key] = F(int(numerator), int(denominator))
    assert len(moments) == 594
    return moments


def extract_coefficients(matrix, raw):
    cleared = [clear_row(row) for row in matrix]
    integer_matrix = [row for _, row in cleared]
    rhs = [[denominator * raw[row_id, moment] for moment in MOMENTS]
           for row_id, (denominator, _) in enumerate(cleared)]
    rhs_scale = [lcm(*(row[column].denominator for row in rhs)) for column in range(len(MOMENTS))]
    integer_rhs = [[int(value * scale) for value, scale in zip(row, rhs_scale)] for row in rhs]
    assert all(F(value, scale) == original for row, original_row in zip(integer_rhs, rhs)
               for value, scale, original in zip(row, rhs_scale, original_row))
    determinant, scaled_solution = bareiss_solve(integer_matrix, integer_rhs)
    assert determinant
    solution = tuple(tuple(value / scale for value, scale in zip(row, rhs_scale))
                     for row in scaled_solution)
    for row_id, row in enumerate(matrix):
        values = apply_polynomials(solution, row)
        assert values == tuple(raw[row_id, moment] for moment in MOMENTS)
    return solution


def apply_polynomials(coefficients, invariant_values):
    return tuple(sum((c[column] * value for c, value in zip(coefficients, invariant_values)), F(0))
                 for column in range(len(MOMENTS)))


def write_coefficients(path, coefficients):
    with path.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(INVARIANT_HEADER)
        for column, (exponents, row) in enumerate(zip(BASIS, coefficients)):
            for moment, value in zip(MOMENTS, row):
                writer.writerow((column, *exponents, moment, value.numerator, value.denominator))


def check_mean_degree(coefficients):
    forbidden = 0
    for (i, j, k, l, m, n, o), values in zip(BASIS, coefficients):
        if max(i + l + m + o, j + l + n + o, k + m + n + o) > 1:
            assert values[0] == 0
            forbidden += 1
    assert forbidden == 84


def check_sealed_fixtures(coefficients, path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == D0C_RAW_SHA
    header = ("K", "regime", "subset", "fixture", "moment", "numerator", "denominator")
    rows = read_csv(path, header)
    expected = {(fixture, moment): F(int(numerator), int(denominator))
                for _, _, subset, fixture, moment, numerator, denominator in rows
                if subset == "12-13-23"}
    assert len(expected) == 42
    for subset, fixture, active in FIXTURES:
        if subset == "12-13-23":
            values = apply_polynomials(coefficients, rational_row(active))
            assert values == tuple(expected[fixture, moment] for moment in MOMENTS), fixture


def check_held_out(coefficients, law, path):
    t = (F(1, 3), F(-1, 3), F(1, 5), F(2, 5), F(-1, 7), F(1, 4))
    h_reflected = (*t[:5], -t[-1])
    fixtures = (("heldout-base", rational_chart(t)),
                ("heldout-orientation", rational_chart(h_reflected)),
                ("heldout-scalar-sign", rational_chart(t, (-1, 1, 1))))
    records = []
    direct = {}
    for fixture, point in fixtures:
        values = moment_row(point, law, law)
        direct[fixture] = values
        records.extend((fixture, moment, value.numerator, value.denominator)
                       for moment, value in zip(MOMENTS, values))
    with path.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(HELD_OUT_HEADER)
        writer.writerows(records)
    for fixture, point in fixtures:
        assert direct[fixture] == apply_polynomials(coefficients, rational_row(point)), fixture
    a1, a2 = law[1], law[2]
    eta = (1 - a2) / 4
    expected = 2 * (4 * a1 ** 2) ** 3 * a1 ** 3 * eta ** 2 * (1 + 2 * a2)
    positive = apply_polynomials(coefficients, rational_row((I, J, K)))[0]
    negative = apply_polynomials(coefficients, rational_row((I, J, tuple(-value for value in K))))[0]
    assert positive - negative == expected > 0


def solve(arguments):
    points = load_points(arguments.points)
    law = coefficient_law(arguments.coefficients)
    matrix = load_matrix(arguments.basis, arguments.matrix, points)
    raw = read_raw_batches(arguments.raw_batches)
    coefficients = extract_coefficients(matrix, raw)
    write_coefficients(arguments.output, coefficients)
    check_mean_degree(coefficients)
    check_sealed_fixtures(coefficients, arguments.d0c_raw)
    check_held_out(coefficients, law, arguments.held_out)
    print("594 exact invariant coefficients; 594 matrix residuals, 84 mean zeros, "
          "42 sealed D0c fixture values, 18 held-out values, and oriented M control pass.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    evaluate_parser = commands.add_parser("evaluate")
    solve_parser = commands.add_parser("solve")
    for command in (evaluate_parser, solve_parser):
        command.add_argument("--points", type=Path, required=True)
        command.add_argument("--coefficients", type=Path, required=True)
        command.add_argument("--output", type=Path, required=True)
    evaluate_parser.add_argument("--first", type=int, required=True)
    evaluate_parser.add_argument("--last", type=int, required=True)
    solve_parser.add_argument("--basis", type=Path, required=True)
    solve_parser.add_argument("--matrix", type=Path, required=True)
    solve_parser.add_argument("--raw-batches", type=Path, nargs=3, required=True)
    solve_parser.add_argument("--d0c-raw", type=Path, required=True)
    solve_parser.add_argument("--held-out", type=Path, required=True)
    arguments = parser.parse_args()
    if arguments.mode == "evaluate":
        evaluate(arguments)
    else:
        solve(arguments)


if __name__ == "__main__":
    main()

"""Independent exact rank check of the D0d positive-sign chart. No moment inputs."""

import argparse
import csv
from fractions import Fraction
from itertools import product
from math import isqrt, lcm, prod
from pathlib import Path

import numpy as np


AXES = ("s", "u", "v", "w", "z", "h")
LABELS = ("a1", "a2", "a3", "p", "q", "r", "omega")
QUARTERS = ((0, 1, 2, 3, 4), (-4, -2, 0, 2, 4))
GRID = tuple(product(*(QUARTERS[i] for i in (0, 1, 0, 1, 1, 1))))


def monomials(cap):
    columns = []
    for i, j, k, l, m, n in product(range(cap + 1), repeat=6):
        for orient in (0, 1):
            degrees = i + l + m, j + l + n, k + m + n
            if max(degrees) + orient <= cap:
                columns.append((i, j, k, l, m, n, orient))
    return columns


def chart_field(group, prime):
    """Group entries are four times their stereographic coordinates."""
    squares = sum(axis * axis for axis in group)
    denominator = 16 + squares
    inverse = np.zeros(65, dtype=np.int64)
    for entry in np.unique(denominator):
        inverse[entry] = pow(int(entry), -1, prime)
    factors = inverse[denominator]
    return tuple(term * factors % prime for term in (16 - squares, *(8 * t for t in group)))


def grid_matrix(columns, prime):
    s, u, v, w, z, h = np.asarray(GRID, dtype=np.int64).T
    a1, x = chart_field((s,), prime)
    a2, y1, y2 = chart_field((u, v), prime)
    a3, z1, z2, z3 = chart_field((w, z, h), prime)
    values = (a1, a2, a3, x*y1, x*z1, y1*z1 + y2*z2, (x*y2 % prime)*z3)
    powers = []
    for value in values:
        value = value % prime
        powers.append((1, value, value * value % prime))
    # Each row is a basis function on the entire ordered grid.
    rows = np.ones((len(columns), len(GRID)), dtype=np.int64)
    for row, degrees in zip(rows, columns):
        for axis, degree in enumerate(degrees):
            if degree:
                row[:] = row * powers[axis][degree] % prime
    return rows


def first_independent_points(matrix, prime):
    """Echelonize basis functions, scanning grid columns in priority order."""
    indices = []
    for col in range(matrix.shape[1]):
        row = len(indices)
        candidates = np.flatnonzero(matrix[row:, col])
        if not candidates.size:
            continue
        pivot = row + int(candidates[0])
        matrix[[row, pivot]] = matrix[[pivot, row]]
        inv = pow(int(matrix[row, col]), -1, prime)
        leading = matrix[row, col:] * inv % prime
        for target in matrix[row + 1:]:
            factor = int(target[col])
            if factor:
                target[col:] = (target[col:] - factor * leading) % prime
        indices.append(col)
        if len(indices) == matrix.shape[0]:
            break
    return indices


def exact_row(grid_index):
    params = tuple(Fraction(n, 4) for n in GRID[grid_index])
    s, u, v, w, z, h = params
    quaternions = []
    for vec in ((s, 0, 0), (u, v, 0), (w, z, h)):
        norm2 = sum(x*x for x in vec)
        denom = 1 + norm2
        point = ((1 - norm2) / denom, *(2*x / denom for x in vec))
        if sum(x*x for x in point) != 1:
            raise ValueError("nonunit row")
        quaternions.append(point)
    return params, quaternions


def rational_invariants(points):
    x, y, z = (point[1:] for point in points)
    def dot(left, right):
        return sum(a*b for a, b in zip(left, right))
    cross = tuple(y[(j+1)%3]*z[(j+2)%3] - y[(j+2)%3]*z[(j+1)%3] for j in range(3))
    return (*(point[0] for point in points), dot(x, y), dot(x, z), dot(y, z), dot(x, cross))


def determinant(matrix, prime):
    """Ordinary row determinant of the independently rebuilt, unscaled minor."""
    result = 1
    for j in range(len(matrix)):
        pivot = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            matrix[pivot], matrix[j] = matrix[j], matrix[pivot]
            result = -result
        lead = matrix[j][j]
        result = result * lead % prime
        inverse = pow(lead, -1, prime)
        for row in matrix[j+1:]:
            factor = row[j] * inverse % prime
            if factor:
                row[j:] = [(a-factor*b) % prime for a, b in zip(row[j:], matrix[j][j:])]
    return result


def check_csv(path, expected):
    with path.open(newline="") as stream:
        actual = list(csv.reader(stream))
    if len(actual) != len(expected):
        raise ValueError(f"{path.name}: row count {len(actual)} vs {len(expected)}")
    for i, (record, reference) in enumerate(zip(actual, expected)):
        if record != list(map(str, reference)):
            raise ValueError(f"{path.name}: field mismatch at CSV row {i}")


def verify(row_path, basis_path, matrix_path):
    columns = monomials(2)
    if len(columns) != 99 or len(monomials(1)) != 15 or len(GRID) != 15625:
        raise ValueError("basis or grid size mismatch")
    for prime in (1000003, 1000033):
        if any(prime % k == 0 for k in range(2, isqrt(prime) + 1)):
            raise ValueError("proposed modulus composite")
        indices = first_independent_points(grid_matrix(columns, prime), prime)
        if len(indices) == len(columns):
            break
    else:
        raise ValueError("no full-rank modular witness")
    header = ("row_id", "grid_index", *AXES, *(f"x{rim}_{j}" for rim in (12, 13, 23) for j in range(4)))
    records = [header]
    minor = []
    matrix_records = [("row_id", *(f"c{j:03d}" for j in range(len(columns))))]
    row_scales = 1
    for row_id, grid_index in enumerate(indices):
        params, points = exact_row(grid_index)
        invariants = rational_invariants(points)
        entries = [prod(a**e for a, e in zip(invariants, exps) if e) for exps in columns]
        matrix_records.append((row_id, *entries))
        row_scales = row_scales * lcm(*(a.denominator for a in entries)) % prime
        minor.append([a.numerator * pow(a.denominator, -1, prime) % prime for a in entries])
        records.append((row_id, grid_index, *params, *(x for point in points for x in point)))
    det = determinant(minor, prime)
    if det == 0:
        raise ValueError("singular rational-chart witness modulo the prime")
    if row_path:
        check_csv(row_path, records)
        check_csv(matrix_path, matrix_records)
        check_csv(basis_path, [("column", *LABELS), *((i, *col) for i, col in enumerate(columns))])
    print(f"rank={len(indices)} prime={prime} unscaled_det_mod_prime={det} selected_csv_checked={bool(row_path)}")
    print(f"row_cleared_det_mod_prime={det * row_scales % prime}")
    print("selected_grid_indices=" + ",".join(map(str, indices)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path)
    parser.add_argument("--basis", type=Path)
    parser.add_argument("--matrix", type=Path)
    args = parser.parse_args()
    if sum(map(bool, (args.rows, args.basis, args.matrix))) not in (0, 3):
        parser.error("--rows, --basis, and --matrix must be supplied together")
    verify(args.rows, args.basis, args.matrix)

"""Independent exact rational row-pivot solve of the D0d spin extraction."""
import csv
from fractions import Fraction as F
from hashlib import sha256
from math import prod
from pathlib import Path
import sys

from common_frame_three_rim_cap1 import FIXTURES, QI, QJ, QK, MOMENTS
from common_frame_three_rim_physical import bessel_grid


BASIS_SHA = "3e42e553b514b01f7d8e82f5cb8f11c10f9f681afed75f872e31bef43a115c3c"
MATRIX_SHA = "f0870cc52b099f33dd0ed9c3da0be692969c5fd1eba1d9374bb8e8387abb2a70"
SPIN_SHA = "c795a885238ae02ad47e913808ecec318ea1ea1d46da1e0311150739027da154"
D0C_SHA = "4fb87f758c7643d817e7524409d33a5882e9d3e1913bed38870df4e6270dddc7"
EXPONENTS = ("a1", "a2", "a3", "p", "q", "r", "omega")


def read_exact_csv(path, digest, header):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"unregistered input hash: {path.name}")
    with path.open(newline="") as fp:
        reader = csv.reader(fp)
        if tuple(next(reader)) != tuple(header):
            raise ValueError(f"unexpected input header: {path.name}")
        return [tuple(row) for row in reader]


def read_basis(path):
    rows = read_exact_csv(path, BASIS_SHA, ("column", *EXPONENTS))
    if len(rows) != 99 or any(int(row[0]) != i for i, row in enumerate(rows)):
        raise ValueError("rank basis indices incorrect")
    return [tuple(map(int, row[1:])) for row in rows]


def read_matrix(path):
    rows = read_exact_csv(path, MATRIX_SHA,
                          ("row_id", *(f"c{i:03d}" for i in range(99))))
    if len(rows) != 99 or any(int(row[0]) != i for i, row in enumerate(rows)):
        raise ValueError("matrix row indices incorrect")
    result = [list(map(F, row[1:])) for row in rows]
    if any(len(row) != 99 for row in result):
        raise ValueError("rank matrix not 99 by 99")
    return result


def read_spin_raw(path):
    rows = read_exact_csv(path, SPIN_SHA,
                          ("row_id", "moment", "numerator", "denominator"))
    keys = [(int(row[0]), row[1]) for row in rows]
    if keys != [(i, moment) for i in range(99) for moment in MOMENTS]:
        raise ValueError("raw moment table lacks complete ordered keys")
    values = [F(int(row[2]), int(row[3])) for row in rows]
    return [values[6*i:6*i+6] for i in range(99)]


def rational_solve(matrix, rhs):
    """Exact row-pivot Gaussian elimination, without fraction-free Bareiss."""
    a = [row.copy() for row in matrix]
    b = [row.copy() for row in rhs]
    n, width = len(a), len(b[0])
    pivots = 0
    for k in range(n):
        pivot_row = next((i for i in range(k, n) if a[i][k]), None)
        if pivot_row is None:
            raise ValueError(f"zero pivot at column {k}")
        if pivot_row != k:
            a[k], a[pivot_row] = a[pivot_row], a[k]
            b[k], b[pivot_row] = b[pivot_row], b[k]
            pivots += 1
        pivot = a[k][k]
        active = [j for j in range(k+1, n) if a[k][j]]
        for i in range(k+1, n):
            if not a[i][k]:
                continue
            factor = a[i][k]/pivot
            a[i][k] = F(0)
            for j in active:
                a[i][j] -= factor*a[k][j]
            for q in range(width):
                b[i][q] -= factor*b[k][q]
    x = [[F(0) for _ in range(width)] for _ in range(n)]
    for i in reversed(range(n)):
        for q in range(width):
            value = b[i][q]-sum(a[i][j]*x[j][q]
                                 for j in range(i+1, n) if a[i][j])
            x[i][q] = value/a[i][i]
    return x, pivots


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1],
            a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def invariant_values(qs):
    a, b, c = [q[0] for q in qs]
    u, v, w = [q[1:] for q in qs]
    return a, b, c, dot(u, v), dot(u, w), dot(v, w), dot(u, cross(v, w))


def polynomial_values(coefficients, exponents, qs):
    invariants = invariant_values(qs)
    features = [prod(x**power for x, power in zip(invariants, row))
                for row in exponents]
    return tuple(sum(coefficients[i][q]*features[i] for i in range(99))
                 for q in range(6))


def check_mean_degree(coefficients, exponents):
    zero_required = 0
    passed = True
    for value, (a1, a2, a3, p, q, r, omega) in zip(coefficients, exponents):
        degrees = a1+p+q+omega, a2+p+r+omega, a3+q+r+omega
        if max(degrees) > 1:
            zero_required += 1
            passed &= value[0] == 0
    return zero_required == 84 and passed


def check_d0c(coefficients, exponents, path):
    rows = read_exact_csv(path, D0C_SHA,
                          ("K", "regime", "subset", "fixture", "moment",
                           "numerator", "denominator"))
    expected = {(fixture, moment): F(int(n), int(d))
                for _, _, subset, fixture, moment, n, d in rows
                if subset == "12-13-23"}
    checks = []
    for subset, fixture, qs in FIXTURES:
        if subset != "12-13-23":
            continue
        vals = polynomial_values(coefficients, exponents, qs)
        checks.extend(value == expected[fixture, moment]
                      for moment, value in zip(MOMENTS, vals))
    return len(checks), all(checks)


def check_orientation(coefficients, exponents):
    plus = polynomial_values(coefficients, exponents, (QI, QJ, QK))[0]
    minus = polynomial_values(coefficients, exponents,
                              (QI, QJ, tuple(-v for v in QK)))[0]
    table = bessel_grid()
    c1, c2 = table[1][2], table[2][2]
    eta = (1-c2)/4
    expected = 2*(4*c1*c1)**3*c1**3*eta*eta*(1+2*c2)
    return plus-minus == expected and expected > 0


def run(basis_path, matrix_path, spin_path, d0c_path, output):
    exponents = read_basis(basis_path)
    matrix = read_matrix(matrix_path)
    rhs = read_spin_raw(spin_path)
    coefficients, pivots = rational_solve(matrix, rhs)
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("column", *EXPONENTS, "moment", "numerator", "denominator"))
    for column, (powers, row) in enumerate(zip(exponents, coefficients)):
        for moment, value in zip(MOMENTS, row):
            writer.writerow((column, *powers, moment,
                             value.numerator, value.denominator))
    output.flush()
    residuals = [sum(matrix[i][j]*coefficients[j][q] for j in range(99))
                 == rhs[i][q] for i in range(99) for q in range(6)]
    mean_ok = check_mean_degree(coefficients, exponents)
    fixture_count, fixture_ok = check_d0c(coefficients, exponents, d0c_path)
    orientation_ok = check_orientation(coefficients, exponents)
    print(f"594 exact coefficients; row pivot swaps {pivots}")
    print(f"matrix residuals {sum(residuals)}/{len(residuals)}")
    print(f"84 mean degree zeros: {mean_ok}")
    print(f"{fixture_count} sealed D0c full-rim fixture fields: {fixture_ok}")
    print(f"orientation contrast: {orientation_ok}")
    return all(residuals) and mean_ok and fixture_count == 42 and fixture_ok and orientation_ok


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit("usage: d0d_spin_solve.py BASIS MATRIX SPIN_ALL D0C_RAW OUTPUT")
    with open(sys.argv[5], "x", newline="") as fp:
        passed = run(*(Path(p) for p in sys.argv[1:5]), fp)
    sys.exit(0 if passed else 1)

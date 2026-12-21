#!/usr/bin/env python3
"""Deterministic realizable 99-row extraction table for N41 D0d.

The rank selector is modular; the selected rational matrix is then checked
by fraction-free elimination, exact determinant, and a reconstruction test.
"""

import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import isqrt, lcm
from pathlib import Path


POSITIVE_NODES = tuple(F(i, 4) for i in range(5))
SIGNED_NODES = tuple(F(i, 2) for i in range(-2, 3))
NODES = (POSITIVE_NODES, SIGNED_NODES, POSITIVE_NODES,
         SIGNED_NODES, SIGNED_NODES, SIGNED_NODES)
PRIMES = (1000003, 1000033)
BASIS_HEADER = ("column", "a1", "a2", "a3", "p", "q", "r", "omega")
POINTS_HEADER = ("row_id", "grid_index", "s", "u", "v", "w", "z", "h",
                 *(f"x{chord}_{component}" for chord in (12, 13, 23) for component in range(4)))


def invariant_basis():
    return tuple((i, j, k, l, m, n, o)
                 for i, j, k, l, m, n, o in product(range(3), range(3), range(3),
                                                    range(3), range(3), range(3), range(2))
                 if i + l + m + o <= 2 and j + l + n + o <= 2 and k + m + n + o <= 2)


BASIS = invariant_basis()


def rational_chart(parameters, signs=(1, 1, 1)):
    s, u, v, w, z, h = parameters
    groups = ((s, F(0), F(0)), (u, v, F(0)), (w, z, h))
    quaternions = []
    for group, sign in zip(groups, signs):
        squared_norm = sum(t * t for t in group)
        denominator = 1 + squared_norm
        q = (sign * (1 - squared_norm) / denominator,
             *(2 * t / denominator for t in group))
        quaternions.append(q)
    return tuple(quaternions)


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def triple(first, second, third):
    i, j, k = first
    l, m, n = second
    x, y, z = third
    return i * (m * z - n * y) + j * (n * x - l * z) + k * (l * y - m * x)


def invariant_coordinates(quaternions):
    first, second, third = quaternions
    v1, v2, v3 = first[1:], second[1:], third[1:]
    return (first[0], second[0], third[0], dot(v1, v2), dot(v1, v3), dot(v2, v3),
            triple(v1, v2, v3))


def rational_row(quaternions):
    coords = invariant_coordinates(quaternions)
    powers = tuple((F(1), value, value * value) for value in coords)
    rows = []
    for monomial in BASIS:
        value = F(1)
        for power, exponent in zip(powers, monomial):
            value *= power[exponent]
        rows.append(value)
    return tuple(rows)


def residue(value, prime):
    denominator = value.denominator % prime
    if not denominator:
        raise ArithmeticError("prime divides a rational denominator")
    return value.numerator * pow(denominator, -1, prime) % prime


def modular_chart(parameters, prime):
    s, u, v, w, z, h = (residue(value, prime) for value in parameters)
    groups = ((s, 0, 0), (u, v, 0), (w, z, h))
    quaternions = []
    for group in groups:
        squared_norm = sum(t * t for t in group) % prime
        denominator = (1 + squared_norm) % prime
        if not denominator:
            raise ArithmeticError("prime divides a chart denominator")
        inverse_denominator = pow(denominator, -1, prime)
        quaternions.append(((1 - squared_norm) * inverse_denominator % prime,
                            *(2 * t * inverse_denominator % prime for t in group)))
    return tuple(quaternions)


def modular_row(parameters, prime):
    coords = invariant_coordinates(modular_chart(parameters, prime))
    powers = tuple((1, value % prime, value * value % prime) for value in coords)
    rows = []
    for monomial in BASIS:
        value = 1
        for power, exponent in zip(powers, monomial):
            value = value * power[exponent] % prime
        rows.append(value)
    return rows


def is_prime(n):
    return n >= 2 and all(n % divisor for divisor in range(2, isqrt(n) + 1))


def select_points(prime):
    assert is_prime(prime)
    echelon = []
    selected = []
    for grid_index, parameters in enumerate(product(*NODES)):
        row = modular_row(parameters, prime)
        for pivot, entries in echelon:
            factor = row[pivot]
            if factor:
                for column, value in entries:
                    row[column] = (row[column] - factor * value) % prime
        pivot = next((column for column, value in enumerate(row) if value), None)
        if pivot is None:
            continue
        inverse_pivot = pow(row[pivot], -1, prime)
        entries = tuple((column, value * inverse_pivot % prime)
                        for column, value in enumerate(row) if value)
        echelon.append((pivot, entries))
        selected.append((grid_index, parameters))
        if len(selected) == len(BASIS):
            return selected
    return selected


def write_csv(path, header, records):
    with path.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def clear_row(row):
    denominator = lcm(*(value.denominator for value in row))
    integer = tuple(int(denominator * value) for value in row)
    assert all(F(value, denominator) == original for value, original in zip(integer, row))
    return denominator, integer


def bareiss_solve(matrix, right_sides):
    """Fraction-free elimination with exact integer RHS and rational backsolve."""
    n = len(matrix)
    count = len(right_sides[0])
    augmented = [list(row) + list(rhs) for row, rhs in zip(matrix, right_sides)]
    previous = 1
    determinant_sign = 1
    for k in range(n - 1):
        pivot_index = next((i for i in range(k, n) if augmented[i][k]), None)
        if pivot_index is None:
            raise ArithmeticError("exact matrix is singular")
        if pivot_index != k:
            augmented[k], augmented[pivot_index] = augmented[pivot_index], augmented[k]
            determinant_sign = -determinant_sign
        pivot = augmented[k][k]
        for i in range(k + 1, n):
            factor = augmented[i][k]
            for j in range(k + 1, n + count):
                numerator = pivot * augmented[i][j] - factor * augmented[k][j]
                quotient, remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("non-exact Bareiss division")
                augmented[i][j] = quotient
            augmented[i][k] = 0
        previous = pivot
    determinant = determinant_sign * augmented[-1][n - 1]
    if not determinant:
        raise ArithmeticError("zero exact determinant")
    solutions = [[F(0) for _ in range(count)] for _ in range(n)]
    for i in range(n - 1, -1, -1):
        for j in range(count):
            residual = augmented[i][n + j] - sum(augmented[i][k] * solutions[k][j]
                                                   for k in range(i + 1, n))
            solutions[i][j] = F(residual) / augmented[i][i]
    return determinant, solutions


def modular_determinant(matrix, prime):
    rows = [[value % prime for value in row] for row in matrix]
    determinant = 1
    for k in range(len(rows)):
        pivot_index = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        if pivot_index is None:
            return 0
        if pivot_index != k:
            rows[k], rows[pivot_index] = rows[pivot_index], rows[k]
            determinant = -determinant
        pivot = rows[k][k]
        determinant = determinant * pivot % prime
        inverse = pow(pivot, -1, prime)
        for i in range(k + 1, len(rows)):
            factor = rows[i][k] * inverse % prime
            for j in range(k + 1, len(rows)):
                rows[i][j] = (rows[i][j] - factor * rows[k][j]) % prime
            rows[i][k] = 0
    return determinant % prime


def verify_reconstruction(matrix, prime):
    cleared = [clear_row(row) for row in matrix]
    integer_matrix = [row for _, row in cleared]
    known = [[(-1) ** j * (j + 1), int(j == 0), int(j == len(BASIS) - 1)]
             for j in range(len(BASIS))]
    right_sides = [[sum(value * known[j][k] for j, value in enumerate(row))
                    for k in range(3)] for row in integer_matrix]
    determinant, reconstructed = bareiss_solve(integer_matrix, right_sides)
    modular_det = modular_determinant(integer_matrix, prime)
    assert modular_det != 0 and determinant % prime == modular_det
    assert reconstructed == known
    for row, rhs in zip(integer_matrix, right_sides):
        assert [sum(value * reconstructed[j][k] for j, value in enumerate(row))
                for k in range(3)] == rhs
    held_out = rational_row(rational_chart((F(1, 3), F(-1, 3), F(1, 5),
                                           F(2, 5), F(-1, 7), F(1, 4))))
    assert [sum(value * reconstructed[j][k] for j, value in enumerate(held_out))
            for k in range(3)] == [sum(value * known[j][k] for j, value in enumerate(held_out))
                                  for k in range(3)]
    return determinant, modular_det


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=Path, required=True)
    parser.add_argument("--basis", type=Path, required=True)
    parser.add_argument("--matrix", type=Path, required=True)
    arguments = parser.parse_args()
    assert len(BASIS) == 99
    assert sum(o == 0 for *_, o in BASIS) == 85
    assert sum(max(i + l + m + o, j + l + n + o, k + m + n + o) <= 1
               for i, j, k, l, m, n, o in BASIS) == 15
    for prime in PRIMES:
        selected = select_points(prime)
        if len(selected) == len(BASIS):
            break
    else:
        raise ArithmeticError("frozen modular primes did not attain rank 99")
    points = []
    matrix = []
    for row_id, (grid_index, parameters) in enumerate(selected):
        quaternions = rational_chart(parameters)
        assert all(dot(q, q) == 1 for q in quaternions)
        row = rational_row(quaternions)
        assert [residue(value, prime) for value in row] == modular_row(parameters, prime)
        matrix.append(row)
        points.append((row_id, grid_index, *parameters,
                       *(value for q in quaternions for value in q)))
    write_csv(arguments.points, POINTS_HEADER, points)
    write_csv(arguments.basis, BASIS_HEADER, ((column, *exponents) for column, exponents in enumerate(BASIS)))
    write_csv(arguments.matrix, ("row_id", *(f"c{column:03d}" for column in range(len(BASIS)))),
              ((row_id, *row) for row_id, row in enumerate(matrix)))
    determinant, modular_det = verify_reconstruction(matrix, prime)
    print(f"rank={len(matrix)} prime={prime} last_grid_index={selected[-1][0]} "
          f"row_cleared_determinant_mod_prime={modular_det}")
    print(f"exact_row_cleared_determinant={determinant}")
    print("Exact rational chart/matrix, determinant, three RHS reconstructions and held-out check pass.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact cap-one Cartesian three-rim reader, independently of spin matrices."""

import argparse
import csv
import hashlib
from fractions import Fraction as F
from functools import lru_cache
from itertools import product as index_product
from pathlib import Path

from d0_cartesian_cap1 import (
    I, J, IDENTITY, NEGATIVE, Q, P, MOMENTS, REGIMES, ONE, ZERO,
    add, constant, scale, multiply, product, quaternion, inverse,
    quaternion_multiply, central_coefficient, central_moment,
    exponents, expect, conjugate_i, FIXTURES as D0A_FIXTURES,
)


K = (F(0), F(0), F(0), F(1))
RATIONAL_THIRD = tuple(F(value, 5) for value in (2, -4, 2, 1))
BASIS = tuple(tuple(F(int(i == j)) for i in range(4)) for j in range(4))
HEADER = ("K", "regime", "subset", "fixture", "moment", "numerator", "denominator")
D0A_SHA256 = "76eb5b39c811e3bb48e03cca63386a1ad22d6c79184cc0bb5cc4dc373e23c2d2"


def numeric_inverse(q):
    return (q[0], -q[1], -q[2], -q[3])


# Immutable D0b fixture table selected by the PI before execution.
FIXTURES = (
    ("12-13", "flat", (IDENTITY, IDENTITY)),
    ("12-13", "crossed", (I, J)),
    ("12-13", "rational", (Q, P)),
    ("12-13-23", "flat", (IDENTITY, IDENTITY, IDENTITY)),
    ("12-13-23", "center-flip", (NEGATIVE, IDENTITY, IDENTITY)),
    ("12-13-23", "collinear", (I, I, IDENTITY)),
    ("12-13-23", "orthogonal", (I, J, K)),
    ("12-13-23", "rational", (Q, P, RATIONAL_THIRD)),
    ("12-13-23", "rational-conj", tuple(map(conjugate_i, (Q, P, RATIONAL_THIRD)))),
    ("12-13-23", "rational-swap", (P, Q, numeric_inverse(RATIONAL_THIRD))),
)


def polynomial_quaternion(q):
    return tuple(map(constant, q))


def dot(first, second):
    return add(*(multiply(a, b) for a, b in zip(first, second)))


def first_and_second(law):
    first = tuple(central_moment(law, exponents(i)) for i in range(4))
    diagonal = tuple(central_moment(law, exponents(i, i)) for i in range(4))
    return first, diagonal


def radial_columns(x, g, coefficient, temporal):
    """Augmented Y columns of 1+t E[a·n] and E[n(1+t a·n)]."""
    mean, diagonal = first_and_second(temporal)
    mean_polynomial = polynomial_quaternion(mean)
    x_polynomial = polynomial_quaternion(x)
    scalar_columns = [ONE]
    vector_columns = [mean_polynomial]
    for basis in BASIS:
        a = quaternion_multiply(quaternion_multiply(x_polynomial,
                                                    polynomial_quaternion(numeric_inverse(basis))),
                                inverse(g))
        scalar_columns.append(scale(dot(mean_polynomial, a), coefficient))
        vector_columns.append(tuple(scale(component, coefficient * value)
                                    for component, value in zip(a, diagonal)))
    return scalar_columns, vector_columns


def coefficient_tensor(active, temporal):
    """Integrate the independent n2,n3 first; leave 5^3 Y slots and g."""
    rim_coefficient = 4 * central_coefficient(temporal, 1) ** 2
    if not active or not rim_coefficient:
        return {(0, 0, 0): ONE}
    g = quaternion(0)
    a_scalar, a_vector = radial_columns(active[0], g, rim_coefficient, temporal)
    if len(active) == 1:
        return {(i, 0, 0): value for i, value in enumerate(a_scalar) if value}
    b_scalar, b_vector = radial_columns(active[1], g, rim_coefficient, temporal)
    coefficients = {}
    for i, j in index_product(range(5), repeat=2):
        value = multiply(a_scalar[i], b_scalar[j])
        if value:
            coefficients[i, j, 0] = value
    if len(active) == 2:
        return coefficients

    c = polynomial_quaternion(active[2])
    c_a = [quaternion_multiply(c, vector) for vector in a_vector]
    # Rim 23 is Re(C n2 g Y23^{-1} g^{-1} n3^{-1}). It is bilinear in
    # n2,n3. Their independent second moments were included in radial_columns.
    for k, basis in enumerate(BASIS, start=1):
        rotated_basis = quaternion_multiply(
            quaternion_multiply(g, polynomial_quaternion(numeric_inverse(basis))), inverse(g))
        for i, left in enumerate(c_a):
            right = quaternion_multiply(left, rotated_basis)
            for j, b in enumerate(b_vector):
                value = scale(dot(b, right), rim_coefficient)
                if value:
                    coefficients[i, j, k] = value
    return coefficients


def augmented_mean(magnetic):
    return (F(1), *(central_moment(magnetic, exponents(i)) for i in range(4)))


def mean_polynomial(tensor, magnetic):
    moments = augmented_mean(magnetic)
    return add(*(scale(polynomial, moments[i] * moments[j] * moments[k])
                 for (i, j, k), polynomial in tensor.items()))


def augmented_gram(magnetic):
    mean = augmented_mean(magnetic)
    entries = {}
    for i, j in index_product(range(5), repeat=2):
        if i == 0:
            value = mean[j]
        elif j == 0:
            value = mean[i]
        else:
            value = central_moment(magnetic, exponents(i - 1, j - 1))
        if value:
            entries[i, j] = value
    return entries


def rotated_gram(magnetic):
    """E[ξ_i(Y) ξ_j(rYr^{-1})] as a polynomial in the common r."""
    gram = augmented_gram(magnetic)
    entries = {key: constant(value) for key, value in gram.items() if max(key) < 2}
    r = quaternion(2)
    for i in range(2, 5):
        rotated_basis = quaternion_multiply(
            quaternion_multiply(r, polynomial_quaternion(BASIS[i - 1])), inverse(r))
        for j in range(2, 5):
            value = scale(rotated_basis[j - 1], gram.get((i, i), F(0)))
            if value:
                entries[i, j] = value
    return entries


@lru_cache(maxsize=None)
def tensor_gram(magnetic, rotated):
    """Product across independent Y, then integrate the SAME r if rotated."""
    gram = rotated_gram(magnetic) if rotated else augmented_gram(magnetic)
    entries = {}
    for rim_a, rim_b, rim_c in index_product(gram.items(), repeat=3):
        pairs = (rim_a[0], rim_b[0], rim_c[0])
        first = tuple(pair[0] for pair in pairs)
        second = tuple(pair[1] for pair in pairs)
        if rotated:
            weight = expect(product((rim_a[1], rim_b[1], rim_c[1])), ("haar",) * 3)
        else:
            weight = rim_a[1] * rim_b[1] * rim_c[1]
        if weight:
            entries[first, second] = weight
    return entries


def average_g(polynomial, temporal):
    return sum((value * central_moment(temporal, powers[:4])
                for powers, value in polynomial.items()), F(0))


def paired_average_g(first, second, temporal):
    """Inner product without materializing the degree-eight product."""
    result = F(0)
    for first_powers, first_value in first.items():
        for second_powers, second_value in second.items():
            powers = tuple(a + b for a, b in zip(first_powers[:4], second_powers[:4]))
            moment = central_moment(temporal, powers)
            if moment:
                result += first_value * second_value * moment
    return result


def unrotated_and_rotated_moments(tensor, temporal, magnetic):
    means = {key: average_g(value, temporal) for key, value in tensor.items()}
    covariance_moments = {}
    results = []
    for rotated in (False, True):
        independent, same = F(0), F(0)
        for (first, second), weight in tensor_gram(magnetic, rotated).items():
            if first not in tensor or second not in tensor:
                continue
            independent += weight * means[first] * means[second]
            pair = tuple(sorted((first, second)))
            if pair not in covariance_moments:
                covariance_moments[pair] = paired_average_g(tensor[first], tensor[second], temporal)
            same += weight * covariance_moments[pair]
        results.extend((independent, same))
    return tuple(results)


@lru_cache(maxsize=None)
def moment_row(active, temporal, magnetic):
    tensor = coefficient_tensor(active, temporal)
    mean = mean_polynomial(tensor, magnetic)
    M = average_g(mean, temporal)
    Z = paired_average_g(mean, mean, temporal)
    U, V, U0, V0 = unrotated_and_rotated_moments(tensor, temporal, magnetic)
    return M, Z, U, V, U0, V0


def csv_rows(fixtures):
    for regime, temporal, magnetic in REGIMES:
        for subset, fixture, active in fixtures:
            assert all(sum(coordinate ** 2 for coordinate in q) == 1 for q in active)
            for moment, value in zip(MOMENTS, moment_row(active, temporal, magnetic)):
                yield (1, regime, subset, fixture, moment, value.numerator, value.denominator)


def table(rows):
    records = {(int(K), regime, subset, fixture, moment): F(int(numerator), int(denominator))
               for K, regime, subset, fixture, moment, numerator, denominator in rows}
    assert len(records) == len(rows), "duplicate moment key"
    return records


def read_d0a(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == D0A_SHA256
    with path.open(newline="") as source:
        reader = csv.reader(source)
        assert tuple(next(reader)) == HEADER
        return table(list(reader))


def run_controls(rows, replay_rows, d0a_path):
    current = table(rows)
    assert len(current) == 180
    prior = read_d0a(d0a_path)
    replay = table(replay_rows)
    assert len(prior) == len(replay) == 288
    assert replay == prior, "full D0a subset replay disagrees"
    repeated = 0
    for (cap, regime, subset, fixture, moment), value in current.items():
        if regime == "haar" or (regime == "formal-haar" and moment in ("M", "Z")):
            assert value == 1, (regime, subset, fixture, moment)
        if subset == "12-13":
            assert value == prior[cap, regime, subset, fixture, moment]
            repeated += 1
        if fixture.endswith("-conj") or fixture.endswith("-swap"):
            assert value == current[cap, regime, subset, fixture[:-5], moment]
    assert repeated == 54
    # A nonzero third Haar rotation moment records the orientation of the
    # three vector slots. Independent rotations of the rims would erase it.
    metric = tensor_gram("haar", True)
    diagonal = first_and_second("haar")[1][1]
    assert metric[(2, 3, 4), (2, 3, 4)] == diagonal ** 3 / 6
    assert metric[(2, 3, 4), (3, 2, 4)] == -diagonal ** 3 / 6
    # Analytic orientation check for a separate internal M-only control.
    # In A=i, B=j, C=±k the triple part is ±t^3 β^3 η²(1+2α2).
    a1 = central_coefficient("temporal", 1)
    a2 = central_coefficient("temporal", 2)
    beta = central_coefficient("magnetic", 1)
    eta = (1 - a2) / 4
    t = 4 * a1 ** 2
    flipped_tensor = coefficient_tensor((I, J, numeric_inverse(K)), "temporal")
    flipped_mean = average_g(mean_polynomial(flipped_tensor, "magnetic"), "temporal")
    orthogonal_mean = current[1, "formal-formal", "12-13-23", "orthogonal", "M"]
    assert orthogonal_mean - flipped_mean == 2 * t ** 3 * beta ** 3 * eta ** 2 * (1 + 2 * a2)
    return repeated


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--d0a", type=Path, required=True, help="sealed D0a raw CSV")
    parser.add_argument("--d0a-replay", type=Path, required=True, help="separate replay CSV")
    arguments = parser.parse_args()
    rows = list(csv_rows(FIXTURES))
    replay_rows = list(csv_rows(D0A_FIXTURES))
    for path, output_rows in ((arguments.output, rows), (arguments.d0a_replay, replay_rows)):
        with path.open("x", newline="") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(HEADER)
            writer.writerows(output_rows)
    repeated = run_controls(rows, replay_rows, arguments.d0a)
    print(f"{len(rows)} exact moments; {repeated} D0a fields and all 288 separate D0a replay keys agree; full Haar, symmetry, "
          "common-rotation cubic orientation and triangular-rim M controls pass")


if __name__ == "__main__":
    main()

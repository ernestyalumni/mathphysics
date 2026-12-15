#!/usr/bin/env python3
"""Exact Gaussian Gram moments and invariant kinetic forms for YM-R468a."""

import argparse
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import sys


ENTRIES = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
ENTRY_INDEX = {entry: index for index, entry in enumerate(ENTRIES)}
ZERO = (0,) * len(ENTRIES)
CONSTANT = {ZERO: 1}
COLUMNS = range(3)
ALPHAS = (Fraction(2), Fraction(5, 2))
CASES = ("d3e", "d3o", "d5e")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def entry_index(i, j):
    return ENTRY_INDEX[min(i, j), max(i, j)]


def change(exponents, index, amount):
    return exponents[:index] + (exponents[index] + amount,) + exponents[index + 1:]


def variable(i, j):
    return {change(ZERO, entry_index(i, j), 1): 1}


def weighted_sum(*terms):
    result = {}
    for weight, polynomial in terms:
        for monomial, coefficient in polynomial.items():
            result[monomial] = result.get(monomial, 0) + weight * coefficient
    return {monomial: value for monomial, value in result.items() if value}


def multiply(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            monomial = tuple(i + j for i, j in zip(a, b))
            result[monomial] = result.get(monomial, 0) + x * y
    return {monomial: value for monomial, value in result.items() if value}


def differentiate(polynomial, index):
    return {change(monomial, index, -1): monomial[index] * coefficient
            for monomial, coefficient in polynomial.items() if monomial[index]}


@cache
def unit_moment(dimension, exponents):
    """Moment of Gram entries from independent unit-variance Gaussian coordinates."""
    for index, power in enumerate(exponents):
        if power:
            break
    else:
        return 1

    # Apply Gaussian IBP in X_ai to X_aj F, summed over a, where
    # G_ij F is the chosen monomial. All recursive calls lose one
    # degree in Gram variables, even those with a replacement factor.
    i, j = ENTRIES[index]
    reduced = change(exponents, index, -1)
    total = dimension * unit_moment(dimension, reduced) if i == j else 0
    for factor, count in enumerate(reduced):
        if not count:
            continue
        k, l = ENTRIES[factor]
        if k == i or l == i:
            rest = change(reduced, factor, -1)
            if k == i:
                total += count * unit_moment(dimension, change(rest, entry_index(j, l), 1))
            if l == i:
                total += count * unit_moment(dimension, change(rest, entry_index(j, k), 1))
    return total


@cache
def gaussian_moment(dimension, alpha, exponents):
    # The squared trial Gaussian is exp(-alpha tr G); its coordinate
    # variance is 1/(2 alpha), and a Gram factor has coordinate degree two.
    variance = 1 / (2 * alpha)
    return unit_moment(dimension, exponents) * variance**sum(exponents)


def expectation(polynomial, dimension, alpha):
    return sum((coefficient * gaussian_moment(dimension, alpha, monomial)
                for monomial, coefficient in polynomial.items()), Fraction(0))


def basis_polynomials():
    g11, g22, g33, g12, g13, g23 = (variable(i, j) for i, j in ENTRIES)
    trace = weighted_sum((1, g11), (1, g22), (1, g33))
    difference = weighted_sum((1, g11), (-1, g22))
    determinant = weighted_sum(
        (1, multiply(multiply(g11, g22), g33)),
        (2, multiply(multiply(g12, g13), g23)),
        (-1, multiply(g11, multiply(g23, g23))),
        (-1, multiply(g22, multiply(g13, g13))),
        (-1, multiply(g33, multiply(g12, g12))),
    )
    return (CONSTANT, g11, g22, g33, g12, g13, g23, difference,
            multiply(trace, trace), determinant)


def principal_minors():
    terms = []
    for i, j in combinations(COLUMNS, 2):
        terms.append((1, multiply(variable(i, i), variable(j, j))))
        terms.append((-1, multiply(variable(i, j), variable(i, j))))
    return weighted_sum(*terms)


def gradient_coefficients(polynomial, alpha):
    # If f=P(G) exp(-alpha tr G/2), then df/dX_ai is the Gaussian
    # times sum_j X_aj C_ij. C_ii = 2 dP/dG_ii - alpha P,
    # while C_ij = dP/dG_ij for the single stored off-diagonal entry.
    result = []
    for i in COLUMNS:
        row = []
        for j in COLUMNS:
            derivative = differentiate(polynomial, entry_index(i, j))
            coefficient = weighted_sum((2, derivative), (-alpha, polynomial)) if i == j else derivative
            row.append(coefficient)
        result.append(tuple(row))
    return tuple(result)


def gradient_contraction(left, right):
    terms = []
    for i, j, k in product(COLUMNS, repeat=3):
        if left[i][j] and right[i][k]:
            pair = multiply(left[i][j], right[i][k])
            terms.append((1, multiply(variable(j, k), pair)))
    return weighted_sum(*terms)


def matrices(alpha):
    basis = basis_polynomials()
    determinant = basis[9]
    minors = principal_minors()
    potential = weighted_sum((2, minors))
    gradients = tuple(gradient_coefficients(P, alpha) for P in basis)
    traces = tuple(weighted_sum(*((1, coeff[i][i]) for i in COLUMNS)) for coeff in gradients)
    output = {case: {} for case in CASES}
    for i, j in combinations_with_replacement(range(len(basis)), 2):
        left, right = basis[i], basis[j]
        overlap = multiply(left, right)
        grad = gradient_contraction(gradients[i], gradients[j])
        value = multiply(potential, overlap)
        kinetic = weighted_sum((Fraction(1, 2), grad))

        # For the odd trials, delta = det X, delta^2 = det G.
        # The product rule gives the first term with det G times grad,
        # two terms with det G times tr C, and the last term with
        # |grad delta|^2 = tr adj(G), the sum of principal minors.
        extra = weighted_sum((1, multiply(left, traces[j])), (1, multiply(right, traces[i])))
        odd_kinetic = weighted_sum(
            (Fraction(1, 2), multiply(determinant, grad)),
            (Fraction(1, 2), multiply(determinant, extra)),
            (Fraction(1, 2), multiply(minors, overlap)),
        )
        even_forms = (overlap, kinetic, value)
        odd_forms = (multiply(determinant, overlap), odd_kinetic, multiply(determinant, value))
        output["d3e"][i, j] = tuple(expectation(poly, 3, alpha) for poly in even_forms)
        output["d3o"][i, j] = tuple(expectation(poly, 3, alpha) for poly in odd_forms)
        output["d5e"][i, j] = tuple(expectation(poly, 5, alpha) for poly in even_forms)
    return output


def check_matrices(alpha, output):
    factor = Fraction(3, 4) / alpha**3
    # Multiplication by det G shifts the Gram density det(G)^((d-4)/2)
    # from d=3 to d=5. The normalized Gaussian mass of this shift is
    # E_d3 det G, computed here by the same invariant moment recurrence.
    shift_mass = expectation(basis_polynomials()[9], 3, alpha)
    require(shift_mass == factor, f"alpha={alpha}: determinant dimension-shift normalization failed")
    for key, row in output["d5e"].items():
        require(output["d3o"][key] == tuple(factor * value for value in row),
                f"alpha={alpha}, indices={key}: odd dimension-shift matrix check failed")

    for case in CASES:
        require(output[case][0, 7] == (0, 0, 0), f"alpha={alpha}, {case}: scalar-traceless entries")
        require(all(value >= 0 for (i, j), row in output[case].items() if i == j for value in row),
                f"alpha={alpha}, {case}: negative diagonal form")
    for dimension, case in ((3, "d3e"), (5, "d5e")):
        expected = (1, 3 * dimension * alpha / 4, Fraction(3 * dimension * (dimension - 1), 2) / alpha**2)
        require(output[case][0, 0] == expected, f"alpha={alpha}, {case}: scalar Gaussian normalization")
    norm = 3 / alpha**2
    expected = (norm, norm * 13 * alpha / 4, norm * 15 / alpha**2)
    require(output["d3e"][7, 7] == expected, f"alpha={alpha}: traceless Gaussian normalization")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    rows = []
    for alpha in ALPHAS:
        output = matrices(alpha)
        check_matrices(alpha, output)
        for case in CASES:
            for (i, j), values in output[case].items():
                rows.append(("GRAM", alpha, case, i, j, *values))
    require(len(rows) == 330, "incorrect registered Gram row count")
    for row in rows:
        print(*row)


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error

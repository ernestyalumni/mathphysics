"""Exact rational half-line and moment nonidentifiability controls."""

from fractions import Fraction as F
from math import prod


LEFT, RIGHT, TARGET = F(1, 2), F(2, 3), F(7, 12)


def polynomial_product(left, right):
    coeffs = [F(0) for _ in range(len(left) + len(right) - 1)]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coeffs[i + j] += a * b
    return coeffs


def moments(nodes, weights, count):
    return [sum(weight * node**k for node, weight in zip(nodes, weights))
            for k in range(count)]


def token(value):
    value = F(value)
    return f"{value.numerator}/{value.denominator}"


def filter_case(n):
    exterior = (F(1), F(1, 4))
    weights = (F(1), F(2), F(1, 4096))
    poly = [F(1)]
    for root in exterior:
        poly = polynomial_product(poly, (-root, F(1)))
    minimum = min(prod((point - root)**2 for root in exterior) for point in (LEFT, RIGHT))
    coeffs = [RIGHT**n * coefficient / minimum
              for coefficient in polynomial_product(poly, poly)]
    readings = moments((*exterior, TARGET), weights, 2 * n + 1)
    upper = sum(coefficient * reading for coefficient, reading in zip(coeffs, readings))
    true = weights[-1] * TARGET**n
    variation = sum(map(abs, coeffs))
    broad = upper + variation / (2**20)
    narrow = upper + variation / (2**40)
    assert broad > narrow > upper >= true
    print("FILTER", n, *(token(x) for x in (true, upper, upper - true, broad, narrow)))


def hidden_case(n):
    nodes = ([F(j, 12 * (n + 1)) for j in range(1, n + 1)]
             + [1 + F(j, n + 1) for j in range(n + 1)])
    base = F(1, 2 * n + 1)
    cardinal = [prod((TARGET - other) / (node - other) for other in nodes if other != node)
                for node in nodes]
    epsilon = min(base / c for c in cardinal if c > 0) / 2
    altered = [base - epsilon * c for c in cardinal]
    assert min(altered) > 0
    assert moments(nodes, [base] * len(nodes), 2 * n + 1) == moments(
        [*nodes, TARGET], [*altered, epsilon], 2 * n + 1)
    print("HIDDEN", n, token(epsilon), token(epsilon * TARGET**n), token(min(altered)))


def invalid_case(n):
    true = TARGET**n
    invalid = (1 - TARGET) + (1 - F(2))
    assert 1 - RIGHT >= RIGHT**n and invalid < 0 < true
    print("INVALID", n, token(invalid), token(true))


if __name__ == "__main__":
    for n in range(2, 9):
        filter_case(n)
        hidden_case(n)
        if n >= 3:
            invalid_case(n)

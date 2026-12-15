"""Exact coefficient recurrence and termwise integration for YM-R498."""

from fractions import Fraction as Q
import json
from math import factorial


def recurrence(order, slope, intercept):
    """Coefficients of T_order(slope*z + intercept), in ascending order."""
    lower, current = [Q(1)], [intercept, slope]
    for _ in range(1, order):
        upper = [Q(0)] * (len(current) + 1)
        for i, value in enumerate(current):
            upper[i] += 2 * intercept * value
            upper[i + 1] += 2 * slope * value
        for i, value in enumerate(lower):
            upper[i] -= value
        lower, current = current, upper
    return current


def evaluate(coefficients, point):
    total = Q(0)
    for coefficient in reversed(coefficients):
        total = total * point + coefficient
    return total


def filter_coefficients(order, gap, lower, upper):
    polynomial = recurrence(order, 2 / gap, Q(-1))
    ceiling_factor = upper**order / evaluate(polynomial, lower)**2
    squares = [Q(0)] * (2 * order + 1)
    for i, first in enumerate(polynomial):
        for j, second in enumerate(polynomial):
            squares[i + j] += first * second
    return [value * ceiling_factor for value in squares], ceiling_factor


def minus_log_interval(point):
    ratio = (1 - point) / (1 + point)
    partial = 2 * sum(ratio**(2 * k + 1) / (2 * k + 1) for k in range(96))
    error = 2 * ratio**193 / (193 * (1 - ratio**2))
    return partial, partial + error


def gamma_survival_interval(point, rate):
    low, high = minus_log_interval(point)
    finite_sum = lambda t: sum(t**k / factorial(k) for k in range(8))
    return point**rate * finite_sum(rate * low), point**rate * finite_sum(rate * high)


def reduce_order(order):
    rate = 2 * order + 1
    gap, lower, upper = Q(order - 2, order), Q(order - 1, order), Q(2 * order - 1, 2 * order)
    coefficients, factor = filter_coefficients(order, gap, lower, upper)
    norm = sum(map(abs, coefficients))
    if any(value * (-1)**j <= 0 for j, value in enumerate(coefficients)):
        raise ArithmeticError("unexpected coefficient sign")
    if evaluate(coefficients, Q(-1)) != norm:
        raise ArithmeticError("wrong alternating coefficient norm")

    massless = [Q(rate, rate + j - order)**8 for j in range(2 * order + 1)]
    gapped = [gap**(j - order) * value for j, value in enumerate(massless)]
    atom_position = Q(3, 2)
    thermal = [atom_position**(j - order) / 2**40 for j in range(2 * order + 1)]
    contaminated = [value + atom for value, atom in zip(gapped, thermal)]

    low_left, high_left = gamma_survival_interval(lower, rate)
    low_right, high_right = gamma_survival_interval(upper, rate)
    row = {
        "order": order,
        "norm": norm,
        "gapped_ceiling": factor * gapped[0],
        "shell_low": low_right - high_left,
        "shell_high": high_right - low_left,
    }
    for name, moments in (
        ("massless", massless),
        ("gapped", gapped),
        ("thermal", thermal),
        ("contaminated", contaminated),
    ):
        row[name] = sum(a * m for a, m in zip(coefficients, moments))
    row["bits"] = 0
    while norm / 2**row["bits"] > Q(1, 1000):
        row["bits"] += 1
    for bits in (128, 256, 512):
        error = norm / 2**bits
        row[f"error_{bits}"] = error
        for name in ("massless", "gapped", "contaminated"):
            row[f"{name}_{bits}"] = row[name] + error
    return row


def serialize_row(row):
    return {key: f"{value.numerator:x}/{value.denominator:x}" if isinstance(value, Q)
            else value for key, value in row.items()}


if __name__ == "__main__":
    for order in (4, 8, 16, 32, 64, 128):
        print(json.dumps(serialize_row(reduce_order(order)), sort_keys=True))

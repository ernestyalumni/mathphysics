"""Directed open-square marked-word reductions for YM-R514."""

from fractions import Fraction as Q
import json
from math import factorial
import sys

from dyadic import Grid, Powers
from square_inputs import (
    electric_backward,
    electric_series,
    magnetic_polynomial_direct,
    magnetic_polynomial_reflected,
    magnetic_reflected,
    magnetic_series,
)

CASES = (
    ("2.3898", "1/2", 2, 9, 4, 8),
    ("2.3898", "1/2", 2, 9, 8, 8),
    ("4", "1", 3, 12, 8, 8),
    ("8", "2", 4, 15, 8, 64),
)
OUTER_CAP = 24


def powers_and_traces(grid, operator, inner, cap, v, binary):
    powers = Powers(grid, operator, binary)
    p_inner = Powers(grid, grid.project(operator, inner), binary)
    p_cap = Powers(grid, grid.project(operator, cap), binary)
    period = 2*(1+v)
    heat = grid.trace(powers(period))
    heat_v = grid.trace(powers(2*v))
    paired_loss = grid.above_zero(grid.subtract(heat, grid.trace(p_cap(period))))
    tail_mid = grid.above_zero(grid.subtract(heat_v, grid.trace(p_inner(2*v))))
    tail_cap = grid.above_zero(grid.subtract(heat_v, grid.trace(p_cap(2*v))))
    return powers, p_cap, heat, heat_v, paired_loss, tail_mid, tail_cap


def word_and_norm(grid, mark, first, second, v, paired_heat, binary):
    if binary:
        exact = grid.product(first(1), grid.product(mark, first(v)))
        changed = grid.product(second(1), grid.product(mark, second(v)))
        sum_squares = grid.add(grid.inner_product(exact, exact),
                               grid.inner_product(changed, changed))
        cross = grid.multiply(grid.enclosure(2), grid.inner_product(exact, changed))
        raw_square = grid.above_zero(grid.subtract(sum_squares, cross))
    else:
        exact = grid.product(grid.product(first(1), mark), first(v))
        changed = grid.product(grid.product(second(1), mark), second(v))
        raw_square = grid.direct_difference_frobenius_squared(exact, changed)
    return grid.root(grid.quotient(raw_square, paired_heat), 2)


def check_buffer(grid, transfer, mark, cutoff, degree, inner):
    if inner < 1 or inner+2*degree+1 > cutoff:
        raise ArithmeticError("registered spin buffer does not suffice")
    for matrix, width in ((transfer, 2*degree), (mark, 1)):
        if any(val for i, row in enumerate(matrix[1])
               for j, val in enumerate(row) if abs(i-j) > width):
            raise ArithmeticError("nonzero outside registered bandwidth")
    full = grid.product(transfer, mark)
    compressed = grid.product(grid.project(transfer, cutoff), grid.project(mark, cutoff))
    for i in range(len(full[0])):
        for j in range(inner):
            if not (max(full[0][i][j], compressed[0][i][j])
                    <= min(full[1][i][j], compressed[1][i][j])):
                raise ArithmeticError("interior short word inconsistent with spin buffer")


def spin_bounds(grid, transfer, mark, cutoff, degree, v, binary):
    inner = cutoff-(2*degree+1)
    check_buffer(grid, transfer, mark, cutoff, degree, inner)
    first, second, heat, heat_v, paired, tail_mid, tail_cap = powers_and_traces(
        grid, transfer, inner, cutoff, v, binary)
    direct = word_and_norm(grid, mark, first, second, v, heat, binary)
    relative = grid.quotient(paired, heat)
    alpha = grid.root(grid.multiply(relative, grid.enclosure(Q(1, 2))), 2*(1+v))
    holder = grid.multiply(grid.enclosure(2), grid.add(alpha, grid.power(alpha, v)))

    total_roots = grid.add(grid.multiply(grid.enclosure(4), grid.root(tail_mid, 2)),
                           grid.root(tail_cap, 2))
    reduction = grid.quotient(grid.multiply(grid.max_row_sum(transfer), total_roots),
                              grid.root(heat, 2))
    return {
        "spin_error": direct,
        "holder_bound": holder,
        "spin_bound": reduction,
        "paired_loss": relative,
        "long_loss_inner": grid.quotient(tail_mid, heat_v),
        "long_loss_cap": grid.quotient(tail_cap, heat_v),
    }


def tail(s, degree):
    partial = sum(s**k/factorial(k) for k in range(degree+1))
    remainder = s**(degree+1)/factorial(degree+1)/(1-s/(degree+2))
    relative = remainder/(partial+remainder)
    return 1-(1-relative)**2


def magnetic_bounds(grid, actual, approximate, mark, s, degree, v, binary):
    first = Powers(grid, actual, binary)
    second = Powers(grid, approximate, binary)
    heat = grid.trace(first(2*(1+v)))
    heat_v = grid.trace(first(2*v))
    reduced_heat_v = grid.trace(second(2*v))
    direct = word_and_norm(grid, mark, first, second, v, heat, binary)
    zeta = tail(s, degree)
    trace_floor = grid.enclosure((1-zeta)**(2*v))
    epsilon = grid.add(grid.enclosure(zeta), grid.root(grid.subtract(grid.one, trace_floor), 2))
    ratio = grid.root(grid.quotient(heat_v, heat), 2)
    bound = grid.multiply(grid.multiply(grid.max_row_sum(actual), ratio), epsilon)
    return {
        "magnetic_error": direct,
        "magnetic_bound": bound,
        "magnetic_trace_ratio": grid.quotient(reduced_heat_v, heat_v),
        "magnetic_trace_floor": trace_floor,
        "zeta": grid.enclosure(zeta),
    }


def read_case(fixture, binary):
    t, s, degree, cutoff, v, scale = fixture
    t, s = Q(t), Q(s)
    grid = Grid(640 if binary else 512)
    mark = grid.matrix([
        [grid.enclosure(Q(1, 2) if abs(i-j) == 1 else 0) for j in range(OUTER_CAP)]
        for i in range(OUTER_CAP)
    ])
    if binary:
        roots = electric_backward(grid, t, OUTER_CAP+degree)
        factor = magnetic_polynomial_reflected(grid, s/2, degree, OUTER_CAP)
        full_magnetic = magnetic_reflected(grid, s, OUTER_CAP)
    else:
        roots = electric_series(grid, t, OUTER_CAP+degree)
        factor = magnetic_polynomial_direct(grid, s/2, degree, OUTER_CAP)
        full_magnetic = magnetic_series(grid, s, OUTER_CAP)

    electric = [grid.square(entry) for entry in roots]
    physical = grid.scale_matrix(
        grid.product(grid.transpose(factor), grid.diagonal_weight(factor, electric, False)),
        scale,
    )
    electric_layout = grid.scale_matrix(
        grid.diagonal_weight(full_magnetic, roots[:OUTER_CAP], True), scale
    )
    polynomial_magnetic = grid.product(grid.transpose(factor), factor)
    order_approximate = grid.scale_matrix(
        grid.diagonal_weight(polynomial_magnetic, roots[:OUTER_CAP], True), scale
    )
    fields = spin_bounds(grid, physical, mark, cutoff, degree, v, binary)
    fields.update(magnetic_bounds(grid, electric_layout, order_approximate,
                                  mark, s, degree, v, binary))
    return {
        "case": fixture,
        "bits": grid.bits,
        "fields": {name: [format(lo, "x"), format(hi, "x")]
                   for name, (lo, hi) in fields.items()},
    }


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("primary", "reflected"):
        raise SystemExit("usage: run_controls.py primary|reflected")
    for case in CASES:
        print(json.dumps(read_case(case, sys.argv[1] == "reflected"), sort_keys=True), flush=True)

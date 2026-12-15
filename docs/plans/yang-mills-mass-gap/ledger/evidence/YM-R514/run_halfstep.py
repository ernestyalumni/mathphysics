"""R514b physically matched half-step word and positive order controls."""

from fractions import Fraction as Q
import json
from math import isqrt
import sys

from dyadic import Grid, Powers
from run_controls import tail
from square_inputs import (
    electric_backward,
    electric_series,
    magnetic_polynomial_direct,
    magnetic_polynomial_reflected,
    magnetic_reflected,
    magnetic_series,
)

CASES = (
    ("2.3898", "1/2", 2, 13, 16),
    ("4", "1", 3, 17, 16),
    ("8", "2", 4, 22, 64),
)
K = 28
V = 8
N0 = 2*(1+V)
NPHYS = 2*(2+V)


def mark(grid, size):
    return grid.matrix([
        [grid.enclosure(Q(1, 2) if abs(i-j) == 1 else 0) for j in range(size)]
        for i in range(size)
    ])


def crop(matrix, cap):
    return tuple([row[:cap] for row in endpoint[:cap]] for endpoint in matrix)


def checked_band(matrix, width):
    if any(value for i, row in enumerate(matrix[1])
           for j, value in enumerate(row) if abs(i-j) > width):
        raise ArithmeticError("matrix exceeds the registered bandwidth")


def make_word(grid, powers, insertion, binary):
    if binary:
        return grid.product(powers(1), grid.product(insertion, powers(V)))
    return grid.product(grid.product(powers(1), insertion), powers(V))


def frobenius_error(grid, a, b, heat, binary):
    if binary:
        sum_squares = grid.add(grid.inner_product(a, a), grid.inner_product(b, b))
        twice_cross = grid.multiply(grid.enclosure(2), grid.inner_product(a, b))
        raw = grid.above_zero(grid.subtract(sum_squares, twice_cross))
    else:
        raw = grid.direct_difference_frobenius_squared(a, b)
    return grid.root(grid.quotient(raw, heat), 2)


def word_controls(grid, fixture, binary):
    t, s, degree, cutoff, scale = fixture
    t, s = Q(t), Q(s)
    if isqrt(scale)**2 != scale:
        raise ValueError("the rectangular transfer normalization must be rational")
    if binary:
        electric = electric_backward
        polynomial = magnetic_polynomial_reflected
        full_weight = magnetic_reflected
    else:
        electric = electric_series
        polynomial = magnetic_polynomial_direct
        full_weight = magnetic_series
    roots = electric(grid, t, K)
    h = polynomial(grid, s/2, degree, K)
    rectangular = grid.scale_matrix(grid.diagonal_weight(grid.transpose(h), roots, False),
                                    isqrt(scale))
    adjoint = grid.transpose(rectangular)
    a_poly_matrix = grid.product(rectangular, adjoint)
    t_poly_matrix = grid.product(adjoint, rectangular)
    physical_mark = mark(grid, K+degree)
    edge_mark = mark(grid, K+1)

    if binary:
        hm_extra = polynomial(grid, s/2, degree, K+1)
        vm_extra = grid.product(grid.transpose(hm_extra), hm_extra)
        vm_mark = crop(grid.product(edge_mark, vm_extra), K)
        m_poly = grid.scale_matrix(grid.diagonal_weight(vm_mark, roots, True), scale)
    else:
        m_poly = grid.product(grid.product(rectangular, physical_mark), adjoint)

    magnetic_full = full_weight(grid, s, K+1)
    a_real_matrix = grid.scale_matrix(grid.diagonal_weight(crop(magnetic_full, K), roots, True),
                                     scale)
    full_marked = grid.product(edge_mark, magnetic_full) if binary else grid.product(magnetic_full, edge_mark)
    m_real = grid.scale_matrix(grid.diagonal_weight(crop(full_marked, K), roots, True), scale)
    checked_band(a_poly_matrix, 2*degree)
    checked_band(m_poly, 2*degree+1)

    inner = cutoff-(4*degree+1)
    if inner < 1:
        raise ArithmeticError("empty registered interior buffer")
    a_poly = Powers(grid, a_poly_matrix, binary)
    t_poly = Powers(grid, t_poly_matrix, binary)
    a_real = Powers(grid, a_real_matrix, binary)
    a_inner = Powers(grid, grid.project(a_poly_matrix, inner), binary)
    a_cut = Powers(grid, grid.project(a_poly_matrix, cutoff), binary)
    m_cut = grid.project(m_poly, cutoff)

    poly_word = make_word(grid, a_poly, m_poly, binary)
    cut_word = make_word(grid, a_cut, m_cut, binary)
    actual_word = make_word(grid, a_real, m_real, binary)
    bound_check = grid.product(grid.project(a_poly_matrix, cutoff), m_cut)
    full_short = grid.product(a_poly_matrix, m_poly)
    for i in range(K):
        for j in range(inner):
            if max(full_short[0][i][j], bound_check[0][i][j]) > min(full_short[1][i][j], bound_check[1][i][j]):
                raise ArithmeticError("short word buffer interval mismatch")

    electric_pair = grid.inner_product(poly_word, poly_word)
    physical_pair = grid.trace(grid.product(grid.product(physical_mark, t_poly(3)),
                                            grid.product(physical_mark, t_poly(2*V+1))))
    electric_heat = grid.trace(a_poly(NPHYS))
    physical_heat = grid.trace(t_poly(NPHYS))
    real_heat = grid.trace(a_real(NPHYS))
    true_heat_0 = grid.trace(a_poly(N0))
    true_heat_v = grid.trace(a_poly(2*V))
    lost_0 = grid.above_zero(grid.subtract(true_heat_0, grid.trace(a_cut(N0))))
    lost_inner = grid.above_zero(grid.subtract(true_heat_v, grid.trace(a_inner(2*V))))
    lost_j = grid.above_zero(grid.subtract(true_heat_v, grid.trace(a_cut(2*V))))

    coefficient = grid.root(grid.quotient(lost_0, grid.multiply(grid.enclosure(2), true_heat_0)), N0)
    time_penalty = grid.root(grid.quotient(true_heat_0, electric_heat), 2)
    spin_magnitude = grid.max_row_sum(a_poly_matrix)
    holder = grid.multiply(grid.multiply(grid.multiply(grid.enclosure(2), spin_magnitude), time_penalty),
                           grid.add(coefficient, grid.power(coefficient, V)))
    short_loss = grid.multiply(grid.enclosure(4), grid.root(lost_inner, 2))
    long_loss = grid.add(short_loss, grid.root(lost_j, 2))
    spin_certificate = grid.quotient(grid.multiply(grid.square(spin_magnitude), long_loss),
                                     grid.root(electric_heat, 2))

    zeta = tail(s, degree)
    floor = grid.enclosure((1-zeta)**(2*V))
    actual_heat_v = grid.trace(a_real(2*V))
    magnetic_penalty = grid.root(grid.quotient(actual_heat_v, real_heat), 2)
    magnetic_template = grid.add(grid.enclosure(2*zeta), grid.root(grid.subtract(grid.one, floor), 2))
    magnetic_certificate = grid.multiply(
        grid.multiply(grid.square(grid.max_row_sum(a_real_matrix)), magnetic_penalty),
        magnetic_template,
    )
    fields = {
        "electric_pair": electric_pair,
        "physical_pair": physical_pair,
        "electric_heat": electric_heat,
        "physical_heat": physical_heat,
        "spin_error": frobenius_error(grid, poly_word, cut_word, electric_heat, binary),
        "holder_bound": holder,
        "spin_bound": spin_certificate,
        "magnetic_error": frobenius_error(grid, actual_word, poly_word, real_heat, binary),
        "magnetic_bound": magnetic_certificate,
        "magnetic_trace_ratio": grid.quotient(true_heat_v, actual_heat_v),
        "magnetic_trace_floor": floor,
    }
    return {
        "case": fixture,
        "bits": grid.bits,
        "fields": {name: [format(lo, "x"), format(hi, "x")]
                   for name, (lo, hi) in fields.items()},
    }


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("primary", "reflected"):
        raise SystemExit("usage: run_halfstep.py primary|reflected")
    for case in CASES:
        print(json.dumps(word_controls(Grid(640 if sys.argv[1] == "reflected" else 512),
                                       case, sys.argv[1] == "reflected"), sort_keys=True), flush=True)

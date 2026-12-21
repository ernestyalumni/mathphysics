"""Exact Fourier-invariant to D0d chart conversion, YM-N41F1.

This symbolic source uses only E0 rational representation conventions.
No physical H, six-moment outputs, ancestor row samples or D0d coefficient
data are loaded.
"""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
from pathlib import Path

from common_frame_cap1 import Q0, Q1, gaussian_add, gaussian_mul
from common_frame_recoupled import color_inverse, singlet_vector
from su2_rational_recoupling import gaussian_pow, gaussian_scale


SCALAR = (0, 1, 2)
NORM = (3, 4, 5)
DOT = {(0, 1): 6, (0, 2): 7, (1, 2): 8}
OMEGA = 9
VARIABLES = 10
NEG_ONE = (F(-1), F(0))
IMAGINARY = (F(0), F(1))
NULL_QUATERNIONS = (
    (Q1, Q1, IMAGINARY, Q0),
    (Q1, Q1, Q0, IMAGINARY),
    (Q1, Q0, Q1, IMAGINARY),
)
EXPECTED_COUNTS = {2: 99, 4: 1359, 6: 8470}
HEADER = ("j1", "j2", "j3", "R1", "R2", "R3",
          "a1", "a2", "a3", "p", "q", "r", "omega",
          "re_num", "re_den", "im_num", "im_den")


def exponents(variables):
    result = [0] * VARIABLES
    for variable in variables:
        result[variable] += 1
    return tuple(result)


def add_term(poly, key, value):
    value += poly.get(key, F(0))
    if value:
        poly[key] = value
    else:
        poly.pop(key, None)


def add_scaled(target, source, factor):
    for key, value in source.items():
        add_term(target, key, factor * value)


def multiply(left, right):
    out = {}
    for key, a in left.items():
        for other, b in right.items():
            add_term(out, tuple(i+j for i, j in zip(key, other)), a*b)
    return out


def differential_term(poly, derivatives, factors, factor):
    result = {}
    shift = exponents(factors)
    for key, value in poly.items():
        powers = list(key)
        coefficient = value * factor
        for variable in derivatives:
            coefficient *= powers[variable]
            powers[variable] -= 1
            if not coefficient:
                break
        if coefficient:
            shifted = tuple(a+b for a, b in zip(powers, shift))
            add_term(result, shifted, coefficient)
    return result


def pair_index(i, j):
    return DOT[tuple(sorted((i, j)))]


def laplacian(poly, axis):
    j, k = [i for i in range(3) if i != axis]
    s = NORM[axis]
    pij, pik, pjk = pair_index(axis, j), pair_index(axis, k), pair_index(j, k)
    terms = (
        ((s,), (), 6),
        ((s, s), (s,), 4),
        ((s, pij), (pij,), 4),
        ((s, pik), (pik,), 4),
        ((s, OMEGA), (OMEGA,), 4),
        ((pij, pij), (NORM[j],), 1),
        ((pik, pik), (NORM[k],), 1),
        ((pij, pik), (pjk,), 2),
        ((OMEGA, OMEGA), (NORM[j], NORM[k]), 1),
        ((OMEGA, OMEGA), (pjk, pjk), -1),
    )
    result = {}
    for derivatives, factors, coefficient in terms:
        add_scaled(result, differential_term(poly, derivatives, factors,
                                             coefficient), F(1))
    return result


def harmonic_project(poly, axis, degree):
    result = dict(poly)
    differentiated = poly
    coefficient = F(1)
    for k in range(1, degree//2 + 1):
        differentiated = laplacian(differentiated, axis)
        coefficient *= F(-1, 2*k*(2*degree-2*k+1))
        shifted = differential_term(differentiated, (), (NORM[axis],)*k,
                                    coefficient)
        add_scaled(result, shifted, F(1))
    return result


def contraction_exponents(spins):
    r1, r2, r3 = spins
    epsilon = (r1+r2+r3) % 2
    numerators = (r1+r2-r3-epsilon, r1+r3-r2-epsilon, r2+r3-r1-epsilon)
    if any(n < 0 or n % 2 for n in numerators):
        raise ValueError("nonadmissible color triangle")
    return tuple(n//2 for n in numerators) + (epsilon,)


@cache
def solid_invariant(spins):
    p, q, r, omega = contraction_exponents(spins)
    key = (0,)*6 + (p, q, r, omega)
    result = {key: F(1)}
    for axis, degree in enumerate(spins):
        result = harmonic_project(result, axis, degree)
    if any(laplacian(result, axis) for axis in range(3)):
        raise ValueError("invariant projection failed harmonicity")
    return result


@cache
def radial(degree, spin, axis):
    d = degree-spin
    if d < 0:
        raise ValueError("invalid local color")
    result = {}
    coefficient = F(1)
    for k in range(d//2 + 1):
        if k:
            coefficient *= F(-(d-2*k+2)*(d-2*k+1),
                             2*k*(2*spin+2*k+1))
        key = exponents((SCALAR[axis],)*(d-2*k) + (NORM[axis],)*k)
        result[key] = coefficient
    return result


def substitute_sphere(poly):
    result = {}
    for key, coeff in poly.items():
        s_powers = key[3:6]
        for ks in product(*(range(s+1) for s in s_powers)):
            value = coeff
            for s, k in zip(s_powers, ks):
                value *= (-1)**k * comb(s, k)
            chart_key = tuple(key[i] + 2*ks[i] for i in range(3)) + key[6:]
            add_term(result, chart_key, value)
    return result


def complex_divide(a, b):
    norm = b[0]**2+b[1]**2
    if not norm:
        raise ValueError("zero complex normalization denominator")
    numerator = gaussian_mul(a, (b[0], -b[1]))
    return numerator[0]/norm, numerator[1]/norm


def spin_matrix_complex(q, n):
    """E0 averaged symmetric matrix, allowing exact complex quaternion entries."""
    a, b, c, d = q
    ib, id_ = gaussian_mul(IMAGINARY, b), gaussian_mul(IMAGINARY, d)
    u00 = gaussian_add(a, ib)
    u01 = gaussian_add(c, id_)
    u10 = gaussian_add(gaussian_scale(c, F(-1)), id_)
    u11 = gaussian_add(a, gaussian_scale(ib, F(-1)))
    out = []
    for i in range(n+1):
        row = []
        for j in range(n+1):
            value = Q0
            for k in range(n-j+1):
                l = i-k
                if not 0 <= l <= j:
                    continue
                term = gaussian_mul(gaussian_pow(u00, n-j-k), gaussian_pow(u10, k))
                term = gaussian_mul(term, gaussian_pow(u01, j-l))
                term = gaussian_mul(term, gaussian_pow(u11, l))
                value = gaussian_add(value, gaussian_scale(term, comb(n-j, k)*comb(j, l)))
            row.append(value)
        out.append(tuple(row))
    return tuple(out)


@cache
def null_spin_matrix(axis, n):
    return spin_matrix_complex(NULL_QUATERNIONS[axis], n)


@cache
def null_color(axis, n, r, a):
    matrix = null_spin_matrix(axis, n)
    value = Q0
    for (nn, i, j), coefficient in color_inverse((n, r, a)):
        if nn != n:
            raise ValueError("color inverse changes the original spin")
        value = gaussian_add(value, gaussian_scale(matrix[i][j], coefficient))
    return value


def null_invariant(degrees, colors):
    _, dual = singlet_vector(*colors)
    value = Q0
    for weights, coefficient in dual:
        term = Q1
        for axis in range(3):
            term = gaussian_mul(term, null_color(axis, degrees[axis],
                                                  colors[axis], weights[axis]))
        value = gaussian_add(value, gaussian_scale(term, coefficient))
    return value


def normalization(degrees, colors):
    spins = tuple(r//2 for r in colors)
    powers = contraction_exponents(spins)
    constants = (Q1, IMAGINARY, NEG_ONE, (F(1), F(-1)))
    denominator = Q1
    for value, power in zip(constants, powers):
        denominator = gaussian_mul(denominator, gaussian_pow(value, power))
    result = complex_divide(null_invariant(degrees, colors), denominator)
    if result == Q0:
        raise ValueError("vanishing Fourier invariant normalization")
    return result


def chart_conversion(degrees, colors):
    spins = tuple(r//2 for r in colors)
    poly = solid_invariant(spins)
    for axis in range(3):
        poly = multiply(poly, radial(degrees[axis], spins[axis], axis))
    chart = substitute_sphere(poly)
    scale = normalization(degrees, colors)
    result = {key: gaussian_scale(scale, value) for key, value in chart.items()}
    for key in result:
        a, b, c, p, q, r, omega = key
        local_degrees = (a+p+q+omega, b+p+r+omega, c+q+r+omega)
        if any(have > cap for have, cap in zip(local_degrees, degrees)):
            raise ValueError("chart degree exceeds Fourier key degree")
        if omega not in (0, 1) or omega != sum(spins)%2:
            raise ValueError("chart orientation parity mismatch")
    if not result:
        raise ValueError("zero invariant chart column")
    return result


def keys(max_degree):
    for degrees in product(range(max_degree+1), repeat=3):
        for colors in product(*(range(0, 2*n+1, 2) for n in degrees)):
            r1, r2, r3 = colors
            if abs(r1-r2) <= r3 <= r1+r2:
                yield degrees, colors


def main(max_degree, output):
    key_count = 0
    with Path(output).open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER)
        for degrees, colors in keys(max_degree):
            for key, (real, imag) in sorted(chart_conversion(degrees, colors).items()):
                writer.writerow((*degrees, *colors, *key, real.numerator,
                                 real.denominator, imag.numerator, imag.denominator))
            key_count += 1
        if key_count != EXPECTED_COUNTS[max_degree]:
            raise ValueError("wrong number of invariant Fourier columns")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("max_degree", type=int, choices=sorted(EXPECTED_COUNTS))
    parser.add_argument("output")
    args = parser.parse_args()
    main(args.max_degree, args.output)

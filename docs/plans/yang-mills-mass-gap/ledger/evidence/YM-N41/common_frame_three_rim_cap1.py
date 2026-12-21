"""D0b cap-one all-three-rim exact common-frame spin tensor.

Stage the two nonshared frame integrations before doing the
shared-frame moments. The output feature basis is multilinear
in the fundamental entries of each Y chord. Integrate matrix
entry products through sparse total-Casimir projection columns.
"""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
import sys

from common_frame_cap1 import (
    K, REGIMES, MOMENTS, Q0, Q1, I, MINUS_I, QI, QJ, Q, P,
    gaussian_add, gaussian_mul, insert, p_add, p_mul, p_scale,
    matrix_mul, trace, unit_inverse, central_coefficient,
    quaternion, conjugate_i,
)


ZERO = (0,)*24
GZERO = (0,)*4
YZERO = (0,)*3


def constant(real, imag=0):
    coeff = (F(real), F(imag))
    return {ZERO: coeff} if coeff != Q0 else {}


def variable(i):
    powers = list(ZERO)
    powers[i] = 1
    return {tuple(powers): Q1}


def matrix_variable(group):
    return tuple(tuple(variable(4*group+2*i+j) for j in range(2))
                 for i in range(2))


def matrix_quaternion(q):
    a, b, c, d = q
    return ((constant(a, b), constant(c, d)),
            (constant(-c, d), constant(a, -b)))


def matrix_product(*factors):
    result = factors[0]
    for factor in factors[1:]:
        result = matrix_mul(result, factor)
    return result


G, N2, N3, Y12, Y13, Y23 = [matrix_variable(i) for i in range(6)]
G1 = ((constant(1), {}), ({}, constant(1)))
G2 = matrix_mul(N2, G)
G3 = matrix_mul(N3, G)


@cache
def casimir_column(p, col):
    """Sparse total Casimir column in a fixed magnetic-weight block."""
    entries = {col: p*(4-p)}
    for i in range(p):
        for j in range(i+1, p):
            target = col
            if ((col >> i) ^ (col >> j)) & 1:
                target ^= (1 << i) | (1 << j)
            entries[target] = entries.get(target, 0) + 4
    return tuple((row, F(value)) for row, value in entries.items() if value)


def apply_shifted_casimir(p, vector, shift, denominator):
    result = {}
    for col, coeff in vector.items():
        result[col] = result.get(col, F(0)) - shift*coeff
        for row, value in casimir_column(p, col):
            result[row] = result.get(row, F(0)) + coeff*value
    return {row: value/denominator for row, value in result.items() if value}


@cache
def projector_column(p, n, col):
    vector = {col: F(1)}
    eigenvalue = n*(n+2)
    for m in range(p, -1, -2):
        if m != n:
            other = m*(m+2)
            vector = apply_shifted_casimir(p, vector, other,
                                           eigenvalue-other)
    return vector


@cache
def central_column(p, col, regime, law):
    result = {}
    for n in range(p, -1, -2):
        coeff = central_coefficient(regime, law, n)
        if coeff == 0:
            continue
        for row, value in projector_column(p, n, col).items():
            result[row] = result.get(row, F(0))+coeff*value
    return result


@cache
def central_monomial(powers, regime, law):
    degree = sum(powers)
    if degree == 0:
        return F(1)
    if degree > 8:
        raise ValueError("unexpected frame tensor degree beyond eight")
    row = col = slot = 0
    for entry, power in enumerate(powers):
        i, j = divmod(entry, 2)
        for _ in range(power):
            row |= i << slot
            col |= j << slot
            slot += 1
    if row.bit_count() != col.bit_count():
        return F(0)
    return central_column(degree, col, regime, law).get(row, F(0))


def integrate_group(poly, group, regime):
    start = 4*group
    stop = start+4
    result = {}
    for monomial, coeff in poly.items():
        weight = central_monomial(monomial[start:stop], regime, "time")
        if weight:
            reduced = monomial[:start]+GZERO+monomial[stop:]
            insert(result, reduced, (coeff[0]*weight, coeff[1]*weight))
    return result


def rim_factor(q, gi, gj, y, a):
    if q is None or a == 0:
        return constant(1)
    x = matrix_quaternion(q)
    loop = matrix_product(x, gi, unit_inverse(y), unit_inverse(gj))
    return p_add(constant(1), p_scale(trace(loop), 2*a*a))


def open_corner_coefficients(qs, regime):
    """H_g as Y feature keys mapped to polynomials in g."""
    a = central_coefficient(regime, "time", 1)
    p12 = rim_factor(qs[0], G1, G2, Y12, a)
    p13 = rim_factor(qs[1], G1, G3, Y13, a)
    p23 = rim_factor(qs[2], G2, G3, Y23, a)
    # n2 occurs only in 12 and 23, so eliminate it first.
    partial = integrate_group(p_mul(p12, p23), 1, regime)
    # The remaining n3 occurs in partial and 13 only.
    full = integrate_group(p_mul(partial, p13), 2, regime)
    result = {}
    for monomial, coeff in full.items():
        if any(monomial[4:12]):
            raise ValueError("nonshared frame left unintegrated")
        feature = []
        for start in (12, 16, 20):
            group = monomial[start:start+4]
            degree = sum(group)
            if degree > 1:
                raise ValueError("cap-one output degree exceeds one")
            feature.append(0 if degree == 0 else 1+group.index(1))
        key = tuple(feature)
        gpower = monomial[:4]
        if sum(gpower) > 4:
            raise ValueError("single-replica shared degree exceeds four")
        insert(result.setdefault(key, {}), gpower, coeff)
    return {key: value for key, value in result.items() if value}


def mean_g_polynomial(poly, regime):
    total = Q0
    for powers, coeff in poly.items():
        weight = central_monomial(powers, regime, "time")
        total = gaussian_add(total, (coeff[0]*weight, coeff[1]*weight))
    return total


def bilinear_g_polynomials(a, b, regime):
    total = Q0
    for ap, ac in a.items():
        for bp, bc in b.items():
            powers = tuple(i+j for i, j in zip(ap, bp))
            weight = central_monomial(powers, regime, "time")
            if weight:
                coeff = gaussian_mul(ac, bc)
                total = gaussian_add(total, (coeff[0]*weight,
                                             coeff[1]*weight))
    return total


@cache
def one_chord_gram(a, b, regime):
    powers = [0]*4
    for feature in (a, b):
        if feature:
            powers[feature-1] += 1
    return central_monomial(tuple(powers), regime, "space")


@cache
def output_gram(a, b, regime):
    result = F(1)
    for ai, bi in zip(a, b):
        result *= one_chord_gram(ai, bi, regime)
        if not result:
            break
    return result


def output_mean_polynomial(h, regime):
    result = {}
    for key, poly in h.items():
        weight = output_gram(key, YZERO, regime)
        if weight:
            result = p_add(result, p_scale(poly, weight))
    return result


def average_shared(h, regime):
    result = {}
    for key, poly in h.items():
        value = mean_g_polynomial(poly, regime)
        if value != Q0:
            result[key] = {GZERO: value}
    return result


def inverse_entry(i, j):
    """Entry and sign of the adjugate of the common rotation."""
    return (3-2*i-j, 1) if i == j else (2*i+j, -1)


def rotate_one(feature):
    # (r Y r^-1)_{ij} = sum_(a,b) r_{ia} Y_{ab} (adj r)_{bj}.
    if feature == 0:
        return ((0, GZERO, 1),)
    i, j = divmod(feature-1, 2)
    result = []
    for a, b in product(range(2), repeat=2):
        inverse, sign = inverse_entry(b, j)
        powers = [0]*4
        powers[2*i+a] += 1
        powers[inverse] += 1
        result.append((1+2*a+b, tuple(powers), sign))
    return tuple(result)


@cache
def rotation_projection(key):
    """Haar average of simultaneous conjugation on output basis."""
    result = {}
    for terms in product(*(rotate_one(feature) for feature in key)):
        target = tuple(term[0] for term in terms)
        powers = tuple(sum(term[1][i] for term in terms) for i in range(4))
        weight = central_monomial(powers, "haar", "rotation")
        for term in terms:
            weight *= term[2]
        if weight:
            result[target] = result.get(target, F(0))+weight
    return tuple((target, coeff) for target, coeff in result.items() if coeff)


def rotate_output(h):
    result = {}
    for key, polynomial in h.items():
        for target, weight in rotation_projection(key):
            result[target] = p_add(result.get(target, {}),
                                   p_scale(polynomial, weight))
    return {key: polynomial for key, polynomial in result.items() if polynomial}


def output_bilinear(a, b, regime):
    result = Q0
    for ka, pa in a.items():
        for kb, pb in b.items():
            weight = output_gram(ka, kb, regime)
            if weight:
                coeff = bilinear_g_polynomials(pa, pb, regime)
                result = gaussian_add(result, (coeff[0]*weight,
                                               coeff[1]*weight))
    return exact_real(result)


def exact_real(value):
    if value[1] != 0:
        raise ValueError(f"nonreal integrated moment {value}")
    return value[0]


def compute_row(qs, regime):
    h = open_corner_coefficients(qs, regime)
    mean = output_mean_polynomial(h, regime)
    averaged = average_shared(h, regime)
    hrot = rotate_output(h)
    averaged_rot = average_shared(hrot, regime)
    return {
        "M": exact_real(mean_g_polynomial(mean, regime)),
        "Z": exact_real(bilinear_g_polynomials(mean, mean, regime)),
        "U": output_bilinear(averaged, averaged, regime),
        "V": output_bilinear(h, h, regime),
        "U0": output_bilinear(averaged, averaged_rot, regime),
        "V0": output_bilinear(h, hrot, regime),
    }


QK = quaternion(0, 0, 0, 1)
RV = quaternion(2, -4, 2, 1, 5)


def inverse_quaternion(q):
    return q[0], -q[1], -q[2], -q[3]


FIXTURES = (
    ("12-13", "flat", (I, I, None)),
    ("12-13", "crossed", (QI, QJ, None)),
    ("12-13", "rational", (Q, P, None)),
    ("12-13-23", "flat", (I, I, I)),
    ("12-13-23", "center-flip", (MINUS_I, I, I)),
    ("12-13-23", "collinear", (QI, QI, I)),
    ("12-13-23", "orthogonal", (QI, QJ, QK)),
    ("12-13-23", "rational", (Q, P, RV)),
    ("12-13-23", "rational-conj", tuple(map(conjugate_i, (Q, P, RV)))),
    ("12-13-23", "rational-swap", (P, Q, inverse_quaternion(RV))),
)


def verify_controls(results):
    checks = []
    for regime in REGIMES:
        for subset, fixture, _ in FIXTURES:
            row = results[regime, subset, fixture]
            if regime == "haar":
                checks.append(all(row[key] == 1 for key in MOMENTS))
            if regime != "formal-formal":
                checks.append(row["M"] == row["Z"] == 1)
            if fixture.endswith(("-conj", "-swap")):
                base = fixture.rsplit("-", 1)[0]
                checks.append(row == results[regime, subset, base])
    return checks


def run(fp):
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("K", "regime", "subset", "fixture", "moment",
                     "numerator", "denominator"))
    results = {}
    for regime in REGIMES:
        for subset, fixture, qs in FIXTURES:
            row = compute_row(qs, regime)
            results[regime, subset, fixture] = row
            for moment in MOMENTS:
                value = row[moment]
                writer.writerow((K, regime, subset, fixture, moment,
                                 value.numerator, value.denominator))
            fp.flush()
    checks = verify_controls(results)
    print(f"registered internal controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: common_frame_three_rim_cap1.py OUTPUT_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        passed = run(fp)
    sys.exit(0 if passed else 1)

"""Streamable exact irreducible common-frame host generator.

Uses the E0 rational product recoupling primitive rather than reducible
Casimir tensor powers. All basis coefficients are forward symmetric
matrix entries in the averaged binary-spinor monomial basis.
The CPU regression entry point is cap one; the host basis and local
contraction functions also specify the future cap-two modular exporter.
"""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
import sys

from common_frame_cap1 import gaussian_add, gaussian_mul, Q0, Q1, MOMENTS, REGIMES
from common_frame_three_rim_cap1 import FIXTURES
from su2_rational_recoupling import (
    basis_norm, channels, central_pair, dual_entry, embedding,
    inverse_entry, product_terms, symmetric_matrix,
)


IDENTITY = (0, 0, 0)
EMPTY6 = (IDENTITY,)*6
EMPTY4 = (IDENTITY,)*4


def scale(value, factor):
    return value[0]*factor, value[1]*factor


def insert(table, key, coeff):
    total = gaussian_add(table.get(key, Q0), coeff)
    if total == Q0:
        table.pop(key, None)
    else:
        table[key] = total


@cache
def basis(cap):
    return tuple((n, i, j) for n in range(cap+1)
                 for i, j in product(range(n+1), repeat=2))


@cache
def multiply_labels(a, b):
    if a == IDENTITY:
        return ((b, F(1)),)
    if b == IDENTITY:
        return ((a, F(1)),)
    return tuple(((r, i, j), coeff) for r, i, j, coeff in
                 product_terms(*a, *b))


@cache
def integral_pair(a, b, coefficients):
    return central_pair(*a, *b, lambda r: coefficients[r])


def representation_entry(n, i, j, inverse):
    if inverse:
        a, b, coeff = inverse_entry(n, i, j)
        return (n, a, b), coeff
    return (n, i, j), F(1)


def trace_word(q, n, word):
    """Tr[X word] sparse Fourier polynomial over (g,n2,n3,Y12,Y13,Y23)."""
    x = symmetric_matrix(q, n)
    length = len(word)+1
    out = {}
    for slots in product(range(n+1), repeat=length):
        coeff = x[slots[0]][slots[1]]
        if coeff == Q0:
            continue
        terms = [(EMPTY6, F(1))]
        for position, (group, inverse) in enumerate(word, 1):
            label, orient = representation_entry(
                n, slots[position], slots[(position+1) % length], inverse)
            updated = []
            for key, weight in terms:
                for output, recoupling in multiply_labels(key[group], label):
                    target = key[:group]+(output,)+key[group+1:]
                    updated.append((target, weight*orient*recoupling))
            terms = updated
        for key, weight in terms:
            insert(out, key, scale(coeff, weight))
    return out


def rim_factor(q, cap, word, temporal):
    out = {EMPTY6: Q1}
    if q is None:
        return out
    for n in range(1, cap+1):
        if temporal[n] == 0:
            continue
        factor = (n+1)*temporal[n]**2
        for key, coeff in trace_word(q, n, word).items():
            insert(out, key, scale(coeff, factor))
    return out


def weight_difference(label):
    return label[1]-label[2]


def eliminate_product(left, right, group, temporal):
    """Central integrate one nonshared frame immediately; retain g pairs."""
    by_weight = {}
    for key, coeff in right.items():
        by_weight.setdefault(weight_difference(key[group]), []).append((key, coeff))
    out = {}
    for a, ac in left.items():
        for b, bc in by_weight.get(-weight_difference(a[group]), ()):
            weight = integral_pair(a[group], b[group], temporal)
            if not weight:
                continue
            coeff = scale(gaussian_mul(ac, bc), weight)
            base = list(EMPTY6)
            for index in range(1, 6):
                if index == group:
                    continue
                if a[index] != IDENTITY and b[index] != IDENTITY:
                    raise ValueError("unexpected common nonshared group")
                base[index] = a[index] if a[index] != IDENTITY else b[index]
            for label, recouple in multiply_labels(a[0], b[0]):
                base[0] = label
                insert(out, tuple(base), scale(coeff, recouple))
    return out


def open_corner(qs, cap, temporal):
    """Sparse H coefficients keyed by (Y12,Y13,Y23,g), g fastest."""
    p12 = rim_factor(qs[0], cap, ((3, True), (0, True), (1, True)), temporal)
    p13 = rim_factor(qs[1], cap, ((4, True), (0, True), (2, True)), temporal)
    p23 = rim_factor(qs[2], cap, ((1, False), (0, False), (5, True),
                                (0, True), (2, True)), temporal)
    partial = eliminate_product(p12, p23, 1, temporal)
    full = eliminate_product(partial, p13, 2, temporal)
    out = {}
    for key, coeff in full.items():
        g, n2, n3, *ys = key
        if n2 != IDENTITY or n3 != IDENTITY:
            raise ValueError("nonshared frame left open")
        if g[0] > 4*cap or any(y[0] > cap for y in ys):
            raise ValueError("unexpected representation degree")
        insert(out, (*ys, g), coeff)
    return out


def axis_transform(table, axis, targets):
    out = {}
    for key, coeff in table.items():
        for target, weight in targets(key[axis]):
            insert(out, key[:axis]+(target,)+key[axis+1:], scale(coeff, weight))
    return out


def average_axis(table, axis, coefficients):
    def targets(label):
        n, i, j = label
        return ((IDENTITY, coefficients[n]),) if i == j and coefficients[n] else ()
    return axis_transform(table, axis, targets)


@cache
def gram_targets(source, cap, coefficients):
    return tuple((target, value) for target in basis(cap)
                 if (value := integral_pair(source, target, coefficients)) != 0)


def gram_axis(table, axis, cap, coefficients):
    return axis_transform(table, axis, lambda source: gram_targets(
        source, cap, coefficients))


def bilinear(a, b):
    result = Q0
    for key in a.keys() & b.keys():
        result = gaussian_add(result, gaussian_mul(a[key], b[key]))
    return exact_real(result)


def exact_real(value):
    if value[1] != 0:
        raise ValueError(f"nonreal moment {value}")
    return value[0]


def moment_norm(table, axes):
    transformed = table
    for axis, cap, coefficients in axes:
        transformed = gram_axis(transformed, axis, cap, coefficients)
    return bilinear(table, transformed)


def y_average(table, spatial):
    for axis in range(3):
        table = average_axis(table, axis, spatial)
    return table


@cache
def color_forward(label):
    n, i, j = label
    tj = (-1)**j*comb(n, j)
    out = []
    for r in channels(n, n):
        a = i-j+r//2
        if 0 <= a <= r:
            coeff = embedding(n, n, r)[a].get((i, n-j), F(0))/tj
            if coeff:
                out.append(((n, r, a), coeff))
    return tuple(out)


@cache
def color_inverse(color):
    n, r, a = color
    out = []
    for i, j in product(range(n+1), repeat=2):
        coeff = dual_entry(n, n, r, a, i, n-j)*((-1)**j*comb(n, j))
        if coeff:
            out.append(((n, i, j), coeff))
    return tuple(out)


@cache
def singlet_vector(r1, r2, r3):
    if r3 not in channels(r1, r2):
        return {}, ()
    vector = {}
    for (p, a3), value in embedding(r3, r3, 0)[0].items():
        for (a1, a2), coeff in embedding(r1, r2, r3)[p].items():
            vector[(a1, a2, a3)] = value*coeff
    norm = sum(coeff*coeff*basis_norm(r1, a1)*basis_norm(r2, a2)
               *basis_norm(r3, a3)
               for (a1, a2, a3), coeff in vector.items())
    dual = tuple(((a1, a2, a3), coeff*basis_norm(r1, a1)
                  *basis_norm(r2, a2)*basis_norm(r3, a3)/norm)
                 for (a1, a2, a3), coeff in vector.items())
    return vector, dual


def compact_projection(h):
    colors = h
    for axis in range(3):
        colors = axis_transform(colors, axis, color_forward)
    compressed = {}
    for key, coeff in colors.items():
        c1, c2, c3, g = key
        n1, r1, a1 = c1
        n2, r2, a2 = c2
        n3, r3, a3 = c3
        vector, _ = singlet_vector(r1, r2, r3)
        weight = vector.get((a1, a2, a3), F(0))
        if weight:
            insert(compressed, (n1, n2, n3, r1, r2, r3, g),
                   scale(coeff, weight))
    return compressed


def expand_projection(compressed):
    colors = {}
    for key, coeff in compressed.items():
        n1, n2, n3, r1, r2, r3, g = key
        _, dual = singlet_vector(r1, r2, r3)
        for (a1, a2, a3), weight in dual:
            insert(colors, ((n1, r1, a1), (n2, r2, a2), (n3, r3, a3), g),
                   scale(coeff, weight))
    for axis in range(3):
        colors = axis_transform(colors, axis, color_inverse)
    return colors


def compute_moments(qs, cap, temporal, spatial):
    h = open_corner(qs, cap, temporal)
    compressed = compact_projection(h)
    # Cap-one regression expands the common projector in the original
    # output basis. A later compact Gram exporter can consume compressed.
    ph = expand_projection(compressed)
    yaxes = tuple((axis, cap, spatial) for axis in range(3))
    gaxis = ((3, 4*cap, temporal),)
    mean_polynomial = y_average(h, spatial)
    mean = average_axis(mean_polynomial, 3, temporal)
    averaged = average_axis(h, 3, temporal)
    projected_averaged = average_axis(ph, 3, temporal)
    values = {
        "M": exact_real(mean.get(EMPTY4, Q0)),
        "Z": moment_norm(mean_polynomial, gaxis),
        "U": moment_norm(averaged, yaxes),
        "V": moment_norm(h, yaxes+gaxis),
        "U0": moment_norm(projected_averaged, yaxes),
        "V0": moment_norm(ph, yaxes+gaxis),
    }
    return values, len(h), len(compressed), len(ph)


def fixture_coefficients(regime, cap):
    temporal = tuple(F(1) if n == 0 else
                     F(0) if regime == "haar" else F(1, (n+1)**2)
                     for n in range(8*cap+1))
    spatial = tuple(F(1) if n == 0 else
                    F(1, 2*n+1) if regime == "formal-formal" else F(0)
                    for n in range(8*cap+1))
    return temporal, spatial


def run(fp, stat_fp):
    cap = 1
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("K", "regime", "subset", "fixture", "moment",
                     "numerator", "denominator"))
    stat = csv.writer(stat_fp, lineterminator="\n")
    stat.writerow(("regime", "subset", "fixture", "H_nonzeros",
                   "PH_compact_nonzeros", "PH_expanded_nonzeros"))
    rows = {}
    checks = []
    for regime in REGIMES:
        temporal, spatial = fixture_coefficients(regime, cap)
        for subset, fixture, qs in FIXTURES:
            values, h_size, compact_size, projected_size = compute_moments(
                qs, cap, temporal, spatial)
            rows[regime, subset, fixture] = values
            for moment in MOMENTS:
                value = values[moment]
                writer.writerow((cap, regime, subset, fixture, moment,
                                 value.numerator, value.denominator))
            stat.writerow((regime, subset, fixture, h_size,
                           compact_size, projected_size))
            checks.extend((0 < h_size <= 125*55,
                           0 < compact_size <= 27*55,
                           0 < projected_size <= 125*55))
            if regime == "haar":
                checks.append(all(value == 1 for value in values.values()))
            if regime != "formal-formal":
                checks.append(values["M"] == values["Z"] == 1)
            if fixture.endswith(("-conj", "-swap")):
                checks.append(values == rows[regime, subset, fixture.rsplit("-", 1)[0]])
            fp.flush()
            stat_fp.flush()
    print(f"internal controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: common_frame_recoupled.py RAW_CSV STATS_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        with open(sys.argv[2], "x", newline="") as stat_fp:
            passed = run(fp, stat_fp)
    sys.exit(0 if passed else 1)

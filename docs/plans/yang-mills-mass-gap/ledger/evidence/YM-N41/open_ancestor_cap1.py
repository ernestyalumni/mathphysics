"""Direct cap-one full-corner Fourier coefficients with open ancestor entries.

The fixed ancestral matrix lookup in E1's trace_word is replaced by a
coefficient key. No physical ancestor values, point matrix, interpolation
coefficients, or D0d raw moment table are read.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

from common_frame_cap1 import Q0, Q1, MOMENTS, gaussian_mul
from common_frame_recoupled import (
    IDENTITY, EMPTY4, EMPTY6, insert, scale, multiply_labels,
    integral_pair, representation_entry, weight_difference,
    average_axis, gram_axis, color_forward, singlet_vector,
    compact_projection, expand_projection,
)
from export_common_frame_host import coefficients
from invariant_fourier_conversion import keys


CAP = 1
EMPTY_ANCESTOR = (IDENTITY,)*3
WORDS = (
    ((3, True), (0, True), (1, True)),
    ((4, True), (0, True), (2, True)),
    ((1, False), (0, False), (5, True), (0, True), (2, True)),
)


def open_trace_word(n, rim, word):
    """Trace coefficient with a separately labeled ancestor matrix entry."""
    length = len(word)+1
    out = {}
    for slots in product(range(n+1), repeat=length):
        ancestor = list(EMPTY_ANCESTOR)
        ancestor[rim] = (n, slots[0], slots[1])
        terms = [(EMPTY6, F(1))]
        for position, (group, inverse) in enumerate(word, 1):
            label, orient = representation_entry(
                n, slots[position], slots[(position+1) % length], inverse)
            updated = []
            for key, weight in terms:
                for output, recoupling in multiply_labels(key[group], label):
                    target = key[:group] + (output,) + key[group+1:]
                    updated.append((target, weight*orient*recoupling))
            terms = updated
        for group_key, weight in terms:
            insert(out, (tuple(ancestor), group_key), scale(Q1, weight))
    return out


def open_rim(rim, temporal):
    result = {}
    for n in range(CAP+1):
        if not temporal[n]:
            continue
        factor = (n+1)*temporal[n]**2
        for key, value in open_trace_word(n, rim, WORDS[rim]).items():
            insert(result, key, scale(value, factor))
    return result


def disjoint_label(left, right):
    if left != IDENTITY and right != IDENTITY:
        raise ValueError("unexpected overlap of distinct open rim labels")
    return left if left != IDENTITY else right


def eliminate_nonshared(left, right, group, temporal):
    """The E1 central integration, retaining open ancestor labels separately."""
    by_weight = {}
    for (ancestor, groups), coefficient in right.items():
        by_weight.setdefault(weight_difference(groups[group]), []).append(
            (ancestor, groups, coefficient))
    out = {}
    for (a_anc, a_groups), a_coeff in left.items():
        candidates = by_weight.get(-weight_difference(a_groups[group]), ())
        for b_anc, b_groups, b_coeff in candidates:
            weight = integral_pair(a_groups[group], b_groups[group], temporal)
            if not weight:
                continue
            coefficient = scale(gaussian_mul(a_coeff, b_coeff), weight)
            ancestor = tuple(disjoint_label(a,b) for a,b in zip(a_anc, b_anc))
            base = list(EMPTY6)
            for index in range(1, 6):
                if index != group:
                    base[index] = disjoint_label(a_groups[index], b_groups[index])
            for g_label, recoupling in multiply_labels(a_groups[0], b_groups[0]):
                base[0] = g_label
                insert(out, (ancestor, tuple(base)), scale(coefficient, recoupling))
    return out


def open_rows(temporal):
    p12, p13, p23 = (open_rim(i, temporal) for i in range(3))
    partial = eliminate_nonshared(p12, p23, 1, temporal)
    full = eliminate_nonshared(partial, p13, 2, temporal)
    rows = {}
    for (ancestor, group_key), value in full.items():
        g, n2, n3, *ys = group_key
        if n2 != IDENTITY or n3 != IDENTITY:
            raise ValueError("nonshared frame remains open")
        if g[0] > 4*CAP or any(x[0] != y[0] for x, y in zip(ancestor, ys)):
            raise ValueError("unexpected open ancestor/rim/shared degree")
        if value[1]:
            raise ValueError("nonreal coefficient before ancestor evaluation")
        insert(rows.setdefault(ancestor, {}), (*ys, g), value)
    return rows


def mean_row(row, axes, law):
    result = row
    for axis in axes:
        result = average_axis(result, axis, law)
    return result


def gram_row(row, axes, law):
    result = row
    for axis, cap in axes:
        result = gram_axis(result, axis, cap, law)
    return result


def map_rows(rows, function):
    transformed = {}
    for ancestor, row in rows.items():
        result = function(row)
        if result:
            transformed[ancestor] = result
    return transformed


def pair_contract(left, right):
    """Bilinear by matching the already Gram-transformed output row keys."""
    index = {}
    for ancestor, row in left.items():
        for output, value in row.items():
            index.setdefault(output, []).append((ancestor, value))
    pairs = {}
    for other, row in right.items():
        for output, value in row.items():
            for ancestor, a in index.get(output, ()):
                insert(pairs, (ancestor, other), gaussian_mul(a, value))
    return pairs


@cache
def paired_color(a, b):
    """Fuse two original ancestor spins, then transform the fused one to color."""
    result = {}
    for fused, product_weight in multiply_labels(a, b):
        for color, color_weight in color_forward(fused):
            result[color] = result.get(color, F(0)) + product_weight*color_weight
    return tuple((key, value) for key, value in sorted(result.items()) if value)


def extract_invariant(factors):
    for (c1, w1), (c2, w2), (c3, w3) in product(*factors):
        n1, r1, a1 = c1
        n2, r2, a2 = c2
        n3, r3, a3 = c3
        singlet, _ = singlet_vector(r1, r2, r3)
        weight = singlet.get((a1, a2, a3), F(0))
        if weight:
            yield (n1, n2, n3, r1, r2, r3), w1*w2*w3*weight


def linear_fourier(coefficients):
    result = {}
    for ancestor, value in coefficients.items():
        for key, weight in extract_invariant(tuple(color_forward(a) for a in ancestor)):
            insert(result, key, scale(value, weight))
    return result


def paired_fourier(coefficients):
    result = {}
    for (ancestor, other), value in coefficients.items():
        factors = tuple(paired_color(a,b) for a,b in zip(ancestor, other))
        for key, weight in extract_invariant(factors):
            insert(result, key, scale(value, weight))
    return result


def compute_moments(law):
    rows = open_rows(law)
    stats = {"ancestor_rows": len(rows),
             "H_coefficients": sum(map(len, rows.values())),
             "max_H_per_row": max(map(len, rows.values()))}
    all_y = (0, 1, 2)
    y_grams = tuple((axis, CAP) for axis in all_y)
    g_gram = ((3, 4*CAP),)
    full_grams = y_grams + g_gram

    reduced_y = map_rows(rows, lambda row: mean_row(row, all_y, law))
    mean = {ancestor: mean_row(row, (3,), law).get(EMPTY4, Q0)
            for ancestor, row in reduced_y.items()}
    results = {"M": linear_fourier(mean)}
    pairs = pair_contract(reduced_y, map_rows(
        reduced_y, lambda row: gram_row(row, g_gram, law)))
    stats["Z_pair_entries"] = len(pairs)
    results["Z"] = paired_fourier(pairs)
    del pairs, reduced_y

    reduced_g = map_rows(rows, lambda row: mean_row(row, (3,), law))
    pairs = pair_contract(reduced_g, map_rows(
        reduced_g, lambda row: gram_row(row, y_grams, law)))
    stats["U_pair_entries"] = len(pairs)
    results["U"] = paired_fourier(pairs)
    del pairs, reduced_g

    pairs = pair_contract(rows, map_rows(rows, lambda row: gram_row(row, full_grams, law)))
    stats["V_pair_entries"] = len(pairs)
    results["V"] = paired_fourier(pairs)
    del pairs

    compact_rows = map_rows(rows, compact_projection)
    projected = map_rows(compact_rows, expand_projection)
    stats["PH_compact_coefficients"] = sum(map(len, compact_rows.values()))
    stats["PH_expanded_coefficients"] = sum(map(len, projected.values()))
    del rows, compact_rows
    projected_g = map_rows(projected, lambda row: mean_row(row, (3,), law))
    pairs = pair_contract(projected_g, map_rows(
        projected_g, lambda row: gram_row(row, y_grams, law)))
    stats["U0_pair_entries"] = len(pairs)
    results["U0"] = paired_fourier(pairs)
    del pairs, projected_g

    pairs = pair_contract(projected, map_rows(
        projected, lambda row: gram_row(row, full_grams, law)))
    stats["V0_pair_entries"] = len(pairs)
    results["V0"] = paired_fourier(pairs)
    return results, stats


def main(output, stats_path):
    law = coefficients(CAP)
    results, stats = compute_moments(law)
    stats["grid20_coefficients"] = [str(a) for a in law]
    allowed = [degrees+colors for degrees, colors in keys(2*CAP)]
    if len(allowed) != 99 or any(set(row)-set(allowed) for row in results.values()):
        raise ValueError("unexpected Fourier output key")
    if any(max(key[:3]) > CAP for key in results["M"]):
        raise ValueError("linear mean contains a forbidden ancestor degree")
    if not any(max(key[:3]) == 2*CAP for name in MOMENTS[1:] for key in results[name]):
        raise ValueError("no highest ancestor pair spin control")
    with Path(output).open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("j1", "j2", "j3", "R1", "R2", "R3", "moment",
                         "re_num", "re_den", "im_num", "im_den"))
        for key in allowed:
            for name in MOMENTS:
                real, imag = results[name].get(key, Q0)
                writer.writerow((*key, name, real.numerator, real.denominator,
                                 imag.numerator, imag.denominator))
    stats["nonzero_fourier"] = {name: len(results[name]) for name in MOMENTS}
    with Path(stats_path).open("x") as stream:
        json.dump(stats, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("output")
    parser.add_argument("stats")
    args = parser.parse_args()
    main(args.output, args.stats)

#!/usr/bin/env python3
"""Exact block Rayleigh tests on an open Z2 d-dimensional unit cube."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import argparse
import json
import numpy as np


def geometry(dimension):
    vertices = range(1 << dimension)
    edges = [(v, v | (1 << i)) for v in vertices
             for i in range(dimension) if not v & (1 << i)]
    edge_index = {edge: i for i, edge in enumerate(edges)}
    faces = []
    for i, j in combinations(range(dimension), 2):
        for v in vertices:
            if v & ((1 << i) | (1 << j)):
                continue
            a, b = v | (1 << i), v | (1 << j)
            c = a | b
            faces.append((v, i, j, (edge_index[v, a], edge_index[v, b],
                                   edge_index[a, c], edge_index[b, c])))
    return vertices, edges, faces


def cycle_basis(vertices, edges, allowed):
    """Fundamental cycles of an exterior spanning forest in full edge bits."""
    parent = list(vertices)
    adjacency = [[] for _ in vertices]
    chords = []

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    for e in allowed:
        u, v = edges[e]
        a, b = root(u), root(v)
        if a == b:
            chords.append(e)
        else:
            parent[a] = b
            adjacency[u].append((v, e))
            adjacency[v].append((u, e))

    def path(u, target, previous=-1):
        if u == target:
            return 0
        for v, e in adjacency[u]:
            if v != previous:
                suffix = path(v, target, u)
                if suffix is not None:
                    return suffix | (1 << e)
        return None

    return [(1 << e) | path(*edges[e]) for e in chords], chords


def project(mask, chord_edges):
    return sum(((mask >> e) & 1) << i for i, e in enumerate(chord_edges))


def syndrome(states, masks, parity):
    key = np.zeros(states.size, dtype=np.int32)
    for i, mask in enumerate(masks):
        key |= parity[states & mask].astype(np.int32) << i
    return key


def exact_fraction(value):
    return [value.numerator, value.denominator]


def polynomial(row, weights):
    return sum(int(c) * w for c, w in zip(row, weights) if c)


def row_groups(histograms):
    records = np.concatenate(histograms, axis=1)
    rows, multiplicities = np.unique(records, axis=0, return_counts=True)
    return zip(rows, multiplicities)


def sum_face_variance(histogram, weights, faces):
    numerator = Fraction(0)
    for row, multiplicity in row_groups([histogram]):
        weighted = [int(c) * w for c, w in zip(row, weights)]
        mass = sum(weighted)
        if not mass:
            continue
        first = sum((faces - 2*d) * w for d, w in enumerate(weighted))
        second = sum((faces - 2*d)**2 * w for d, w in enumerate(weighted))
        numerator += int(multiplicity) * (second - Fraction(first*first, mass))
    return numerator


def single_face_variance(histogram, negative, weights, degree):
    numerator = Fraction(0)
    for row, multiplicity in row_groups([histogram, negative]):
        mass = polynomial(row[:degree], weights)
        if mass:
            n = polynomial(row[degree:], weights)
            numerator += int(multiplicity) * Fraction(4*n*(mass-n), mass)
    return numerator


def run(dimension, histogram_file=None):
    vertices, edges, faces = geometry(dimension)
    full_cycles, chord_edges = cycle_basis(vertices, edges, range(len(edges)))
    rank = len(chord_edges)
    states = np.arange(1 << rank, dtype=np.int32)
    parity = np.fromiter((i.bit_count() & 1 for i in range(states.size)),
                         dtype=np.uint8, count=states.size)
    face_masks = [project(sum(1 << e for e in face[3]), chord_edges) for face in faces]
    signs = [parity[states & mask] for mask in face_masks]
    defect = np.sum(signs, axis=0, dtype=np.int32)
    per_state_mask = np.zeros(states.size, dtype=np.uint32)
    for i, sign in enumerate(signs):
        per_state_mask |= sign.astype(np.uint32) << i
    assert np.unique(per_state_mask).size == states.size
    degree = len(faces) + 1
    denominators = (1, 2, 4, 10)
    weights = {q: [q ** (len(faces) - d) for d in range(degree)] for q in denominators}
    totals = np.bincount(defect, minlength=degree)
    z = {q: polynomial(totals, weights[q]) for q in denominators}
    face_global_neg = [
        np.bincount(defect[sign != 0], minlength=degree) for sign in signs
    ]
    summed = {q: Fraction(0) for q in denominators}
    single = [{q: Fraction(0) for q in denominators} for _ in faces]
    exterior = []
    # At Haar, the cycle character indexed by the coefficients of the
    # full fundamental cycle basis is a Dirichlet eigenvector. Count blocks
    # touched by each full edge support, with cancellation of repeated edges.
    support = np.zeros(states.size, dtype=np.uint64)
    for i, mask in enumerate(full_cycles):
        support ^= (((states >> i) & 1).astype(np.uint64) * np.uint64(mask))
    touch_count = np.zeros(states.size, dtype=np.uint8)
    for v in vertices:
        block = [e for e, (u, _) in enumerate(edges) if u == v]
        block_mask = sum(1 << e for e in block)
        touch_count += (support & np.uint64(block_mask) != 0)
        if not block:
            exterior.append({"vertex": v, "classes": states.size, "class_size": 1})
            continue
        ext_cycles, _ = cycle_basis(vertices, edges,
                                    [e for e in range(len(edges)) if e not in block])
        masks = [project(mask, chord_edges) for mask in ext_cycles]
        keys = syndrome(states, masks, parity)
        classes = 1 << len(masks)
        class_counts = np.bincount(keys, minlength=classes)
        assert np.all(class_counts == states.size // classes)
        exterior.append({"vertex": v, "classes": classes,
                         "class_size": int(class_counts[0])})
        addr = keys * degree + defect
        hist = np.bincount(addr, minlength=classes*degree).reshape(classes, degree).astype(np.int32)
        if histogram_file is not None:
            histogram_file.write(hist.astype('<u4').tobytes())
        for q in denominators:
            summed[q] += sum_face_variance(hist, weights[q], len(faces))
        for i, face in enumerate(faces):
            if not set(face[3]).intersection(block):
                continue
            neg = np.bincount(addr[signs[i] != 0], minlength=classes*degree)
            neg = neg.reshape(classes, degree).astype(np.int32)
            if histogram_file is not None:
                histogram_file.write(neg.astype('<u4').tobytes())
            for q in denominators:
                single[i][q] += single_face_variance(hist, neg, weights[q], degree)

    series = []
    for q in denominators:
        row = [int(c)*w for c, w in zip(totals, weights[q])]
        first = sum((len(faces)-2*d)*w for d, w in enumerate(row))
        second = sum((len(faces)-2*d)**2*w for d, w in enumerate(row))
        total_var = second - Fraction(first*first, z[q])
        face_ratios = []
        for i, neg in enumerate(face_global_neg):
            mass_neg = polynomial(neg, weights[q])
            var = Fraction(4*mass_neg*(z[q]-mass_neg), z[q])
            face_ratios.append(exact_fraction(single[i][q] / var))
        for i, a in enumerate(faces):
            for j, b in enumerate(faces):
                if a[0].bit_count() == b[0].bit_count():
                    assert face_ratios[i] == face_ratios[j]
        total_ratio = summed[q] / total_var
        if q == 1:
            assert total_ratio == 3 and all(row == [3, 1] for row in face_ratios)
        series.append({"r": [1,q], "Z_integer": z[q],
                       "sum_face_ratio": exact_fraction(total_ratio),
                       "face_ratios": face_ratios,
                       "sum_decimal": float(total_ratio)})
    assert np.min(touch_count[1:]) == 3
    return {"dimension": dimension, "vertices": len(vertices), "edges": len(edges),
            "faces": len(faces), "states": states.size, "chord_rank": rank,
            "haar_spectrum": np.bincount(touch_count).tolist(),
            "energy_histogram": totals.tolist(), "exterior": exterior, "weights": series}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dimension", type=int, choices=(2, 3, 4))
    parser.add_argument('--hist-output')
    args = parser.parse_args()
    if args.hist_output:
        with open(args.hist_output, 'wb') as file:
            result = run(args.dimension, file)
    else:
        result = run(args.dimension)
    print(json.dumps(result, sort_keys=True))

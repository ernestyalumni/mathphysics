"""Exact diagonal weighting of a fixed R534 Laurent residual."""

from fractions import Fraction as Q
from pathlib import Path
import json
import sys

import numpy as np

import verify_independent as independent
import verify_primary as primary


def exact_weighted_primary(matrices, weights, denominator, order):
    rows = [0]*len(weights)
    for offset, block in matrices.items():
        r = offset[0]
        multiplier = (1, abs(r), abs(r*(r-1)//2))[order]
        if multiplier:
            for i, row in enumerate(block):
                rows[i] += multiplier*sum(abs(int(value))*w for value, w in zip(row, weights) if value)
    return max(Q(row, denominator*w) for row, w in zip(rows, weights))


def exact_weighted_independent(matrices, weights, denominator):
    dim = len(weights)
    rows = [[0]*dim for _ in range(3)]
    for (r, _, _, _), values in matrices.items():
        for index, value in enumerate(values):
            if value:
                i, j = divmod(index, dim)
                for degree, factor in enumerate((1, r, r*(r-1)//2)):
                    rows[degree][i] += abs(value*factor)*weights[j]
    return [max(Q(total, denominator*w) for total, w in zip(row, weights))
            for row in rows]


def weight_candidate(matrices, scale):
    blocks = iter(matrices.values())
    nonnegative = np.abs(next(blocks)).astype(np.float64)/scale
    for block in blocks:
        nonnegative += np.abs(block)/scale
    vec = np.ones(len(nonnegative), dtype=np.float64)
    for _ in range(80):
        vec = vec + nonnegative @ vec
        vec /= np.min(vec)
    if not np.all(np.isfinite(vec)):
        raise ArithmeticError("numerical weight candidate is nonfinite")
    weights = [round(float(value)*2**20) for value in vec]
    if min(weights) <= 0:
        raise ArithmeticError("weights must be strictly positive")
    return weights


def report(path):
    dim, bits, d, p = primary.load(path)
    scale = 2**bits
    e_primary = primary.residual(d, p, dim, bits)
    weights = weight_candidate(e_primary, scale)
    first = [exact_weighted_primary(e_primary, weights, scale, j) for j in range(3)]
    with Path(path).open(encoding="utf-8") as stream:
        raw = json.load(stream)
    dim2, expected = independent.independent_flat_matrix()
    if dim2 != dim or expected != independent.unpack(raw["D"], dim):
        raise ArithmeticError("independent geometry differs")
    e_secondary = independent.residual(expected, independent.unpack(raw["P"], dim), dim, scale)
    second = exact_weighted_independent(e_secondary, weights, scale)
    if first != second:
        raise ArithmeticError("independent weighted residual constants differ")
    return {
        "receipt": Path(path).name, "weights": weights, "radii": [str(x) for x in first],
        "stop_go": "GO" if first[0] < 1 else "STOP",
    }


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_weighted.py RECEIPT")
    print(json.dumps(report(sys.argv[1]), sort_keys=True))

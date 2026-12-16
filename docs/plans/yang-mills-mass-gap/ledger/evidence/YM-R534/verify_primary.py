"""Exact integer Laurent residual and raw norm numerators."""

from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

import numpy as np

from geometry import add, hessian, row_matrices, zero


def norm_rows(matrices, jet_order, dim):
    rows = [0]*dim
    cols = [0]*dim
    for shift, block in matrices.items():
        r = shift[0]
        weight = (1, abs(r), abs(r*(r-1)//2))[jet_order]
        if not weight:
            continue
        absolute = np.abs(block)
        for i, entry in enumerate(np.sum(absolute, axis=1, dtype=np.int64)):
            rows[i] += weight*int(entry)
        for i, entry in enumerate(np.sum(absolute, axis=0, dtype=np.int64)):
            cols[i] += weight*int(entry)
    return max(max(rows), max(cols))


def residual(d, p, dim, bits):
    biggest_p = max(max(abs(int(v)) for v in a.flat) for a in p.values())
    absolute_d_rows = sum(max(sum(abs(int(v)) for v in row) for row in a) for a in d.values())
    ceiling_per_entry = 2**bits + biggest_p*absolute_d_rows
    if ceiling_per_entry*dim >= 2**63:
        raise ArithmeticError("integer range too small for this exact residual")
    result = defaultdict(lambda: np.zeros((dim, dim), dtype=np.int64))
    for r, a in d.items():
        for s, b in p.items():
            result[add(r, s)] -= a @ b
    diag = result[zero(4)]
    diag[np.diag_indices(dim)] += 2**bits
    return dict(result)


def load(path):
    raw = json.loads(Path(path).read_text(encoding="utf-8"))
    dim, bits = raw["dim"], raw["bits"]
    if dim != 45 or bits != 44:
        raise ValueError("receipt has unexpected dimension or dyadic grid")
    d, p = row_matrices(raw["D"], dim), row_matrices(raw["P"], dim)
    _, _, expected = hessian(4)
    if d.keys() != expected.keys() or any(not np.array_equal(d[r], expected[r]) for r in d):
        raise ArithmeticError("receipt D disagrees with regenerated exact Hessian")
    return dim, bits, d, p


def certify(path):
    dim, bits, d, p = load(path)
    result = residual(d, p, dim, bits)
    numerator = [norm_rows(result, j, dim) for j in range(3)]
    r0, r1, r2 = [str(Q(value, 2**bits)) for value in numerator]
    return {
        "receipt": Path(path).name, "dim": dim, "bits": bits,
        "numerators": numerator, "rational": [r0, r1, r2],
        "stop_go": "GO" if numerator[0] < 2**bits else "STOP",
        "residual_blocks": len(result), "candidate_blocks": len(p),
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: verify_primary.py RECEIPT [RECEIPT ...]")
    for path in sys.argv[1:]:
        print(json.dumps(certify(path), sort_keys=True), flush=True)

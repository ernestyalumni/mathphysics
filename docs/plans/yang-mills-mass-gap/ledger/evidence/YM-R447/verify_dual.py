#!/usr/bin/env python3
"""Check the finite dual twist identity from the registered R447 supplement."""

from itertools import product
from pathlib import Path
import sys


CASES = ("A", "B", "Z")
PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
SHAPES = sorted({tuple(sorted(shape)) for shape in product((1, 2), repeat=4)})
KEYS = [(case, shape, mask) for case in CASES for shape in SHAPES for mask in range(64)]


def read_rows(filename, allow_zero):
    rows = {}
    for raw in Path(filename).read_text().splitlines():
        case, a, b, c, d, mask, value = raw.split()
        key = (case, tuple(int(x) for x in (a, b, c, d)), int(mask))
        if key in rows:
            raise ValueError(f"duplicate row {key}")
        number = int(value)
        if number < 0 or (not allow_zero and number == 0):
            raise ValueError(f"out-of-domain partition {key}")
        rows[key] = number
    if list(rows) != KEYS:
        raise ValueError("input keys or order differ from the registration")
    return rows


def complement(mask):
    output = 0
    for bit, pair in enumerate(PLANES):
        if mask >> bit & 1:
            other = tuple(axis for axis in range(4) if axis not in pair)
            output |= 1 << PLANES.index(other)
    return output


def fourier(rows, case, shape, mode):
    return sum((-1) ** ((mode & twist).bit_count() % 2) * rows[case, shape, twist]
               for twist in range(64))


def main(primary_file, dual_file):
    primal = read_rows(primary_file, allow_zero=False)
    dual = read_rows(dual_file, allow_zero=True)
    total = 0
    for case, shape, mode in KEYS:
        volume = shape[0] * shape[1] * shape[2] * shape[3]
        numerator = fourier(primal, case, shape, mode) * (1 << (3 * volume + 3))
        if numerator != 64 * dual[case, shape, complement(mode)]:
            raise ValueError(f"duality mismatch {(case, shape, mode)}")
        total += 1
    for case in ("A", "B"):
        shape = (1, 1, 2, 2)
        if dual[case, shape, 1] == dual[case, shape, complement(1)]:
            raise ValueError(f"unmapped-plane mutant survived in {case}")
    print(f"dual identities matched {total}; unmapped-plane controls rejected 2")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: verify_dual.py PRIMARY_ROWS DUAL_ROWS")
    main(*sys.argv[1:])

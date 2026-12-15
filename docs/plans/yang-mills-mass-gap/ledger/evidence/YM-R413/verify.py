"""Check and seal exact gauge transfer fixture outputs from independent engines."""
import csv
import math
from fractions import Fraction
from pathlib import Path
import sys

PRIMES = (167772161, 469762049, 754974721, 998244353, 1000000007,
          1000000009, 1004535809, 1224736769, 2013265921)
FIXTURES = ((1, 1, 1, 1), (1, 1, 1, 2), (3, 4, 0, 1), (1, 2, 1, 4),
            (1, 4, 3, 4), (3, 4, 1, 2), (1, 2, 1, 1))
SHAPE = [(i, p, h) for i in range(len(FIXTURES)) for p in PRIMES for h in range(8)]
PRODUCT = math.prod(PRIMES)
MULTIPLIERS = [PRODUCT // p * pow(PRODUCT // p, -1, p) for p in PRIMES]


def read_rows(filename):
    with Path(filename).open(encoding="ascii", newline="") as source:
        rows = [tuple(map(int, row)) for row in csv.reader(source)]
    if len(rows) != len(SHAPE):
        raise ValueError(f"expected {len(SHAPE)} rows, received {len(rows)}")
    for expected, row in zip(SHAPE, rows):
        if len(row) != 6 or row[:3] != expected:
            raise ValueError(f"wrong row shape or key at {expected}")
        if any(not 0 <= z < expected[1] for z in row[3:]):
            raise ValueError(f"invalid modulus residue at {expected}")
    return rows


def compare(expected, actual):
    for a, b in zip(expected, actual, strict=True):
        if a != b:
            raise ValueError(f"trace residue mismatch at {a[:3]}")


def traces(rows, fixture, flux):
    first = fixture * len(PRIMES) * 8 + flux
    packed = (row[3:] for row in rows[first:first + 8 * len(PRIMES):8])
    return tuple(sum(r * m for r, m in zip(column, MULTIPLIERS)) % PRODUCT
                 for column in zip(*packed))


def report(rows):
    if PRODUCT <= 512 * (28 ** 12) ** 4:
        raise ValueError("CRT product is too small")
    for i, (a_s, b_s, a_t, b_t) in enumerate(FIXTURES):
        sector = [traces(rows, i, h) for h in range(8)]
        upper = b_s ** 12 * (a_t + b_t) ** 12
        for values in sector:
            if any(z > 64 * upper ** n for n, z in zip((1, 2, 4), values)):
                raise ValueError(f"trace exceeds the row bound for fixture {i}")
        z1, z2, z4 = map(sum, zip(*sector))
        scale = 4096 * (b_s * b_t) ** 12
        if a_t == b_t and (any(z[0] for z in sector[1:])
                           or z1 * z1 != z2 or z2 * z2 != z4):
            raise ValueError(f"rank-one control failed at fixture {i}")
        if a_t == 0 and len(set(sector)) != 1:
            raise ValueError(f"flat-sector control failed at fixture {i}")
        if i == 1 and (Fraction(z1, scale), Fraction(z2, scale ** 2)) != (
                Fraction(353, 2048), Fraction(885100625, 2 ** 39)):
            raise ValueError("hand control failed at fixture 1")
        purity = Fraction(z4, z2 ** 2)
        if not 0 < purity <= 1:
            raise ValueError(f"purity out of range at fixture {i}")
        print(f"case {i}: u={Fraction(a_s, b_s)} v={Fraction(a_t, b_t)} "
              f"purity={float(purity):.12f} nonzero sectors={sum(z[0] > 0 for z in sector)}")


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: verify.py FOURIER.csv DESKTOP.csv LAPTOP.csv")
    canonical, first, second = map(read_rows, sys.argv[1:])
    compare(canonical, first)
    compare(canonical, second)
    if Path(sys.argv[2]).read_bytes() != Path(sys.argv[3]).read_bytes():
        raise ValueError("device outputs differ byte-for-byte")
    report(canonical)
    print(f"PASS {len(SHAPE)} rows, {len(SHAPE) * 3} trace residues per device")


if __name__ == "__main__":
    main()

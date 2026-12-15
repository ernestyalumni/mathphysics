#!/usr/bin/env python3
"""Strict comparison and exact normalization for the registered R435 fixtures."""

from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
import sys


PRIMES = (
    998244353, 1004535809, 469762049, 167772161, 754974721, 1224736769,
    2013265921, 1811939329, 2113929217, 1000000007, 1000000009,
)
GEOMETRIES = ("two-site", "cube")
COUPLINGS = ("free", "interacting")
SECTORS = range(8)
SECTOR_KEYS = tuple(product(GEOMETRIES, COUPLINGS, SECTORS))
KEYS = tuple((*key, p) for key in SECTOR_KEYS for p in PRIMES)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prime(p):
    return p > 2 and p % 2 and all(p % d for d in range(3, isqrt(p) + 1, 2))


def read_modular(path):
    rows = []
    with Path(path).open() as handle:
        for line in handle:
            kind, geometry, coupling, sector, prime_, *fields = line.split()
            require(kind == "sector" and len(fields) == 6, "unexpected modular schema")
            sector, prime_ = int(sector), int(prime_)
            dims, *traces = map(int, fields)
            require(all(0 <= x < prime_ for x in traces), "noncanonical residue")
            rows.append(((geometry, coupling, sector, prime_), (dims, *traces)))
    require(tuple(key for key, _ in rows) == KEYS, "missing or disordered modular row")
    return rows


def read_integer(path):
    table = {}
    with Path(path).open() as handle:
        for line in handle:
            kind, g, c, sector, mode, *fields = line.split()
            require(kind == "sector" and mode == "integer" and len(fields) == 6,
                    "unexpected integer schema")
            key = (g, c, int(sector))
            require(key not in table, "duplicate integer row")
            table[key] = tuple(map(int, fields))
    require(tuple(table) == SECTOR_KEYS, "missing or disordered integer row")
    return table


def crt(residues):
    result, context = 0, 1
    for r, p in zip(residues, PRIMES):
        result += context * ((r - result) * pow(context, -1, p) % p)
        context *= p
    return result


def same(expected, actual):
    require(len(expected) == len(actual), "missing row")
    for (expected_key, expected_values), (actual_key, actual_values) in zip(expected, actual):
        require(expected_key == actual_key, f"wrong key: {actual_key}")
        require(expected_values == actual_values, f"residue mismatch at {actual_key}")


def decisions(key, values):
    g, c, _ = key
    dims, z1, z2, retained, rejected, marked = values
    want_dimension = 4 if g == "two-site" else 16384
    scale_bits = 18 if g == "two-site" else 72
    require(dims == want_dimension, f"sector dimension at {key}")
    require(0 < z1 <= dims * 2 ** scale_bits, f"first trace at {key}")
    require(0 < z2 <= dims * 2 ** (2 * scale_bits), f"second trace at {key}")
    require(0 <= retained <= z2 and 0 < rejected <= z2, f"patch traces at {key}")
    require((marked == 0) if c == "free" else (0 < marked <= z2), f"marked trace at {key}")
    eps0 = Fraction(rejected, z2)
    eps_plus = (1 - Fraction(marked, z2)) / 2
    fraction = Fraction(retained, z2)
    require((1 - eps0) ** 2 <= fraction, f"thermal rejection bound at {key}")
    loss = 1 - (1 - eps0) / 2
    bound = (1 - loss) ** 2
    require(bound <= fraction / 4, f"overlapping trace certificate at {key}")
    combined = eps0 + eps_plus
    if combined <= 1:
        require(loss <= 4 * combined / (1 + combined) ** 2, f"overlapping union at {key}")


def validate_control(table):
    z1 = sum(table["two-site", "interacting", sector][1] for sector in SECTORS)
    z2 = sum(table["two-site", "interacting", sector][2] for sector in SECTORS)
    require(Fraction(z1, 2 ** 18) == Fraction(10125, 4096), "R432 first trace")
    require(Fraction(z2, 2 ** 36) == Fraction(10053137, 16777216), "R432 second trace")
    # The unprojected traces do not depend on which axes carry the selected charge.
    for g in GEOMETRIES:
        for c in COUPLINGS:
            if g != "cube":
                continue
            for s in SECTORS:
                for t in SECTORS:
                    if s.bit_count() == t.bit_count():
                        require(table[g, c, s][1:3] == table[g, c, t][1:3],
                                "cube permutation of full absolute traces")


def negative_controls(rows):
    missing = [row for row in rows if row[0][2] != 5]
    key, fields = rows[17]
    changed = list(fields)
    changed[-1] = (changed[-1] + 1) % key[-1]
    altered = rows[:17] + [(key, tuple(changed))] + rows[18:]
    for mutant in (missing, altered):
        try:
            same(rows, mutant)
        except ValueError:
            continue
        raise ValueError("comparison accepted the mutant")


def main(cpu_modular_path, cpu_integer_path, *gpu_paths):
    require(len(set(PRIMES)) == len(PRIMES) and all(prime(p) for p in PRIMES),
            "invalid registered primes")
    require(prod(PRIMES) > 2 ** 305, "insufficient reconstruction width")
    cpu = read_modular(cpu_modular_path)
    integer = read_integer(cpu_integer_path)
    for path in gpu_paths:
        same(cpu, read_modular(path))
    rows = dict(cpu)
    for key in SECTOR_KEYS:
        group = [rows[(*key, p)] for p in PRIMES]
        require(all(v[0] == integer[key][0] for v in group), f"dimension mismatch at {key}")
        for pos in range(1, 6):
            require(crt([value[pos] for value in group]) == integer[key][pos],
                    f"CRT disagreement at {key}")
        decisions(key, integer[key])
    validate_control(integer)
    negative_controls(cpu)
    print(f"352 residue rows per reader; {len(gpu_paths)} GPU outputs compared")
    print("32 exact center-sector blocks passed all registered Stage I decisions")
    print("Missing-sector and changed-residue controls rejected")


if __name__ == "__main__":
    main(*sys.argv[1:])

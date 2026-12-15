#!/usr/bin/env python3
"""Exact fourth-trace cross-check for the original and dual GPU readers."""

from fractions import Fraction
from pathlib import Path
import sys

from verify import PRIMES, crt, read_integer, require


KEYS = tuple((sector, p) for sector in range(8) for p in PRIMES)


def read_fourth(path):
    rows = {}
    with Path(path).open() as handle:
        for line in handle:
            kind, geometry, coupling, sector, prime, full, retained = line.split()
            require((kind, geometry, coupling) == ("fourth", "cube", "interacting"),
                    "fourth-period schema")
            key = int(sector), int(prime)
            values = int(full), int(retained)
            require(all(0 <= value < key[1] for value in values), "noncanonical residue")
            require(key not in rows, "duplicate fourth row")
            rows[key] = values
    require(tuple(rows) == KEYS, "missing or disordered fourth row")
    return rows


def read_pilot(path):
    rows = {}
    with Path(path).open() as handle:
        for line in handle:
            kind, geometry, coupling, sector, prime, difference, full, retained = line.split()
            require((kind, geometry, coupling, difference) ==
                    ("sample", "cube", "interacting", "all"), "pilot schema")
            key = int(sector), int(prime)
            require(key not in rows, "duplicate pilot row")
            rows[key] = int(full), int(retained)
    require(tuple(rows) == tuple((s, PRIMES[0]) for s in range(8)), "missing pilot row")
    return rows


def agree(primary, secondary):
    require(tuple(primary) == tuple(secondary), "fourth-trace row keys differ")
    for key, values in primary.items():
        require(secondary[key] == values, f"dual reduction disagrees at {key}")


def negative_controls(rows):
    changed = dict(rows)
    key = next(iter(changed))
    full, keep = changed[key]
    changed[key] = (full + 1) % key[1], keep
    missing = {k: v for k, v in rows.items() if k[0] != 4}
    wrongly_scaled = {k: tuple(x * 2 ** 56 % k[1] for x in v) for k, v in rows.items()}
    for mutant in (changed, missing, wrongly_scaled):
        try:
            agree(rows, mutant)
        except ValueError:
            continue
        raise ValueError("fourth-trace comparison accepted a mutant")


def main(orbit_path, dual_path, pilot_path, stage1_path):
    orbit = read_fourth(orbit_path)
    dual = read_fourth(dual_path)
    agree(orbit, dual)
    for key, values in read_pilot(pilot_path).items():
        require(orbit[key] == values, f"first-prime pilot changed at {key}")
    negative_controls(orbit)
    integers = []
    for s in range(8):
        full = crt([orbit[s, p][0] for p in PRIMES])
        keep = crt([orbit[s, p][1] for p in PRIMES])
        require(0 < full <= 2 ** 302 and 0 <= keep <= full, "fourth trace size")
        integers.append((full, keep))
    for s, (full, _) in enumerate(integers):
        for t, (other, _) in enumerate(integers):
            if s.bit_count() == t.bit_count():
                require(full == other, "uncompressed cube symmetry")
    stage1 = read_integer(stage1_path)
    second = [stage1["cube", "interacting", s] for s in range(8)]
    z2, z2_keep, reject = (sum(row[index] for row in second) for index in (2, 3, 4))
    z4, z4_keep = (sum(row[index] for row in integers) for index in (0, 1))
    p_full = Fraction(z4, z2 ** 2)
    p_keep = Fraction(z4_keep, z2_keep ** 2)
    eps = Fraction(reject, z2)
    bound = (1 - eps) ** 4 * p_keep
    require(0 < p_keep <= 1 and 0 < p_full <= 1, "normalized purities")
    require(bound <= p_full, "phase-II thermal-projection purity certificate")
    for name, value in (
        ("full_purity", p_full),
        ("retained_purity", p_keep),
        ("sufficient_lower", bound),
        ("retained_fourth_fraction", Fraction(z4_keep, z4)),
    ):
        print(f"{name}={value} approximately {float(value):.12f}")
    print("88 matching fourth rows, first-prime pilot, and three rejected mutants")


if __name__ == "__main__":
    main(*sys.argv[1:])

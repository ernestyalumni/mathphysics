#!/usr/bin/env python3
"""Exact preregistered R437b pilot gate and production CRT reduction."""

import argparse
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "YM-R435"))
from verify import PRIMES as BASE_PRIMES, crt as base_crt  # noqa: E402
from verify_fourth import read_fourth  # noqa: E402

PRIMES = (*BASE_PRIMES, 1000000033, 1000000087, 1000000093)
SCALE = {"empty": 1, "even": 2, "fit": 7141888}
SECTORS = range(8)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_primes():
    require(len(PRIMES) == len(set(PRIMES)) == 14, "duplicate or missing prime")
    for p in PRIMES:
        require(p % 2 == 1 and p < 2 ** 31, "unexpected modulus size")
        require(all(p % d for d in range(3, isqrt(p) + 1, 2)), f"composite modulus {p}")
    require(prod(PRIMES) > 2 ** 397, "CRT modulus product is too small")


def parse_rows(path, pilot):
    primes = PRIMES[:1] if pilot else PRIMES
    projections = ("empty", "even", "fit") if pilot else ("even", "fit")
    keys = [(s, tag, p) for s in SECTORS for tag in projections for p in primes]
    rows = {}
    for line in path.read_text(encoding="ascii").splitlines():
        kind, geom, coupling, s, tag, p, value = line.split()
        require((kind, geom, coupling) == ("patch4", "cube", "interacting"), "schema mismatch")
        key = int(s), tag, int(p)
        require(key not in rows and 0 <= int(value) < key[2], "duplicate or invalid residue")
        rows[key] = int(value)
    require(list(rows) == keys, f"wrong number or order of rows in {path.name}")
    return rows


def compare(primary, independent):
    require(len(primary) == len(independent), "independent table size changed")
    for key, value in primary.items():
        require(independent.get(key) == value, f"independent streams disagree at {key}")


def reconstruct(residues):
    result, modulus = 0, 1
    for p, r in zip(PRIMES, residues):
        correction = ((r - result) * pow(modulus, -1, p)) % p
        result += modulus * correction
        modulus *= p
    return result


def check_pilot(primary, independent, baseline):
    compare(primary, independent)
    p = PRIMES[0]
    for s in SECTORS:
        require(primary[s, "empty", p] == baseline[s, p][1], f"empty baseline changed in {s}")


def read_second(path):
    totals = {tag: Fraction(0) for tag in ("full", "empty", "even", "fit")}
    sector_traces = {}
    singles = {}
    for line in path.read_text(encoding="ascii").splitlines():
        match line.split():
            case ["trace", "interacting", s, full, empty, even, fit]:
                require(int(s) not in sector_traces, "duplicate R437 trace row")
                sector_traces[int(s)] = dict(
                    zip(totals, (Fraction(v) for v in (full, empty, even, fit)))
                )
            case ["retention", "interacting", even, fit]:
                require(not singles, "duplicate R437 retention row")
                singles = {"even": Fraction(even), "fit": Fraction(fit)}
    require(list(sector_traces) == list(SECTORS) and singles, "incomplete R437 second traces")
    for record in sector_traces.values():
        for tag, value in record.items():
            totals[tag] += value
    require(all(0 < value <= 1 for value in singles.values()), "invalid thermal retention")
    return totals, singles


def report(primary, baseline, pilot, old_second):
    p0 = PRIMES[0]
    totals = {tag: Fraction(0) for tag in ("full", "empty", "even", "fit")}
    for s in SECTORS:
        full = base_crt([baseline[s, p][0] for p in BASE_PRIMES])
        empty = base_crt([baseline[s, p][1] for p in BASE_PRIMES])
        require(0 < empty <= full < 2 ** 305, f"bad original fourth-period trace in sector {s}")
        totals["full"] += full
        totals["empty"] += empty
        for tag in ("even", "fit"):
            require(primary[s, tag, p0] == pilot[s, tag, p0], f"pilot changed in {s}, {tag}")
            integer = reconstruct([primary[s, tag, p] for p in PRIMES])
            fourth = Fraction(integer, SCALE[tag] ** 4)
            require(0 < fourth <= full and integer < 2 ** 397, f"invalid trace in {s}, {tag}")
            totals[tag] += fourth
            print("sector", s, tag, fourth, sep="\t")
    second, single = read_second(old_second)
    full_purity = totals["full"] / second["full"] ** 2
    require(0 < full_purity <= 1, "invalid baseline purity")
    print("full_purity", full_purity, sep="\t")
    certificates = {}
    for tag in ("empty", "even", "fit"):
        fraction = totals[tag] / totals["full"]
        compressed_purity = totals[tag] / second[tag] ** 2
        known_denominator = totals[tag] / second["full"] ** 2
        require(0 < compressed_purity <= 1 and 0 < known_denominator <= full_purity,
                "invalid retained purity or denominator")
        thermal = single[tag] ** 4 * compressed_purity if tag in single else None
        require(thermal is None or 0 < thermal <= known_denominator,
                "invalid one-sided thermal certificate")
        certificates[tag] = thermal
        print("total", tag, fraction, compressed_purity, known_denominator, thermal, sep="\t")
    predictions = {
        "fit_gt_even_gt_empty_fourth": totals["fit"] > totals["even"] > totals["empty"],
        "fit_gt_even_thermal_certificate": certificates["fit"] > certificates["even"],
    }
    for name, outcome in predictions.items():
        print("prediction", name, "pass" if outcome else "fail", sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--primary-pilot", type=Path, required=True)
    parser.add_argument("--independent-pilot", type=Path, required=True)
    parser.add_argument("--primary-full", type=Path)
    parser.add_argument("--independent-full", type=Path)
    parser.add_argument("--second", type=Path)
    args = parser.parse_args()
    check_primes()
    baseline = read_fourth(args.baseline)
    pilot = parse_rows(args.primary_pilot, pilot=True)
    check_pilot(pilot, parse_rows(args.independent_pilot, pilot=True), baseline)
    print("pilot", "24 exact matched records including eight R435 empty checks", sep="\t")
    full_inputs = (args.primary_full, args.independent_full, args.second)
    if any(full_inputs):
        require(all(full_inputs), "production needs both streams and the R437 second traces")
        primary = parse_rows(args.primary_full, pilot=False)
        compare(primary, parse_rows(args.independent_full, pilot=False))
        report(primary, baseline, pilot, args.second)
        print("production", "224 exact matched records", sep="\t")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""R444 exact marked trace matching and one-sided certificate reduction."""

import argparse
from fractions import Fraction
from pathlib import Path
import sys

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "YM-R435"))
from verify import PRIMES as BASE, crt as base_crt  # noqa: E402
from verify_fourth import read_fourth  # noqa: E402

# The complete R437b verifier uses the same CRT and reconstruction schema.
sys.path.insert(0, str(base / "YM-R437b"))
from importlib.util import module_from_spec, spec_from_file_location  # noqa: E402

spec = spec_from_file_location("r437b_reference", base / "YM-R437b" / "verify.py")
reference = module_from_spec(spec)
spec.loader.exec_module(reference)
PRIMES = reference.PRIMES
SCALE = reference.SCALE


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact_rows(path, pilot):
    modes = ("empty", "even", "fit") if pilot else ("even", "fit")
    primes = PRIMES[:1] if pilot else PRIMES
    keys = [(s, mode, p) for s in range(8) for mode in modes for p in primes]
    out = {}
    for line in path.read_text().splitlines():
        tag, s, mode, prime, value = line.split()
        p, v = int(prime), int(value)
        key = (int(s), mode, p)
        require(tag == "MARK4" and key not in out and 0 <= v < p, f"invalid marked row {key}")
        out[key] = v
    require(list(out) == keys, "missing or disordered Mark4 rows")
    return out


def same(a, b):
    require(tuple(a) == tuple(b), "marked keys differ")
    for key in a:
        require(a[key] == b[key], f"independent mismatch at {key}")


def reduction(production, pilot, fourth, full, second_file):
    baseline = read_fourth(full)
    bare2, retention = reference.read_second(second_file)
    bare4 = freeze_full_fourth(baseline)
    known_compressed = reference.parse_rows(fourth, pilot=False)
    old, marked = {}, {}
    for s in range(8):
        for mode in ("even", "fit"):
            require(production[s, mode, PRIMES[0]] == pilot[s, mode, PRIMES[0]],
                    "first-prime marked result changed")
            b4 = Fraction(reference.reconstruct([known_compressed[s, mode, p] for p in PRIMES]),
                          SCALE[mode] ** 4)
            tangent_scaled = reference.reconstruct([production[s, mode, p] for p in PRIMES])
            require(tangent_scaled < SCALE[mode] ** 3 * 2 ** 305, "tangent outside CRT bound")
            tangent = Fraction(tangent_scaled, SCALE[mode] ** 3)
            corrected = 4 * tangent - 3 * b4
            require(0 < b4 <= tangent <= corrected <= bare4[s], f"convexity bound at {s} {mode}")
            old[mode] = old.get(mode, Fraction(0)) + b4
            marked[mode] = marked.get(mode, Fraction(0)) + tangent
            print("sector", s, mode, b4, tangent, corrected, sep="\t")
    total = sum(bare4)
    actual_purity = total / bare2["full"] ** 2
    for mode in ("even", "fit"):
        numerator = 4 * marked[mode] - 3 * old[mode]
        known_denominator = numerator / bare2["full"] ** 2
        old_retention = retention[mode] ** 4 * old[mode] / bare2[mode] ** 2
        improved = retention[mode] ** 4 * numerator / bare2[mode] ** 2
        require(0 < old_retention < improved <= known_denominator <= actual_purity,
                f"registered strict gain or exact bound failed for {mode}")
        print("total", mode, old_retention, improved, known_denominator, actual_purity, sep="\t")


def freeze_full_fourth(baseline):
    return [base_crt([baseline[s, p][0] for p in BASE]) for s in range(8)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", nargs=2, required=True, type=Path)
    parser.add_argument("--production", nargs=2, type=Path)
    parser.add_argument("--reference-compressed", type=Path)
    parser.add_argument("--reference-full", type=Path)
    parser.add_argument("--reference-second", type=Path)
    args = parser.parse_args()
    reference.check_primes()
    pilot = exact_rows(args.pilot[0], pilot=True)
    same(pilot, exact_rows(args.pilot[1], pilot=True))
    print("pilot\t24 matched records")
    if args.production:
        require(all((args.reference_compressed, args.reference_full, args.reference_second)),
                "production needs each frozen comparison")
        full = exact_rows(args.production[0], pilot=False)
        same(full, exact_rows(args.production[1], pilot=False))
        reduction(full, pilot, args.reference_compressed, args.reference_full, args.reference_second)
        print("production\t224 matched records")


if __name__ == "__main__":
    main()

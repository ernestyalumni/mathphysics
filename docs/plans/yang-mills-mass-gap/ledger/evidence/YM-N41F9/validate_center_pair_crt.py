#!/usr/bin/env python3
"""Manufactured stripe/combined-inventory controls; no physical data or CUDA."""
import argparse
import math
import struct
from fractions import Fraction
from pathlib import Path

import cap2_center_pair_preflight as pf
from cap2_center_pair_production import inventory, validate_combined, SCHEMA, pack_prime
from decode_center_pair_crt import STRIPE, prefix_schedule, reconstruct_stripe


def expect_failure(operation, name):
    try:
        operation()
    except ValueError:
        return
    raise ValueError("expected failure: " + name)


def stripe(output):
    primes = [101, 103, 107]
    d = 12
    values = [0, 1, -1, 11, -11, 500000, -500000]
    signed = [values[i % len(values)] for i in range(STRIPE+3)]
    schedule, modulus = prefix_schedule(primes, d)
    pf.require(modulus == math.prod(primes) and modulus > 2*500000, "test range")
    paths = []
    for prime in primes:
        path = output/f"{prime}.bin"
        inverse = pow(d, -1, prime)
        with path.open("xb") as stream:
            for value in signed:
                stream.write(struct.pack("<II", value*inverse % prime, 0))
        paths.append(path)

    got = reconstruct_stripe(paths, schedule, 0, STRIPE, modulus)
    got += reconstruct_stripe(paths, schedule, STRIPE, 3, modulus)
    pf.require(got == signed, "signed stripe reconstruction mismatch")

    # Independent malformed copies preserve the three correct fixture files.
    bad = output/"bad.bin"
    data = bytearray(paths[0].read_bytes())
    data[4] = 1
    bad.write_bytes(data)
    expect_failure(lambda: reconstruct_stripe([bad, *paths[1:]], schedule, 0, 1, modulus),
                   "nonzero imaginary raw residue")
    short = output/"short.bin"
    short.write_bytes(b"")
    expect_failure(lambda: reconstruct_stripe([short, *paths[1:]], schedule, 0, 1, modulus),
                   "short stripe")
    return {"slots": len(got), "stride": STRIPE, "signed_extremes": [-500000, 500000],
            "short_and_nonreal_rejected": True}


def packing():
    # Exact globally cleared synthetic records in physical index layout,
    # without reading any physical coefficient or structural plan.
    def hflat(a, b, c, d):
        return ((a*14+b)*14+c)*285+d
    h = [(0, hflat(0, 0, 0, 0), 2), (0, hflat(0, 0, 0, 1), -3),
         (0, hflat(1, 0, 0, 0), 4), (0, hflat(2, 3, 0, 0), 7),
         (1, hflat(0, 0, 0, 0), 2), (1, hflat(0, 0, 0, 1), 3)]
    ph = [(0, 0, 11), (0, 1, -13)]
    exact_maps = {"my": {(0, 0): 5, (1, 0): -1}, "mg": {(0, 0): 3, (1, 0): -2}}
    expected = {
        ("V", (0, 0, 0, 0)): {0: {0: 2, 1: -3, hflat(1, 0, 0, 0): 4},
                                 1: {0: 2, 1: 3}},
        ("V", (-1, 1, 0, 0)): {0: {hflat(2, 3, 0, 0): 7}},
        ("U", (0, 0, 0)): {0: {0: 12, hflat(1, 0, 0, 0)//285: 12}, 1: {0: 0}},
        ("U", (-1, 1, 0)): {0: {hflat(2, 3, 0, 0)//285: 21}},
        ("Z", ()): {0: {0: 150, 1: -375}, 1: {0: 250, 1: 375}},
        ("V0", ()): {0: {0: 11, 1: -13}},
        ("U0", ()): {0: {0: 59}},
    }
    for prime in (101, 103):
        observed, _ = pack_prime(({"H": h, "PH": ph}, exact_maps), prime)
        target = {key: {row: {flat: value % prime for flat, value in entries.items()}
                        for row, entries in rows.items()} for key, rows in expected.items()}
        pf.require(dict(observed) == target, "batch sparse packer mismatch")
    return {"primes": [101, 103], "charge_blocks": len(expected), "cancellation_key_retained": True}


def combined():
    # Synthetic arithmetic receipt exercises a new excluded prime without
    # reading any actual center tensor, map, norm or private receipt.
    den = {name: 1 for name in pf.ARRAYS}
    norm = {name: Fraction(1) for name in pf.ARRAYS}
    pair = pf.budget(den, norm)
    pair.update({"F6_manifest_sha256": pf.F6_SEAL, "E2c_manifest_sha256": pf.E2C_SEAL,
                 "charge_support_counts": pf.EXPECTED_SUPPORT,
                 "sample_pairs_per_R": {r: len(rows) for r, rows in pf.sample_keys().items()},
                 "mean_rows": 99, "sample_pair_rows": 155})
    map_d = 2147483647
    map_sha = "0"*64
    map_manifest = {"cap": 2, "center_count": 630, "pair_count": 96068,
                    "local_pair_controls": 196, "linear_controls": 99,
                    "map_nonzeros": 1,
                    "sha256": {"local-reduced.csv": "1"*64, "pair-to-fourier.csv": "2"*64}}
    bound = 245*map_d
    receipt = {
        "version": "F7c-cap2-center-crt-budget", "center_manifest_sha256": pf.F6_SEAL,
        "gram_manifest_sha256": pf.E2C_SEAL, "map_manifest_sha256": map_sha,
        "center_H_entries": pf.EXPECTED_SUPPORT["center-H.csv"],
        "center_PH_entries": pf.EXPECTED_SUPPORT["center-PH.csv"],
        "sparse_map_entries": 1,
        "center_denominators": {name: "1" for name in ("H", "PH")},
        "gram_denominators": {name: "1" for name in pf.SHAPES},
        "center_max_row_norms": {name: "1" for name in ("H", "PH")},
        "gram_component_bounds": {name: "1" for name in pf.SHAPES},
        "reduced_scalar_clearings": pair["scalar_clearings"],
        "reduced_raw_component_bounds": pair["raw_component_bounds"],
        "reduced_clearing": "1", "reduced_scaled_bound": "1",
        "quadratic_pair_clearing": "1", "map_denominator_lcm": str(map_d),
        "fourier_clearing": str(map_d), "min_invariant_haar_norm_squared": "1",
        "min_invariant_key": [0, 0, 0, 0, 0, 0], "norm_count": 1359,
        "physical_raw_polynomial_supremum": 245, "fourier_scaled_bound": str(bound),
        "prime_exclusion_lcm": str(map_d),
        "reduced_inventory": inventory(map_d, 1),
        "fourier_inventory": inventory(map_d, bound),
        "combined_inventory": inventory(map_d, bound),
    }
    validate_combined(pair, receipt, map_sha, map_manifest)
    pf.require(pair["primes"] == [2147483647] and
               receipt["combined_inventory"]["primes"] == [2147483629, 2147483587],
               "combined extension control")
    changed = {**receipt, "reduced_clearing": "2"}
    expect_failure(lambda: validate_combined(pair, changed, map_sha, map_manifest),
                   "reduced clearing disagreement")
    changed = {**receipt, "combined_inventory": receipt["reduced_inventory"]}
    expect_failure(lambda: validate_combined(pair, changed, map_sha, map_manifest),
                   "short combined inventory")
    return {"pair_primes": pair["primes"], "combined_primes": receipt["combined_inventory"]["primes"],
            "reduced_disagreement_and_short_inventory_rejected": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=False)
    pf.write(args.output/"receipt.json", {"schema": SCHEMA, "stripe": stripe(args.output),
                                        "combined": combined(), "packing": packing()})


if __name__ == "__main__":
    main()

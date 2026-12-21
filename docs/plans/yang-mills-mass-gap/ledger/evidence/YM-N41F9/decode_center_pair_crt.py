#!/usr/bin/env python3
"""Bounded stripe CRT of all registered unscaled N41F9 reduced-pair residues."""
import argparse
import csv
import fcntl
import itertools as it
import math
import os
import struct
import time
from fractions import Fraction
from pathlib import Path

import cap2_center_pair_preflight as pf
from cap2_center_pair_production import (BATCH_SIZE, ENTRIES, RAW_BYTES, SCHEMA,
    exact_int, inventory, prime_name, rational_output_bytes, require_sha,
    validate_prime, write_json)

STRIPE = 4096
MEAN_HEADER = ("n1", "n2", "n3", "r1", "r2", "r3", "ell", "R", "A",
               "re_num", "re_den", "im_num", "im_den")
PAIR_HEADER = ("moment", *(f"l_{field}" for field in MEAN_HEADER[:9]),
               *(f"r_{field}" for field in MEAN_HEADER[:9]), *MEAN_HEADER[9:])


def slots():
    for center in pf.GROUPS[0]:
        yield "M", center, -1
    for moment in pf.MOMENTS[1:]:
        for group in pf.GROUPS.values():
            for left, right in it.product(group, repeat=2):
                yield moment, left, right


def validate_inventory(root, inv_sha, plan_path, plan_sha):
    receipt = pf.sealed_json(root / "inventory.json", require_sha(inv_sha))
    plan = pf.sealed_json(plan_path, require_sha(plan_sha))
    pf.require(receipt["schema"] == SCHEMA and receipt["pair_plan_sha256"] == plan_sha and
               receipt["F6_manifest_sha256"] == pf.F6_SEAL and
               receipt["E2c_manifest_sha256"] == pf.E2C_SEAL and
               receipt["batch_size"] == BATCH_SIZE and receipt["entries_per_prime"] == ENTRIES and
               receipt["raw_bytes_per_prime"] == RAW_BYTES and
               receipt["binary_encoding"] == "little-endian uint32 re,im; unscaled residues" and
               receipt["slot_order"] == "M,R0,center;Z,U,V,U0,V0,R,left_center_flat,right_center_flat",
               "inventory format binding")
    pf.require(plan["logical_entries"] == ENTRIES and plan["raw_bytes_per_prime"] == RAW_BYTES,
               "pair plan format")
    for name in ("pair_preflight_sha256", "pair_plan_sha256", "combined_receipt_sha256",
                 "projection_map_manifest_sha256", "source_seal_sha256", "library_sha256",
                 "pilot_manifest_sha256", "pilot_binary_sha256"):
        require_sha(receipt[name])
    clears = {name: exact_int(value) for name, value in receipt["reduced_scalar_clearings"].items()}
    bounds = {name: Fraction(value) for name, value in receipt["reduced_raw_component_bounds"].items()}
    pf.require(set(clears) == set(bounds) == set(pf.MOMENTS) and
               all(value > 0 for value in clears.values()) and all(value >= 0 for value in bounds.values()),
               "reduced CRT moment bounds")
    d = exact_int(receipt["reduced_clearing"])
    b = exact_int(receipt["reduced_scaled_bound"])
    f_d = exact_int(receipt["fourier_clearing"])
    f_b = exact_int(receipt["fourier_scaled_bound"])
    exclusion = exact_int(receipt["prime_exclusion_lcm"])
    pf.require(d == math.lcm(*clears.values()) and b == math.ceil(d*max(bounds.values())) and
               f_d > 0 and f_b >= 0 and exclusion > 0 and exclusion % math.lcm(d, f_d) == 0,
               "reduced CRT clearing/bound")
    regenerated = inventory(exclusion, max(b, f_b))
    primes = receipt["primes"]
    pf.require(regenerated["primes"] == primes and regenerated["prime_product"] == receipt["prime_product"]
               and receipt["prime_count"] == len(primes) and receipt["total_raw_bytes"] == len(primes)*RAW_BYTES,
               "combined CRT inventory")
    pf.require(receipt["pilot_prime_in_combined"] is (receipt["pilot_prime"] in primes),
               "pilot inventory membership")
    complete = {}
    raw_paths = []
    expected = {prime_name(i, p) for i, p in enumerate(primes)}
    pf.require({path.name for path in (root/"primes").iterdir()} == expected, "incomplete raw prime inventory")
    for index, prime in enumerate(primes):
        directory = root/"primes"/prime_name(index, prime)
        pilot_expected = receipt["pilot_binary_sha256"] if prime == receipt["pilot_prime"] else None
        complete[index] = validate_prime(directory, inv_sha, index, prime, plan, pilot_expected)
        binary = directory/"residues.bin"
        validate_raw(binary, prime)
        raw_paths.append(binary)
    batch_count = (len(primes) + BATCH_SIZE - 1)//BATCH_SIZE
    expected_batches = {f"{i:06d}.json" for i in range(batch_count)}
    actual_batches = {p.name for p in (root/"batches").iterdir() if p.suffix == ".json"}
    pf.require(actual_batches == expected_batches, "incomplete batch receipts")
    for batch in range(batch_count):
        start, stop = batch*BATCH_SIZE, min((batch+1)*BATCH_SIZE, len(primes))
        expected_batch = {"schema": SCHEMA, "inventory_sha256": inv_sha, "batch_index": batch,
                          "start": start, "stop": stop,
                          "prime_manifest_sha256": {str(i): complete[i] for i in range(start, stop)}}
        pf.require(pf.json_read(root/"batches"/f"{batch:06d}.json") == expected_batch,
                   "batch manifest hash mismatch")
    return primes, raw_paths, d, b, clears, bounds, receipt, complete


def validate_raw(path, prime):
    # Check all canonical residues and raw transpose equalities independently
    # of the producer's manifest assertions. Keep only one prime in memory.
    payload = path.read_bytes()
    pf.require(len(payload) == RAW_BYTES, "raw prime length")
    pf.require(all(re < prime and im == 0 for re, im in struct.iter_unpack("<II", payload)),
               "noncanonical or nonreal raw prime residue")
    slot = 99
    for _ in pf.MOMENTS[1:]:
        for group in pf.GROUPS.values():
            n = len(group)
            for i in range(n):
                for j in range(i):
                    a, b = (slot + i*n + j)*8, (slot + j*n + i)*8
                    pf.require(payload[a:a+8] == payload[b:b+8], "raw prime transpose")
            slot += n*n
    pf.require(slot == ENTRIES, "raw prime slot count")


def prefix_schedule(primes, denominator):
    schedule = []
    prefix = 1
    for p in primes:
        schedule.append((p, prefix, pow(prefix, -1, p), denominator % p))
        prefix *= p
    return schedule, prefix


def reconstruct_stripe(raw_paths, schedule, offset, length, modulus):
    values = [0] * length
    for path, (prime, prefix, inverse, factor) in zip(raw_paths, schedule, strict=True):
        with path.open("rb") as stream:
            stream.seek(8*offset)
            raw = stream.read(8*length)
        pf.require(len(raw) == 8*length, "short prime stripe")
        for i, (re, im) in enumerate(struct.iter_unpack("<II", raw)):
            pf.require(re < prime and im == 0, "invalid stripe residue")
            correction = ((re*factor-values[i]) % prime)*inverse % prime
            values[i] += prefix*correction
    return [value-modulus if 2*value > modulus else value for value in values]


def decode(args):
    started = time.perf_counter()
    # Hold a shared lock so the final inventory and all binary files are
    # stable throughout the decoding pass.
    with (args.root/".lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        primes, paths, d, b, clears, bounds, receipt, complete = validate_inventory(
            args.root, args.inventory_sha256, args.plan, args.plan_sha256)
        schedule, modulus = prefix_schedule(primes, d)
        pf.require(str(modulus) == receipt["prime_product"] and modulus > 2*b, "CRT modulus")
        args.output.mkdir(exist_ok=False)
        disk = os.statvfs(args.output)
        pf.require(disk.f_frsize*disk.f_bavail >= rational_output_bytes(receipt), "CRT output free space")
        mean_path = args.output/"reduced-mean.csv"
        pair_path = args.output/"reduced-pairs.csv"
        keys = slots()
        counts = {moment: 0 for moment in pf.MOMENTS}
        # Every component is checked against the global interval, the
        # tighter moment interval and its scalar denominator clearing.
        maximum = {moment: 0 for moment in pf.MOMENTS}
        with mean_path.open("x", newline="") as ms, pair_path.open("x", newline="") as ps:
            means = csv.writer(ms, lineterminator="\n")
            pairs = csv.writer(ps, lineterminator="\n")
            means.writerow(MEAN_HEADER)
            pairs.writerow(PAIR_HEADER)
            for offset in range(0, ENTRIES, STRIPE):
                length = min(STRIPE, ENTRIES-offset)
                values = reconstruct_stripe(paths, schedule, offset, length, modulus)
                for (moment, left, right), value in zip(it.islice(keys, length), values, strict=True):
                    pf.require(abs(value) <= b and abs(value) <= d*bounds[moment] and
                               value % (d//clears[moment]) == 0, f"CRT signed bound/clearing: {moment}")
                    coefficient = Fraction(value, d)
                    fields = (coefficient.numerator, coefficient.denominator, 0, 1)
                    if moment == "M":
                        means.writerow((*pf.CENTERS[left], *fields))
                    else:
                        pairs.writerow((moment, *pf.CENTERS[left], *pf.CENTERS[right], *fields))
                    counts[moment] += 1
                    maximum[moment] = max(maximum[moment], abs(value))
            pf.require(next(keys, None) is None and counts == {
                "M": 99, **{name: 96068 for name in pf.MOMENTS[1:]}},
                "exact output coverage")
            for stream in (ms, ps):
                stream.flush()
                os.fsync(stream.fileno())
        write_json(args.output/"manifest.json", {
            "schema": "N41F9-reduced-signed-CRT-v1", "inventory_sha256": args.inventory_sha256,
            "prime_product": str(modulus), "reduced_clearing": str(d),
            "stripe_slots": STRIPE, "counts": counts,
            "all_raw_transposes_checked": True, "all_raw_imaginary_components_zero": True,
            "all_scalar_clearings_checked": True, "all_component_bounds_checked": True,
            "max_abs_scaled_by_moment": {name: str(value) for name, value in maximum.items()},
            "prime_manifest_sha256": {str(i): sha for i, sha in complete.items()},
            "elapsed_seconds_before_manifest": time.perf_counter()-started,
            "sha256": {path.name: pf.digest(path) for path in (mean_path, pair_path)},
        })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("inventory_sha256")
    parser.add_argument("plan", type=Path)
    parser.add_argument("plan_sha256")
    parser.add_argument("output", type=Path)
    decode(parser.parse_args())


if __name__ == "__main__":
    main()

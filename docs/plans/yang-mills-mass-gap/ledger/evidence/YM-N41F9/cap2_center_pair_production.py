#!/usr/bin/env python3
"""Registered N41F9 combined-prime sweep, resumable by sealed prime directory."""
import argparse
import csv
import fcntl
import json
import math
import os
import re
import resource
import shutil
import struct
import tempfile
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import cap2_center_pair_preflight as pf
import cap2_center_pair_gpu_pilot as gpu

BATCH_SIZE = 4
ENTRIES = 480439
RAW_BYTES = ENTRIES * 8
E2D_PIN = "3283e9b175e1b08966d3637055b5e331d7eb8176"
F7C_PIN = "cdd697a0124dadf5976426eeb061bed91f031a0b"
DEPENDENCIES = {
    "axis_moments.cu": "3c9fea151f6ee28ee14aa89c64639be9c997148863f6ee88b2089be9b67b1a3a",
    "modular_contract.cu": "d6ecc8b629bf2b71f299b8aa4e7b0f61b233c1d0fabd17df1ee5f78f1a3fbd8b",
}
SOURCE_FILES = ("cap2_center_pair_preflight.py", "cap2_center_pair_gpu_pilot.py",
                "center_pair_sector.cu", "cap2_center_pair_production.py",
                "decode_center_pair_crt.py", "validate_center_pair_crt.py")
SCHEMA = "N41F9-combined-unscaled-pairs-v1"


def require_sha(value):
    pf.require(isinstance(value, str) and re.fullmatch("[a-f0-9]{64}", value) is not None,
               "noncanonical SHA-256")
    return value


def exact_int(value):
    pf.require(isinstance(value, str), "expected exact integer string")
    return pf.integer(value)


def inventory(exclusion, bound):
    product, primes = 1, []
    for p in range(2**31 - 1, 2**30, -2):
        if math.gcd(p, exclusion) == 1 and pf.prime_31(p):
            primes.append(p)
            product *= p
            if product > 2 * bound:
                break
    pf.require(primes and product > 2 * bound, "combined CRT product insufficient")
    return {"primes": primes, "prime_product": str(product), "strict_margin": str(product-2*bound)}


def validate_combined(pair, combined, map_sha, map_manifest):
    den, norm = gpu.validate_budget(pair)
    pf.require(combined["version"] == "F7c-cap2-center-crt-budget" and
               combined["center_manifest_sha256"] == pf.F6_SEAL and
               combined["gram_manifest_sha256"] == pf.E2C_SEAL and
               combined["map_manifest_sha256"] == map_sha, "combined receipt input binding")
    pf.require(combined["center_H_entries"] == pf.EXPECTED_SUPPORT["center-H.csv"] and
               combined["center_PH_entries"] == pf.EXPECTED_SUPPORT["center-PH.csv"] and
               combined["sparse_map_entries"] == map_manifest["map_nonzeros"],
               "combined input support counts")
    pf.require((map_manifest["cap"], map_manifest["center_count"], map_manifest["pair_count"],
                map_manifest["local_pair_controls"], map_manifest["linear_controls"]) ==
               (2, 630, 96068, 196, 99), "projection map dimensions")
    pf.require(set(map_manifest["sha256"]) == {"local-reduced.csv", "pair-to-fourier.csv"},
               "projection map file inventory")
    for seal in map_manifest["sha256"].values():
        require_sha(seal)
    for key, names in (("center_denominators", ("H", "PH")),
                       ("gram_denominators", tuple(pf.SHAPES))):
        pf.require(combined[key] == {name: str(den[name]) for name in names}, key)
    for key, names in (("center_max_row_norms", ("H", "PH")),
                       ("gram_component_bounds", tuple(pf.SHAPES))):
        pf.require(combined[key] == {name: str(norm[name]) for name in names}, key)
    pf.require(combined["reduced_scalar_clearings"] == pair["scalar_clearings"] and
               combined["reduced_raw_component_bounds"] == pair["raw_component_bounds"] and
               combined["reduced_clearing"] == pair["scalar_lcm_clearing"] and
               combined["reduced_scaled_bound"] == pair["scaled_component_bound"],
               "combined reduced budget disagreement")
    clear = {name: exact_int(value) for name, value in pair["scalar_clearings"].items()}
    pair_d = math.lcm(*(clear[name] for name in pf.MOMENTS[1:]))
    reduced_d = math.lcm(*clear.values())
    map_d = exact_int(combined["map_denominator_lcm"])
    pf.require(map_d > 0 and combined["quadratic_pair_clearing"] == str(pair_d),
               "invalid pair/map clearing")
    fourier_d = math.lcm(clear["M"], pair_d*map_d)
    pf.require(combined["fourier_clearing"] == str(fourier_d), "Fourier clearing")
    norm_min = Fraction(combined["min_invariant_haar_norm_squared"])
    key = combined["min_invariant_key"]
    pf.require(norm_min > 0 and str(norm_min) == combined["min_invariant_haar_norm_squared"] and
               combined["norm_count"] == 1359 and combined["physical_raw_polynomial_supremum"] == 245,
               "Fourier Haar bound metadata")
    pf.require(len(key) == 6 and all(type(j) is int for j in key), "minimum norm key type")
    degrees, colors = key[:3], key[3:]
    pf.require(all(0 <= j <= 4 and 0 <= q <= 2*j and q % 2 == 0
                   for j, q in zip(degrees, colors)) and
               abs(colors[0]-colors[1]) <= colors[2] <= colors[0]+colors[1],
               "minimum norm key outside target basis")
    square = Fraction((245*fourier_d)**2) / norm_min
    fourier_b = math.isqrt(square.numerator // square.denominator)
    if fourier_b**2 < square:
        fourier_b += 1
    reduced_b = exact_int(pair["scaled_component_bound"])
    exclusion = math.lcm(*den.values(), map_d, reduced_d, fourier_d)
    pf.require(combined["fourier_scaled_bound"] == str(fourier_b) and
               combined["prime_exclusion_lcm"] == str(exclusion), "combined bound/exclusion")
    for name, bound in (("fourier_inventory", fourier_b),
                        ("reduced_inventory", reduced_b),
                        ("combined_inventory", max(reduced_b, fourier_b))):
        pf.require(combined[name] == inventory(exclusion, bound), "prime inventory mismatch: " + name)
    # The Haar minimum and map LCM are bound to the separately independently
    # verified F7c receipt and projection map. This arithmetic rederives
    # their clearing/range implications and checks the full prime inventories.
    return den, norm


def source_seal(path, sha, library, library_sha):
    seal = pf.sealed_json(path, require_sha(sha))
    pf.require(seal["schema"] == "N41F9-production-source-v1" and
               re.fullmatch("[a-f0-9]{40}", seal["commit"]) is not None and
               seal["E2d_commit"] == E2D_PIN and seal["F7c_commit"] == F7C_PIN and
               seal["dependency_sha256"] == DEPENDENCIES and
               seal["library_sha256"] == require_sha(library_sha),
               "production source seal")
    base = Path(__file__).resolve().parent
    pf.require(seal["files"] == {name: pf.digest(base / name) for name in SOURCE_FILES},
               "source hash mismatch")
    pf.require(pf.digest(library) == library_sha, "library hash mismatch")
    for key in ("toy_receipt_sha256", "pilot_comparison_receipt_sha256",
                "combined_agreement_receipt_sha256"):
        require_sha(seal[key])
    pf.require(seal["all_gates_passed"] is True, "missing independent gate attestations")
    return seal


def sync_dir(path):
    descriptor = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, indent=2) + "\n").encode("utf-8")


def write_json(path, value):
    # All JSON written here uses this deterministic format. The final path
    # is created once, only after a synced complete temporary file exists.
    pf.require(not path.exists(), "refusing to overwrite " + path.name)
    with tempfile.NamedTemporaryFile(mode="wb", dir=path.parent,
                                     prefix=path.name + ".part.", delete=False) as stream:
        temporary = Path(stream.name)
        stream.write(json_bytes(value))
        stream.flush()
        os.fsync(stream.fileno())
    os.rename(temporary, path)
    sync_dir(path.parent)


def prime_name(index, prime):
    return f"{index:06d}-{prime}"


def validate_prime(directory, inventory_sha, index, prime, plan, pilot_expected=None):
    manifest = pf.json_read(directory / "manifest.json")
    binary = directory / "residues.bin"
    expected = {"schema": SCHEMA, "inventory_sha256": inventory_sha, "index": index,
                "prime": prime, "entries": ENTRIES, "binary_bytes": RAW_BYTES,
                "means": 99, "zero_means_checked": 531, "pair_entries_per_moment": 96068,
                "transpose_check": True, "imaginary_zero_check": True,
                "charge_sector_calls": sum(not s["skip_structurally_zero"] for s in plan["sectors"])}
    pf.require(all(manifest.get(key) == value for key, value in expected.items()),
               "prime manifest metadata mismatch")
    pf.require(0 < manifest["max_explicit_device_bytes"] <= plan["conservative_explicit_device_bytes"],
               "prime device footprint mismatch")
    pf.require(binary.stat().st_size == RAW_BYTES and
               pf.digest(binary) == require_sha(manifest["binary_sha256"]), "prime binary seal")
    if pilot_expected is not None:
        pf.require(manifest["binary_sha256"] == pilot_expected, "combined prime differs from matched pilot")
    pf.require(set(entry.name for entry in directory.iterdir()) == {"manifest.json", "residues.bin"},
               "unexpected files in completed prime")
    return pf.digest(directory / "manifest.json")


def validate_pilot(args, pair, plan):
    manifest = pf.sealed_json(args.pilot_directory/"manifest.json",
                              require_sha(args.pilot_manifest_sha256))
    expected = {"schema": "N41F9-first-prime-unscaled-ordered-pairs-v1",
                "prime": pair["primes"][0], "inventory_index": 0,
                "entries": ENTRIES, "means": 99, "zero_means_checked": 531,
                "pair_entries_per_moment": 96068, "pair_moments": list(pf.MOMENTS[1:]),
                "all_pairs_transpose_check": True, "all_imaginary_residues_zero": True,
                "F6_manifest_sha256": pf.F6_SEAL, "E2c_manifest_sha256": pf.E2C_SEAL,
                "preflight_sha256": args.preflight_sha256, "pilot_plan_sha256": args.plan_sha256,
                "library_sha256": args.library_sha256,
                "charge_sector_calls": sum(not row["skip_structurally_zero"] for row in plan["sectors"])}
    pf.require(all(manifest.get(key) == value for key, value in expected.items()),
               "pilot manifest metadata mismatch")
    binary = args.pilot_directory/"residues.bin"
    binary_sha = require_sha(manifest["sha256"]["residues.bin"])
    pf.require(binary.stat().st_size == RAW_BYTES and pf.digest(binary) == binary_sha,
               "pilot binary seal")
    return manifest["prime"], binary_sha


def prepare_inventory(args):
    pair = pf.sealed_json(args.preflight, require_sha(args.preflight_sha256))
    plan = pf.sealed_json(args.plan, require_sha(args.plan_sha256))
    combined = pf.sealed_json(args.combined, require_sha(args.combined_sha256))
    map_manifest = pf.sealed_json(args.map_manifest, require_sha(args.map_manifest_sha256))
    den, norm = validate_combined(pair, combined, args.map_manifest_sha256, map_manifest)
    seal = source_seal(args.source_seal, args.source_seal_sha256, args.library, args.library_sha256)
    pf.require(plan["first_prime"] == pair["primes"][0] and
               plan["logical_entries"] == ENTRIES and plan["raw_bytes_per_prime"] == RAW_BYTES,
               "pair plan metadata")
    primes = combined["combined_inventory"]["primes"]
    pilot_prime, pilot_binary_sha = validate_pilot(args, pair, plan)
    receipt = {
        "schema": SCHEMA, "primes": primes, "prime_count": len(primes),
        "prime_product": combined["combined_inventory"]["prime_product"],
        "batch_size": BATCH_SIZE, "entries_per_prime": ENTRIES,
        "raw_bytes_per_prime": RAW_BYTES, "total_raw_bytes": len(primes)*RAW_BYTES,
        "F6_manifest_sha256": pf.F6_SEAL, "E2c_manifest_sha256": pf.E2C_SEAL,
        "pair_preflight_sha256": args.preflight_sha256, "pair_plan_sha256": args.plan_sha256,
        "combined_receipt_sha256": args.combined_sha256,
        "projection_map_manifest_sha256": args.map_manifest_sha256,
        "source_seal_sha256": args.source_seal_sha256, "source_commit": seal["commit"],
        "library_sha256": args.library_sha256,
        "pilot_manifest_sha256": args.pilot_manifest_sha256, "pilot_prime": pilot_prime,
        "pilot_binary_sha256": pilot_binary_sha, "pilot_prime_in_combined": pilot_prime in primes,
        "reduced_clearing": combined["reduced_clearing"],
        "reduced_scalar_clearings": combined["reduced_scalar_clearings"],
        "reduced_raw_component_bounds": combined["reduced_raw_component_bounds"],
        "reduced_scaled_bound": combined["reduced_scaled_bound"],
        "fourier_clearing": combined["fourier_clearing"],
        "fourier_scaled_bound": combined["fourier_scaled_bound"],
        "prime_exclusion_lcm": combined["prime_exclusion_lcm"],
        "slot_order": "M,R0,center;Z,U,V,U0,V0,R,left_center_flat,right_center_flat",
        "binary_encoding": "little-endian uint32 re,im; unscaled residues",
    }
    return pair, plan, den, norm, receipt


def rational_output_bytes(receipt):
    # Worst-case canonical CSV text extent, including labels, commas,
    # signed numerators, denominators, both components and header.
    bdigits = len(receipt["reduced_scaled_bound"])
    ddigits = len(receipt["reduced_clearing"])
    return ENTRIES * (128 + 2*(bdigits+ddigits)) + 4096


def verify_completed(root, inv_sha, receipt, plan):
    expected = {prime_name(i, p): (i, p) for i, p in enumerate(receipt["primes"])}
    complete = {}
    for entry in (root / "primes").iterdir():
        pf.require(entry.is_dir() and entry.name in expected, "unregistered prime directory")
        index, prime = expected[entry.name]
        pilot_expected = receipt["pilot_binary_sha256"] if prime == receipt["pilot_prime"] else None
        complete[index] = validate_prime(entry, inv_sha, index, prime, plan, pilot_expected)
    return complete


def verify_batch_receipts(root, inventory_sha, receipt, complete):
    count = (len(receipt["primes"]) + BATCH_SIZE - 1)//BATCH_SIZE
    for path in (root / "batches").iterdir():
        if path.suffix != ".json":
            continue
        pf.require(re.fullmatch("[0-9]{6}", path.stem) is not None, "unexpected batch receipt")
        batch = int(path.stem)
        pf.require(batch < count, "unregistered batch receipt")
        start, stop = batch*BATCH_SIZE, min((batch+1)*BATCH_SIZE, len(receipt["primes"]))
        pf.require(all(i in complete for i in range(start, stop)), "batch references missing prime")
        expected = {"schema": SCHEMA, "inventory_sha256": inventory_sha,
                    "batch_index": batch, "start": start, "stop": stop,
                    "prime_manifest_sha256": {str(i): complete[i] for i in range(start, stop)}}
        pf.require(pf.json_read(path) == expected, "previous batch receipt hash disagreement")


def exact_integer(value, denominator):
    pf.require(denominator % value.denominator == 0, "input clearing is not divisible")
    return value.numerator * (denominator // value.denominator)


def read_batch_cache(f6, manifest, rational_maps, den, norm, pair, plan):
    # Verify and parse exactly once per batch. Retain the globally cleared
    # integer coefficient of each sparse entry, not a dense array or four
    # simultaneous modular copies.
    center_rows = {"H": [], "PH": []}
    support = pf.Support(rational_maps)
    row_norms = {kind: [Fraction(0)]*630 for kind in center_rows}
    row_den = {kind: 1 for kind in center_rows}
    totals = defaultdict(int)
    exact_maps = {name: {key: exact_integer(value, den[name]) for key, value in table.items()}
                  for name, table in rational_maps.items()}
    for ns in pf.BLOCKS:
        block = "".join(map(str, ns))
        directory = f6/block
        local = pf.sealed_json(directory/"manifest.json", manifest["block_manifests"][block])
        pf.require(local["rim_labels"] == list(ns), "block labels")
        names = (*pf.EXPECTED_SUPPORT, "raw-row-stats.csv", "center-row-stats.csv")
        pf.require(set(local["sha256"]) == set(names) == set(local["rows"]), "block inventory")
        for name in ("raw-row-stats.csv", "center-row-stats.csv", "center-H.csv", "center-PH.csv"):
            pf.require(pf.digest(directory/name) == local["sha256"][name], "consumed file seal")
        raw_counts, center_counts = pf.read_stats(directory, ns)
        pf.require(len(raw_counts) == local["rows"]["raw-row-stats.csv"] and
                   len(center_counts) == local["rows"]["center-row-stats.csv"], "stats counts")
        rank = {center: i for i, center in enumerate(center_counts)}
        for kind_index, kind in enumerate(("H", "PH")):
            raw_name = "raw-" + kind + ".csv"
            raw_total = sum(counts[kind_index] for counts in raw_counts.values())
            pf.require(raw_total == local["rows"][raw_name], "raw stats total")
            totals[raw_name] += raw_total
            name = "center-" + kind + ".csv"
            seen = defaultdict(int)
            preceding = (-1, -1)
            with (directory/name).open(newline="") as stream:
                reader = csv.reader(stream)
                pf.require(tuple(next(reader)) == ("center_flat", "flat", *pf.PARTS),
                           "center tensor header")
                for record in reader:
                    pf.require(len(record) == 6, "center tensor field count")
                    center, flat = map(pf.integer, record[:2])
                    pf.require(center in rank and preceding < (rank[center], flat),
                               "center tensor key/order")
                    preceding = rank[center], flat
                    value = pf.real_nonzero(record[2:])
                    indices, labels, charge = pf.decode(kind, flat)
                    pf.require(labels == ns, "center tensor original labels")
                    seen[center] += 1
                    row_norms[kind][center] += abs(value)
                    row_den[kind] = math.lcm(row_den[kind], value.denominator)
                    support.from_center(kind, center, flat, indices, charge)
                    center_rows[kind].append((center, flat, exact_integer(value, den[kind])))
            pf.require(all(seen[center] == counts[kind_index]
                           for center, counts in center_counts.items()), "center tensor stats")
            count = sum(seen.values())
            pf.require(count == local["rows"][name], "center block count")
            totals[name] += count
    pf.require(dict(totals) == pf.EXPECTED_SUPPORT and
               all(manifest["rows"][name] == count for name, count in totals.items()),
               "global support counts")
    for kind in row_den:
        pf.require(row_den[kind] == den[kind] and max(row_norms[kind]) == norm[kind],
                   "center clearing or L1 mismatch")
    reconstructed = pf.plan(support, rational_maps, pair, pf.sample_keys())
    pf.require(json.loads(json.dumps(reconstructed)) == plan, "sector plan mismatch")
    return center_rows, exact_maps


def pack_prime(cache, prime):
    # Same clearing, sparse charge support and modular linear reductions
    # as the pilot. Only parsing of the exact input data has been hoisted.
    center_rows, exact_maps = cache
    maps = {name: {key: value % prime for key, value in table.items()}
            for name, table in exact_maps.items()}
    rows = defaultdict(lambda: defaultdict(dict))
    my = {i: value for (i, _), value in maps["my"].items()}
    mg = {i: value for (i, _), value in maps["mg"].items()}

    def add(moment, charge, center, flat, value):
        tensor_row = rows[moment, charge][center]
        tensor_row[flat] = (tensor_row.get(flat, 0) + value) % prime

    for center, flat, value in center_rows["H"]:
        indices, _, charge = pf.decode("H", flat)
        a, b, c, d = indices
        x = value % prime
        add("V", charge, center, flat, x)
        if d in mg:
            add("U", charge[:3], center, flat//285, x*mg[d])
        if a in my and b in my and c in my:
            add("Z", (), center, d, x*my[a]*my[b]*my[c])
    for center, flat, value in center_rows["PH"]:
        nu, d = divmod(flat, 285)
        x = value % prime
        add("V0", (), center, flat, x)
        if d in mg:
            add("U0", (), center, nu, x*mg[d])
    return rows, maps


def execute_prime(stage, inventory_sha, index, prime, pair, plan, cache, kernel, cache_seconds,
                  pilot_expected):
    started = time.perf_counter()
    rows, mod_maps = pack_prime(cache, prime)
    packing_seconds = time.perf_counter() - started
    sector_start = time.perf_counter()
    means, matrices, calls, max_bytes = gpu.reduce_pairs(kernel, prime, plan, rows, mod_maps)
    sector_seconds = time.perf_counter() - sector_start
    pf.require(calls == sum(not sector["skip_structurally_zero"] for sector in plan["sectors"]),
               "sector call count")
    binary = stage / "residues.bin"
    count = 0
    with binary.open("xb") as stream:
        for record in gpu.output_records(prime, pair, means, matrices):
            stream.write(struct.pack("<II", *record[-2:]))
            count += 1
        stream.flush()
        os.fsync(stream.fileno())
    pf.require(count == ENTRIES and binary.stat().st_size == RAW_BYTES, "raw output count")
    manifest = {
        "schema": SCHEMA, "inventory_sha256": inventory_sha, "index": index, "prime": prime,
        "entries": count, "binary_bytes": RAW_BYTES, "binary_sha256": pf.digest(binary),
        "means": 99, "zero_means_checked": 531, "pair_entries_per_moment": 96068,
        "transpose_check": True, "imaginary_zero_check": True, "charge_sector_calls": calls,
        "max_explicit_device_bytes": max_bytes, "packing_seconds": packing_seconds,
        "batch_cache_validation_seconds": cache_seconds,
        "sector_seconds": sector_seconds, "elapsed_seconds_before_manifest": time.perf_counter()-started,
        "process_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "axis_complex_products": plan["axis_complex_products_upper"],
        "gemm_complex_products": plan["gemm_complex_products"],
        "padded_gemm_complex_products": plan["padded_gemm_complex_products"],
    }
    if pilot_expected is not None:
        pf.require(manifest["binary_sha256"] == pilot_expected, "combined prime differs from matched pilot")
    write_json(stage / "manifest.json", manifest)
    return validate_prime(stage, inventory_sha, index, prime, plan, pilot_expected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("f6", "e2c", "preflight"):
        parser.add_argument(name, type=Path)
    parser.add_argument("preflight_sha256")
    for name in ("plan", "combined", "map_manifest", "source_seal", "library"):
        parser.add_argument(name, type=Path)
        parser.add_argument(name + "_sha256")
    parser.add_argument("pilot_directory", type=Path)
    parser.add_argument("pilot_manifest_sha256")
    parser.add_argument("output", type=Path)
    parser.add_argument("batch_index", type=int)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    pair, plan, den, norm, receipt = prepare_inventory(args)
    start = args.batch_index * BATCH_SIZE
    stop = min(start + BATCH_SIZE, len(receipt["primes"]))
    pf.require(0 <= start < stop, "batch index outside inventory")
    root = args.output
    root.mkdir(exist_ok=True)
    with (root / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        inv_path = root / "inventory.json"
        if inv_path.exists():
            pf.require(inv_path.read_bytes() == json_bytes(receipt), "inventory changed")
        else:
            pf.require(not args.resume and {p.name for p in root.iterdir()} == {".lock"},
                       "existing unsealed output root")
            write_json(inv_path, receipt)
        inventory_sha = pf.digest(inv_path)
        for name in ("primes", "staging", "batches"):
            (root / name).mkdir(exist_ok=True)
        sync_dir(root)
        complete = verify_completed(root, inventory_sha, receipt, plan)
        verify_batch_receipts(root, inventory_sha, receipt, complete)
        batch_path = root / "batches" / f"{args.batch_index:06d}.json"
        pending = [i for i in range(start, stop) if i not in complete]
        if batch_path.exists():
            pf.require(not pending, "batch receipt without every completed prime")
            expected = {"schema": SCHEMA, "inventory_sha256": inventory_sha,
                        "batch_index": args.batch_index, "start": start, "stop": stop,
                        "prime_manifest_sha256": {str(i): complete[i] for i in range(start, stop)}}
            pf.require(pf.json_read(batch_path) == expected,
                       "completed batch receipt mismatch")
            print(f"verified already completed batch {args.batch_index}")
            return
        pf.require(args.resume or all(i not in complete for i in range(start, stop)),
                   "partially completed batch requires explicit --resume")

        missing = len(receipt["primes"]) - len(complete)
        minimum_free = (missing + BATCH_SIZE)*RAW_BYTES + rational_output_bytes(receipt)
        pf.require(shutil.disk_usage(root).free >= minimum_free,
                   "insufficient free space for complete binary inventory and rational output")
        mf, me = pf.check_manifests(args.f6, args.e2c)
        maps, map_den, map_norm = pf.read_maps(args.e2c, me)
        pf.require(all(map_den[name] == den[name] and map_norm[name] == norm[name] for name in maps),
                   "local map bound mismatch")
        cache = None
        cache_seconds = 0.0
        kernel = None
        for index in pending:
            prime = receipt["primes"][index]
            pilot_expected = receipt["pilot_binary_sha256"] if prime == receipt["pilot_prime"] else None
            name = prime_name(index, prime)
            attempts = sorted((root / "staging").glob(name + ".attempt-*"))
            pf.require(not attempts or args.resume, "incomplete attempt requires explicit --resume")
            recoverable = [path for path in attempts if (path / "manifest.json").exists()
                           and not (path / "failure.json").exists()]
            if recoverable:
                pf.require(len(recoverable) == 1, "ambiguous completed staged attempts")
                attempt = recoverable[0]
                seal = validate_prime(attempt, inventory_sha, index, prime, plan, pilot_expected)
                os.rename(attempt, root / "primes" / name)
                sync_dir(root / "primes")
                sync_dir(root / "staging")
                complete[index] = seal
                print(f"recovered sealed index={index} p={prime} manifest_sha256={seal}", flush=True)
                continue
            attempt = root / "staging" / f"{name}.attempt-{len(attempts):06d}"
            attempt.mkdir(exist_ok=False)
            try:
                if cache is None:
                    cache_started = time.perf_counter()
                    cache = read_batch_cache(args.f6, mf, maps, den, norm, pair, plan)
                    cache_seconds = time.perf_counter() - cache_started
                    kernel = gpu.load_kernel(args.library)
                seal = execute_prime(attempt, inventory_sha, index, prime,
                                     pair, plan, cache, kernel, cache_seconds, pilot_expected)
                os.rename(attempt, root / "primes" / name)
                sync_dir(root / "primes")
                sync_dir(root / "staging")
                complete[index] = seal
            except BaseException as error:
                if attempt.exists():
                    write_json(attempt / "failure.json", {"type": type(error).__name__,
                                                           "message": str(error)})
                raise
            print(f"sealed index={index} p={prime} manifest_sha256={seal}", flush=True)
        write_json(batch_path, {"schema": SCHEMA, "inventory_sha256": inventory_sha,
                               "batch_index": args.batch_index, "start": start, "stop": stop,
                               "prime_manifest_sha256": {str(i): complete[i] for i in range(start, stop)}})


if __name__ == "__main__":
    main()

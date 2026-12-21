#!/usr/bin/env python3
"""N41F9 one-prime pilot: sealed center rows, charge axes, full ordered residues."""
import argparse
import csv
import ctypes as ct
import itertools as it
import json
import math
import resource
import struct
import time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import cap2_center_pair_preflight as pf


class Residue(ct.Structure):
    _fields_ = [("re", ct.c_uint32), ("im", ct.c_uint32)]


class HostMap(ct.Structure):
    _fields_ = [("source", ct.c_size_t), ("target", ct.c_size_t),
                ("nnz", ct.c_size_t), ("row_ptr", ct.POINTER(ct.c_uint64)),
                ("column", ct.POINTER(ct.c_uint32)), ("value", ct.POINTER(Residue))]


def load_kernel(library):
    kernel = ct.CDLL(str(library.resolve())).n41_f9_sector_pair
    kernel.argtypes = [ct.c_uint32, ct.c_size_t, ct.c_size_t, ct.c_size_t,
                       ct.POINTER(ct.c_size_t), ct.POINTER(HostMap),
                       ct.c_size_t, ct.POINTER(ct.c_uint32),
                       ct.POINTER(Residue), ct.POINTER(Residue),
                       ct.POINTER(Residue), ct.c_size_t]
    kernel.restype = ct.c_int
    return kernel


def cleared(value, denominator, prime):
    pf.require(denominator % value.denominator == 0, "input clearing is not divisible")
    return value.numerator * (denominator // value.denominator) % prime


def validate_budget(budget):
    den = {name: int(value) for name, value in budget["input_denominators"].items()}
    norm = {name: Fraction(value) for name, value in budget["row_component_norms"].items()}
    pf.require(set(den) == set(norm) == set(pf.ARRAYS), "input inventory")
    pf.require(all(value >= 1 for value in den.values()) and
               all(value >= 0 for value in norm.values()), "invalid bound inputs")
    recomputed = pf.budget(den, norm)
    pf.require(all(budget[key] == value for key, value in recomputed.items()),
               "bound or prime inventory mismatch")
    pf.require(budget["F6_manifest_sha256"] == pf.F6_SEAL and
               budget["E2c_manifest_sha256"] == pf.E2C_SEAL and
               budget["charge_support_counts"] == pf.EXPECTED_SUPPORT and
               budget["sample_pairs_per_R"] == {r: len(rows) for r, rows in pf.sample_keys().items()}
               and budget["mean_rows"] == 99 and budget["sample_pair_rows"] == 155,
               "budget input and sample binding")
    return den, norm


def read_center_rows(f6, manifest, maps, denom, norm, prime):
    # The raw ancestor tensors were verified during the separately sealed
    # preflight. Here only center tensors, stats, and local maps enter the pilot.
    support = pf.Support(maps)
    rows = defaultdict(lambda: defaultdict(dict))
    row_norms = {kind: [Fraction(0)] * 630 for kind in ("H", "PH")}
    row_den = {"H": 1, "PH": 1}
    totals = defaultdict(int)
    mod = {name: {key: cleared(value, denom[name], prime)
                  for key, value in table.items()} for name, table in maps.items()}
    my = {i: value for (i, _), value in mod["my"].items()}
    mg = {i: value for (i, _), value in mod["mg"].items()}

    def add(moment, charge, center, flat, value):
        tensor_row = rows[moment, charge][center]
        tensor_row[flat] = (tensor_row.get(flat, 0) + value) % prime

    for ns in pf.BLOCKS:
        block = "".join(map(str, ns))
        directory = f6 / block
        local = pf.sealed_json(directory / "manifest.json", manifest["block_manifests"][block])
        pf.require(local["rim_labels"] == list(ns), "block labels")
        names = (*pf.EXPECTED_SUPPORT, "raw-row-stats.csv", "center-row-stats.csv")
        pf.require(set(local["sha256"]) == set(names) == set(local["rows"]), "block inventory")
        for name in ("raw-row-stats.csv", "center-row-stats.csv", "center-H.csv", "center-PH.csv"):
            pf.require(pf.digest(directory / name) == local["sha256"][name], "consumed file seal")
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
            with (directory / name).open(newline="") as stream:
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
                    x = cleared(value, denom[kind], prime)
                    if kind == "H":
                        a, b, c, d = indices
                        add("V", charge, center, flat, x)
                        if d in mg:
                            add("U", charge[:3], center, flat // 285, x * mg[d])
                        if a in my and b in my and c in my:
                            add("Z", (), center, d, x * my[a] * my[b] * my[c])
                    else:
                        nu, d = indices
                        add("V0", (), center, flat, x)
                        if d in mg:
                            add("U0", (), center, nu, x * mg[d])
            pf.require(all(seen[center] == counts[kind_index]
                           for center, counts in center_counts.items()), "center tensor stats")
            count = sum(seen.values())
            pf.require(count == local["rows"][name], "center block count")
            totals[name] += count
    pf.require(dict(totals) == pf.EXPECTED_SUPPORT and
               all(manifest["rows"][name] == count for name, count in totals.items()),
               "global support counts")
    for kind in row_den:
        pf.require(row_den[kind] == denom[kind] and max(row_norms[kind]) == norm[kind],
                   "center clearing or L1 mismatch")
    return rows, mod, support


def charge_axis(labels, charge):
    return tuple(i for i, label in enumerate(labels) if pf.weight(label) == charge)


def sector_axes(moment, charge):
    # Each element records the Gram, original radix, source and target axes.
    def charged(name, labels, q):
        return name, len(labels), charge_axis(labels, q), charge_axis(labels, -q)
    compact = ("W0", len(pf.P), tuple(range(len(pf.P))), tuple(range(len(pf.P))))
    if moment == "V":
        return [charged("Wy", pf.Y, q) for q in charge[:3]] + [charged("G", pf.G, charge[3])]
    if moment == "U":
        return [charged("Wy", pf.Y, q) for q in charge]
    if moment == "Z":
        return [charged("G", pf.G, 0)]
    if moment == "U0":
        return [compact]
    pf.require(moment == "V0", "unknown pair moment")
    return [compact, charged("G", pf.G, 0)]


def position(flat, radices, axis_indices):
    coordinates = []
    for radix in reversed(radices):
        flat, coordinate = divmod(flat, radix)
        coordinates.append(coordinate)
    pf.require(flat == 0, "feature flat out of range")
    local = 0
    for coordinate, axis in zip(reversed(coordinates), axis_indices):
        pf.require(coordinate in axis, "feature not in charge sector")
        local = local * len(axis) + axis[coordinate]
    return local


def residue(value):
    return Residue(value, 0) if isinstance(value, int) else Residue(*value)


def csr(table, source, target):
    offsets, cols, vals = [0], [], []
    for i in target:
        for col, j in enumerate(source):
            if (i, j) in table:
                cols.append(col)
                vals.append(residue(table[i, j]))
        offsets.append(len(cols))
    # Keep explicit Python owners for the backing arrays during the call.
    backing = ((ct.c_uint64 * len(offsets))(*offsets),
               (ct.c_uint32 * len(cols))(*cols),
               (Residue * len(vals))(*vals))
    return HostMap(len(source), len(target), len(cols), *backing), backing


def pair_sector(kernel, prime, sector, rows, maps, axes, cap):
    moment, charge = sector["moment"], tuple(sector["right_charge"])
    opposite = tuple(-q for q in charge)
    left_rows = sector["left_rows"]
    right_rows = sector["right_rows"]
    left_support = sector["left_flat_support"]
    radices = [radix for _, radix, _, _ in axes]
    src = [{x: i for i, x in enumerate(source)} for _, _, source, _ in axes]
    tgt = [{x: i for i, x in enumerate(target)} for _, _, _, target in axes]
    dims = [len(axis) for axis in src]
    pf.require(dims == [len(axis) for axis in tgt], "opposite-charge dimensions")
    full = math.prod(dims)
    k, nl, nr = len(left_support), len(left_rows), len(right_rows)
    pf.require(full == sector["sector_dimension"], "sector dimension")
    compact = {flat: i for i, flat in enumerate(left_support)}
    selected = [position(flat, radices, tgt) for flat in left_support]
    pf.require(selected == sorted(set(selected)), "target positions")

    left = (Residue * (nl * k))()
    right = (Residue * (nr * full))()
    for row_index, center in enumerate(left_rows):
        for flat, value in rows[moment, opposite][center].items():
            left[row_index * k + compact[flat]] = residue(value)
    for row_index, center in enumerate(right_rows):
        for flat, value in rows[moment, charge][center].items():
            right[row_index * full + position(flat, radices, src)] = residue(value)

    owners = [csr(maps[name], source, target) for name, _, source, target in axes]
    descriptors = (HostMap * len(axes))(*(descriptor for descriptor, _ in owners))
    pf.require([descriptor.nnz for descriptor, _ in owners] == sector["axis_nnz"],
               "sector CSR support")
    expected_bytes = 8 * (3 * nr * full + nl * k + nl * nr) + 4 * k
    expected_bytes += sum(8 * (descriptor.target + 1) + 12 * descriptor.nnz
                          for descriptor, _ in owners)
    pf.require(expected_bytes <= cap, "sector device-byte estimate")
    result = (Residue * (nl * nr))()
    status = kernel(prime, nl, nr, len(dims), (ct.c_size_t * len(dims))(*dims),
                    descriptors, k, (ct.c_uint32 * k)(*selected), left, right, result, cap)
    pf.require(status == 0, f"CUDA sector failure {moment}, R={sector['R']}, q={charge}, status={status}")
    pf.require(all(value.re < prime and value.im < prime for value in result), "noncanonical sector residue")
    return result, expected_bytes


def reduce_pairs(kernel, prime, plan, rows, maps):
    matrices = {(moment, r): [0] * len(group)**2 for moment in pf.MOMENTS[1:]
                for r, group in pf.GROUPS.items()}
    ranks = {r: {center: i for i, center in enumerate(group)} for r, group in pf.GROUPS.items()}
    calls, max_bytes = 0, 0
    cap = min(plan["explicit_device_cap"], plan["conservative_explicit_device_bytes"])
    for sector in plan["sectors"]:
        if sector["skip_structurally_zero"]:
            continue
        axes = sector_axes(sector["moment"], tuple(sector["right_charge"]))
        result, memory = pair_sector(kernel, prime, sector, rows, maps, axes, cap)
        pf.require(all(value.im == 0 for value in result), "nonreal physical sector residue")
        calls += 1
        max_bytes = max(max_bytes, memory)
        moment, r = sector["moment"], sector["R"]
        matrix, rank = matrices[moment, r], ranks[r]
        right_rows = sector["right_rows"]
        for i, left in enumerate(sector["left_rows"]):
            for j, right in enumerate(right_rows):
                index = rank[left] * len(rank) + rank[right]
                matrix[index] = (matrix[index] + result[i * len(right_rows) + j].re) % prime

    means = [0] * 630
    mg = {i: value for (i, _), value in maps["mg"].items()}
    for center, row in rows["Z", ()].items():
        means[center] = sum(value * mg[flat] for flat, value in row.items()) % prime
    pf.require(all(means[i] == 0 for r, group in pf.GROUPS.items() if r != 0 for i in group),
               "nonzero R>0 mean")
    for (moment, r), matrix in matrices.items():
        size = len(pf.GROUPS[r])
        pf.require(all(matrix[i * size + j] == matrix[j * size + i]
                       for i in range(size) for j in range(i)), f"asymmetric matrix {moment}, {r}")
    return means, matrices, calls, max_bytes


def output_records(prime, budget, means, matrices):
    inverse = {name: pow(int(clearing), -1, prime)
               for name, clearing in budget["scalar_clearings"].items()}
    for center in pf.GROUPS[0]:
        yield "M", 0, center, -1, means[center] * inverse["M"] % prime, 0
    for moment in pf.MOMENTS[1:]:
        for r, group in pf.GROUPS.items():
            matrix = matrices[moment, r]
            for index, (left, right) in enumerate(it.product(group, repeat=2)):
                yield moment, r, left, right, matrix[index] * inverse[moment] % prime, 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("f6", type=Path)
    parser.add_argument("e2c", type=Path)
    parser.add_argument("preflight", type=Path)
    parser.add_argument("preflight_sha256")
    parser.add_argument("plan", type=Path)
    parser.add_argument("plan_sha256")
    parser.add_argument("library", type=Path)
    parser.add_argument("library_sha256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    started = time.perf_counter()
    budget = pf.sealed_json(args.preflight, args.preflight_sha256)
    plan = pf.sealed_json(args.plan, args.plan_sha256)
    denom, norm = validate_budget(budget)
    prime = budget["primes"][0]
    pf.require(plan["first_prime"] == prime, "not the first registered pair prime")
    pf.require(pf.digest(args.library) == args.library_sha256, "library digest mismatch")
    mf, me = pf.check_manifests(args.f6, args.e2c)
    rational_maps, map_den, map_norm = pf.read_maps(args.e2c, me)
    pf.require(all(map_den[name] == denom[name] and map_norm[name] == norm[name]
                   for name in rational_maps), "local map preflight mismatch")
    rows, maps, support = read_center_rows(args.f6, mf, rational_maps, denom, norm, prime)
    reconstructed = pf.plan(support, rational_maps, budget, pf.sample_keys())
    pf.require(json.loads(json.dumps(reconstructed)) == plan, "sector plan mismatch")
    packing_seconds = time.perf_counter() - started
    args.output.mkdir(exist_ok=False)
    kernel = load_kernel(args.library)
    sector_start = time.perf_counter()
    means, matrices, calls, max_bytes = reduce_pairs(kernel, prime, plan, rows, maps)
    sector_seconds = time.perf_counter() - sector_start
    pf.require(calls == sum(not row["skip_structurally_zero"] for row in plan["sectors"]),
               "executed sector count")
    csv_path, bin_path = args.output / "residues.csv", args.output / "residues.bin"
    count = 0
    with csv_path.open("x", newline="") as stream, bin_path.open("xb") as binary:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("moment", "R", "left_center_flat", "right_center_flat", "re", "im"))
        for record in output_records(prime, budget, means, matrices):
            writer.writerow(record)
            binary.write(struct.pack("<II", *record[-2:]))
            count += 1
    pf.require(count == plan["logical_entries"] == 480439 and
               bin_path.stat().st_size == plan["raw_bytes_per_prime"] == count * 8,
               "pilot output cardinality")
    pf.write(args.output / "manifest.json",
             {"schema": "N41F9-first-prime-unscaled-ordered-pairs-v1",
              "prime": prime, "inventory_index": 0, "entries": count, "means": 99, "zero_means_checked": 531,
              "pair_entries_per_moment": 96068, "pair_moments": list(pf.MOMENTS[1:]),
              "all_pairs_transpose_check": True, "all_imaginary_residues_zero": True,
              "charge_sector_calls": calls, "max_explicit_device_bytes": max_bytes,
              "axis_complex_products": plan["axis_complex_products_upper"],
              "gemm_complex_products": plan["gemm_complex_products_upper"],
              "padded_gemm_complex_products": plan["padded_gemm_complex_products"],
              "input_and_packing_seconds": packing_seconds, "sector_seconds": sector_seconds,
              "elapsed_seconds_before_manifest": time.perf_counter() - started,
              "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              "explicit_device_cap": plan["explicit_device_cap"],
              "F6_manifest_sha256": pf.F6_SEAL, "E2c_manifest_sha256": pf.E2C_SEAL,
              "preflight_sha256": args.preflight_sha256, "pilot_plan_sha256": args.plan_sha256,
              "library_sha256": args.library_sha256,
              "sha256": {path.name: pf.digest(path) for path in (csv_path, bin_path)}})
    print(f"sealed {count} unscaled residues for p={prime}; {calls} GPU sectors")


if __name__ == "__main__":
    main()

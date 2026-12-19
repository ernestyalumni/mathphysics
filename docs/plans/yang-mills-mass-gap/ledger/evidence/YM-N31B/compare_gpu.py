#!/usr/bin/env python3
"""Compare a frozen CUDA run against independent CPU and directed formulas."""

import argparse
import csv
from decimal import Decimal as D
import json
from pathlib import Path

from cpu_reader import (
    GPU_TOL, MODES, ORACLE_HASH, RATIO_TOL, TEMPERATURES,
    check_graph, demand, numeric_json, sha, update_max, zero_matrix,
)


def read_cuda(path, n):
    result = [
        {"x": None, "w": None, "matrices": {mode: zero_matrix(n) for mode in MODES}}
        for _ in TEMPERATURES
    ]
    keys = set()
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        demand(reader.fieldnames == ["fixture", "x", "w", "mode", "i", "j", "value"],
               "unexpected CUDA table header")
        for item in reader:
            k, i, j = (int(item["fixture"]), int(item["i"]), int(item["j"]))
            mode = item["mode"]
            demand(0 <= k < len(TEMPERATURES) and 0 <= i < n and 0 <= j < n
                   and mode in MODES, "unexpected CUDA index")
            key = (k, mode, i, j)
            demand(key not in keys, "duplicate CUDA scalar")
            keys.add(key)
            x, w, value = D(item["x"]), D(item["w"]), D(item["value"])
            demand(all(q.is_finite() for q in (x, w, value)), "nonfinite CUDA value")
            record = result[k]
            if record["x"] is None:
                record["x"], record["w"] = x, w
            demand(record["x"] == x and record["w"] == w, "inconsistent temporal ratios")
            record["matrices"][mode][i][j] = value
    demand(len(keys) == len(TEMPERATURES) * len(MODES) * n * n,
           "missing CUDA scalar")
    return result


def compare_entries(records, cpu_records, n, stats, synthetic=False):
    for k, (row, cpu) in enumerate(zip(records, cpu_records)):
        for key in ("x", "w"):
            error = abs(row[key] - D(cpu[key]))
            update_max(stats, "cuda_cpu_ratio", error)
            demand(error <= RATIO_TOL, "CUDA vs CPU Bessel ratio")
        for mode in MODES:
            for i in range(n):
                for j in range(n):
                    actual = row["matrices"][mode][i][j]
                    expected = D(cpu["matrices"][mode][i][j])
                    error = abs(actual - expected)
                    update_max(stats, "cuda_synthetic" if synthetic else "cuda_cpu_matrix", error)
                    demand(error <= GPU_TOL * (1 + abs(expected)),
                           f"CUDA CPU mismatch at {k} {mode} ({i},{j})")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cpu", type=Path, required=True)
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--gpu-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    oracle_raw = args.oracle.read_bytes()
    demand(sha(oracle_raw) == ORACLE_HASH, "untrusted oracle")
    oracle = json.loads(oracle_raw)["results"]
    cpu_raw = args.cpu.read_bytes()
    cpu = json.loads(cpu_raw)
    stats, hashes, lows = {}, {}, {}
    primary_count = 0

    for case, graph_name in (("cube1", "one"), ("cube2", "two")):
        graph = cpu["graphs"][case]["Q"]
        n = len(graph)
        path = args.gpu_dir / (case + ".tsv")
        hashes[path.name] = sha(path.read_bytes())
        records = read_cuda(path, n)
        compare_entries(records, cpu["graphs"][case]["records"], n, stats)
        lows[case] = []
        for k, row in enumerate(records):
            check_graph(row["matrices"], graph, row["x"], row["w"], oracle[k],
                        graph_name, GPU_TOL, stats)
            # Lowest values have already been checked by check_graph.
            from cpu_reader import jacobi_lowest
            lows[case].append({
                mode: jacobi_lowest(row["matrices"][mode]) for mode in MODES
            })
        primary_count += len(records) * len(MODES) * n * n

    control_records = {}
    for name in ("signed-control", "sign-mutation"):
        path = args.gpu_dir / (name + ".tsv")
        hashes[path.name] = sha(path.read_bytes())
        records = read_cuda(path, 2)
        compare_entries(records, cpu["controls"][name], 2, stats, synthetic=True)
        control_records[name] = records

    for base, flipped in zip(control_records["signed-control"],
                             control_records["sign-mutation"]):
        w = base["w"]
        full_weight = D("0.5") + w ** 4 / (1 - w ** 4)
        for mode, target in (("full", full_weight / 4), ("mag", D(0)),
                             ("elec", D("0.125"))):
            for i in range(2):
                for j in range(2):
                    actual = flipped["matrices"][mode][i][j] - base["matrices"][mode][i][j]
                    expected = target if i != j else D(0)
                    error = abs(actual - expected)
                    update_max(stats, "cuda_sign_mutation", error)
                    demand(error <= GPU_TOL * (1 + abs(expected)), "CUDA sign mutation difference")
    demand(primary_count == 4239, "unexpected primary comparison count")
    output = numeric_json({
        "primary_count": primary_count, "synthetic_count": 216,
        "max_errors": stats, "raw_output_hashes": hashes,
        "cpu_hash": sha(cpu_raw), "oracle_hash": ORACLE_HASH,
        "lowest": lows,
    })
    demand(not args.output.exists(), "refusing to overwrite comparison")
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"sha256": sha(args.output.read_bytes()),
                      "max_errors": numeric_json(stats),
                      "primary_count": primary_count}, sort_keys=True))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Manifesting entry point for separately dispatched GLUE6li pilot stages."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

CHECKS = {"fixed_pins_unchanged": True, "norms_passed": True,
          "rejection_cap_hits": 0, "envelope_failures": 0}
OUTER = [{"chain": c, "round": r, "seed": 7326061100+c}
         for c in range(2) for r in (500, 540)]
DEPENDENCIES = {
    "GLUE6r coupling.cu": "ddfd0492994836dbbce1676e81ea96e3662904581db131564bca6f33728db29c",
    "GLUE3 su2_device.cuh": "fc7156d45ae59b13b176b74103b41563ed0d63fbce58b58cc69e02d1b85e8862",
}
SCHEMA_SYNTHETIC = "GLUE6LI-paired-synthetic-v1"
SCHEMA_TIMING = "GLUE6LI-outer-timing-v1"
SCHEMA_PILOT = "GLUE6LI-paired-pilot-v1"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def sha(value):
    require(isinstance(value, str) and len(value) == 64 and
            all(ch in "0123456789abcdef" for ch in value), "SHA format")
    return value


def unique(entries):
    result = {}
    for key, value in entries:
        require(key not in result, "duplicate JSON key")
        result[key] = value
    return result


def read_json(path):
    return json.loads(path.read_text(), object_pairs_hook=unique)


def write_json(path, value):
    temporary = path.with_name(path.name + ".part")
    with temporary.open("x") as stream:
        json.dump(value, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    require(not path.exists(), "refusing to overwrite receipt")
    os.rename(temporary, path)


def provenance(args):
    directory = Path(__file__).resolve().parent
    geometry = args.geometry.resolve()
    files = {name: digest(geometry/name) for name in ("geometry.txt", "geometry.json", "pin_keys.csv")}
    require(files["geometry.txt"] == sha(args.geometry_sha256), "geometry hash")
    require(digest(args.binary) == sha(args.library_sha256), "binary hash")
    expected = {"schema": "GLUE6LI1", "free_links": 80, "full_pins": 5056,
                "full_shell": 48, "plaquettes": 248, "D_key": [1, 0, 0, 0, 0],
                "V_key": [3, -1, 0, 0, 1]}
    geo = read_json(geometry/"geometry.json")
    require(all(geo.get(key) == value for key, value in expected.items()), "geometry metadata")
    return {"geometry_sha256": args.geometry_sha256,
            "source_sha256": digest(directory/"paired_pilot.cu"),
            "library_sha256": args.library_sha256,
            "host_source_sha256": digest(Path(__file__).resolve()),
            "geometry_source_sha256": digest(directory/"paired_pilot_geometry.py"),
            "geometry_files_sha256": files, "dependency_sha256": DEPENDENCIES}


def read_stage(path, expected_hash, common, schema):
    manifest = path/"manifest.json"
    require(digest(manifest) == sha(expected_hash), "Stage A receipt seal")
    result = read_json(manifest)
    require(result["schema"] == schema and result["status"] == "complete" and
            all(result[key] == value for key, value in common.items()), "Stage A source/schema mismatch")
    for name, value in result["sha256"].items():
        require(digest(path/name) == sha(value), "Stage A raw seal")
    require(math.isfinite(result["wall_seconds"]) and 0 < result["wall_seconds"] <= 60,
            "Stage A time")
    return result


def validate_stage_a(args, common):
    required = ("zero_dir", "zero_sha256", "benchmark_dir", "benchmark_sha256",
                "probe_dir", "probe_sha256", "gate_receipt_sha256",
                "primary_reducer_sha256", "independent_reducer_sha256")
    require(all(getattr(args, key) is not None for key in required), "Stage B gates not supplied")
    zero = read_stage(args.zero_dir, args.zero_sha256, common, SCHEMA_SYNTHETIC)
    bench = read_stage(args.benchmark_dir, args.benchmark_sha256, common, SCHEMA_SYNTHETIC)
    probe = read_stage(args.probe_dir, args.probe_sha256, common, SCHEMA_TIMING)
    for row, name, seed, beta, equality in ((zero, "zero", 7326061000, "0", True),
                                           (bench, "benchmark", 7326061001, "2.3898", None)):
        require(row["case"] == name and row["seed"] == seed and row["beta"] == beta and
                row["pairs"] == 64 and row["cases"] == 1 and row["checkpoints"] == [100, 200] and
                row["mode"] == "scaled-maximal" and row["producer_checks"] == CHECKS and
                row["beta0_free_pairs_equal"] is equality and
                set(row["sha256"]) == {"pins.csv", "endpoints.csv"}, "Stage A synthetic metadata")
    require(probe["side"] == 16 and probe["rounds"] == 10 and probe["seed"] == 7326061002 and
            probe["beta"] == "2.3898" and set(probe["sha256"]) == {"trajectory.csv"},
            "Stage A outer probe metadata")
    plan = 2*(108*probe["wall_seconds"]+8*bench["wall_seconds"])
    require(plan <= 240.0, "registered Stage B timing gate")
    directory = Path(__file__).resolve().parent
    require(digest(directory/"reduce_paired_pilot.py") == sha(args.primary_reducer_sha256),
            "primary reader source changed")
    return {"zero_receipt_sha256": args.zero_sha256, "benchmark_receipt_sha256": args.benchmark_sha256,
            "outer_probe_receipt_sha256": args.probe_sha256, "projected_seconds": plan,
            "independent_gate_receipt_sha256": sha(args.gate_receipt_sha256),
            "primary_reducer_sha256": args.primary_reducer_sha256,
            "independent_reducer_sha256": sha(args.independent_reducer_sha256)}


def run_command(args, command, logfile, deadline):
    remaining = deadline-time.perf_counter()
    require(remaining > 0, "group cap expired")
    env = os.environ.copy()
    # Device selection is explicit in the coordinating process, not hidden here.
    require(env.get("CUDA_DEVICE_ORDER") == "PCI_BUS_ID" and
            env.get("CUDA_VISIBLE_DEVICES") == "1", "registered desktop RTX3060 selection")
    with logfile.open("x") as stream:
        result = subprocess.run([str(args.binary.resolve()), *map(str, command)],
                                stdout=stream, stderr=subprocess.STDOUT, env=env,
                                timeout=remaining, check=False)
    require(result.returncode == 0, f"producer exit {result.returncode}: {logfile.name}")


def count_rows(path, header):
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == header, "raw header " + path.name)
        count = 0
        for row in reader:
            require(len(row) == len(header), "raw field cardinality")
            count += 1
    return count


def verify_rows(root, cases, pairs):
    pins = ("case", "kind", "t", "x", "u", "v", "dir", "q0", "q1", "q2", "q3")
    endpoints = ("case", "start", "pair", "sweep",
                 "d000", "d001", "d002", "d003", "d100", "d101", "d102", "d103")
    require(count_rows(root/"pins.csv", pins) == cases*(5056+48), "pin count")
    require(count_rows(root/"endpoints.csv", endpoints) == cases*pairs*2, "endpoint count")


def trajectory_rows(path, expected):
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == ("chain", "round", "seed", "plaquette", "save_case"),
                "trajectory header")
        keys = []
        for row in reader:
            require(len(row) == 5 and math.isfinite(float(row[3])) and abs(float(row[3]))<=1.0+1e-12,
                    "trajectory plaquette")
            keys.append(tuple(int(row[i]) for i in (0, 1, 2, 4)))
        require(keys == expected, "trajectory order/count")


def execute(args):
    common = provenance(args)
    gate = validate_stage_a(args, common) if args.stage == "stage-b" else None
    root = args.output
    root.mkdir(exist_ok=False)
    started = time.perf_counter()
    cap = 300 if args.stage == "stage-b" else 60
    deadline = started+cap
    geo = args.geometry/"geometry.txt"
    try:
        if args.stage in ("zero", "benchmark"):
            benchmark = args.stage == "benchmark"
            run_command(args, ("synthetic", geo, args.stage, root/"pins.csv", root/"endpoints.csv"),
                        root/"producer.log", deadline)
            verify_rows(root, 1, 64)
            value = {**common, "schema": SCHEMA_SYNTHETIC, "case": args.stage,
                     "beta": "2.3898" if benchmark else "0", "cases": 1, "pairs": 64,
                     "checkpoints": [100, 200], "mode": "scaled-maximal",
                     "seed": 7326061001 if benchmark else 7326061000,
                     "producer_checks": CHECKS, "beta0_free_pairs_equal": None if benchmark else True,
                     "sha256": {name: digest(root/name) for name in ("pins.csv", "endpoints.csv")}}
        elif args.stage == "outer-probe":
            run_command(args, ("outer-probe", root/"trajectory.csv"), root/"producer.log", deadline)
            trajectory_rows(root/"trajectory.csv", [(0, 10, 7326061002, -1)])
            value = {**common, "schema": SCHEMA_TIMING, "beta": "2.3898", "side": 16,
                     "rounds": 10, "seed": 7326061002,
                     "sha256": {"trajectory.csv": digest(root/"trajectory.csv")}}
        else:
            outer_started = time.perf_counter()
            run_command(args, ("outer-pins", root/"pins.csv", root/"trajectory.csv"),
                        root/"outer.log", deadline)
            outer_seconds = time.perf_counter()-outer_started
            expected_trajectory = [(c, r, 7326061100+c, 2*c+(r==540) if r in (500, 540) else -1)
                                   for c in range(2) for r in (100, 200, 300, 400, 500, 540)]
            trajectory_rows(root/"trajectory.csv", expected_trajectory)
            inner_started = time.perf_counter()
            run_command(args, ("paired", geo, root/"pins.csv", root/"endpoints.csv"),
                        root/"paired.log", deadline)
            inner_seconds = time.perf_counter()-inner_started
            verify_rows(root, 4, 128)
            value = {**common, "schema": SCHEMA_PILOT, "beta": "2.3898", "cases": 4, "pairs": 128,
                     "checkpoints": [100, 200], "mode": "scaled-maximal", "outer": OUTER,
                     "inner_seeds": [7326061200+i for i in range(4)],
                     "producer_checks": CHECKS, "stage_a_gate": gate,
                     "outer_seconds": outer_seconds, "inner_seconds": inner_seconds,
                     "outer_trajectory_sha256": digest(root/"trajectory.csv"),
                     "sha256": {name: digest(root/name) for name in ("pins.csv", "endpoints.csv")}}
        elapsed = time.perf_counter()-started
        require(elapsed <= cap, "group wall cap")
        value.update({"wall_seconds": elapsed, "status": "complete"})
        write_json(root/"manifest.json", value)
    except BaseException as error:
        write_json(root/"failure.json", {"type": type(error).__name__, "message": str(error),
                                        "wall_seconds": time.perf_counter()-started})
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("zero", "benchmark", "outer-probe", "stage-b"))
    parser.add_argument("geometry", type=Path)
    parser.add_argument("geometry_sha256")
    parser.add_argument("binary", type=Path)
    parser.add_argument("library_sha256")
    parser.add_argument("output", type=Path)
    for name in ("zero", "benchmark", "probe"):
        parser.add_argument("--"+name+"-dir", type=Path)
        parser.add_argument("--"+name+"-sha256")
    parser.add_argument("--gate-receipt-sha256")
    parser.add_argument("--primary-reducer-sha256")
    parser.add_argument("--independent-reducer-sha256")
    execute(parser.parse_args())


if __name__ == "__main__":
    main()

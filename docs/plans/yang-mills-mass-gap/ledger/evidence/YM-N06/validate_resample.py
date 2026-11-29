#!/usr/bin/env python3
"""Generate a small deterministic synthetic stream and validate resample.py.

This is an oracle for paired resampling and connected-correlator shift
invariance, not a lattice simulation or a production uncertainty estimate.
All generated files are written under a caller-supplied external directory.
"""
import argparse
import hashlib
import json
import math
import random
import subprocess
import sys
from pathlib import Path

import resample


def write_stream(path, measurements=256, nt=16, shifted=False):
    rng = random.Random(918273)
    shifts = [3.1, -2.2, 1.7, -0.4]
    with path.open("w") as stream:
        for _ in range(measurements):
            common = rng.gauss(0.0, 0.35)
            rows = []
            for level in range(4):
                phase = 0.37 * level
                amplitude = 1.0 + 0.13 * level
                row = []
                for t in range(nt):
                    angle = 2 * math.pi * t / nt
                    periodic = (math.cos(angle) + 0.20 * math.sin(2 * angle + phase)
                                + 0.10 * math.cos(3 * angle + 0.61 * level))
                    value = amplitude * (1 + 0.25 * common) * periodic + 0.015 * rng.gauss(0, 1)
                    if shifted:
                        value += shifts[level]
                    row.append(value)
                rows.append(row)
            for level, row in enumerate(rows):
                stream.write(str(level) + "\t" + "\t".join(f"{x:.12e}" for x in row) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=24)
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error("at least two replicates are required")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    raw = args.output_dir / "periodic.tsv"
    shifted = args.output_dir / "periodic-shifted.tsv"
    short = args.output_dir / "short-replica.tsv"
    write_stream(raw, measurements=258)
    write_stream(shifted, measurements=258, shifted=True)
    write_stream(short, measurements=255)

    def manifest(path):
        return {
            "data_kind": "synthetic", "seed": 20261128, "replicates": args.replicates,
            "ensembles": [{
                "name": "paired-synthetic", "n": 4, "beta": 2.0, "L": 8,
                "bins_per_replica": 16,
                "replicas": [{"plaquette": path.name, "torelon": path.name}],
            }],
        }

    outputs = []
    for label, path in (("base", raw), ("shifted", shifted)):
        manifest_path = args.output_dir / f"manifest-{label}.json"
        manifest_path.write_text(json.dumps(manifest(path), indent=1) + "\n")
        result = resample.run(manifest_path)
        assert result["manifest_sha256"] == hashlib.sha256(manifest_path.read_bytes()).hexdigest()
        provenance = result["ensembles"][0]["provenance"][0]
        assert provenance["used_measurements"] == 256 and provenance["dropped_trailing"] == 2
        (args.output_dir / f"result-{label}.json").write_text(json.dumps(result, indent=1) + "\n")
        outputs.append(result)

    base, shifted_result = outputs
    correlation = base["ensembles"][0]["paired_ET_m0_correlation"]
    assert correlation is not None and abs(correlation - 1.0) < 1e-10, correlation
    central_differences = []
    for left, right in zip(base["central_estimates"], shifted_result["central_estimates"]):
        for key in ("ET", "m0", "x", "conditional_F"):
            difference = abs(left[key] - right[key])
            central_differences.append(difference)
            assert difference < 1e-9, (key, difference)
    assert base["data_kind"] == shifted_result["data_kind"] == "synthetic"

    def expect_failure(label, exception, action):
        try:
            action()
        except exception:
            return label
        raise AssertionError(f"{label}: invalid input was accepted")

    failure_checks = []
    missing_kind = manifest(raw)
    del missing_kind["data_kind"]
    missing_kind_path = args.output_dir / "manifest-missing-kind.json"
    missing_kind_path.write_text(json.dumps(missing_kind) + "\n")
    failure_checks.append(expect_failure(
        "explicit data_kind required", ValueError, lambda: resample.run(missing_kind_path, 2)))

    unequal = manifest(raw)
    unequal["ensembles"][0]["replicas"].append({"plaquette": short.name, "torelon": short.name})
    unequal_path = args.output_dir / "manifest-unequal-replicas.json"
    unequal_path.write_text(json.dumps(unequal) + "\n")
    failure_checks.append(expect_failure(
        "unequal pooled replica block sizes rejected", ValueError,
        lambda: resample.run(unequal_path, 2)))

    mismatched_group = manifest(raw)
    second = json.loads(json.dumps(mismatched_group["ensembles"][0]))
    second["name"] = "mismatched-block-count"
    second["bins_per_replica"] = 8
    mismatched_group["ensembles"][0]["bootstrap_group"] = "asserted-alignment"
    second["bootstrap_group"] = "asserted-alignment"
    mismatched_group["ensembles"].append(second)
    mismatched_group_path = args.output_dir / "manifest-mismatched-group.json"
    mismatched_group_path.write_text(json.dumps(mismatched_group) + "\n")
    failure_checks.append(expect_failure(
        "mismatched explicit bootstrap group rejected", ValueError,
        lambda: resample.run(mismatched_group_path, 2)))

    dimension = len(resample.primaries([[0.0] * 16 for _ in range(4)], 16))
    zero_block = {"size": 1, "torelon": [0.0] * dimension}
    failure_checks.append(expect_failure(
        "invalid correlator is fatal", ValueError,
        lambda: resample.effective_energy([zero_block] * 3, [0, 1, 2], "torelon")))

    # Independent algebraic crossing oracle, including explicit endpoint and no-crossing cases.
    records = [
        {"n": 4, "x": 1.0, "conditional_F": 0.02, "beta": 2.0},
        {"n": 4, "x": 2.0, "conditional_F": 0.01, "beta": 2.1},
    ]
    found = resample.crossing(records, 4, "conditional_F")
    fraction = math.log((1 / 80) / 0.02) / math.log(0.01 / 0.02)
    assert abs(found[0] - (1.0 + fraction)) < 1e-14
    assert abs(found[1] - (2.0 + 0.1 * fraction)) < 1e-14
    exact = [dict(records[0], conditional_F=1 / 80), dict(records[1], conditional_F=1 / 80)]
    assert resample.crossing(exact, 4, "conditional_F") == [1.0, 2.0]
    no_crossing = [dict(records[0], conditional_F=0.02), dict(records[1], conditional_F=0.03)]
    assert resample.crossing(no_crossing, 4, "conditional_F") is None
    summary = resample.crossing_summary(records, [records, no_crossing], 4, "conditional_F")
    assert summary["crossings_found"] == 1 and summary["no_crossing_in_sampled_range"] == 1

    protected_output = args.output_dir / "result-base.json"
    before = protected_output.read_bytes()
    refused = subprocess.run(
        [sys.executable, str(Path(resample.__file__)), "--manifest",
         str(args.output_dir / "manifest-base.json"), "--output", str(protected_output),
         "--replicates", "2"], capture_output=True, text=True, check=False)
    assert refused.returncode != 0 and "refusing to overwrite" in refused.stderr
    assert protected_output.read_bytes() == before
    failure_checks.append("existing output refused without modification")

    report = {
        "result": "PASS",
        "data_kind": "synthetic only; no production inference",
        "replicates_per_fixture": args.replicates,
        "paired_correlation": correlation,
        "maximum_central_constant_shift_difference": max(central_differences),
        "crossing_oracle": found,
        "no_crossing_accounting": summary["no_crossing_in_sampled_range"],
        "checks": [
            "identical paired channels retain correlation one under shared block indices",
            "per-operator constant shifts leave connected central estimates invariant",
            "log-linear crossing agrees with an independent algebraic evaluation",
            "a no-crossing replicate is counted and is not converted to seed nonexistence",
            "exact-threshold endpoints are handled without division by zero",
            "two trailing measurements are reported and excluded by equal-size blocking",
            "the report is bound to the exact manifest bytes by SHA-256",
        ] + failure_checks,
        "not_checked": [
            "production streams, production crossing uncertainty, and independently justified cross-ensemble alignment",
            "CUDA, thermalization, block-length sensitivity, and finite-time/model systematics",
        ],
    }
    report_path = args.output_dir / "validation.json"
    report_path.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic reconstruction from the pinned N34B scalar records."""

import argparse
import csv
from decimal import Decimal, getcontext
import hashlib
import io
import json
from pathlib import Path

D = Decimal
getcontext().prec = 60

CPU_HASH = "2909cd38806ea1dd7ff762fb2c2e08e5144b56c45fadfcb6037d08d8bcab49b8"
GPU_HASH = "8a6630ae8dac2d5cd9d0d56c69e8bfdb27471f43c4a01fed5caf4d5d236efc8c"
FIXTURES = tuple(map(D, ("0", ".01", ".05", ".1", ".5", "1", "2.3898", "3", "4")))
GRID = {(cap, order) for cap in (8, 16, 32) for order in (32, 64, 128)}
TOL = D("5e-10")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_records(path, digest, gpu=False):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == digest, "unexpected input digest")
    records = {}
    for row in csv.DictReader(io.StringIO(raw.decode("utf-8"))):
        actual_beta = D(row["beta"])
        beta = min(FIXTURES, key=lambda value: abs(value - actual_beta))
        require(abs(beta - actual_beta) <= D("1e-12"), "unexpected beta")
        if gpu:
            key = (beta, int(row["cap"]), int(row["order"]))
            require(key[1:] in GRID, "unexpected grid point")
        else:
            key = beta
        require(key not in records, "duplicate record")
        records[key] = row
    expected = (
        {(beta, cap, order) for beta in FIXTURES for cap, order in GRID}
        if gpu else set(FIXTURES)
    )
    require(set(records) == expected, "missing record")
    return records


def roots_by_quadratic(a, b, r):
    s = 3 * r
    c = 1 + s
    determinant = c * c - s * s
    discriminant = c * c * (a - b) ** 2 + 4 * a * b * s * s
    require(determinant > 0 and discriminant >= 0, "invalid pencil")
    center = (a + b) * c
    spread = discriminant.sqrt()
    return (center - spread) / (2 * determinant), (center + spread) / (2 * determinant)


def roots_by_whitening(a, b, r):
    scale = 1 + 6 * r
    require(scale > 0, "nonpositive covariance")
    # In the even/odd group basis, C has diagonal (scale, 1).
    midpoint = (a + b) / 2
    m00 = midpoint / scale
    m11 = midpoint
    m01 = (a - b) / (2 * scale.sqrt())
    spread = ((m00 - m11) ** 2 + 4 * m01 ** 2).sqrt()
    return (m00 + m11 - spread) / 2, (m00 + m11 + spread) / 2


def derive(row, beta):
    variance, d2, d3, given_sum = (D(row[key]) for key in ("var", "D2", "D3", "R"))
    require(all(v.is_finite() for v in (variance, d2, d3, given_sum)), "nonfinite input")
    c = d3 / 3
    require(c > 0 and d2 > 0 and variance > 0, "nonpositive scalar data")
    q = (2 * c - d2) / (4 * c)
    r = (variance - 6 * c) / (36 * c)
    require(q >= D("-5e-11") and q < D("0.5"), "q outside numerical gate")
    require(r >= D("-5e-11"), "r outside numerical gate")
    if beta != 0:
        require(q > 0, "nonzero beta q sign failed")
    direct = roots_by_quadratic(D(3), 3 - 4 * q, r)
    whitened = roots_by_whitening(D(3), 3 - 4 * q, r)
    require(max(abs(a - b) for a, b in zip(direct, whitened)) <= D("1e-50"),
            "algebraic root representations disagree")
    minimum = min(direct[0], D(3), 3 - q)
    uniform = (3 - 2 * q) / (1 + 6 * r)
    require(all(value > 0 for value in (*direct, 3 - q)), "nonpositive Ritz eigenvalue")
    require(abs(minimum - direct[0]) <= TOL * (1 + abs(direct[0])),
            "constant sector is not minimum")
    require(minimum <= uniform + TOL * (1 + abs(uniform)), "trial span exceeds sum")
    require(abs(uniform - given_sum) <= TOL * (1 + abs(given_sum)), "scalar recomposition")
    if beta == 0:
        require(all(abs(value - 3) <= D("1e-12") for value in (*direct, 3 - q)),
                "Haar gate")
        weight = None
        slope = None
    else:
        denominator = 3 - direct[0] * (1 + 3 * r)
        require(denominator > 0, "undefined lower-to-upper ratio")
        weight = 3 * r * direct[0] / denominator
        slope = (3 - minimum) / beta**2
    return {
        "c": c, "q": q, "r": r, "constant_min": direct[0], "constant_max": direct[1],
        "std_lower": D(3), "std_upper": 3 - q, "minimum": minimum,
        "uniform": uniform, "weight_lower_to_upper": weight, "small_beta_coefficient": slope,
    }


def round_output(data):
    if isinstance(data, Decimal):
        return format(data, ".18g")
    if isinstance(data, dict):
        return {key: round_output(value) for key, value in data.items()}
    if isinstance(data, list):
        return [round_output(value) for value in data]
    return data


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cpu", type=Path, required=True)
    parser.add_argument("--gpu", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), "refusing to overwrite result")
    cpu = {beta: derive(row, beta)
           for beta, row in read_records(args.cpu, CPU_HASH).items()}
    gpu = {key: derive(row, key[0])
           for key, row in read_records(args.gpu, GPU_HASH, gpu=True).items()}

    compared = ("constant_min", "constant_max", "std_lower", "std_upper", "minimum")
    absolute = {name: D(0) for name in compared}
    absolute_hi = {name: D(0) for name in compared}
    for (beta, cap, order), row in gpu.items():
        reference = cpu[beta]
        for name in compared:
            error = abs(row[name] - reference[name])
            require(error <= TOL * (1 + abs(reference[name])),
                    f"CPU/GPU {beta}, {cap}, {order}, {name} mismatch")
            absolute[name] = max(absolute[name], error)
            if (cap, order) == (32, 128):
                absolute_hi[name] = max(absolute_hi[name], error)
    result = {
        "source_pin": "b2d60d5d3aa8750ce4074614c32a7850806c95aa",
        "input_hashes": {"independent_opus_cpu": CPU_HASH, "desktop_and_laptop": GPU_HASH},
        "cpu_records": len(cpu), "gpu_records": len(gpu),
        "max_absolute_reader_difference_all_grid": absolute,
        "max_absolute_reader_difference_hi_grid": absolute_hi,
        "high_grid_comparison": [
            {"beta": beta, "gpu": gpu[beta, 32, 128], "cpu": cpu[beta]}
            for beta in FIXTURES
        ],
    }
    args.output.write_text(json.dumps(round_output(result), indent=2) + "\n")
    print(json.dumps(round_output({
        "counts": [len(cpu), len(gpu)], "max_difference": absolute,
        "max_hi_difference": absolute_hi,
        "minimum": [[beta, gpu[beta, 32, 128]["minimum"]] for beta in FIXTURES],
    }), sort_keys=True))


if __name__ == "__main__":
    main()

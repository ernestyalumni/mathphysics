#!/usr/bin/env python3
"""Primary, frozen Stage B paired endpoint diagnostic; no acquisition code."""
import argparse
import csv
import hashlib
import itertools as it
import json
import math
import statistics as stats
from pathlib import Path

SCHEMA = "GLUE6LI-paired-pilot-v1"
CASES, PAIRS = 4, 128
CHECKPOINTS = (100, 200)
STARTS = ("cold", "haar")
PIN_HEADER = ("case", "kind", "t", "x", "u", "v", "dir", "q0", "q1", "q2", "q3")
ENDPOINT_HEADER = ("case", "start", "pair", "sweep",
                   "d000", "d001", "d002", "d003",
                   "d100", "d101", "d102", "d103")
OUTER = [{"chain": chain, "round": round_, "seed": 7326061100+chain}
         for chain in range(2) for round_ in (500, 540)]
INNER = [7326061200+i for i in range(CASES)]
THRESHOLD = 1/79
D0 = 2/math.sqrt(79)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate manifest key")
        result[key] = value
    return result


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha(value):
    require(isinstance(value, str) and len(value) == 64 and
            all(c in "0123456789abcdef" for c in value), "invalid SHA-256")
    return value


def integer(value):
    n = int(value)
    require(str(n) == value, "noncanonical integer")
    return n


def norm(q):
    return math.sqrt(math.fsum(x*x for x in q))


def quaternion(fields):
    q = tuple(map(float, fields))
    require(len(q) == 4 and all(math.isfinite(x) for x in q) and
            abs(math.fsum(x*x for x in q)-1) <= 1e-12, "invalid unit quaternion")
    return q


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def conjugate(a):
    return (a[0], -a[1], -a[2], -a[3])


def multiply(a, b):
    # Native GLUE3/GLUE6r convention: negative vector cross product.
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+b0*a1-(a2*b3-a3*b2),
            a0*b2+b0*a2-(a3*b1-a1*b3),
            a0*b3+b0*a3-(a1*b2-a2*b1))


def site_links(cell):
    for offset in it.product((0, 1), repeat=4):
        anchor = tuple(2*c+o for c, o in zip(cell, offset, strict=True))
        for direction in range(4):
            yield (*anchor, direction)


def pin_keys():
    c, y = (0, 0, 0, 0), (1, -1, 0, 0)
    z = sorted(key for cell in it.product((-1, 0, 1), repeat=4)
               if cell not in (c, y) for key in site_links(cell))
    shell = sorted(key for key in site_links(y) if key[0] == 3 or key[1] == -2)
    require(len(z) == 5056 and len(shell) == 48, "fixed pin geometry")
    for case in range(CASES):
        for kind, keys in (("z", z), ("shell0", shell)):
            for key in keys:
                yield case, kind, key


def read_pins(path):
    z_frame = {}
    # b=(1,0,0,0); negative-u opposite path uses these three pins.
    needed = ((1, 0, -1, 0, 2), (1, 0, -1, 0, 0), (2, 0, -1, 0, 2))
    for case in range(CASES):
        z_frame[case] = {}
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == PIN_HEADER, "pin header")
        for expected, row in zip(pin_keys(), reader, strict=True):
            require(len(row) == 11, "pin field count")
            case, kind = integer(row[0]), row[1]
            key = tuple(map(integer, row[2:7]))
            require((case, kind, key) == expected, "pin key/order")
            value = quaternion(row[7:])
            if kind == "z" and key in needed:
                z_frame[case][key] = value
    frames = {}
    for case, values in z_frame.items():
        require(set(values) == set(needed), "missing common frame pins")
        a, b, c = (values[key] for key in needed)
        frames[case] = multiply(multiply(conjugate(a), b), c)
        require(abs(norm(frames[case])-1) <= 1e-10, "frame product norm")
    return frames


def endpoint_keys():
    for case in range(CASES):
        for pair in range(PAIRS):
            start = STARTS[pair//(PAIRS//2)]
            for sweep in CHECKPOINTS:
                yield case, start, pair, sweep


def read_endpoints(path, frames):
    records = {}
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == ENDPOINT_HEADER, "endpoint header")
        for expected, row in zip(endpoint_keys(), reader, strict=True):
            require(len(row) == 12, "endpoint field count")
            key = integer(row[0]), row[1], integer(row[2]), integer(row[3])
            require(key == expected, "endpoint key/order")
            q0, q1 = quaternion(row[4:8]), quaternion(row[8:12])
            frame = conjugate(frames[key[0]])
            values = multiply(q0, frame), multiply(q1, frame)
            require(all(abs(norm(q)-1) <= 1e-10 for q in values), "framed endpoint norm")
            records[key] = values
    return records


def manifest(root, expected_sha):
    path = root/"manifest.json"
    require(digest(path) == sha(expected_sha), "manifest seal")
    receipt = json.loads(path.read_text(), object_pairs_hook=unique)
    expected = {"schema": SCHEMA, "beta": "2.3898", "cases": CASES,
                "pairs": PAIRS, "checkpoints": list(CHECKPOINTS), "mode": "scaled-maximal",
                "outer": OUTER, "inner_seeds": INNER, "status": "complete",
                "producer_checks": {"fixed_pins_unchanged": True, "norms_passed": True,
                                    "rejection_cap_hits": 0, "envelope_failures": 0}}
    require(all(receipt.get(key) == value for key, value in expected.items()), "pilot metadata mismatch")
    for key in ("geometry_sha256", "source_sha256", "library_sha256"):
        sha(receipt[key])
    require(set(receipt["sha256"]) == {"pins.csv", "endpoints.csv"}, "raw inventory")
    for name, value in receipt["sha256"].items():
        require(digest(root/name) == sha(value), "raw seal " + name)
    return receipt


def summary(values):
    columns = list(zip(*values, strict=True))
    require(len(columns) == 4 and len(values) >= 2, "vector sample size")
    return {"mean": [stats.fmean(col) for col in columns],
            "se2": [stats.variance(col)/len(col) for col in columns]}


def combine(groups):
    a, b = groups
    return {"mean": [(x+y)/2 for x, y in zip(a["mean"], b["mean"], strict=True)],
            "se2": [(x+y)/4 for x, y in zip(a["se2"], b["se2"], strict=True)]}


def aggregate_se(result):
    return math.sqrt(math.fsum(result["se2"]))


def contrast(a, b):
    return {"mean": subtract(a["mean"], b["mean"]),
            "se2": [x+y for x, y in zip(a["se2"], b["se2"], strict=True)]}


def gate(result):
    effect, error = norm(result["mean"]), aggregate_se(result)
    return {"effect": effect, "aggregate_se": error, "passed": effect <= 4*error}


def case_result(records, case):
    values = {}
    for start in STARTS:
        base = 0 if start == "cold" else PAIRS//2
        for sweep in CHECKPOINTS:
            pairs = [records[case, start, i, sweep] for i in range(base, base+PAIRS//2)]
            values[start, sweep, "row0"] = [p[0] for p in pairs]
            values[start, sweep, "row1"] = [p[1] for p in pairs]
            values[start, sweep, "difference"] = [subtract(*p) for p in pairs]
    kinds = ("row0", "row1", "difference")
    summaries = {key: summary(sample) for key, sample in values.items()}
    mixing = {}
    for kind in kinds:
        for start in STARTS:
            changes = [subtract(a, b) for a, b in zip(values[start, 200, kind],
                                                     values[start, 100, kind], strict=True)]
            mixing[f"{kind}-{start}-checkpoint"] = gate(summary(changes))
        mixing[f"{kind}-cold-vs-haar-final"] = gate(contrast(summaries["cold", 200, kind],
                                                            summaries["haar", 200, kind]))
    passed = all(item["passed"] for item in mixing.values())
    final = {kind: combine([summaries[start, 200, kind] for start in STARTS]) for kind in kinds}
    delta = final["difference"]
    effect, se = norm(delta["mean"]), aggregate_se(delta)
    ell = max(0, effect-3*se)**2/4 if passed else 0.0
    v0 = max(0, 1-norm(final["row0"]["mean"])**2)
    v1 = max(0, 1-norm(final["row1"]["mean"])**2)
    plugin = effect**2/(2*(v0+v1)) if v0+v1 > 0 else None
    indep_se2 = math.fsum(final["row0"]["se2"])+math.fsum(final["row1"]["se2"])
    variance_ratio = se**2/indep_se2 if indep_se2 else None
    n_req = None
    if passed and effect > D0:
        raw = PAIRS*(3*se/(0.8*(effect-D0)))**2
        n_req = max(PAIRS, 64*math.ceil(raw/64))
    return {"case": case, "outer_chain": OUTER[case]["chain"], "mixing_passed": passed,
            "mixing_checks": mixing, "final": final,
            "start_checkpoint": {f"{a}-{b}-{c}": item for (a,b,c), item in summaries.items()},
            "paired_difference_norm": effect, "paired_aggregate_se": se,
            "independent_row_aggregate_se": math.sqrt(indep_se2),
            "paired_to_independent_variance_ratio": variance_ratio,
            "empirical_lower_proxy": ell, "plugin_variance_bound": plugin,
            "planning_pairs": n_req, "planning_eligible": n_req is not None and n_req <= 512}


def design_summary(rows):
    proxies = [row["empirical_lower_proxy"] for row in rows]
    scale = max(proxies)
    moment = scale*(math.fsum((x/scale)**81 for x in proxies)/CASES)**(1/81) if scale else 0.0
    both_positive = all(any(row["outer_chain"] == chain and
                            row["empirical_lower_proxy"] > THRESHOLD for row in rows)
                        for chain in range(2))
    both_eligible = all(any(row["outer_chain"] == chain and row["planning_eligible"] for row in rows)
                        for chain in range(2))
    return {"empirical_81st_moment_proxy": moment, "threshold": THRESHOLD,
            "positive_exploratory_screen": moment > THRESHOLD and both_positive,
            "planning_eligible_both_chains": both_eligible,
            "qualification": "finite warm-up and endpoint SE diagnostics; no equilibrium or coverage certificate"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("manifest_sha256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    receipt = manifest(args.root, args.manifest_sha256)
    frames = read_pins(args.root/"pins.csv")
    records = read_endpoints(args.root/"endpoints.csv", frames)
    rows = [case_result(records, case) for case in range(CASES)]
    result = {"schema": SCHEMA, "input_manifest_sha256": args.manifest_sha256,
              "input_hashes": receipt["sha256"], "cases": rows, "decision": design_summary(rows)}
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()

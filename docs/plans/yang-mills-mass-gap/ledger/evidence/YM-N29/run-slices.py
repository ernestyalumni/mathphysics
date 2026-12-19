#!/usr/bin/env python3
"""N29 case runner. Reads table artifacts only when invoked for a sealed index."""
import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import subprocess
import time

PRIMES = (1000000007, 1000000009)
PERIODS = {0:(1,2), 1:(1,2,4), 2:(1,2,4,6), 3:(1,2,4,6)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_index(path):
    entries = json.loads(path.read_text())
    require(isinstance(entries, list) and entries, "index must contain case records")
    names = set()
    files = set()
    for entry in entries:
        name = entry["name"]
        require(isinstance(name, str) and name and name not in names, "duplicate case name")
        names.add(name)
        require(entry["nx"] in (1, 2) and 0 <= entry["cap"] <= 3, "unregistered graph or cap")
        period = entry["period"]
        require(period in PERIODS[entry["cap"]] and 0 <= entry["lag"] < period,
                "unregistered period or lag")
        allowed_faces = {None} | {f"plane{i}" for i in range(entry["nx"]+1)} | {
            f"side{x}-{i}" for x in range(entry["nx"]) for i in range(4)
        }
        require(entry["face"] in allowed_faces, "unregistered face label")
        require(entry["prime"] in (0, *PRIMES), "unregistered arithmetic channel")
        require(entry["weight"] in ("unit", "half", "1", "2.3898", "4"), "unregistered weight")
        require(entry["face"] is not None or entry["lag"] == 0, "electric trace must use zero lag")
        if "zero_by_empty_transition" in entry:
            require(entry["zero_by_empty_transition"] is True, "invalid structural-zero flag")
            require("file" not in entry and entry["cap"] == 0 and entry["lag"] > 0
                    and entry["face"] is not None, "incorrect structural-zero entry")
        else:
            name = entry["file"]
            require(Path(name).name == name and name not in files, "duplicate or nonlocal case filename")
            files.add(name)
    return entries


def load_reference(path, entries):
    document = json.loads(path.read_text())
    results = document["results"] if isinstance(document, dict) else document
    result = {}
    for row in results:
        name = row["name"]
        require(name not in result, "duplicate reference case")
        result[name] = row["value"]
    require(set(result) == {row["name"] for row in entries}, "reference case list differs from index")
    return result


def validate_value(value, prime):
    if prime:
        require(type(value) is int and 0 <= value < prime, "invalid modular residue in receipt")
    else:
        require(type(value) in (int, float) and math.isfinite(value) and value >= 0,
                "invalid nonnegative real contraction")


def agree(left, right, prime):
    if prime:
        return left == right
    allowance = 1e-12 if right == 0 else 1e-10 * abs(right)
    return abs(left-right) <= allowance


def validate_receipt(row, receipt, engine):
    require(receipt["engine"] == engine, "unexpected engine")
    require(receipt["nx"] == row["nx"] and receipt["prime"] == row["prime"],
            "receipt geometry/channel mismatch")
    expected_mode = "MOD" if row["prime"] else "REAL"
    require(receipt["mode"] == expected_mode, "receipt arithmetic mode mismatch")
    require(len(receipt["x_dims"]) == row["nx"] and len(receipt["yz_dims"]) == row["nx"]+1,
            "wrong receipt edge-array lengths")
    for dims in receipt["x_dims"] + receipt["yz_dims"]:
        require(len(dims) == 4 and all(type(n) is int and 1 <= n <= 7 for n in dims),
                "invalid receipt dimensions")
    edge_counts = [math.prod(dims) for dims in receipt["x_dims"]]
    counts = [1]+edge_counts+[1]
    require(receipt["slice_shapes"] == [[a,b] for a,b in zip(counts, counts[1:])],
            "receipt slice dimensions inconsistent with edge dimensions")
    require(0 < receipt["array_bytes"] <= 500*1024**2, "registered array limit exceeded")
    validate_value(receipt["value"], row["prime"])


def execute(engine, executable, path, row, timeout):
    before = time.monotonic()
    result = subprocess.run([str(executable),str(path)], text=True,
                            capture_output=True, timeout=timeout, check=False)
    elapsed = time.monotonic()-before
    if result.returncode:
        raise ValueError(engine+" exited "+str(result.returncode)+" "+result.stderr.strip())
    receipt = json.loads(result.stdout)
    validate_receipt(row,receipt,engine)
    receipt["elapsed_seconds"] = elapsed
    return receipt


def check_zero_rank(entry, value):
    prime = entry["prime"]
    nx, cap = entry["nx"], entry["cap"]
    if cap == 0:
        if entry["face"] is None:
            expected = 1
        elif entry["lag"] > 0:
            expected = 0
        else:
            expected = pow(4,-1,prime) if prime else 0.25
        require(agree(value,expected,prime), "J=0 projection/lag control failed")
    if cap == 1 and entry["weight"] == "unit" and entry["face"] is None:
        expected = 32 if nx == 1 else 868
        if prime:
            expected %= prime
        require(agree(value,expected,prime), "J=1 full invariant rank control failed")


def reduce_case(entry, index_dir, engines, timeout, reference):
    row = dict(entry)
    prime = entry["prime"]
    if entry.get("zero_by_empty_transition",False):
        row.update(status="STRUCTURAL_ZERO", value=0, receipts=[])
    else:
        path = index_dir/entry["file"]
        row["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        if "sha256" in entry:
            require(row["sha256"] == entry["sha256"].lower(), "case seal mismatch")
        receipts = [execute(engine, executable, path, row, timeout)
                    for engine, executable in engines]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"],
                "case changed during execution")
        first = receipts[0]
        for other in receipts[1:]:
            require(first["x_dims"] == other["x_dims"] and first["yz_dims"] == other["yz_dims"],
                    "producer edge dimensions differ")
            require(agree(other["value"],first["value"],prime), "CPU/GPU contraction mismatch")
        row.update(status="EXECUTED", value=first["value"], receipts=receipts)
    if reference is not None:
        expected = reference[entry["name"]]
        validate_value(expected,prime)
        require(agree(row["value"],expected,prime), "supplied reference contraction mismatch")
        for receipt in row["receipts"]:
            require(agree(receipt["value"],expected,prime), "engine differs from supplied reference")
        row["reference_value"] = expected
    check_zero_rank(row,row["value"])
    return row


def faces_and_lags(rows):
    """All comparisons are per individual face/lag before grouping responses."""
    groups = defaultdict(dict)
    for row in rows:
        group = (row["nx"],row["cap"],row["period"],row["weight"],row["prime"])
        item = (row["face"],row["lag"])
        require(item not in groups[group], "duplicate semantic face/lag case")
        groups[group][item] = row["value"]

    # The minimal full-geometry control is mandatory whenever its group
    # is present. Validate coverage before using any representative sum.
    test_faces = {f"plane{i}" for i in range(3)} | {
        f"side{x}-{i}" for x in range(2) for i in range(4)
    }
    for (nx,cap,p,weight,prime), values in groups.items():
        if nx == 2 and cap == 1 and p == 2 and weight == "unit":
            require(all((face,lag) in values for face in test_faces for lag in range(2)),
                    "smallest nonzero-cutoff fixture misses full face-orbit control")

    responses, symmetry = [], []
    for (nx,cap,p,weight,prime), values in groups.items():
        label = {"nx": nx, "cap": cap, "period": p, "weight": weight, "prime": prime}
        rank_z = values.get((None,0))
        require(rank_z is not None, "missing electric Z for response group")
        if not any(face is not None for face,lag in values):
            responses.append({**label,"status":"ELECTRIC_ONLY","Z":rank_z})
            continue

        if nx == 2:
            classes = [
                ("plane0", ("plane0","plane2"), 2),
                ("plane1", ("plane1",), 1),
                ("side0-0", tuple(f"side{x}-{i}" for x in range(2) for i in range(4)), 8),
            ]
        else:
            classes = [
                ("plane0", ("plane0","plane1",*(f"side0-{i}" for i in range(4))), 6),
            ]

        # Before multiplying representative values, check every supplied
        # member of any orbit at each lag. A fully enumerated orbit is
        # explicitly distinguished from an orbit with a representative only.
        complete_orbits = []
        absent = []
        terms = []
        for lag in range(p):
            for representative, orbit, mult in classes:
                available = [face for face in orbit if (face,lag) in values]
                if available:
                    ref = values[available[0],lag]
                    for face in available[1:]:
                        require(agree(values[face,lag],ref,prime),
                                f"face orbit mismatch at {label} lag {lag}: {face}")
                    symmetry.append({**label, "lag": lag, "representative": representative,
                                     "members_checked": available, "full_orbit": len(available)==len(orbit)})
                if len(available)==len(orbit):
                    complete_orbits.append((representative,lag))
                if (representative,lag) not in values:
                    absent.append((representative,lag))
                else:
                    terms.append(mult*values[representative,lag])
        if absent:
            responses.append({**label,"status":"INCOMPLETE_MARKED_RESPONSE",
                              "Z":rank_z,"missing":absent})
            continue
        if prime:
            response = (p*sum(terms)) % prime
        else:
            response = p*math.fsum(terms)
        if cap == 0:
            area_count = 6 if nx == 1 else 11
            expected = (area_count*p*pow(4,-1,prime))%prime if prime else area_count*p/4
            require(agree(response,expected,prime), "J=0 summed true-projection response failed")
        responses.append({**label,"status":"COMPLETE_MARKED_RESPONSE",
                          "Z":rank_z,"R":response,"complete_orbits":complete_orbits})
    derivative = []
    by_group = {
        (r["nx"],r["cap"],r["period"],r["weight"],r["prime"]):r
        for r in responses if r["status"] == "COMPLETE_MARKED_RESPONSE"
    }
    for (nx,cap,p,weight,prime), at_p in by_group.items():
        at_2p = by_group.get((nx,cap,2*p,weight,prime))
        if at_2p is None:
            continue
        if at_p["Z"] == 0 or at_2p["Z"] == 0:
            derivative.append({"nx":nx,"cap":cap,"p":p,"weight":weight,
                               "prime":prime,"status":"ZERO_NORMALIZER"})
            continue
        if prime:
            value = (2*at_p["R"]*pow(at_p["Z"],-1,prime) -
                     at_2p["R"]*pow(at_2p["Z"],-1,prime))%prime
        else:
            value = 2*at_p["R"]/at_p["Z"] - at_2p["R"]/at_2p["Z"]
        if cap == 0:
            require(agree(value,0,prime), "J=0 purity-response derivative failed")
        derivative.append({"nx":nx,"cap":cap,"p":p,"weight":weight,"prime":prime,"value":value})
    return responses,symmetry,derivative


def save_report(path, report):
    with path.open("w", encoding="utf-8") as file:
        json.dump(report,file,indent=2,allow_nan=False)
        file.write("\n")


def main(args):
    entries = load_index(args.index)
    reference = load_reference(args.reference,entries) if args.reference else None
    engines = []
    if args.cpu:
        engines.append(("CPU_DIRECT",args.cpu.resolve()))
    if args.gpu:
        engines.append(("CUDA_SPLIT",args.gpu.resolve()))
    require(engines, "choose an executable CPU and/or GPU reader")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    receipt_path = args.output.with_name(args.output.stem+".receipts.jsonl")
    report = {
        "index_sha256": hashlib.sha256(args.index.read_bytes()).hexdigest(),
        "engines": [engine for engine, executable in engines],
        "comparison_basis": "SUPPLIED_REFERENCE" if reference is not None else
            ("SAME_FAMILY_CPU_GPU" if len(engines)==2 else "SINGLE_ENGINE"),
        "registered_cases": len(entries), "results": [],
    }
    failed = None
    with receipt_path.open("w", encoding="utf-8") as journal:
        for entry in entries:
            try:
                row = reduce_case(entry,args.index.parent,engines,args.timeout,reference)
            except Exception as error:
                failed = {"name":entry["name"],"error":str(error)}
                journal.write(json.dumps({"failure":failed})+"\n")
                journal.flush()
                break
            report["results"].append(row)
            journal.write(json.dumps(row,allow_nan=False)+"\n")
            journal.flush()
    report["completed_cases"] = len(report["results"])
    report["structural_zeros"] = sum(row["status"]=="STRUCTURAL_ZERO" for row in report["results"])
    if failed:
        report.update(status="FAILED_CASE",failure=failed,
                      unrun=[e["name"] for e in entries[len(report["results"])+1:]])
    else:
        try:
            responses,symmetry,derivative = faces_and_lags(report["results"])
        except Exception as error:
            report.update(status="FAILED_COMBINED_GATE",error=str(error))
        else:
            complete = not any(r["status"] == "INCOMPLETE_MARKED_RESPONSE" for r in responses)
            report.update(status="COMPLETED" if complete else "UNRESOLVED_INCOMPLETE_RESPONSE",
                          responses=responses,face_symmetry=symmetry,purity_derivative=derivative)
    save_report(args.output, report)
    print(json.dumps({"status":report["status"],
                      "completed":report["completed_cases"],
                      "structural_zeros":report["structural_zeros"],
                      "comparison_basis":report["comparison_basis"]}))
    return 0 if report["status"]=="COMPLETED" else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--cpu",type=Path)
    parser.add_argument("--gpu",type=Path)
    parser.add_argument("--reference",type=Path)
    parser.add_argument("--timeout",type=float,default=60)
    args = parser.parse_args()
    require(0 < args.timeout <= 300, "invalid per-case timeout")
    raise SystemExit(main(args))

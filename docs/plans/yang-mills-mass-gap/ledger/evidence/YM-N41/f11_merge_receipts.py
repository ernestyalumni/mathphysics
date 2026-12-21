"""Combine independently replayed F11 receipt stages without rereading leaves.

This is a bookkeeping verifier of exact checker results, not a substitute
for that checker or a source/provenance audit of the physical moments.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re


CHARTS = tuple("".join(x) for x in product("+-", repeat=3))
TARGETS = ("e0","e","u","w0","w")
BUDGETS = {b:TARGETS for b in ("hybrid","N38k","relaxed")}
BUDGETS["combined"] = ("u","ell","S")
KEYS = tuple(f"{b}/{t}" for b,ts in BUDGETS.items() for t in ts)
MAP_SHA = "e90b64c570e147c21da1aa6a1bceec5dd0b9d2498dc75b22b0fde9df179f549c"
HELDOUT_SHA = "6120ac80092a7462a62ba0ac5529d01f305d3bac53b07d0a8510fd82a9ae05c4"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(value):
    require(type(value) is str, "expected rational string")
    result = Fraction(value)
    require(str(result) == value, "noncanonical rational")
    return result


def integer(n):
    require(type(n) is int and n >= 0, "invalid leaf count")
    return n


def unique_pairs(pairs):
    out = {}
    for k,v in pairs:
        require(k not in out,"duplicate JSON key")
        out[k] = v
    return out


def reject_float(_):
    raise ValueError("receipt contains nonintegral JSON number")


def read_receipt(path):
    raw = path.read_bytes()
    value = json.loads(raw, object_pairs_hook=unique_pairs,
                       parse_float=reject_float, parse_constant=reject_float)
    return sha256(raw).hexdigest(), value


def verify_root(root):
    require(type(root) is dict and set(root) == {
        "status","P","U","minimum_control","upper_witness"},
        "invalid replay root fields")
    p,u = integer(root["P"]),integer(root["U"])
    require(1 <= p+u <= 65,"invalid full binary-tree leaf count")
    minimum = root["minimum_control"]
    if p:
        require(rational(minimum) >= 0,"negative certified leaf control")
    else:
        require(minimum is None,"empty P count with claimed minimum")
    witness = root["upper_witness"]
    if witness is not None:
        require(u > 0 and rational(witness) < 0,"invalid upper witness")
        status = "FAIL"
    else:
        status = "UNRESOLVED" if u else "PASS"
    require(root["status"] == status,"inconsistent root status")
    return status


def verify_chart_target(entry):
    require(type(entry) is dict and set(entry) == {"status","roots"},
            "invalid chart/target replay fields")
    roots = entry["roots"]
    require(type(roots) is list and len(roots) == 12,"missing one of twelve roots")
    states = [verify_root(root) for root in roots]
    status = ("FAIL" if "FAIL" in states else
              ("PASS" if all(s == "PASS" for s in states) else "UNRESOLVED"))
    require(status == entry["status"],"incorrect chart/target status")
    return status


def outcomes(charts):
    targets = {}
    counts = {}
    for key in KEYS:
        entries = [chart[key] for chart in charts.values() if key in chart]
        statuses = [verify_chart_target(e) for e in entries]
        roots = [root for e in entries for root in e["roots"]]
        counts[key] = {
            "charts":len(entries),
            "roots":len(roots),
            "passed_roots":sum(r["status"] == "PASS" for r in roots),
            "failed_roots":sum(r["status"] == "FAIL" for r in roots),
            "unresolved_roots":sum(r["status"] == "UNRESOLVED" for r in roots),
            "positive_leaves":sum(r["P"] for r in roots),
            "unresolved_leaves":sum(r["U"] for r in roots),
        }
        targets[key] = ("FAIL" if "FAIL" in statuses else
                         ("PASS" if len(entries)==8 and all(s=="PASS" for s in statuses)
                          else "UNRESOLVED"))
    allocations = {}
    for b,ts in BUDGETS.items():
        states = [targets[f"{b}/{t}"] for t in ts]
        allocations[b] = ("FAIL" if "FAIL" in states else
                           ("PASS" if all(s=="PASS" for s in states) else "UNRESOLVED"))
    return targets,allocations,counts


def merge(items):
    charts = {}
    hashes = []
    fourier = None
    for digest,receipt in items:
        require(re.fullmatch(r"[0-9a-f]{64}",digest) is not None and digest not in hashes,
                "duplicate or invalid receipt digest")
        hashes.append(digest)
        require(type(receipt) is dict and set(receipt) == {
            "fourier_sha256","conversion_sha256","heldout_moments_sha256","chart_results",
            "whole_domain_targets","allocation_status"},"invalid exact verifier receipt schema")
        f = receipt["fourier_sha256"]
        require(type(f) is str and re.fullmatch(r"[0-9a-f]{64}",f) is not None,
                "invalid Fourier digest")
        require(receipt["conversion_sha256"] == MAP_SHA,"incorrect F1b map digest")
        require(receipt["heldout_moments_sha256"] == HELDOUT_SHA,"incorrect E2d held-out gate digest")
        if fourier is None:
            fourier = f
        require(f == fourier,"incompatible Fourier digests")
        result = receipt["chart_results"]
        require(type(result) is dict and result and set(result) <= set(CHARTS),
                "invalid chart identities")
        for chart,group in result.items():
            require(type(group) is dict and group and set(group) <= set(KEYS),
                    "invalid target identities")
            previous = charts.setdefault(chart,{})
            require(not set(group).intersection(previous),
                    "duplicate chart/budget/target replay")
            previous.update(group)
        own_targets,own_allocations,_ = outcomes(result)
        require(own_targets == receipt["whole_domain_targets"] and
                own_allocations == receipt["allocation_status"],
                "inconsistent stage aggregate")
    require(hashes,"empty receipt collection")
    targets,allocations,counts = outcomes(charts)
    return {
        "fourier_sha256":fourier,"conversion_sha256":MAP_SHA,
        "heldout_moments_sha256":HELDOUT_SHA,
        "receipt_sha256":hashes,"chart_results":charts,
        "whole_domain_targets":targets,"allocation_status":allocations,
        "coverage_counts":counts,
    }


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("receipts",type=Path,nargs="+")
    args = parser.parse_args()
    result = merge([read_receipt(path) for path in args.receipts])
    with args.output.open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()

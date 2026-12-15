"""Match all R511 evidence rows and reduce the preregistered comparisons."""

import argparse
import json
from math import isfinite
from pathlib import Path
from statistics import fmean

EPS = 2e-11
AUDIT = (0, 31, 63)
SHAPES = {"R511ROW": (2, 3), "R511PAIR": (2, 4),
          "R511MARK": (3, 2), "R511GEOM": (1, 4)}
EXPECTED = {
    "R511ROW": {(c, s) for c in range(64) for s in range(5)},
    "R511PAIR": {(c, p) for c in range(64) for p in range(2)},
    "R511MARK": {(c, s, i) for c in AUDIT for s in range(5) for i in range(16)},
    "R511GEOM": {(c,) for c in AUDIT},
}


def parsed(path, cell, replica):
    values = {name: {} for name in EXPECTED}
    for line in path.read_text().splitlines():
        tag, c, r, *fields = line.split()
        if (int(c), int(r)) != (cell, replica) or tag not in SHAPES:
            raise ValueError("record tag mismatch")
        keys, n = SHAPES[tag]
        if len(fields) != keys+n:
            raise ValueError("record length mismatch")
        identifier = tuple(map(int, fields[:keys]))
        row = tuple(map(float, fields[keys:]))
        if not all(map(isfinite, row)) or identifier in values[tag]:
            raise ValueError("nonfinite or duplicate value")
        values[tag][identifier] = row
    if any(set(value) != EXPECTED[tag] for tag, value in values.items()):
        raise ValueError("missing or unexpected keys")
    return values


def compare(a, b):
    errors = {}
    for tag in a:
        errors[tag] = max(abs(x-y) for key in a[tag] for x, y in zip(a[tag][key], b[tag][key]))
    if max(errors.values()) > EPS:
        raise ArithmeticError(errors)
    for dataset in (a, b):
        if max(abs(x-y) for x, y in dataset["R511MARK"].values()) > EPS:
            raise ArithmeticError("audit mark mismatch")
        for c in range(64):
            rows = dataset["R511ROW"]
            for phase in range(2):
                left, right = rows[c, 2*phase+1], rows[c, 2*phase+2]
                cross0, cross2, within0, within2 = dataset["R511PAIR"][c, phase]
                difference = (cross0+within0-(left[1]+right[1])/2,
                              cross2+within2-(left[2]+right[2])/2)
                if max(map(abs, difference)) > EPS:
                    raise ArithmeticError("cross plus within identity")
    return errors


def statistics(chains, first, last):
    def means(tag, snapshot):
        return tuple(map(fmean, zip(*(a[tag][c, snapshot]
                                    for a in chains for c in range(first, last)))))
    snap = []
    for s in range(5):
        mean, p0, p2 = means("R511ROW", s)
        snap.append((mean, p0-mean*mean, p2-mean*mean))
    estimates = []
    for p in range(2):
        left, right = snap[2*p+1], snap[2*p+2]
        average = (left[0]+right[0])/2
        cross0, cross2, within0, within2 = means("R511PAIR", p)
        within = within0, within2
        between = cross0-average*average, cross2-average*average
        total = tuple(a+b for a, b in zip(within, between))
        estimates.append({"mean": average, "within": within, "between": between, "total": total})
    return {"snapshots": snap, "estimates": estimates}


def maxdiff(a, b):
    return max(abs(x-y) for x, y in zip(a, b))


def between_runs(a, b):
    mean_gap = max(abs(x[0]-y[0]) for x, y in zip(a["snapshots"], b["snapshots"]))
    cov_gap = max(maxdiff(x[1:], y[1:]) for x, y in zip(a["snapshots"], b["snapshots"]))
    combined = [maxdiff(x[k], y[k]) for x, y in zip(a["estimates"], b["estimates"])
                for k in ("within", "between", "total")]
    return mean_gap, max(cov_gap, *combined)


def gates(full, halves, pooled, beta):
    outer, a0, b0, a1, b1 = full["snapshots"]
    early, late = full["estimates"]
    thresholds = {
        "closure": (.018, .012) if pooled else (.030, .022),
        "early_late": (.012, .009) if pooled else (.025, .016),
        "branches": (.018, .012) if pooled else (.035, .022),
        "halves": (.025, .016) if pooled else (.045, .028),
    }
    observed = {
        "closure": (abs(late["mean"]-outer[0]), maxdiff(late["total"], outer[1:])),
        "early_late": (abs(early["mean"]-late["mean"]),
                       max(maxdiff(early[k], late[k]) for k in ("within", "between", "total"))),
        "branches": (max(abs(a0[0]-b0[0]), abs(a1[0]-b1[0])),
                     max(maxdiff(a0[1:], b0[1:]), maxdiff(a1[1:], b1[1:]))),
        "halves": between_runs(*halves),
    }
    decisions = {k: x <= thresholds[k][0] and y <= thresholds[k][1]
                 for k, (x, y) in observed.items()}
    if pooled and beta == 0:
        decisions["haar_means"] = max(abs(x[0]-.5) for x in full["snapshots"]) <= .015
        contacts = [outer[1], early["within"][0], late["within"][0],
                    early["total"][0], late["total"][0]]
        decisions["haar_contact"] = max(abs(x-1/16) for x in contacts) <= .012
        lag2 = [x[2] for x in full["snapshots"]]
        lag2 += [r[k][1] for r in (early, late) for k in ("within", "between", "total")]
        decisions["haar_zero"] = max(map(abs, (*lag2, early["between"][0], late["between"][0]))) <= .012
    if pooled and beta == 8:
        decisions["interacting_trend"] = outer[0] < .20 and late["within"][0] > .0003
    return {"differences": observed, "thresholds": thresholds, "passes": decisions}


def all_diagnostics(chains, pooled, beta):
    full = statistics(chains, 0, 64)
    halves = [statistics(chains, 0, 32), statistics(chains, 32, 64)]
    return {"full": full, "halves": halves, "gates": gates(full, halves, pooled, beta)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    result = {"cells": [], "counts": {k: 8*len(v) for k, v in EXPECTED.items()}}
    errors = dict.fromkeys(EXPECTED, 0.0)
    for cell, beta in enumerate((0, 8)):
        chains = []
        for replica in range(4):
            name = f"c{cell}r{replica}.rows"
            a = parsed(args.primary / name, cell, replica)
            b = parsed(args.independent / name, cell, replica)
            for k, delta in compare(a, b).items():
                errors[k] = max(errors[k], delta)
            chains.append(a)
        result["cells"].append({"beta": beta, "pooled": all_diagnostics(chains, True, beta),
                               "chains": [all_diagnostics([a], False, beta) for a in chains]})
    result["max_errors"] = errors
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

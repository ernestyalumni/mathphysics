#!/usr/bin/env python3
"""Independently verify F5d dual witnesses against the exact Cartesian F5r Gram."""

import argparse
import copy
import hashlib
import json
import runpy
from fractions import Fraction as F
from math import prod
from pathlib import Path


REFERENCE_SHA = "35f6cff668a71f67c4a3b695a87912aa2a8c48bdda7ab77e198167944891be01"
REFERENCE = Path(__file__).with_name("F5r-independent-verifier.py")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fraction(value):
    require(isinstance(value, str), "rational field must be a string")
    return F(value)


def read_sparse_vector(entries, size):
    require(isinstance(entries, list) and entries, "empty sparse vector")
    vector = {}
    for entry in entries:
        require(isinstance(entry, list) and len(entry) == 2, "sparse entry schema")
        index, value = entry
        require(type(index) is int and 0 <= index < size, "original-basis index")
        require(index not in vector, "duplicate sparse index")
        value = fraction(value)
        require(value != 0, "explicit zero sparse entry")
        vector[index] = value
    return vector


def exact_dual(candidate, target, bound, Q, group_of, degrees):
    require(candidate["target"] == target, "target mismatch")
    require(fraction(candidate["bound"]) == bound, "bound mismatch")
    decision = candidate["decision"]
    witness = candidate["witness"]
    if decision == "UNRESOLVED":
        require(witness is None, "unresolved witness present")
        return {"target": target, "decision": decision}
    require(decision == "OBSTRUCTED", "unknown decision")
    require(isinstance(witness, dict), "missing dual witness")
    reported_trace = fraction(witness["trace"])
    vectors = witness["vectors"]
    require(isinstance(vectors, list) and vectors, "empty witness")
    N = len(group_of)
    require(len(Q) == N and all(len(row) == N for row in Q), "matrix size")
    require(all(Q[i][j] == Q[j][i] for i in range(N) for j in range(i)),
            "Gram is not real symmetric")
    # The full rational vectors determine a positive semidefinite
    # dual operator when all weights are nonnegative. Upper-triangular
    # storage avoids duplicate evaluation but includes both cross terms.
    upper = [(i, j, Q[i][j] * (1 if i == j else 2))
             for i in range(N) for j in range(i, N) if Q[i][j]]
    masses = [F(0) for _ in degrees]
    trace = F(0)
    support_entries = 0
    for item in vectors:
        alpha = fraction(item["alpha"])
        require(alpha >= 0, "negative dual weight")
        vector = read_sparse_vector(item["entries"], N)
        support_entries += len(vector)
        for i, x in vector.items():
            masses[group_of[i]] += alpha*x*x
        quadratic = sum((q*vector[i]*vector[j]
                         for i, j, q in upper if i in vector and j in vector),
                        F(0))
        trace += alpha * quadratic
    require(masses == list(map(F, degrees)), "original-group trace identity")
    require(trace == reported_trace, "reported dual trace mismatch")
    require(trace < 0, "nonnegative dual trace")
    return {"target": target, "decision": decision, "trace": str(trace),
            "group_traces": list(map(str, masses)), "vectors": len(vectors),
            "support_entries": support_entries}


def synthetic_controls(group_of, degrees):
    N = len(group_of)
    Q = [[F(0) for _ in range(N)] for _ in range(N)]
    first = [group_of.index(k) for k in range(len(degrees))]
    for i in range(N):
        Q[i][i] = F(-1)
    i, j = first[:2]
    Q[i][j] = Q[j][i] = F(2)
    # Cross terms matter: alpha*2*Q_ij*v_i*v_j = 3/4.
    cross = {"alpha": "1/4", "entries": [[i, "1/2"], [j, "3/2"]]}
    masses = list(map(F, degrees))
    masses[0] -= F(1, 16)
    masses[1] -= F(9, 16)
    vectors = [cross] + [{"alpha": str(mass), "entries": [[k, "1"]]}
                          for k, mass in zip(first, masses)]
    trace = -sum(degrees) + F(3, 4)
    candidate = {"target": "control", "bound": "0", "decision": "OBSTRUCTED",
                 "witness": {"trace": str(trace), "vectors": vectors}}
    require(exact_dual(candidate, "control", F(0), Q, group_of, degrees)["trace"]
            == str(trace), "valid synthetic dual failed")

    def reject(changed, expected, matrix=Q):
        try:
            exact_dual(changed, "control", F(0), matrix, group_of, degrees)
        except ValueError as exc:
            require(str(exc) == expected, f"wrong synthetic rejection: {exc}")
        else:
            raise ValueError(f"synthetic mutation accepted: {expected}")

    bad = copy.deepcopy(candidate)
    bad["witness"]["vectors"][0]["alpha"] = "-1/4"
    reject(bad, "negative dual weight")
    bad = copy.deepcopy(candidate)
    bad["witness"]["vectors"][0]["entries"].append([i, "1/2"])
    reject(bad, "duplicate sparse index")
    bad = copy.deepcopy(candidate)
    bad["witness"]["vectors"][1]["alpha"] = str(masses[0]+1)
    reject(bad, "original-group trace identity")
    bad = copy.deepcopy(candidate)
    bad["witness"]["trace"] = str(trace-F(1))
    reject(bad, "reported dual trace mismatch")
    bad = copy.deepcopy(candidate)
    bad["witness"]["trace"] = str(sum(degrees))
    identity = [[F(int(i == j)) for j in range(N)] for i in range(N)]
    reject(bad, "nonnegative dual trace", identity)
    bad = copy.deepcopy(candidate)
    bad["decision"] = "UNRESOLVED"
    reject(bad, "unresolved witness present")
    unresolved = {"target": "control", "bound": "0", "decision": "UNRESOLVED",
                  "witness": None}
    require(exact_dual(unresolved, "control", F(0), Q, group_of, degrees)
            == {"target": "control", "decision": "UNRESOLVED"},
            "unresolved status control failed")
    return 8


def execute(args, ref):
    seals = ref["SEALS"]
    N, raw = ref["N"], ref["RAW"]
    group_of, degrees = ref["GROUP_OF"], ref["DEGREES"]
    total, centers = ref["TOTAL"], ref["CENTER"]
    require(N == len(total) == 125 and [len(v) for v in centers.values()] == [15, 21, 8, 1],
            "representation dimension")
    require(degrees == [prod(n + 1 for n in sector) for sector in ref["GROUPS"]],
            "representation dimensions")
    require(group_of == [ref["GROUPS"].index(tuple(rim[0] for rim in key))
                         for key in raw], "original sector ordering")
    controls = synthetic_controls(group_of, degrees)
    for label, expected in seals.items():
        require(file_sha(getattr(args, label)) == expected, f"{label} seal mismatch")
    forward = ref["read_map"](args.forward, False)
    inverse = ref["read_map"](args.inverse, True)
    ref["check_inverse"](forward, inverse)
    ref["check_inverse"](inverse, forward)
    partners, signs = ref["j_action"]()
    ref["check_group_identities"](partners, signs)
    mean, pair, support = ref["read_moments"](args.mean, args.pairs, inverse)
    chart = ref["read_chart"](args.chart)
    require(ref["raw_linear"](mean) == chart["M"], "M chart mismatch")
    for moment, matrix in pair.items():
        require(ref["raw_quadratic"](matrix) == chart[moment], f"{moment} chart mismatch")
    print("PASS eight dual controls, exact maps, group metrics and six complete moments", flush=True)
    candidate_sha = file_sha(args.candidates)
    require(candidate_sha == args.candidate_sha256, "candidate seal mismatch")
    with args.candidates.open(encoding="utf-8") as stream:
        candidates = json.load(stream)["tests"]
    tests = ref["TESTS"]
    require(isinstance(candidates, list) and len(candidates) == len(tests) == 7,
            "candidate test count")
    by_target = {test["target"]: test for test in candidates}
    require(set(by_target) == {test[0] for test in tests}, "candidate target coverage")
    records = []
    for target, bound, moment in tests:
        B, truth = ref["signed_inputs"](target, bound, moment, mean, pair, chart)
        require(ref["raw_quadratic"](B) == truth, f"{target} directed bilinear polynomial")
        Q = ref["gram"](B, partners, signs)
        require(ref["hermitian_polynomial"](Q, partners, signs) == truth,
                f"{target} Hermitian polynomial")
        rec = exact_dual(by_target[target], target, bound, Q, group_of, degrees)
        records.append(rec)
        print(f"PASS {target}: {rec['decision']}, exact Gram and dual controls", flush=True)
    return {"inputs": seals, "candidate_sha256": candidate_sha,
            "reference_sha256": REFERENCE_SHA, "map_compositions": 250,
            "group_metrics": 8, "conjugates": 125, "synthetic_dual_controls": controls,
            "raw_support": support, "moment_polynomials": 6,
            "directed_bilinear_and_Hermitian_polynomials": 14, "tests": records}


def main():
    require(file_sha(REFERENCE) == REFERENCE_SHA, "independent reconstruction source seal")
    ref = runpy.run_path(str(REFERENCE))
    parser = argparse.ArgumentParser(__doc__)
    for label in (*ref["SEALS"], "candidates", "report"):
        parser.add_argument("--" + label, type=Path, required=True)
    parser.add_argument("--candidate-sha256", required=True)
    args = parser.parse_args()
    with args.report.open("x", encoding="ascii") as stream:
        json.dump(execute(args, ref), stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()

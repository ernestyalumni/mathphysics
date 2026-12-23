#!/usr/bin/env python3
"""Frozen exact rational GLUE6q harmonic-overlap controls."""

import argparse
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path

from harmonic_overlap import (CertificateError, read_json, require, solve, verify,
                              write_json, parse_problem)
from harmonic_overlap_gpu_export import export_masses


def reject(problem, certificate):
    try:
        verify(problem, certificate)
    except CertificateError as error:
        return str(error)
    raise AssertionError("altered certificate or invalid law passed verification")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    table = read_json(args.fixtures)
    require(table["schema"] == "glue6q-harmonic-controls-v1", "incorrect fixture schema")
    args.output.mkdir()
    problems, certificates = {}, {}
    summary = {"cases": {}, "rejected_mutations": {}}
    for case in table["cases"]:
        name = case["name"]
        problem = case["problem"]
        cert = solve(problem)
        problems[name], certificates[name] = problem, cert
        write_json(args.output / f"{name}.json", cert)
        result = verify(problem, cert)
        lower, upper = map(F, result["q_finite"])
        if "expected_q" in case:
            expected = F(case["expected_q"])
            require(lower <= expected <= upper, f"expected q outside enclosure: {name}")
            if case.get("exact_q"):
                require(lower == upper == expected, f"q was not exact: {name}")
        if "expected_q_upper" in case:
            require(upper <= F(case["expected_q_upper"]), f"expected upper missed: {name}")
        if "expected_q_interval" in case:
            require((lower, upper) == tuple(map(F, case["expected_q_interval"])), f"unexpected bracket: {name}")
        if "expected_status" in case:
            require(result["status"] == case["expected_status"], f"wrong status: {name}")
        if "expected_corrected" in case:
            require(tuple(map(F, result["q_corrected"])) == tuple(map(F, case["expected_corrected"])),
                    f"wrong relative error charge: {name}")
        exported = export_masses(problem)
        columns = parse_problem(problem)[0]
        exact = [entry for column in columns for entry in column]
        for entry, lo_hex, hi_hex in zip(exact, exported["mass_lower_hex"], exported["mass_upper_hex"]):
            require(F.from_float(float.fromhex(lo_hex)) <= entry.lo
                    and F.from_float(float.fromhex(hi_hex)) >= entry.hi,
                    f"host-directed binary64 normalization export failed: {name}")
        result["binary64_export_enclosed"] = True
        summary["cases"][name] = result

    mutations = []
    base = certificates["symmetric"]
    bad = deepcopy(base)
    bad["pairs"][0]["intervals"] = []
    mutations.append(("missing-leaf", problems["symmetric"], bad))
    bad = deepcopy(base)
    bad["pairs"][0]["intervals"][0]["lower"] = "1"
    mutations.append(("false-lower", problems["symmetric"], bad))
    bad = deepcopy(base)
    bad["witness"]["upper_h"] = "1/2"
    mutations.append(("false-witness", problems["symmetric"], bad))
    bad = deepcopy(certificates["zero-split-cap"])
    bad["pairs"][0]["intervals"][0]["proof"] = "increasing"
    mutations.append(("false-monotonicity", problems["zero-split-cap"], bad))
    bad = deepcopy(certificates["relative-error-transfer"])
    bad["q_corrected"] = bad["q_finite"]
    mutations.append(("missing-relative-error", problems["relative-error-transfer"], bad))
    bad = deepcopy(certificates["multi-column"])
    bad["pairs"].pop()
    mutations.append(("missing-pair", problems["multi-column"], bad))
    bad_problem = deepcopy(problems["source-factor-retained"])
    bad_problem.pop("source_factor")
    mutations.append(("missing-source-factor", bad_problem, base))
    bad_problem = deepcopy(problems["symmetric"])
    bad_problem["table"][0][0] = 0
    mutations.append(("zero-entry", bad_problem, base))
    bad_problem = deepcopy(problems["symmetric"])
    bad_problem["weights"][0] = 0.5
    mutations.append(("floating-input", bad_problem, base))
    for name, problem, cert in mutations:
        summary["rejected_mutations"][name] = reject(problem, cert)
    write_json(args.output / "summary.json", summary)
    print(f"{len(summary['cases'])} finite harmonic interval controls, "
          f"{len(summary['rejected_mutations'])} verifier mutations passed.")


if __name__ == "__main__":
    main()

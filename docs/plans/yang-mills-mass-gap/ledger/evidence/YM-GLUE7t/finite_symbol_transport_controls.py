#!/usr/bin/env python3
"""Registered finite transport fixtures and certificate mutations."""

import argparse
from copy import deepcopy
from fractions import Fraction
from pathlib import Path

from finite_symbol_transport import (CertificateError, read_json, require, solve,
                                     verify, write_json)


def reject(problem, certificate):
    try:
        verify(problem, certificate)
    except CertificateError as error:
        return str(error)
    raise AssertionError("invalid certificate or law passed verification")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("output_directory", type=Path)
    arguments = parser.parse_args()
    fixture_table = read_json(arguments.fixtures)
    require(fixture_table["schema"] == "glue7-finite-transport-controls-v1", "wrong fixture schema")
    output = arguments.output_directory
    output.mkdir()
    cases = {}
    certificates = {}
    summary = {"cases": {}, "rejected_mutations": {}}
    for case in fixture_table["cases"]:
        name = case["name"]
        require(name not in cases, "duplicate fixture name")
        problem = {"left": case["left"], "right": case["right"]}
        cases[name] = problem
        certificate = solve(problem)
        certificates[name] = certificate
        write_json(output / f"{name}.json", certificate)
        result = verify(problem, certificate)
        require(result["status"] == case["expected_status"], f"unexpected status for {name}")
        if result["status"] == "optimal":
            require(Fraction(result["raw_hamming_cost"]) == Fraction(case["expected_cost"]),
                    f"unexpected cost for {name}")
        else:
            require(certificate["common_mismatch"] == case["expected_mismatch"],
                    f"unexpected common mismatch for {name}")
        summary["cases"][name] = result

    # In the common-locked problem, removing only the common constraint
    # gives identical unconditioned terminal laws and zero cost.
    collapsed = deepcopy(cases["shared-common-locked"])
    for rows in collapsed.values():
        for row in rows:
            row["common"] = "all"
    collapsed_cert = solve(collapsed)
    write_json(output / "common-collapsed.json", collapsed_cert)
    collapsed_result = verify(collapsed, collapsed_cert)
    require(Fraction(collapsed_result["raw_hamming_cost"]) == 0,
            "unconditioned common-collapse control did not give zero")
    summary["cases"]["common-collapsed"] = collapsed_result

    # The unique optimal rerouting plan avoids the initially available
    # lexicographic unit-cost edge 010->000, which a greedy plan would take.
    reroute_flows = {(tuple(row["left"]), tuple(row["right"])): Fraction(row["mass"])
                     for row in certificates["rerouting"]["coupling"]}
    require(reroute_flows == {(('0', '1', '0'), ('0', '1', '1')): Fraction(1, 2),
                              (('1', '0', '0'), ('0', '0', '0')): Fraction(1, 2)},
            "rerouting control did not find the unique optimal flow")
    summary["rerouting_plan_exact"] = True

    # Mutations target the independent verifier, not the optimizer.
    mutations = []
    tiny = deepcopy(certificates["tiny-positive"])
    tiny["raw_hamming_cost"] = "0"
    mutations.append(("false-cost", cases["tiny-positive"], tiny))
    zero = deepcopy(certificates["zero-duplicate-rows"])
    zero["coupling"][0]["mass"] = "1/4"
    mutations.append(("altered-marginal", cases["zero-duplicate-rows"], zero))
    locked = deepcopy(certificates["shared-common-locked"])
    locked["coupling"][0]["common"] = "b"
    mutations.append(("changed-common", cases["shared-common-locked"], locked))
    zero_dual = deepcopy(certificates["zero-duplicate-rows"])
    zero_dual["dual"]["left"][0]["potential"] += 1
    mutations.append(("infeasible-dual", cases["zero-duplicate-rows"], zero_dual))
    false_impossible = deepcopy(certificates["impossible-common-marginal"])
    false_impossible["common_mismatch"]["left_mass"] = "1/3"
    mutations.append(("false-impossible", cases["impossible-common-marginal"], false_impossible))
    invalid_law = deepcopy(cases["tiny-positive"])
    invalid_law["left"][0]["mass"] = "99/100"
    mutations.append(("invalid-normalization", invalid_law, certificates["tiny-positive"]))
    float_law = deepcopy(cases["tiny-positive"])
    float_law["left"][0]["mass"] = 1.0
    mutations.append(("inexact-float-input", float_law, certificates["tiny-positive"]))
    unequal_length = deepcopy(cases["tiny-positive"])
    for row in unequal_length["right"]:
        row["terminal"].pop()
    mutations.append(("unequal-vector-length", unequal_length, certificates["tiny-positive"]))
    for name, problem, certificate in mutations:
        summary["rejected_mutations"][name] = reject(problem, certificate)

    write_json(output / "summary.json", summary)
    print(f"{len(summary['cases'])} exact fixture certificates and "
          f"{len(summary['rejected_mutations'])} verifier mutations passed.")


if __name__ == "__main__":
    main()

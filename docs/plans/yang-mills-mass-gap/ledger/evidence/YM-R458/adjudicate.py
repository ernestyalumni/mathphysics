#!/usr/bin/env python3
"""Compare the independent R458 readers and verify the preregistered gates."""

import argparse
from fractions import Fraction
from math import factorial
from pathlib import Path

from envelope import CASES, ERRORS, read_moments


SCALE = 10**12


def parse_report(path):
    result = {}
    collision = {}
    for line in path.read_text(encoding="ascii").splitlines():
        entries = dict(word.split("=", 1) for word in line.split() if "=" in word)
        if "case" not in entries or "eps" not in entries:
            continue
        key = entries["case"], Fraction(entries["eps"])
        if "s" in entries:
            result[key + (int(entries["s"]),)] = tuple(
                Fraction(entries[field]) for field in
                ("scalar_lower", "best_cut_lower", "resolved_lower")
            )
        elif "r449_resolved" in entries:
            collision[key] = tuple(
                Fraction(entries[field]) for field in
                ("r449_scalar", "r449_best_cut", "r449_resolved")
            )
    return result, collision


def parse_endpoints(path):
    result = {}
    for line in path.read_text(encoding="ascii").splitlines():
        kind, case, s, eps, mask, digits = line.split()
        if kind != "ENV" or not 0 <= int(digits) <= SCALE:
            raise ValueError(f"invalid endpoint: {line}")
        key = case, Fraction(eps), int(s), int(mask)
        if key in result:
            raise ValueError(f"repeated endpoint: {key}")
        result[key] = Fraction(int(digits), SCALE)
    if len(result) != 541:
        raise ValueError("wrong number of endpoints")
    return result


def check(primary, independent, old, moments):
    if primary.read_bytes() != independent.read_bytes():
        raise ValueError("independent arithmetic differed at the registered digits")
    entries = parse_endpoints(primary)
    baselines, collisions = parse_report(old)
    strict = 0
    for case in CASES:
        denominator = sum(moments[case, 4, e] for e in range(8)) ** 2
        actual = Fraction(sum(moments[case, 8, e] for e in range(8)), denominator)
        for eps in ERRORS:
            for s in (1, 2, 3):
                bounds = [entries[case, eps, s, m] for m in range(9)]
                if any(value > actual for value in bounds):
                    raise ValueError(f"overestimate in {(case, eps, s)}")
                chosen = bounds[0], max(bounds[1:8]), bounds[8]
                baseline = baselines[case, eps, s]
                if any(a + Fraction(2, SCALE) < b for a, b in zip(chosen, baseline)):
                    raise ValueError(f"R454 dominance failed in {(case, eps, s)}")
                if eps == 0:
                    if chosen[2] < max(chosen[:2]):
                        raise ValueError(f"exact refinement failed in {(case, s)}")
                    strict += sum(a > b + Fraction(1, 10**6) for a, b in zip(chosen, baseline))
                    if case == "Z" and min(bounds) != 1:
                        raise ValueError("constant control did not attain purity one")
                if s == 2 and any(
                    a + Fraction(2, SCALE) < b
                    for a, b in zip(chosen, collisions[case, eps])
                ):
                    raise ValueError(f"R449 dominance failed in {(case, eps)}")
                terms = " ".join(str(value * SCALE // 1) for value in chosen)
                print("RESULT", case, s, eps, terms)
    if strict < 1:
        raise ValueError("registered strict-improvement gate failed")
    ratio = Fraction(8, 25)
    abstract_actual = (1 + ratio**8) / (1 + ratio**4)**2
    abstract = entries["S", Fraction(0), 3, 0]
    holder = (1 + ratio**4)**3 / (1 + ratio**3)**4
    exp_partial = lambda n: sum(Fraction((-1)**k, 45**k * factorial(k)) for k in range(n + 1))
    if not abstract <= abstract_actual < abstract + Fraction(1, SCALE):
        raise ValueError("two-eigenvalue lower endpoint is not sharp at the registered digits")
    if not holder < exp_partial(13) <= exp_partial(12) < abstract:
        raise ValueError("two-eigenvalue threshold comparison failed")
    print("strict_exact_comparisons", strict)
    print("synthetic_sharp", abstract * SCALE // 1, "holder", holder * SCALE // 1)
    print("gates", "pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    parser.add_argument("r454_report", type=Path)
    parser.add_argument("r454_moments", type=Path)
    args = parser.parse_args()
    check(args.primary, args.independent, args.r454_report, read_moments(args.r454_moments))


if __name__ == "__main__":
    main()

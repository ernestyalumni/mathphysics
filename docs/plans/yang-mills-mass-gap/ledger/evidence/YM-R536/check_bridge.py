"""Reconcile the exact R536 ledgers and test the registered bridge gates."""

import argparse
from fractions import Fraction
from itertools import combinations, product
from math import prod
from pathlib import Path

STATES = range(4)
LADDER_WINDOWS = ((1, 3), (4, 6), (9, 11), (12, 14))
CORE = {"A": (16, 8, LADDER_WINDOWS), "B": (10, 5, ((1, 3),))}
STRETCH = {"C": (16, 8, LADDER_WINDOWS)}
VARIANTS = ("reflection", "stiff")


def require(predicate, message):
    if not predicate:
        raise ValueError(message)


def parse_fractions(data):
    rows = {}
    for line in data.splitlines():
        tokens = line.split()
        if tokens[0] == "KERNEL":
            key, value = tuple(tokens[:-1]), int(tokens[-1])
            require(value > 0, f"nonpositive kernel entry: {key}")
        else:
            key = tuple(tokens[:-2])
            value = Fraction(int(tokens[-2]), int(tokens[-1]))
            require(0 < value < 1, f"nonpositive or unnormalized probability: {key}")
        require(key not in rows, f"duplicate ledger entry: {key}")
        rows[key] = value
    return rows


def expected_keys(name, size, windows):
    keys = set()

    def add(tag, prefix, dimensions):
        for indices in product(*dimensions):
            keys.add(tuple(map(str, (tag, name, *prefix, *indices))))

    add("KERNEL", (), (range(size), STATES, STATES))
    add("BRIDGE", (), (STATES, STATES, STATES))
    for window in windows:
        add("WINDOW", window, (STATES, STATES, STATES))
    for variant in VARIANTS:
        add("COMPLETE", (variant,), (STATES, STATES, STATES))
        add("ENDPOINT", (variant,), (STATES, STATES))
    add("OPEN", (), (STATES, STATES))
    add("CYCLE", (), (STATES, STATES))
    return keys


def tv(first, second):
    return sum(abs(p - q) for p, q in zip(first, second, strict=True)) / 2


def display(value):
    return f"{float(value):.12g}"


def evaluate(rows, name, center, windows):
    pairs = tuple(product(STATES, repeat=2))

    def record(tag, *arguments):
        return rows[(tag, name, *map(str, arguments))]

    def distribution(tag, *arguments):
        result = tuple(record(tag, *arguments, z) for z in STATES)
        require(sum(result) == 1, f"{name} unnormalized {tag} {arguments}")
        return result

    bridges = {pair: distribution("BRIDGE", *pair) for pair in pairs}

    endpoints = {}
    for variant in VARIANTS:
        endpoints[variant] = tuple(record("ENDPOINT", variant, *pair) for pair in pairs)
        require(sum(endpoints[variant]) == 1, f"{name} unnormalized endpoint law {variant}")
        for pair, bridge in bridges.items():
            conditioned = distribution("COMPLETE", variant, *pair)
            require(conditioned == bridge, f"{name} exterior alters bridge {variant} {pair}")
    exterior_tv = tv(*(endpoints[variant] for variant in VARIANTS))
    require(exterior_tv > 0, f"{name} exterior perturbation leaves joint endpoints unchanged")
    print("EXTERIOR", name, "BRIDGES_EQUAL", len(pairs) * len(VARIANTS),
          "ENDPOINT_TV", display(exterior_tv))

    left, right = [], []
    for start, end in windows:
        block = {pair: distribution("WINDOW", start, end, *pair) for pair in pairs}
        reference = block[(0, 0)]
        delta = max(tv(row, reference) for row in block.values())
        if name in ("A", "C") and (start, end) == (12, 14):
            opposing = tv(reference, block[(3, 3)])
            require(opposing > Fraction(1, 2), "defective-window control too weak")
            coefficient = Fraction(1)
            print("DEFECT", name, start, end, "TV_00_33", display(opposing))
        else:
            coefficient = 2 * delta
            require(coefficient < Fraction(1, 4), f"{name} weak good window {start}:{end}")
            if name == "C":
                require(coefficient > 0, f"{name} degenerate good window {start}:{end}")
        print("WINDOW", name, start, end, "DELTA", display(delta),
              "COEFFICIENT", display(coefficient))
        (left if end <= center else right).append(coefficient)

    c_left, c_right = Fraction(prod(left)), Fraction(prod(right))
    max_left = max(
        tv(bridges[(x, y)], bridges[(other, y)])
        for x, other in combinations(STATES, 2) for y in STATES
    )
    max_right = max(
        tv(bridges[(x, y)], bridges[(x, other)])
        for y, other in combinations(STATES, 2) for x in STATES
    )
    max_pair = max(tv(bridges[one], bridges[two]) for one, two in combinations(pairs, 2))
    require(max_left <= c_left, f"{name} forward one-endpoint contraction fails")
    require(max_right <= c_right, f"{name} reverse one-endpoint contraction fails")
    require(max_pair <= c_left + c_right, f"{name} paired endpoint contraction fails")
    if name == "C":
        require(max_left > 0 and max_right > 0, "held-out endpoint effect vanishes")
        require(0 < max_pair < c_left + c_right < Fraction(1, 4), "held-out paired bound")
        require(0 < c_left < min(left), "held-out product does not improve either factor")
    print("CONTRACT", name, "LEFT", display(max_left), display(c_left),
          "RIGHT", display(max_right), display(c_right),
          "BOTH", display(max_pair), display(c_left + c_right))

    cyclic = {(x, z): record("CYCLE", x, z) for x, z in pairs}
    require(sum(cyclic.values()) == 1, f"{name} unnormalized cycle law")
    first_mark = sum(cyclic[(0, z)] for z in STATES)
    second_mark = sum(cyclic[(x, 0)] for x in STATES)
    covariance = cyclic[(0, 0)] - first_mark * second_mark
    require(abs(covariance) <= c_left + c_right, f"{name} covariance bound fails")
    print("COVARIANCE", name, display(covariance), display(c_left + c_right))

    open_rows = {x: distribution("OPEN", x) for x in STATES}
    if name == "B":
        open_error = tv(bridges[(0, 0)], open_rows[0])
        require(open_error > Fraction(1, 4), "open-period mutant survives")
        paired = tv(bridges[(0, 0)], bridges[(3, 3)])
        require(paired > max(c_left, Fraction(1, 2)), "single-arc bridge mutant survives")
        require(abs(covariance) > c_left, "single-arc covariance mutant survives")
        print("MUTANTS", name, "OPEN_TV", display(open_error),
              "PAIR_TV", display(paired), "SINGLE_ARC", display(c_left))


def compare_independent(path, rows):
    direct = parse_fractions(path.read_text())
    bridge = {key: value for key, value in rows.items() if key[0] == "BRIDGE"}
    require(bridge.keys() == direct.keys(), "independent BRIDGE schema mismatch")
    for key, value in bridge.items():
        require(direct[key] == value, f"independent BRIDGE disagreement at {key}")
    print("INDEPENDENT", len(direct), "PASS")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("site", type=Path)
    parser.add_argument("parity", type=Path)
    parser.add_argument("--independent", type=Path)
    parser.add_argument("--stretch", action="store_true")
    args = parser.parse_args()
    require(not (args.independent and args.stretch), "independent data cover core only")
    decisions = STRETCH if args.stretch else CORE
    primary = args.site.read_bytes()
    secondary = args.parity.read_bytes()
    require(primary == secondary, "site-spin and parity ledgers differ")
    rows = parse_fractions(primary.decode())
    keys = set().union(*(expected_keys(name, n, windows) for name, (n, _, windows) in decisions.items()))
    require(rows.keys() == keys, "ledger schema mismatch")
    print("WILSON_LEDGERS", len(rows), "BYTE_IDENTICAL")
    for name, (_, center, windows) in decisions.items():
        evaluate(rows, name, center, windows)
    if args.independent is not None:
        compare_independent(args.independent, rows)
    print("R536_PASS")


if __name__ == "__main__":
    main()

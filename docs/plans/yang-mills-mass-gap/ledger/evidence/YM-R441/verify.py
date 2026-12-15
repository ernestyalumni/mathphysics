#!/usr/bin/env python3
"""Registered R441 exact SU(2) moment comparison and shape controls."""

import argparse
from fractions import Fraction
from pathlib import Path

RANKS = (7, 6, 6, 6, 34, 24, 24, 18)
VACUUM = (Fraction(1), Fraction(1, 2), Fraction(49, 24))
X_DIAGONAL = (Fraction(1), Fraction(3, 4), None)
X_CROSS = (Fraction(0), Fraction(1, 2), Fraction(1))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pilot_keys():
    return tuple(
        (order, sector, i, j)
        for order in range(3)
        for sector, pairs in ((0, ((0, 0),)), (1, ((0, 0), (0, 1), (1, 1))))
        for i, j in pairs
    )


def full_keys(ranks):
    return tuple(
        (order, sector, i, j)
        for order in range(3)
        for sector, size in enumerate(ranks)
        for i in range(size)
        for j in range(i, size)
    )


def parse(path):
    ranks = []
    records = {}
    for line in path.read_text(encoding="ascii").splitlines():
        match line.split():
            case ["rank", sector, count]:
                require(not records and int(sector) == len(ranks), "rank rows disordered")
                ranks.append(int(count))
            case ["entry", k, s, i, j, value]:
                key = tuple(map(int, (k, s, i, j)))
                require(key not in records, f"duplicate entry {key}")
                record = Fraction(value)
                require(value == str(record), f"noncanonical rational at {key}")
                require(0 <= key[0] <= 2 and abs(record) <= 6 ** key[0],
                        f"entry outside the registered norm bound at {key}")
                records[key] = record
            case _:
                raise ValueError(f"unexpected record: {line}")
    require(len(ranks) == 8, "expected eight rank records")
    return tuple(ranks), records


def check_pilot(entries):
    for k, expectation in enumerate(VACUUM):
        require(entries[k, 0, 0, 0] == expectation, f"vacuum moment {k} missed")
        require(entries[k, 1, 0, 1] == X_CROSS[k], f"x-loop off-diagonal {k} missed")
        require(entries[k, 1, 0, 0] == entries[k, 1, 1, 1],
                f"translation symmetry failed in moment {k}")
        if X_DIAGONAL[k] is not None:
            require(entries[k, 1, 0, 0] == X_DIAGONAL[k], f"x-loop diagonal {k} missed")


def supports():
    """Return the support mask of each basis vector, using only Catalan counts."""
    from math import comb

    groups = [[] for _ in RANKS]
    z_bonds = (2, 5)
    for mask in range(64):
        bits = [(mask >> i) & 1 for i in range(6)]
        b = sum(bits[z] for z in z_bonds)
        if b % 2:
            continue
        arms = [2 * (bits[0] + bits[1]) + b, 2 * (bits[3] + bits[4]) + b]
        invariant_count = 1
        for count in arms:
            r = count // 2
            invariant_count *= comb(2 * r, r) // (r + 1)
        sector = (bits[0] ^ bits[3]) + 2 * (bits[1] ^ bits[4]) + 4 * bits[5]
        groups[sector].extend([mask] * invariant_count)
    require(tuple(map(len, groups)) == RANKS, "basis-support counts differ")
    return groups


def metric_psd(matrix, strict, label):
    size = len(matrix)
    for i in range(size):
        pivot = matrix[i][i]
        require(pivot >= 0, f"{label}: negative pivot {i}")
        if pivot == 0:
            require(not strict and all(matrix[j][i] == 0 for j in range(i + 1, size)),
                    f"{label}: invalid vanishing pivot {i}")
            continue
        for j in range(i + 1, size):
            entry = matrix[j][i]
            if not entry:
                continue
            scale = entry / pivot
            for k in range(j, size):
                updated = matrix[k][j] - scale * matrix[k][i]
                matrix[k][j] = matrix[j][k] = updated


def check_full(entries):
    for s, labels in enumerate(supports()):
        size = len(labels)
        blocks = [
            [[entries[k, s, min(i, j), max(i, j)] for j in range(size)] for i in range(size)]
            for k in range(3)
        ]
        gram, first, second = blocks
        for i, mask in enumerate(labels):
            require(gram[i][i] == 1, f"sector {s}: Gram diagonal {i} changed")
            for j in range(i + 1, size):
                if labels[j] != mask:
                    require(gram[i][j] == 0, f"sector {s}: Gram crosses supports")
        metric_psd([row[:] for row in gram], True, f"sector {s} Gram")
        metric_psd(
            [grow + mrow for grow, mrow in zip(gram, first)]
            + [mrow + qrow for mrow, qrow in zip(first, second)],
            False,
            f"sector {s} magnetic block",
        )


def check_mutants(missing, seam):
    if missing is not None:
        ranks, entries = parse(missing)
        require(ranks == (*RANKS[:4], 0, 0, 0, 0), "missing-bond rank control failed")
        require(entries.get((1, 1, 0, 1)) == Fraction(1, 4),
                "missing-bond magnetic control failed")
    if seam is not None:
        ranks, _ = parse(seam)
        require(ranks == (41, 30, 30, 24, 0, 0, 0, 0), "wrong-seam rank control failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("pilot", "full"))
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    parser.add_argument("--missing", type=Path)
    parser.add_argument("--seam", type=Path)
    args = parser.parse_args()
    ranks, original = parse(args.primary)
    other_ranks, independent = parse(args.independent)
    require(ranks == other_ranks == RANKS, "physical rank mismatch")
    wanted = pilot_keys() if args.phase == "pilot" else full_keys(ranks)
    require(tuple(original) == tuple(independent) == wanted, "missing or disordered matrix keys")
    for key, value in original.items():
        require(value == independent[key], f"independent disagreement at {key}")
    check_pilot(original)
    if args.phase == "full":
        check_full(original)
    check_mutants(args.missing, args.seam)
    print(f"{args.phase}: 8 matching ranks and {len(original)} matching exact moments")


if __name__ == "__main__":
    main()

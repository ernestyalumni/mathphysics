#!/usr/bin/env python3
"""Compare exact CUDA and cycle-space outputs on the registered mixed tori."""

import argparse
import itertools
from pathlib import Path


def read_rows(path, pilot):
    ns = (4,) if pilot else (4, 16, 24)
    keys = ((g, f, j) for g, n in enumerate(ns) for f in range(3)
            for j in range(6 * n + 1289))
    rows = {}
    with Path(path).open() as handle:
        for key, line in itertools.zip_longest(keys, handle):
            if key is None or line is None:
                raise ValueError(f"wrong row count: {path}")
            g, f, j, rank, mask = map(int, line.split())
            if (g, f, j) != key or not (0 <= rank <= 3 * ns[g] - 3 and 0 <= mask < 2**64):
                raise ValueError(f"noncanonical row: {key}")
            rows[key] = (rank, mask)
    return rows


def image(mask, transform):
    transformed = 0
    for twist in range(64):
        if mask >> twist & 1:
            transformed |= 1 << transform(twist)
    return transformed


def swap(twist):
    return (twist & 30) | ((twist & 1) << 5) | ((twist & 32) >> 5)


def check_geometry(rows, pilot):
    ns = (4,) if pilot else (4, 16, 24)
    all_classes = (1 << 64) - 1
    for g, n in enumerate(ns):
        for f in range(3):
            if rows[g, f, 0] != (0, all_classes):
                raise ValueError("invalid empty-mask normalization")
        expected_masks = (1, 1 << 37, 0)
        for f, expected in enumerate(expected_masks):
            if rows[g, f, 1] != (3 * n - 3, expected):
                raise ValueError("invalid full-mask rank or classes")
        for s in range(6 * n + 1289):
            rank, mask = rows[g, 0, s]
            if rows[g, 1, s] != (rank, image(mask, lambda z: z ^ 37)):
                raise ValueError(f"field-one shift failed at {(g, s)}")
            rank_two, mask_two = rows[g, 2, s]
            size = bin(mask).count("1")
            if rank_two != rank or (mask_two and bin(mask_two).count("1") != size):
                raise ValueError(f"field-two affine cardinality at {(g, s)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--mutant", required=True)
    parser.add_argument("primary")
    parser.add_argument("independent")
    parser.add_argument("replay")
    args = parser.parse_args()
    primary = read_rows(args.primary, args.pilot)
    independent = read_rows(args.independent, args.pilot)
    replay = read_rows(args.replay, args.pilot)
    if primary != independent or primary != replay:
        mismatched = next(k for k in primary if not primary[k] == independent[k] == replay[k])
        raise ValueError(f"full reader mismatch: {mismatched}")
    check_geometry(primary, args.pilot)
    mutant = read_rows(args.mutant, True)
    for key, (rank, actual) in mutant.items():
        same_rank, expected = primary[key]
        if rank != same_rank or actual != image(expected, swap):
            raise ValueError(f"misregistered seam mutant at {key}")
    witness = (0, 0, 26)
    if primary[witness][1] == mutant[witness][1]:
        raise ValueError("designated mutant witness did not discriminate")
    print(f"matched {len(primary)} exact rows; full-rank and shift controls passed"
          f"; rejected seam mutant on witness {witness}")


if __name__ == "__main__":
    main()

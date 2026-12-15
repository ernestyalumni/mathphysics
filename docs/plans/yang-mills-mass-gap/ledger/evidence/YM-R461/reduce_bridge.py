#!/usr/bin/env python3
"""Compare the two native bridge readers and reduce matched-chain influence."""

import argparse
from math import fsum, isfinite, log
from pathlib import Path


def read_frames(path, cell, replica, frames):
    rows = []
    for line in path.read_text(encoding="ascii").splitlines():
        kind, c, r, frame, *fields = line.split()
        if kind != "bridge" or (int(c), int(r), int(frame)) != (cell, replica, len(rows)):
            raise ValueError(f"misordered bridge row in {path}: {line}")
        if len(fields) != 4:
            raise ValueError(f"wrong number of bridge weights: {line}")
        values = tuple(map(float, fields))
        if not all(isfinite(x) and x > 0 for x in values):
            raise ValueError(f"invalid bridge weights in {path}")
        rows.append(values)
    if len(rows) != frames:
        raise ValueError(f"wrong frame count in {path}")
    return rows


def mean(values):
    return fsum(values) / len(values)


def variance(values):
    avg = mean(values)
    return fsum((x - avg) ** 2 for x in values) / (len(values) - 1)


def inverse_influence(rows, minus_col, plus_col):
    minus = mean([x[minus_col] for x in rows])
    plus = mean([x[plus_col] for x in rows])
    return log(minus / plus), minus, plus


def influence(rows, minus_col, plus_col):
    _, minus, plus = inverse_influence(rows, minus_col, plus_col)
    return [v[minus_col] / minus - v[plus_col] / plus for v in rows]


def block_variance(chains, minus_col, plus_col):
    block_size = 8
    blocks = []
    for rows in chains:
        g = influence(rows, minus_col, plus_col)
        for start in range(0, len(g), block_size):
            blocks.append(mean(g[start : start + block_size]))
    return block_size * variance(blocks)


def describe(cell, primary, independent):
    count = 32 if cell == 0 else 128
    chains = []
    max_diff = 0.0
    for r in range(4):
        name = f"c{cell}-r{r}.rows"
        one = read_frames(primary / name, cell, r, count)
        two = read_frames(independent / name, cell, r, count)
        for left, right in zip(one, two, strict=True):
            for a, b in zip(left, right, strict=True):
                diff = abs(a - b) / max(a, b)
                max_diff = max(max_diff, diff)
                if diff > 2e-11:
                    raise ValueError(f"cross-family numerical mismatch in {name}: {a}, {b}")
                if cell == 0 and (a != 1.0 or b != 1.0):
                    raise ValueError("zero-coupling bridge must be one")
        chains.append(one)
    print("coverage", cell, count * 4, "max_relative", f"{max_diff:.12g}")
    pooled = [row for chain in chains for row in chain]
    for kind, (m, p) in (("raw", (0, 1)), ("conditional", (2, 3))):
        lr, minus, plus = inverse_influence(pooled, m, p)
        print(
            "estimator", cell, kind, "log_ratio", f"{lr:.12g}",
            "minus", f"{minus:.12g}", "plus", f"{plus:.12g}",
            "pooled_var", f"{variance(influence(pooled, m, p)):.12g}",
            "block8_var", f"{block_variance(chains, m, p):.12g}",
        )
        for r, chain in enumerate(chains):
            first, second = chain[:count // 2], chain[count // 2:]
            print(
                "chain", cell, kind, r,
                "log_ratio", f"{inverse_influence(chain, m, p)[0]:.12g}",
                "within_var", f"{variance(influence(chain, m, p)):.12g}",
                "half_difference", f"{inverse_influence(first, m, p)[0] - inverse_influence(second, m, p)[0]:.12g}",
            )
        for tag, parity in (("hot", 0), ("cold", 1)):
            rows = [row for r, chain in enumerate(chains) if r % 2 == parity for row in chain]
            lr, minus, plus = inverse_influence(rows, m, p)
            print("init", cell, kind, tag, f"{lr:.12g}", f"{minus:.12g}", f"{plus:.12g}")
    raw_var = variance(influence(pooled, 0, 1))
    cond_var = variance(influence(pooled, 2, 3))
    ratio = cond_var / raw_var if raw_var > 0 else None
    rendered = f"{ratio:.12g}" if ratio is not None else "zero"
    print("pooled_variance_ratio", cell, rendered)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=int, choices=range(6))
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    describe(args.cell, args.primary, args.independent)


if __name__ == "__main__":
    main()

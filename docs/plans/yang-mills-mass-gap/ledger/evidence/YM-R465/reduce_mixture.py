#!/usr/bin/env python3
"""Cross-check the expanded seam readers and compare sampled influence variance."""

import argparse
from math import fsum, isfinite, log
from pathlib import Path

CELLS = {0: (0.0, 32, 4), 2: (0.49, 128, 16), 4: (0.53, 128, 16), 5: (0.86, 128, 16)}
TOLERANCE = 2e-11


def parse(path, cell, mode, replica):
    _, frames, stride = CELLS[cell]
    count = frames * stride // 4
    rows = []
    footer = None
    for line in path.read_text(encoding="ascii").splitlines():
        kind, c, m, r, *fields = line.split()
        if (int(c), int(m), int(r)) != (cell, mode, replica) or footer is not None:
            raise ValueError(f"unexpected chain identity or footer order in {path}")
        if kind == "mixture":
            frame, before, after, full, joint = fields
            key = (int(frame), int(before), int(after))
            values = float(full), float(joint)
            if key[0] != len(rows) or any(label not in (0, 1) for label in key[1:]):
                raise ValueError(f"invalid key or labels in {path}")
            if not all(isfinite(x) and 0 < x < 1 for x in values):
                raise ValueError(f"invalid probability in {path}")
            rows.append((key, values))
        elif kind == "switches":
            refreshes, changes = map(int, fields)
            if refreshes != count or not 0 <= changes <= refreshes:
                raise ValueError(f"invalid refresh count in {path}")
            footer = refreshes, changes
        else:
            raise ValueError(f"unexpected record {kind}")
    if len(rows) != frames or footer is None:
        raise ValueError(f"incomplete output in {path}")
    return rows, footer


def mean(values):
    return fsum(values) / len(values)


def variance(values):
    avg = mean(values)
    return fsum((x - avg) ** 2 for x in values) / (len(values) - 1)


def describe(cell, primary, independent):
    bias, frames, _ = CELLS[cell]
    max_delta = 0.0
    for mode in (0, 1):
        chains = []
        switches = refreshes = 0
        for r in range(4):
            name = f"c{cell}-m{mode}-r{r}.rows"
            left, footer = parse(primary / name, cell, mode, r)
            right, other_footer = parse(independent / name, cell, mode, r)
            if footer != other_footer:
                raise ValueError(f"switch counts disagree in {name}")
            n, k = footer
            refreshes += n
            switches += k
            if len({key[1] for key, _ in left}) != 2:
                raise ValueError(f"printed fields miss one label in {name}")
            if cell != 0 and 100 * k < n:
                raise ValueError(f"less than one percent of barriers switch in {name}")
            vec = []
            for (lkey, lprob), (rkey, rprob) in zip(left, right, strict=True):
                if lkey != rkey:
                    raise ValueError(f"noncanonical independent labels in {name}")
                delta = max(abs(a - b) for a, b in zip(lprob, rprob, strict=True))
                if delta > TOLERANCE:
                    raise ValueError(f"posteriors disagree in {name} frame {lkey[0]}")
                if cell == 0 and (lprob != (0.5, 0.5) or rprob != (0.5, 0.5)):
                    raise ValueError(f"zero coupling must give both posteriors one half in {name}")
                max_delta = max(max_delta, delta)
                vec.append((float(lkey[1]), *lprob))
            chains.append(vec)
            print("chain", cell, mode, r, "switches", k, "refreshes", n)
        print("switch_fraction", cell, mode, f"{switches / refreshes:.12g}")
        grand = [row for chain in chains for row in chain]
        for column, label in enumerate(("raw-label", "label-given-field", "joint-link-conditional")):
            values = [row[column] for row in grand]
            p = mean(values)
            derivative = p * (1 - p)
            standardized = [(v - p) / derivative for v in values]
            block_size = 8
            block_values = [
                mean(standardized[start : start + block_size])
                for start in range(0, len(standardized), block_size)
            ]
            print(
                "estimator", cell, mode, label,
                "p", f"{p:.12g}", "stage_log_ratio", f"{log(p / (1 - p)) - bias:.12g}",
                "influence_var", f"{variance(standardized):.12g}",
                "block8_var", f"{block_size * variance(block_values):.12g}",
            )
    print("coverage", cell, 8 * frames, "max_posterior_difference", f"{max_delta:.12g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=int, choices=CELLS)
    parser.add_argument("primary", type=Path)
    parser.add_argument("independent", type=Path)
    args = parser.parse_args()
    describe(args.cell, args.primary, args.independent)


if __name__ == "__main__":
    main()

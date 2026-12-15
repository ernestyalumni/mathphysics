"""Check the sealed R497 replay and summarize ordered-chain stability."""
import argparse
from math import isfinite
from pathlib import Path
from statistics import fmean, variance

FRAMES = (0, 1, 15, 31, 63, 127, 255, 511)
CELLS = (1, 2, 4, 5, 6)
EPS = 2e-8
LENGTH = 1024


def records(path, tag, fields):
    for line in path.read_text().splitlines():
        row = line.split()
        if len(row) != fields or row[0] != tag:
            raise ValueError(f"bad {tag} record in {path}")
        yield row[1:]


def summary(chains):
    flat = [x for chain in chains for x in chain]
    halves = tuple(fmean(x for chain in chains for x in chain[i:i+LENGTH//2])
                   for i in (0, LENGTH//2))
    blocks = []
    for width in (16, 32, 64, 128):
        means = [fmean(c[i:i+width]) for c in chains for i in range(0, LENGTH, width)]
        blocks.append(variance(means))
    return fmean(flat), variance(flat), halves, blocks


def close(actual, expected):
    err = abs(actual-expected)
    if not isfinite(err) or err > EPS:
        raise ArithmeticError((actual, expected, err))
    return err


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("primary", type=Path)
    args = parser.parse_args()
    max_base = max_recombine = max_matrix = 0.0
    for cell in CELLS:
        bases, controls = [], []
        for rep in range(4):
            name = f"c{cell}r{rep}"
            baseline = {}
            for c, d, beta, r, f, score, tangent, value, s2, s4 in records(
                    args.primary / f"{name}.rows", "SCORE", 11):
                if (int(c), int(r)) != (cell, rep) or int(f) in baseline:
                    raise ValueError("baseline identity or duplicate")
                baseline[int(f)] = float(value)
            rows = {}
            for c, r, f, old, stein, new in records(args.run / f"{name}.rows", "STEIN", 7):
                f = int(f)
                if (int(c), int(r)) != (cell, rep) or f in rows:
                    raise ValueError("replay identity or duplicate")
                old, stein, new = map(float, (old, stein, new))
                max_base = max(max_base, close(old, baseline[f]))
                max_recombine = max(max_recombine, close(new, old-stein))
                rows[f] = old, stein, new
            if set(rows) != set(range(LENGTH)) or set(rows) != set(baseline):
                raise ValueError("replay frame set")
            audit = {}
            for line in (args.run / f"{name}.audit").read_text().splitlines():
                tag, c, r, f, *data = line.split()
                if tag == "AUDIT":
                    if (int(c), int(r)) != (cell, rep) or int(f) in audit:
                        raise ValueError("audit identity or duplicate")
                    audit[int(f)] = tuple(map(float, data))
            completed = []
            for c, r, f, chi, force, haar, cutoff, delta in records(
                    args.run / f"{name}.matrix", "MATRIX", 9):
                f = int(f)
                if (int(c), int(r)) != (cell, rep):
                    raise ValueError("matrix identity")
                completed.append(f)
                chi, force, haar, cutoff, delta = map(float, (chi, force, haar, cutoff, delta))
                max_matrix = max(max_matrix, close(delta, 0.0))
                div = audit[f][3]
                composed = chi * (force + haar + div) + cutoff
                max_recombine = max(max_recombine, close(rows[f][1], composed))
            if tuple(completed) != FRAMES or set(audit) != set(FRAMES):
                raise ValueError("independent frame set")
            bases.append([rows[f][0] for f in range(LENGTH)])
            controls.append([rows[f][2] for f in range(LENGTH)])
        baseline = summary(bases)
        controlled = summary(controls)
        v_ratio = controlled[1]/baseline[1]
        gap = abs(controlled[2][1]-controlled[2][0])
        print("CELL", cell, "baseline", baseline, "controlled", controlled)
        print("VARIANCE_RATIO", cell, v_ratio, "CONTROLLED_HALF_GAP", gap)
        if cell == 6:
            print("GATES", "variance", v_ratio <= 0.25, "half_difference", gap <= 0.30)
    print("MAX_ERRORS", max_base, max_matrix, max_recombine)


if __name__ == "__main__":
    main()

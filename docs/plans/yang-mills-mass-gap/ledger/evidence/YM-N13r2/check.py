"""Independent receipt checks for the blind H6 reduction. Standard library only."""

from math import exp, fsum, hypot, isclose
from pathlib import Path
import sys


def check(a, b, tol):
    if not isclose(a, b, abs_tol=tol, rel_tol=0):
        raise ValueError(f"{a:.17g} differs from {b:.17g} by more than {tol:g}")


def read_receipt(path):
    rows = [line.split("=", 1) for line in path.read_text().splitlines()]
    fields = dict(rows)
    assert len(fields) == len(rows), "duplicate output key"
    return fields


def compare_stage1(path, fields):
    nodes = splits = summaries = 0
    for line in path.read_text().splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "node" and f[1].isdigit():
            j = int(f[1])
            for offset, key in enumerate(("z", "weight"), 2):
                check(float(f[offset]), float(fields[f"grid.{j:02}.{key}"]), 5.01e-13)
            for start, est in ((6, "plain"), (9, "integrated")):
                for i, key in enumerate(("mean", "mean.se", "tau"), start):
                    check(float(f[i]), float(fields[f"{est}.H6-a0.node.{j:02}.{key}"]), 5.01e-11)
            nodes += 1
        if f[0] == "summary" and f[1] in ("plain", "integrated"):
            keys = ("log_r", "log_r.se", "r", "r.se", "deficit", "deficit.se")
            for key, value in zip(keys, f[2:], strict=True):
                check(float(value), float(fields[f"{f[1]}.H6-a0.{key}"]), 5.01e-11)
            summaries += 1
        mapping = {"even_odd": "start", "replica_pairs": "machine", "halves": "half"}
        if f[0] == "split" and f[1] in mapping:
            prefix = "integrated.H6-a0.split." + mapping[f[1]]
            keys = ("first", "first.se", "second", "second.se", "pull")
            for key, value in zip(keys, f[2:], strict=True):
                check(float(value), float(fields[f"{prefix}.{key}"]), 5.01e-11)
            splits += 1
    assert (nodes, summaries, splits) == (24, 2, 3)


def means(path):
    with path.open() as stream:
        next(stream)
        next(stream)
        columns = ([], [])
        for line in stream:
            if line.startswith("#"):
                break
            _, a, b = line.split()
            columns[0].append(float(a))
            columns[1].append(float(b))
    assert len(columns[0]) == 8750
    return [fsum(x) / len(x) for x in columns]


def combine(logs):
    a, b, c = map(exp, logs)
    return (1 + 3*a*a + 3*b*b + c*c) / 8


def compare_stage2(inputs, fields):
    # Tabulated GL6 weights in abscissa order. Reflect the measured means first.
    outer = (0.17132449237917035, 0.3607615730481386, 0.46791393457269105)
    panel = outer + outer[::-1]
    w = [v * width / 2 for width in (0.25, 0.75) for v in panel]
    logs = [[], []]
    errors = [[], []]
    labels = ("H6-a0", "H6-a01", "H6-a012")
    for label in labels:
        nodes = []
        for j in range(24):
            replicas = [means(inputs / f"{label}-k{j}-r{r}.tsv") for r in range(4)]
            nodes.append([fsum(col)/4 for col in zip(*replicas)])
        for col, est in enumerate(("plain", "integrated")):
            prefix = f"{est}.{label}"
            for j, node in enumerate(nodes):
                check(node[col], float(fields[f"{prefix}.node.{j:02}.mean"]), 1e-11)
            total = -2.2841 * fsum(
                weight * (nodes[12+i][col] + nodes[11-i][col]) for i, weight in enumerate(w)
            )
            s = 2.2841 * hypot(*(
                weight * float(fields[f"{prefix}.node.{j:02}.mean.se"])
                for j, weight in enumerate(w[::-1] + w)
            ))
            check(total, float(fields[prefix+".log_r"]), 1e-11)
            check(s, float(fields[prefix+".log_r.se"]), 1e-13)
            logs[col].append(total)
            errors[col].append(s)
    for est, center, se in zip(("plain", "integrated"), logs, errors):
        check(combine(center), float(fields[est+".U"]), 1e-11)
        contributions = []
        for j in range(3):
            left, right = center.copy(), center.copy()
            step = 1e-5
            left[j] -= step
            right[j] += step
            contributions.append(se[j] * (combine(right) - combine(left)) / (2 * step))
        check(hypot(*contributions), float(fields[est+".U.se"]), 1e-11)


if __name__ == "__main__":
    receipt, stage1, inputs = map(Path, sys.argv[1:])
    values = read_receipt(receipt)
    compare_stage1(stage1, values)
    compare_stage2(inputs, values)
    print("PASS. Stage-1 node columns, summaries and splits match their archived precision.")
    print("PASS. Direct block sums reproduce 144 node means, six log ratios and both U estimates.")
    print("PASS. Tabulated weights reproduce six log errors from node errors and numerical derivatives reproduce both U errors.")

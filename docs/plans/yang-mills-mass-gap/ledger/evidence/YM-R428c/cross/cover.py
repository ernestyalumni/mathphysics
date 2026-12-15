"""Audit interval union and endpoint signs from the second reader, in any row order."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def check(q):
    if not q:
        raise ValueError("invalid interval or coverage")


def main():
    target = {"L": (F(18, 25), F(91, 100)), "M": (F(91, 100), F(97, 100)),
              "R": (F(97, 100), F(2))}
    sweep = {s: Counter() for s in target}
    points = {s: [] for s in "LR"}
    failures = 0
    for row in Path("other-cells.txt").read_text().splitlines():
        k, s, x, y, d, z = row.split()
        a, b, depth, margin = F(x), F(y), int(d), int(z)
        check(int(k) <= 8*a <= 8*b <= int(k)+1)
        if a == b:
            check(depth == -1 and s in points and target["M"][0] <= a <= target["M"][1])
            if margin > 0:
                points[s].append(a)
            continue
        check(0 <= depth <= 12 and target[s][0] <= a < b <= target[s][1])
        failures += int(margin <= 0)
        sweep[s][a] += 1
        sweep[s][b] -= 1
    for s, c in sweep.items():
        l, r = target[s]
        check({x: v for x, v in c.items() if v != 0} == {l: 1, r: -1})
    print("all three closed unions match, failed leaves", failures)
    if not failures:
        lo, hi = max(points["L"]), min(points["R"])
        check(lo < hi)
        print("positive and negative endpoint witnesses", lo, hi)


if __name__ == "__main__":
    main()

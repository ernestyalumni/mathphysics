"""L3d. Independent of the orbit contraction, reduce its integer rows."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from math import ceil
import sys

W = 10**30


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def main(costs, old, trials):
    cost = defaultdict(list)
    for line in Path(costs).read_text().splitlines():
        t, d, cap, *ys = map(int, line.split())
        cost[t, d, cap].append(ys)
    old_cost = {}
    for line in Path(old).read_text().splitlines():
        b, d, cap, _, num, e, path, _, _, _, _, u, *_ = map(int, line.split())
        old_cost[b, d, cap] = e, u+path+num
    vac = {}
    for line in Path(trials).read_text().splitlines():
        if line.startswith("B "):
            idx, h, step, a, b, *_ = map(int, line.split()[1:])
            vac[idx] = max(a, b)
    check(len(cost) == 8, "cases")
    for (t, d, cap), values in sorted(cost.items()):
        check([x[0] for x in values] == list(range(5)), "iteration count")
        check(len({(n, m, f) for _, n, m, c, f, _ in values}) == 1, "geometry")
        check(all(z == c+f and c > 0 and f > 0 for _, n, m, c, f, z in values), "sum")
        k, n, maxd, mid, far, total = min(values, key=lambda y: (y[5], y[0]))
        b = (5, 8, 9)[t]
        ed, rest = old_cost[b, d, cap]
        use = min(ed, total)
        x = F(rest+use, W)
        v = F(vac[b], 10**45)
        margin = (v-x)*10**45
        check(margin.denominator == 1 and v > 0, "scales")
        ratio = min(W, ceil(W*x/v))
        change = max(0, 1+(W*(x-v)).__floor__())
        print(t, d, cap, k, n, maxd, mid, far, total, ed, use, rest,
              vac[b], int(margin), ratio, change)


def report():
    check(Path("cost.txt").read_bytes() == Path("other-cost.txt").read_bytes(), "cost")
    val = Path("decision.txt").read_bytes()
    check(val == Path("other-decision.txt").read_bytes(), "decision")
    for row in val.decode().splitlines():
        t, d, j, k, n, maxd, u, tail, s, old, e, base, vac, m, ratio, change = map(int, row.split())
        print("case", t, d, j, "k", k, "mid-tail-cost-old upper in 1e-15",
              *(ceil(F(p, 10**15)) for p in (u, tail, s, old)),
              "ratio upper in 1e-12", ceil(F(ratio, 10**18)),
              "margin floor in 1e-15", m//10**30,
              "cut needed upper in 1e-15", ceil(F(change, 10**15)))
        if t == 2 and d == 20 and j == 4:
            print("D x4", 4*s <= old, "strict target", 10**9*s <= 180*W,
                  "full decision", ratio < W)


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report()
    else:
        main(*sys.argv[1:])

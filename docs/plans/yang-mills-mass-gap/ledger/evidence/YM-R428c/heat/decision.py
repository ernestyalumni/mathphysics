"""Registered tier decisions and comparisons for K5c4b."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from evaluation import U, TIMES, FAMILIES, exact, check

CUTS = {"P": (U-U//10000, U-U//1000, U-U//100, U//100),
        "S": (U-U//10**6, U-U//10**6, U-U//1000, U//1000)}


def classify(x, req):
    low, best, basis, full, active, delta = x
    if (low[0] >= req[0] and full[0] >= req[1] and active[0] >= req[2]
            and delta[1] <= req[3]):
        return 0
    if (low[1] < req[0] or full[1] < req[1] or active[1] < req[2]
            or delta[0] > req[3]):
        return 1
    return 2


def read():
    cells = {}
    for line in Path("heat.txt").read_text().splitlines():
        c, fam, cap, order, p, *numbers = line.split()
        key = F(c), fam, int(cap), int(order), int(p)
        nums = list(map(int, numbers))
        intervals = tuple(zip(nums[::2], nums[1::2]))
        check(len(numbers) == 12 and all(0 <= l <= r for l, r in intervals)
              and all(r <= U for l, r in intervals[:-1]), ("bad interval", key))
        check(key not in cells, "duplicate key")
        cells[key] = intervals
    check(len(cells) == 19152, "case count")
    return cells


def select(table):
    chosen = {}
    lines = []
    for c in exact():
        for p in TIMES:
            best = table[c, "B", 1, 0, p][1]
            for tier, thresholds in CUTS.items():
                blocked = int(best[1] < thresholds[1])
                for group in "*"+FAMILIES:
                    totals, win = [0]*3, []
                    for f in FAMILIES if group == "*" else group:
                        for cap in range(1, 7):
                            for order in range(6):
                                x = table[c, f, cap, order, p]
                                check(x[1] == best, "inconsistent rank limit")
                                decision = classify(x, thresholds)
                                totals[decision] += 1
                                if decision == 0:
                                    win.append((order, cap, -x[3][0], -x[4][0], FAMILIES.index(f)))
                    if win:
                        d, J, _, _, pos = min(win)
                        family = FAMILIES[pos]
                        check(not blocked, "success at impossible rank")
                    else:
                        d, J, family = -1, 0, "-"
                    entry = (family, J, d)
                    chosen[c, p, tier, group] = (entry, totals, blocked)
                    lines.append(" ".join(map(str, (c, p, tier, group, *totals, blocked, *entry))))
    data = "\n".join(lines)+"\n"
    Path("decisions.txt").write_text(data)
    return chosen


def summary():
    for first, second, rows in (("ritz", "other-ritz", 2736), ("heat", "other-heat", 19152),
                                ("decisions", "other-decisions", 1330)):
        a, b = (Path(s+".txt").read_text().splitlines() for s in (first, second))
        check(len(a) == len(b) == rows, ("length", first))
        for x, y in zip(a, b):
            check(x == y, (first, x, y))
        print(first, rows, "agree")
    t = read()
    r = select(t)
    for tier in CUTS:
        for group in "*"+FAMILIES:
            chosen = [(entry, count, rank) for (c, p, target, g), (entry, count, rank) in r.items()
                      if (target, g) == (tier, group)]
            print(tier, group, "selected", sorted(Counter(x[0] for x, n, b in chosen).items()),
                  "rank impossible", sum(b for x, n, b in chosen),
                  "row status pass fail undecided", *(sum(n[i] for x, n, b in chosen)
                                                        for i in range(3)))
    for tier in CUTS:
        print(tier, "selected by c across p", *TIMES)
        for c in exact():
            print(c, *["".join(map(str, r[c, p, tier, "*"][0])) for p in TIMES])
    print("rank seven first point", t[F(1, 64), "B", 1, 0, 1][1])
    print("c 1/4 p>=2 J<=5 primary by point", *(any(
        classify(t[F(1, 4), f, j, d, p], CUTS["P"]) == 0
        for f in FAMILIES for d in range(6) for j in range(1, 6)) for p in TIMES[1:]))
    for method in "VUC":
        pairs = Counter()
        for c in exact():
            if c <= F(1, 2):
                x = t[c, "B", 6, 5, 1][5]
                y = t[c, method, 6, 5, 1][5]
                pairs["B" if x[1] < y[0] else method if y[1] < x[0] else "?"] += 1
        print("B vs", method, sorted(pairs.items()))
    counts = Counter()
    for c in exact():
        for d in range(2, 6):
            x, y = (t[c, method, 5, d, 1][5] for method in "UC")
            counts["U" if x[1] < y[0] else "C" if y[1] < x[0] else "?"] += 1
    print("J5 d>=2 gap error lower for", sorted(counts.items()))
    print("bare vacuum .5", *(t[F(1, 2), "B", 1, 0, p][0] for p in TIMES))
    for c, p in ((F(1, 4), 2), (F(1, 2), 4), (F(1, 2), 256), (F(1), 4), (F(2), 256)):
        entry = r[c, p, "P", "*"][0]
        if entry[0] != "-":
            print("primary", c, p, entry, t[(c, *entry, p)])


if __name__ == "__main__":
    if sys.argv[1] == "decide":
        select(read())
    else:
        check(sys.argv[1] == "compare", "mode")
        summary()

"""K5c6b. Compare the exact spectra, run the K5c4b bounds, score held-out nodes."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from primary import HERE, NODES, STAGES, FAMILY, OFF, BASE, GRID
from evaluation import (U, Z, TIMES, exact, check, floors, rootcounts, heat, complement,
                        upward, absolute, gap, exp_negative, read_trials, ratio, pin)
from decision import CUTS, classify


def compare(a, b, count):
    data = Path(a+".txt").read_text().splitlines()
    peer = Path(b+".txt").read_text().splitlines()
    check(len(data) == len(peer) == count, ("row count", a, len(data), len(peer)))
    for i, (x, y) in enumerate(zip(data, peer)):
        check(x == y, ("disagree", a, i, x, y))
    print(a, "matched", count)
    return data


def spectra():
    data = compare("primary", "independent", 1995)
    with open("ranks.txt", "w") as ranks, open("ritz.txt", "w") as output:
        shapes = {}
        for row in data:
            c, f, j, d, a, b, t, *values = row.split()
            check(len(values) == 8, "four energy intervals")
            print(c, f, j, d, *values, file=output)
            print(c, f, j, d, a, b, t, file=ranks)
            rank = tuple(map(int, (a, b, t)))
            check(shapes.setdefault((f, j, d), rank) == rank, "fixed rank")
    for f in GRID:
        print(f, "ranks", sorted(set(r for (g, j, d), r in shapes.items() if g == f)))
    print("dependent cases at cap one", sum(
        int(sum(r) < 4*len(GRID[g])) for (g, j, d), r in shapes.items() if g in GRID and j == "1"))


def thermal(graph):
    true, bounds, counts = exact(), floors(), rootcounts(graph)
    tables = {}
    for c, ref in true.items():
        b, bx = ref[0][0], ref[1][0]
        for p in TIMES:
            A, AX = heat(ref, b, p), heat(ref, bx, p, True)
            T = complement(counts, bounds[c], c, b, p)
            full = A[0]+T[0], A[1]+T[1]
            W7 = A[0]*U//(A[0]+T[1]), upward(A[1]*U, A[1]+T[0])
            tables[c, p] = A, AX, full, W7
    count = 0
    for key, v in read_trials("ritz.txt"):
        c, family, cap, d = key
        ref = true[c]
        b, bx = ref[0][0], ref[1][0]
        delta = absolute(gap(v), gap(ref))
        for p in TIMES:
            A, AX, full, W7 = tables[c, p]
            V, VX = heat(v, b, p), heat(v, bx, p, True)
            wlo = exp_negative(p*max(0, v[0][1]-ref[0][0]))[0]
            whi = exp_negative(p*max(0, v[0][0]-ref[0][1]))[1]
            W0 = wlo*U//Z, upward(whi*U, Z)
            WB, W, WX = ratio(V, A), ratio(V, full), ratio(VX, AX)
            check(W[0] <= W7[1] and W[0] <= WB[1] and W7[0] <= W7[1] <= U, "rank")
            if c == F(1, 2) and p == 256 and d == 0:
                check(W0[1] < U and exp_negative(0) == (Z, Z), "wrong vacuum reference")
            print(*key, p, *W0, *W7, *WB, *W, *WX, *(p*x for x in delta))
            count += 1
    check(count == 13965, "heat rows")


def read(p, count):
    rows = {}
    for line in p.read_text().splitlines():
        c, f, cap, d, period, *raw = line.split()
        v = list(map(int, raw))
        intervals = list(zip(v[::2], v[1::2]))
        key = F(c), f, int(cap), int(d), int(period)
        check(key not in rows and len(v) == 12, "heat columns")
        check(all(0 <= a <= b <= U for a, b in intervals[:-1]) and
              0 <= intervals[-1][0] <= intervals[-1][1], "endpoints")
        rows[key] = intervals
    check(len(rows) == count, "heat count")
    return rows


def winners(table, c, p, t, group):
    ok = []
    w7 = table[c, "D", 1, 12, p][1]
    counts = [0, 0, 0]
    for f in FAMILY if group == "*" else group:
        for j in range(1, 6):
            for d in STAGES:
                row = table[c, f, j, d, p]
                check(row[1] == w7, "rank bound")
                status = classify(row, CUTS[t])
                counts[status] += 1
                if status == 0:
                    ok.append((d, j, -row[3][0], -row[4][0], FAMILY.index(f)))
    blocked = int(w7[1] < CUTS[t][1])
    if not ok:
        return counts, blocked, ("-", 0, -1), 0
    check(not blocked, "passed while impossible")
    d, j, _, _, a = min(ok)
    return counts, blocked, (FAMILY[a], j, d), min(v[1] for v in ok)


def decide():
    compare("heat", "other-heat", 13965)
    table = read(Path("heat.txt"), 13965)
    with open("decisions.txt", "w") as out, open("caps.txt", "w") as caps:
        for c in NODES[1:]:
            for p in TIMES:
                for t in CUTS:
                    for f in "*"+FAMILY:
                        stats, blocked, choice, j = winners(table, c, p, t, f)
                        print(c, p, t, f, *stats, blocked, *choice, file=out)
                        print(c, p, t, f, j, file=caps)


def report(old):
    compare("decisions", "other-decisions", 2128)
    table = read(Path("heat.txt"), 13965)
    pin(old, HERE.parent/"heat/results.sha256")
    baseline = read(old, 19152)
    def score(c, f, p, t, limit=5):
        if f == "B":
            return min((j for d in range(6) for j in range(1, limit+1)
                        if not classify(baseline[c, f, j, d, p], CUTS[t])), default=0)
        return winners(table, c, p, t, f)[3]
    for t in CUTS:
        for f in "*"+FAMILY+"B":
            for nodes, desc in ((NODES[1:], "all"), (OFF, "held")):
                for limit in ((5, 6) if f == "B" else (5,)):
                    cells = [score(c, f, p, t, limit) for c in nodes for p in TIMES]
                    times = [sum(bool(score(c, f, p, t, limit)) for c in nodes) for p in TIMES]
                    print(t, f, desc, "cap", limit, "pass", sum(times), "each", *times,
                          "least", sorted(Counter(cells).items()))
    for t in CUTS:
        print("last time", t, *FAMILY, "B5 B6")
        for c in NODES[1:]:
            print(c, *(score(c, f, 256, t) for f in FAMILY),
                  *(score(c, "B", 256, t, lim) for lim in (5, 6)))
    for f in FAMILY+"B":
        row = (table[2, f, 5, 20, 256] if f != "B" else baseline[2, f, 5, 5, 256])
        print("endpoint", f, *[classify(row, v) for v in CUTS.values()], *row)
    for f in "XY":
        for c in NODES[1:]:
            if c > max(GRID[f]):
                for t in CUTS:
                    print("extrapolate", f, c, t, *(score(c, f, p, t) for p in TIMES))
    print("F definitely fails all trials, R strict pass, primary F test",
          [(str(c), p) for c in OFF for p in TIMES if score(c, "R", p, "S") and
           winners(table, c, p, "P", "F")[0] == [0, 15, 0]])
    print("R vs L held scaled gap upper d20 J5 p256",
          sorted(Counter("<" if a < b else (">" if a > b else "=") for a, b in
                  ((table[c, "R", 5, 20, 256][5][1], table[c, "L", 5, 20, 256][5][1])
                   for c in OFF)).items()))
    print("endpoint D J2", [classify(table[2, "D", 2, d, 256], CUTS["P"]) for d in STAGES])


if __name__ == "__main__":
    op = sys.argv[1]
    if op == "spectra":
        spectra()
    elif op == "heat":
        thermal(sys.argv[2])
    elif op == "decide":
        decide()
    else:
        check(op == "report", "mode")
        report(Path(sys.argv[2]))

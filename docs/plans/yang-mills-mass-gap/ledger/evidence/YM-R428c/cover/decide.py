"""L4d. Compare fixed-point statistics and all diagonal controls, then cover closed intervals."""
from fractions import Fraction
from pathlib import Path
from hashlib import sha256
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"grid"))
from restrict import OLD, GRID, check

W = 10**45
H = 10**30
S = W//H
BANDS = tuple((Fraction(s), Fraction(t)) for s, t in (
    ("1/2", 3), ("5/2", "7/2"), (3, 4), ("7/2", 4), ("15/4", 4), (4, 4)))


def content(path):
    return [list(map(int, v.split())) for v in Path(path).read_text().splitlines()]


def verify(kind, oldfile):
    path = Path(kind+".txt")
    check(path.read_bytes() == Path("other-"+path.name).read_bytes(), kind)
    key = "r32/"+path.name
    check(sha256(Path(oldfile).read_bytes()).hexdigest()+"  "+key in
          (ROOT/"hopgap"/"results.sha256").read_text().splitlines(), "old data")
    now = content(path)
    check(len(now) == 404 and [(i, j) for i, j, *_ in now] ==
          [(i, j) for i in range(27) for j in range(min(27, i+2))], "temporal and spatial grid")
    old = [row for row in content(oldfile) if row[1:4] == [16, 4, 1922]]
    check(len(old) == 10, "old cases")
    match = 0
    for row in now:
        i, j = row[:2]
        check(row[2:5] == [16, 4, 1922], "external cutoff")
        if i == j and GRID[i] in OLD:
            index = OLD.index(GRID[i])
            check([index]+row[2:] == old[index], ("control", i))
            match += 1
        if kind == "statistics":
            check(len(row) == 181 and row[19:23] == row[100:104] == [0]*4, "exit locality")
            check(all(f <= o <= 48*f for f, o in zip(row[19:100], row[100:])), "exit ratio")
        else:
            check(len(row) == 20 and row[9] >= row[10] >= 0 and
                  row[11] >= row[12] >= 0 and row[8] >= row[7] > 0, "ordered")
    check(match == 10, "overlap count")
    print(kind, "matched", len(now), "new and", match, "prior records")


def up(a, b):
    return min(H, -((-H*a)//b)) if b else H


def decide():
    data = {(v[0], v[1]): v for v in content("bounds.txt")}
    electric = content(ROOT/"rectangles"/"cost.txt")
    lower = content(ROOT/"twotrial"/"summary.txt")
    for v in lower:
        x, y = v[:2]
        costs = [(data[y, y][6], -1)]
        for n, row in enumerate(electric):
            s, t = BANDS[row[0]]
            check(n == 5*row[0]+row[3], "cost order")
            if s <= GRID[x] <= GRID[y] <= t:
                costs.append((row[8], n))
        cost, tag = min(costs)
        mixed = data[x, y]
        baseline = [S*max(0, r-mixed[5]-mixed[7]) for r in mixed[9:11]]
        left = [max(a, b) for a, b in zip(baseline, (v[5], v[8]))]
        candidates = [[S*(row[11+k]+row[5]+row[7]+cost) for k in range(2)]
                      for row in (data[y, j] for j in range(x+1))]
        right = [min(z) for z in zip(*candidates)]
        choices = [z.index(min(z)) for z in zip(*candidates)]
        check(all(0 < a <= b for a, b in zip(left, right)), "interval")
        lo, hi = H*left[1]//right[0], up(right[1], left[0])
        fixed = up(candidates[-1][1], left[0])
        standard = up(right[1], baseline[0])
        check(0 < lo <= hi <= min(fixed, standard) <= H, "ratio")
        print(x, y, cost, tag, *baseline, *left, *choices, *right, lo, hi,
              fixed, standard, H*baseline[1]//right[0])


def report():
    check(Path("cover.txt").read_bytes() == Path("other-cover.txt").read_bytes(), "decision match")
    rows = content("cover.txt")
    check([(v[0], v[1]) for v in rows] == [(i, j) for i in range(27)
          for j in range(i, min(i+2, 27))], "coverage")
    pairs = {(v[0], v[1]): v for v in rows}
    intervals = rows[1::2]
    for v in intervals:
        for j in v[:2]:
            ctrl = pairs[j, j]
            check(max(v[12], ctrl[12]) <= min(v[13], ctrl[13]), ("intersection", j))
    for v in rows:
        print(GRID[v[0]], GRID[v[1]], "ratio in 1e-12", v[12]//10**18, -(-v[13]//10**18),
              "spatial", GRID[v[8]], GRID[v[9]], "electric id", v[3])
    for side, part in (("intervals", intervals), ("points", rows[::2])):
        for k in (13, 14, 15):
            worst = max(part, key=lambda r: r[k])
            above = [v[:2] for v in part if v[k] == H]
            print(side, "column", k, "worst", *worst[:2], worst[k], "misses", above)
        print(side, "earlier j improves", sum(v[13] < v[14] for v in part),
              "sphere L0 improves upper", sum(v[13] < v[15] for v in part),
              "sphere L1 improves lower", sum(v[12] > v[16] for v in part))
    peak = max([up(27, 4096)]+[v[13] for v in intervals])
    print("global", peak, peak < H, 4*peak < 3*H, "gap at least 1e-12",
          (2*10**12*(H-peak))//(H+peak))
    last = pairs[26, 26]
    print("beta four", last[12], last[13], 100*last[12] > H, 10*last[13] < 7*H)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode in ("statistics", "bounds"):
        verify(mode, sys.argv[2])
    elif mode == "decide":
        decide()
    else:
        check(mode == "report", "command")
        report()

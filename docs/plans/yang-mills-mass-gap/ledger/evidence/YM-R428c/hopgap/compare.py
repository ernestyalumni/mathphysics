"""Compare the measured-exit and original shell upper bounds on the same cuts."""
from pathlib import Path
from hashlib import sha256
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from primary import check, H, BETAS


def rows(path):
    data = [list(map(int, line.split())) for line in path.read_text().splitlines()]
    check(len(data) == 280 and all(len(a) == 19 and 0 <= a[15] <= a[16] <= H for a in data),
          ("spectral table", path))
    return data


def fmt(x, up=False, digits=12):
    a = 10**digits
    q = (a*x+(H-1 if up else 0))//H
    return f"{q//a}.{q%a:0{digits}d}"


def compare():
    root = Path(__file__).resolve().parents[1]
    base = root/"isogap"/"bounds.txt"
    check(sha256(base.read_bytes()).hexdigest() ==
          "50820a45fd66744ccad527e4dc84cbc468b9c3f6b2b9328864034889f4890779", "L1b")
    refs = rows(base)
    tables = {"shell": refs}
    for r in (24, 28, 32):
        original = Path(f"r{r}/bounds.txt")
        check(original.read_bytes() == Path(f"r{r}/other-bounds.txt").read_bytes(), "joint gate")
        data = rows(original)
        tables[str(r)] = data
        for x, old in zip(data, refs):
            check(x[:4] == old[:4] and x[5] == old[5], "paired cut")
            if r == 24:
                check(x[:6] == old[:6] and x[8:15] == old[8:15] and x[17] == old[17],
                      "unchanged base eigenvalues")
            check(x[17] <= x[16] <= x[18], "path comparisons")
        print("R", r, "path smaller/equal/larger than original",
              *(sum((x[6] > y[6])-(x[6] < y[6]) == v for x, y in zip(data, refs))
                for v in (-1, 0, 1)))
        for cut in (1, 2, 4):
            a = [cut*x[16] < H for x in data]
            b = [cut*x[16] < H for x in refs]
            print("gate", cut, "passes", sum(a), "miss", len(a)-sum(a),
                  "gains", sum(x > y for x, y in zip(a, b)),
                  "losses", sum(x < y for x, y in zip(a, b)),
                  "zero-path-only", sum(cut*x[17] < H <= cut*x[16] for x in data),
                  "grouping", sum(cut*x[16] < H <= cut*x[18] for x in data))
        q = next((x, y) for x, y in zip(data, refs) if x[:3] == [5, 20, 4])
        print("beta 2.3898 d20 J4 reduction lower", (1000*q[1][6]//q[0][6]), "/1000")
    print("beta radius d J N combined_lower combined_upper best_ungrouped")
    for t, beta in enumerate(BETAS):
        low = 0
        high = H
        for radius, data in tables.items():
            grid = [x for x in data if x[0] == t]
            left = max(x[15] for x in grid)
            best = min(grid, key=lambda x: (x[16], x[3], x[1], x[2]))
            right = best[16]
            low, high = max(low, left), min(high, right)
            check(low <= high, ("empty ratio intersection", t, radius))
            print(str(beta), radius, *best[1:4], fmt(left), fmt(right, True),
                  fmt(min(x[18] for x in grid), True))
            if t >= 3:
                fixed = next(x for x in grid if x[1:3] == [20, 4])
                print("    at d20 J4 Eq ED Epath L0 U1 ratio",
                      *(fmt(fixed[i], i != 8, 18) for i in [4, 5, 6, 8, 11, 16]))
        print("intersection", str(beta), fmt(low), fmt(high, True))


if __name__ == "__main__":
    compare()

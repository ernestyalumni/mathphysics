"""L4e. Validate parity splits, bound terms, agreement and interval improvements."""
from pathlib import Path
from hashlib import sha256
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"cover"))
from decide import check, content, H, GRID


def paired(kind):
    path = Path(kind+".txt")
    check(path.read_bytes() == Path("other-"+kind+".txt").read_bytes(), "independent "+kind)
    return content(path)


def verify(old):
    raw = Path(old)
    ref = (ROOT/"cover"/"results.sha256").read_text().splitlines()
    for path in (raw, ROOT/"cover"/"bounds.txt"):
        check(sha256(path.read_bytes()).hexdigest()+"  "+path.name in ref, "L4d digest")
    split = paired("split")
    costs = paired("cost")
    check([(v[0], v[1]) for v in split] == [(i, r) for i in range(27) for r in (0, 1)],
          "both parities")
    data = content(raw)
    check(len(costs) == len(data) == 404, "cost size")
    for w, v in zip(data, costs):
        i, j = w[:2]
        check(v[:2] == [i, j], "cost order")
        a, b = split[2*i:2*i+2]
        check(len(a) == len(b) == 84 and a[2]+b[2] == w[5], "mass split")
        check([p+q for p, q in zip(a[3:], b[3:])] == w[100:], "O split")
    print("matched 54 sign rows, 404 costs and all 404 L4d mass and absolute orbit sums")
    for prefix in ("", "other-"):
        oldrows = content(ROOT/"cover"/"bounds.txt")
        new = content(prefix+"cost.txt")
        gains = 0
        with open(prefix+"bounds.txt", "x") as out:
            for v, s in zip(oldrows, new):
                check(v[:2] == s[:2] and len(s) == 7, "keys")
                a, b, c, end, amt = s[2:]
                check(0 < end <= amt and a > 0 and b > 0 and c > 0, "form")
                rhs = (a-c)**2+4*b*b
                t = 2*H**2*(amt-end)-a-c
                check(t >= 0 and t*t >= rhs and
                      (t < 2*H**2 or (t-2*H**2)**2 < rhs), "minimal ceiling")
                if s[:2] == [26, 26]:
                    print(prefix+"beta4", v[7], amt, "factor>1.5", 2*v[7] > 3*amt)
                gains += amt < v[7]
                v[7] = min(v[7], amt)
                # The four single-point ratio fields here are unused. Keep
                # a 20-field layout but zero them to avoid stale outputs.
                print(*v[:16], 0, 0, 0, 0, file=out)
        print(prefix+"improvements", gains)
    paired("bounds")


def report():
    now = paired("cover")
    old = content(ROOT/"cover"/"cover.txt")
    check(len(now) == len(old) == 53, "comparisons")
    for part, ids in (("points", range(0, 53, 2)), ("intervals", range(1, 53, 2))):
        for i in ids:
            q, p = now[i], old[i]
            check(q[:4] == p[:4] and 0 < p[12] <= q[12] <= q[13] <= p[13], "inclusion")
        print(part, "strict upper gains", sum(now[i][13] < old[i][13] for i in ids),
              "strict lower gains", sum(now[i][12] > old[i][12] for i in ids))
        for n, d in ((3, 4), (7, 10), (11, 20)):
            misses = [tuple(now[i][:2]) for i in ids if d*now[i][13] >= n*H]
            print(part, "threshold", n, d, "misses", misses)
    for i in [16, 22, 51, 52]:
        row = now[i]
        print(GRID[row[0]], GRID[row[1]], "lower and upper", row[12], row[13],
              "L0, L1, B0, B1", *row[6:8], *row[10:12])


if __name__ == "__main__":
    if len(sys.argv) == 2:
        verify(sys.argv[1])
    else:
        report()

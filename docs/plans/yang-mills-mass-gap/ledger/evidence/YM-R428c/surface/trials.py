"""L3b. Deterministic rational inverse iteration and separate signed enclosures."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from matrices import H, BETAS, check, upper

GRID = 10**20


def solve(M, y):
    A = [row+[b] for row, b in zip(M, y)]
    n = len(y)
    prev = 1
    for i in range(n):
        pivot = A[i][i]
        check(pivot > 0, ("positive midpoint pivot", i))
        for j in range(i+1, n):
            d = A[j][i]
            for k in range(i+1, n+1):
                a, b = divmod(pivot*A[j][k]-d*A[i][k], prev)
                check(not b, "exact elimination")
                A[j][k] = a
        prev = pivot
    x = [F(0)]*n
    for i in reversed(range(n)):
        x[i] = (F(A[i][-1])-sum(A[i][j]*x[j] for j in range(i+1, n)))/A[i][i]
    check(all(sum(a*b for a, b in zip(row, x)) == z for row, z in zip(M, y)), "linear solve")
    return x


def trials(keys, table, h):
    ids = [x for x in keys if sum(map(int, x)) <= h]
    n = len(ids)
    a = [[sum(table[k, l][:2]) for l in ids] for k in ids]
    b = [[sum(table[k, l][2:]) for l in ids] for k in ids]
    v = [GRID]+[0]*(n-1)
    for step in range(5):
        lo = [0, 0]
        hi = [0, 0]
        for i, k in enumerate(ids):
            for j in range(i, n):
                u = (1+(i != j))*v[i]*v[j]
                data = table[k, ids[j]]
                for q in (0, 1):
                    x, y = data[2*q:2*q+2]
                    lo[q] += u*(x if u >= 0 else y)
                    hi[q] += u*(y if u >= 0 else x)
        check(all(0 < x <= y for x, y in zip(lo, hi)), "trial intervals")
        yield step, v, (lo[0], hi[0], lo[1], hi[1], H*lo[0]//hi[1])
        if step < 4:
            w = solve(b, [sum(x*y for x, y in zip(row, v)) for row in a])
            check(w[0] > 0, "constant sign")
            v = [(GRID*x/w[0]+F(1, 2)).__floor__() for x in w]


def tables():
    raw = Path("matrices.txt").read_bytes()
    check(raw == Path("other-matrices.txt").read_bytes(), "two matrix readers")
    result = defaultdict(dict)
    for line in raw.decode().splitlines():
        t, k, l, *items = line.split()
        x = result[int(t)]
        check(k <= l and (k, l) not in x and len(items) == 4, "matrix rows")
        x[k, l] = x[l, k] = tuple(map(int, items))
    check(len(result) == 10 and all(len(x) == 33**2 for x in result.values()), "all entries")
    return result


def ratio(p, q):
    return H if q == 0 else min(H, upper(p*H, q))


def main(paths):
    data = tables()
    old = defaultdict(list)
    for r, path in zip((24, 28, 32), paths):
        for line in Path(path).read_text().splitlines():
            x = list(map(int, line.split()))
            err = x[4]+x[6]
            old_scale = H//10**30
            old[x[0]].append((r, x[1], x[2], max(0, x[8]-err)*old_scale,
                              (x[11]+err+x[5])*old_scale, (x[10]+err+x[5])*old_scale, x[5]*old_scale))
    best = {}
    with open("vectors.txt", "x") as out:
        for t in range(10):
            keys = sorted({k for k, l in data[t]})
            check(keys[0] == "000000", "ordering")
            cand = []
            for h in range(7):
                for step, v, endpoints in trials(keys, data[t], h):
                    print(t, h, step, *v, file=out)
                    print("V", t, h, step, len(v), *endpoints)
                    cand.append((endpoints[-1], -h, -step))
            best[t] = max(cand)
    for t in range(10):
        lo, hi, top = max(x[3] for x in old[t]), min(x[4] for x in old[t]), min(x[5] for x in old[t])
        value, h, step = best[t]
        check(len(old[t]) == 84 and value <= top, "L2c ceiling")
        _, _, _, rl, ru, _, de = next(x for x in old[t] if x[:3] == (32, 20, 4))
        print("B", t, -h, -step, value, lo, hi, ratio(hi, max(value, lo)),
              rl, ru, ratio(ru, max(value, rl)), ratio(ru-de, max(value, rl)))


def report():
    v = Path("values.txt").read_bytes()
    check(v == Path("other-values.txt").read_bytes(), "two trial readers")
    z = v.decode().splitlines()
    check(len(z) == 360, "trial count")
    for line in z[-10:]:
        tag, *rest = line.split()
        i, h, s, low, first, u, rat, ref, refup, oldrat, drop = map(int, rest)
        check(tag == "B", "summary")
        unit = H//10**18
        print(str(BETAS[i]), h, s, low//unit, first//unit, upper(rat, unit),
              upper(oldrat, unit), upper(drop, unit))
        if i == 9:
            print("beta 4 decisions", low > ref, low*10**7 > 45*H, low > 5*int(z[315].split()[-1]))
            for row in z[315:350:5]:
                print("initial", row.split()[2], int(row.split()[-1])//unit)
            for k in range(7):
                part = z[315+5*k:320+5*k]
                print("h", k, "rank", part[0].split()[4], "values", *(int(y.split()[-1])//unit for y in part))


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report()
    else:
        main(sys.argv[1:])

"""K5c6b. Exact snapshot Ritz roots by translated real-rooted determinants."""
from fractions import Fraction as F
from itertools import chain
from math import comb, factorial, gcd, lcm, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"heat"))
from evaluation import U, pin, check, exact, ordered

D = 420**4
STAGES = (12, 16, 20)
FAMILY = "DFLTXYR"
NODES = (F(0), F(1, 64), F(1, 32), F(1, 16), *(F(i, 8) for i in range(1, 17)))
BASE = tuple(F(j, 2) for j in range(5))
GRID = {"T": BASE[::2], "X": BASE[:4], "Y": (*BASE[:4], F(7, 4)), "R": BASE}
OFF = tuple(c for c in NODES[1:] if c not in {*BASE, F(7, 4)})


def det(rows):
    # Bareiss with row swaps. Evaluate a single polynomial sample exactly.
    a = [list(row) for row in rows]
    prev = sign = 1
    n = len(a)
    for j in range(n-1):
        idx = next((i for i in range(j, n) if a[i][j]), None)
        if idx is None:
            return 0
        if idx != j:
            a[j], a[idx] = a[idx], a[j]
            sign = -sign
        p = a[j][j]
        for i in range(j+1, n):
            r = a[i][j]
            for k in range(j+1, n):
                a[i][k], rem = divmod(p*a[i][k]-r*a[j][k], prev)
                check(not rem, "determinant exact division")
        prev = p
    return sign*a[-1][-1]


def poly(H, G):
    # Interpolate n! det(xG-H) in falling factorials. Then scale x by 1/U.
    n = len(H)
    samples = [det([[x*b-a for a, b in zip(row, gs)] for row, gs in zip(H, G)])
               for x in range(n+1)]
    ans = [0]*(n+1)
    f = [1]
    for i in range(n+1):
        a = samples[0]*(factorial(n)//factorial(i))
        for k, b in enumerate(f):
            ans[k] += a*b
        samples = [y-x for x, y in zip(samples, samples[1:])]
        f = [x-i*y for x, y in zip([0]+f, f+[0])]
    check(ans[n] == factorial(n)*det(G) and ans[n] > 0, "leading coefficient")
    out = [x*U**(n-i) for i, x in enumerate(ans)]
    z = gcd(*out)
    out = [x//z for x in out]
    return [tuple(comb(k, j)*out[k] for k in range(n, j-1, -1)) for j in range(n+1)]


def inertia(p, x):
    # Sign changes in P(x-y). Descartes is exact when all roots are real.
    changes = zeros = last = 0
    for j, row in enumerate(p):
        value = 0
        for c in row:
            value = x*value+c
        if not value:
            zeros += int(not last)
            continue
        sign = (1 if value > 0 else -1)*(-1 if j % 2 else 1)
        changes += int(last != 0 and last != sign)
        last = sign
    return changes, zeros


def bracket(H, G, count):
    p = poly(H, G)
    result = []
    lower, upper = -13*U, 110*U
    check(inertia(p, lower) == (0, 0) and inertia(p, upper) == (len(G), 0), "spectral range")
    for j in range(1, count+1):
        lo, hi = lower, upper
        while hi-lo > 1:
            x = (hi+lo)//2
            below, zeros = inertia(p, x)
            if below+zeros < j:
                lo = x
            else:
                hi = x
        below, zeros = inertia(p, hi)
        check(below+zeros >= j and sum(inertia(p, lo)) < j, "root count")
        result.append((hi if below < j else lo, hi))
    return result


def fixtures():
    # Include dependencies, negative roots, zero, repeated roots and exact grid hits.
    val = (F(-7, 3), F(0), F(5, 8), F(5, 8), F(17, 13))
    m = [[int(i == j) for j in range(len(val))] for i in range(len(val))]
    h = [[v.numerator*b for b in row] for row, v in zip(m, val)]
    g = [[v.denominator*b for b in row] for row, v in zip(m, val)]
    check(bracket(h, g, len(val)) ==
          [((U*t).__floor__(), (U*t).__ceil__()) for t in val], "grid fixture")
    check(det(((1, 1), (1, 1))) == 0 and det(((0, 1), (2, 0))) == -2, "pivot fixtures")


def load(forms, scales):
    for source in (forms, scales):
        pin(source, HERE.parent/"snapshots/results.sha256")
    tables, div = {}, {}
    for row in forms.read_text().splitlines():
        d, j, a, b, g, k, s = map(int, row.split())
        table = tables.setdefault((d, j), {})
        check((a, b) not in table and a <= b, "form index")
        table[a, b] = table[b, a] = (g, k, s)
    for row in scales.read_text().splitlines():
        d, i, c, tag, r = row.split()
        d, i, r = int(d), int(i), int(r)
        check((NODES[i//4], "GAET"[i % 4]) == (F(c), tag) and r > 0, "divisor index")
        div[d, i] = r
    check(len(div) == 240 and len(tables) == 15, "table shape")
    return tables, div


def expansion(c, method, d, tags, div, mutant=False):
    # Each trial column has a map of source indices to integer coefficients.
    # Clear a common positive denominator per column.
    if method == "L":
        weights = {x: prod((c-y)/(x-y) for y in BASE if x != y) for x in BASE}
        ans = []
        for tag in tags:
            q = {4*NODES.index(x)+tag: v for x, v in weights.items() if v}
            v = {i: (w if mutant else w/div[d, i]) for i, w in q.items()}
            z = lcm(*(w.denominator for w in v.values()))
            ans.append({i: int(w*z) for i, w in v.items()})
        return ans
    nodes = ((c,) if method == "D" else
             (min(BASE, key=lambda x: (abs(c-x), x)),) if method == "F" else GRID[method])
    return [{4*NODES.index(x)+tag: 1} for x in nodes for tag in tags]


def contract(cols, raw):
    data = []
    for v in cols:
        row = []
        for w in cols:
            dot = [0, 0, 0]
            for i, a in v.items():
                for j, b in w.items():
                    coef = a*b
                    for h, val in enumerate(raw[i, j]):
                        dot[h] += coef*val
            row.append(dot)
        data.append(row)
    # Compress to the Gram range without a numerical cutoff.
    idx = []
    for m in range(len(cols)):
        test = idx+[m]
        q = [[data[i][j][0] for j in test] for i in test]
        for row in q:
            g = gcd(*row) or 1
            for k in range(len(row)):
                row[k] //= g
        v = det(q)
        check(v >= 0, "Gram")
        if v:
            idx.append(m)
    return [[data[i][j] for j in idx] for i in idx]


def solve(c, data, count, drop=False):
    check(len(data) >= count, "deficient trial span")
    factor = 2*D*c.denominator
    H, G = [], []
    for i, row in enumerate(data):
        h = [factor*k-c.numerator*s for g, k, s in row]
        a = [factor*g for g, k, s in row]
        if drop:
            h = [v if j == i else 0 for j, v in enumerate(h)]
        # Positive row scaling leaves all determinant zeros unchanged.
        r = gcd(*h, *a)
        G.append([v//r for v in a])
        H.append([v//r for v in h])
    return bracket(H, G, count)


def evaluate(forms, scales):
    fixtures()
    tables, div = load(forms, scales)
    truth = exact()
    cache = {}

    def run(c, method, J, d, mutant=False):
        ranks, energies = [], []
        for tags in ((0, 1), (2,), (3,)):
            key = method, (c if method in "DFL" else 0), J, d, tags, mutant
            if key not in cache:
                cols = expansion(c, method, d, tags, div, mutant)
                data = contract(cols, tables[d, J])
                if method in "DFL":
                    check(len(data) == len(cols), "deficient rank seven")
                cache[key] = data
            data = cache[key]
            ranks.append(len(data))
            energies.extend(solve(c, data, len(tags), mutant and method == "D"))
        return ranks, energies

    total = 0
    for c in NODES[1:]:
        done = {}
        for f in FAMILY:
            for J in range(1, 6):
                for d in STAGES:
                    ranks, val = run(c, f, J, d)
                    check(val[0][1] < min(x for x, y in val[1:]), "ground first")
                    check(all(a[0] >= b[0] for a, b in zip(ordered(val), ordered(truth[c]))),
                          ("ordered min-max", c, f, J, d))
                    if J > d//4:
                        check((ranks, val) == done[f, J-1, d], "saturated cap")
                    if c in BASE and f in "FL":
                        check((ranks, val) == done["D", J, d], "training match")
                    for inner in {"R": "TXFL", "Y": "X"}.get(f, ""):
                        check(all(x <= y for x, y in zip(val, done[inner, J, d][1])),
                              ("nested space", f, inner))
                    if J == 5 and d == 20 and ((f == "L" and c == F(7, 8)) or (f == "D" and c == 2)):
                        mutant = run(c, f, J, d, True)[1]
                        print("mutation", c, f, "grid detected", mutant != val, file=sys.stderr)
                        if f == "D":
                            g, k, s = tables[d, J][76, 77]
                            # Dropping the Hamiltonian cross changes the constant
                            # term of det(H-zG) by its strictly positive square.
                            check(k*D != s, "trivial mutation")
                            print("scalar determinant changed exactly", file=sys.stderr)
                    done[f, J, d] = ranks, val
                    print(c, f, J, d, *ranks, *chain.from_iterable(val))
                    total += 1
        sys.stdout.flush()
    check(total == 1995, "Ritz cases")


if __name__ == "__main__":
    evaluate(Path(sys.argv[1]), Path(sys.argv[2]))

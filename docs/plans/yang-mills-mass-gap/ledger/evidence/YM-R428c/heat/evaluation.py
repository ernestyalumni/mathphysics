"""K5c4b. Projected Ritz values and independently replayable heat bounds."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import comb, isqrt, lcm
from pathlib import Path
import struct
import sys


ROOT = Path(__file__).resolve().parents[1]
FORMS = ROOT/"seven/forms.txt"
EXACT = ROOT/"levels/levels.txt"
FLOORS = ROOT/"floors/certified.txt"
U, Z = 10**18, 10**24
FAMILIES = "BVUC"
TIMES = (1, 2, 4, 8, 16, 64, 256)
MULT = (1, 1, 2, 3)


def check(test, why):
    if not test:
        raise ValueError(why)


def upward(i, j):
    return -(-i//j)


def pin(path, manifest):
    expected = sha256(path.read_bytes()).hexdigest()+"  "+path.name
    check(expected in (path.parent/manifest).read_text().splitlines(), ("digest", path))


def exact():
    pin(EXACT, "results.sha256")
    data = {}
    for row in EXACT.read_text().splitlines():
        name, *seq = row.split()
        v = list(map(int, seq))
        source = [tuple(v[i:i+2]) for i in range(0, 8, 2)]
        check(tuple(v[8:]) == gap(source), "true gap")
        data[F(name)] = source
    check(len(data) == 19, "source energies")
    return data


def gap(v):
    return (min(a for a, b in v[1:])-v[0][1], min(b for a, b in v[1:])-v[0][0])


def fraction(q):
    return q.numerator*U//q.denominator, upward(q.numerator*U, q.denominator)


def quadratic(a, b, c):
    # det(H-xG)=a x^2-b x+c. Clear rational coefficients before the root.
    den = lcm(a.denominator, b.denominator, c.denominator)
    A, B, C = (int(q*den) for q in (a, b, c))
    disc = (B*B-4*A*C)*U**2
    check(A > 0 and disc >= 0, "symmetric pencil")
    r = isqrt(disc)
    s = r+int(r*r < disc)
    return ((B*U-s)//(2*A), upward(B*U-r, 2*A)), ((B*U+r)//(2*A), upward(B*U+s, 2*A))


def roots(G, H):
    g, x, j = G[0, 0], G[0, 1], G[1, 1]
    h, y, k = H[0, 0], H[0, 1], H[1, 1]
    a = g*j-x*x
    check(g > 0 and a > 0 and G[2, 2] > 0 and G[3, 3] > 0, "Gram rank")
    scalar = quadratic(a, h*j+k*g-2*x*y, h*k-y*y)
    return [*scalar, *(fraction(H[i, i]/G[i, i]) for i in (2, 3))]


def ordered(v):
    return sorted(t for pair, m in zip(v, MULT) for t in [pair]*m)


def raw_forms():
    pin(FORMS, "results.sha256")
    forms = defaultdict(list)
    for row in FORMS.read_text().splitlines():
        f, cap, i, j, *nums = row.split()
        n, s = divmod(int(i), 4)
        m, t = divmod(int(j), 4)
        key = min(s, t), max(s, t)
        # Collect by the order at which this pair first enters the span.
        factor = 2 if s == t and n != m else 1
        forms[f, int(cap), max(n, m)].append((key, n+m, factor, *map(F, nums)))
    return forms


def energies():
    forms = raw_forms()
    true = exact()
    count = 0
    for c, ref in true.items():
        powers = [c**i for i in range(11)]
        base = [*quadratic(F(1), F(6), -3*c*c/2), (6*U, 6*U), (6*U, 6*U)]
        check(base[0][1] < 0, "missing scalar coupling")
        for f in FAMILIES:
            prior = {}
            for cap in range(1, 7):
                G = defaultdict(F)
                H = defaultdict(F)
                for d in range(6):
                    for key, degree, factor, g, k, s in forms[f, cap, d]:
                        a = powers[degree]*factor
                        G[key] += a*g
                        H[key] += a*(k-c*s/2)
                    ans = roots(G, H)
                    check(ans[0][1] < min(x for x, y in ans[1:]), ("G not low", c, f, cap, d))
                    check(all(trial[0] >= actual[0] for trial, actual in
                              zip(ordered(ans), ordered(ref))), ("min-max", c, f, cap, d))
                    if d == 0:
                        check(ans == base, "two-level seed")
                    if cap > d+1:
                        check(ans == prior[d], ("saturation", c, f, cap, d))
                    if f == "U" and d == 1:
                        check(G[0, 1] == c and H[0, 1] != 0,
                              "off-diagonal order or missing cross orientation")
                    prior[d] = ans
                    print(c, f, cap, d, *(x for pair in ans for x in pair))
                    count += 1
    check(count == 2736, "energy count")


def read_trials(path):
    for row in Path(path).read_text().splitlines():
        c, f, j, d, *entries = row.split()
        v = list(map(int, entries))
        yield (F(c), f, int(j), int(d)), [tuple(v[i:i+2]) for i in range(0, 8, 2)]


def rootcounts(path):
    raw = Path(path).read_bytes()
    check(sha256(raw).hexdigest() ==
          "a1d10f32d92a52308ad704d968e4056334adce1b53091da56313dd1f47bd89d7",
          "K5c1 digest")
    n, = struct.unpack_from("<Q", raw)
    counts = Counter()
    for word in struct.unpack_from("<%dQ" % n, raw, 8):
        energy2 = 0
        for j in range(12):
            i = (word >> (4*j)) & 15
            energy2 += i*(i+2)
        counts[energy2//2] += 1
    check(counts.pop(0) == 1 and counts.pop(6) == 6 and min(counts) == 9, "complement")
    check(sum(counts.values()) == n-sum(MULT) and sum(MULT) != 4, "multiplicities")
    return counts


def floors():
    pin(FLOORS, "portable.sha256")
    table = defaultdict(dict)
    for line in FLOORS.read_text().splitlines():
        a, b, e, g, d, n, m = map(int, line.split())
        check(U % d == 0, "floor lattice")
        table[F(a, b)][e] = U*g//d
    return table


@lru_cache(None)
def exp_negative(t):
    """Return neighboring integer endpoints for Z exp(-t/U)."""
    check(t >= 0, ("negative heat cost", t))
    if not t:
        return Z, Z
    if t >= 60*U:
        return 0, 1
    # Alternate with outward rounding at argument below one.
    high_scale = 10**50
    l = h = lo = hi = high_scale
    for k in range(1, 49):
        l, h = l*t//(64*U*k), upward(h*t, 64*U*k)
        if k % 2:
            lo -= h
            hi -= l
        else:
            lo += l
            hi += h
    # The next negative term bounds all remaining error.
    lo -= upward(h*t, 64*U*49)
    for _ in range(6):
        lo, hi = lo*lo//high_scale, upward(hi*hi, high_scale)
    x, y = lo*Z//high_scale, upward(hi*Z, high_scale)
    check(y == x+1 and 0 <= x < y <= Z, ("exponential grid", t, x, y))
    return x, y


def heat(v, shift, p, excited=False):
    start = 1 if excited else 0
    return tuple(sum(MULT[i]*exp_negative(p*(v[i][1-side]-shift))[side]
                     for i in range(start, 4)) for side in (0, 1))


def complement(counts, levels, c, shift, p):
    check(U % c.denominator == 0, "coupling lattice")
    v = int(6*c*U)
    low = high = 0
    for k, size in counts.items():
        floor = max(k*U-v, *(value for e, value in levels.items() if e <= k))
        low += size*exp_negative(p*(k*U+v-shift))[0]
        high += size*exp_negative(p*(floor-shift))[1]
    high += upward(50*comb(37, 11)*exp_negative(p*(53*U-v-shift))[1], 49)
    check(0 <= low <= high, "tail enclosure")
    return low, high


def ratio(a, b):
    check(0 <= a[0] <= a[1] and 0 < b[0] <= b[1], ("ratio", a, b))
    out = a[0]*U//b[1], min(U, upward(a[1]*U, b[0]))
    check(out[0] <= out[1], "trace bound")
    return out


def absolute(x, y):
    l, r = x[0]-y[1], x[1]-y[0]
    return max(l, -r, 0), max(r, -l)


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
    check(count == 19152, "heat rows")


if __name__ == "__main__":
    if sys.argv[1] == "ritz":
        energies()
    else:
        check(sys.argv[1] == "heat", "mode")
        thermal(sys.argv[2])

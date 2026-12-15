import sys
from fractions import Fraction

B = 6
M = (1 << B) - 1


def msign(a, b):
    if a == 0 or b == 0:
        return 1
    if a == b:
        return -1
    return 1 if (a, b) in ((1, 2), (2, 3), (3, 1)) else -1


def dfact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


MOM = {}


def moment(e):
    if e in MOM:
        return MOM[e]
    if any(x & 1 for x in e):
        MOM[e] = None
        return None
    ns = [x // 2 for x in e]
    num = 1
    for n in ns:
        num *= dfact(2 * n - 1)
    den = 1
    for j in range(sum(ns)):
        den *= 4 + 2 * j
    r = Fraction(num, den)
    MOM[e] = r
    return r


def word_poly(word, idx):
    states = {(0, 0): 1}
    for j in word:
        v = idx[abs(j)]
        s = 1 if j > 0 else -1
        new = {}
        for (lab, mon), c in states.items():
            for l in range(4):
                cc = c * msign(lab, l) * (1 if l == 0 else s)
                key = (lab ^ l, mon + (1 << (B * (4 * v + l))))
                new[key] = new.get(key, 0) + cc
        states = new
    out = {}
    for (lab, mon), c in states.items():
        if lab == 0 and c != 0:
            out[mon] = out.get(mon, 0) + c
    return out


def integrate(poly, v):
    sh = B * 4 * v
    mask = ((1 << (4 * B)) - 1) << sh
    out = {}
    for mon, c in poly.items():
        blk = (mon & mask) >> sh
        e = (blk & M, (blk >> B) & M, (blk >> (2 * B)) & M, (blk >> (3 * B)) & M)
        m = moment(e)
        if m is None:
            continue
        key = mon & ~mask
        out[key] = out.get(key, 0) + c * m
    return {k: x for k, x in out.items() if x != 0}


def mul(p, q):
    out = {}
    for a, ca in p.items():
        for b, cb in q.items():
            k = a + b
            out[k] = out.get(k, 0) + ca * cb
    return out


def solve(words):
    words = [w for w in words if w]
    if not words:
        return Fraction(1)
    letters = sorted({abs(j) for w in words for j in w})
    idx = {a: i for i, a in enumerate(letters)}
    wv = [frozenset(idx[abs(j)] for j in w) for w in words]
    polys = [word_poly(w, idx) for w in words]
    remaining = list(range(len(words)))
    acc = {0: Fraction(1)}
    live = set()
    while remaining:
        best = None
        for i in remaining:
            others = set()
            for k in remaining:
                if k != i:
                    others |= wv[k]
            allv = live | wv[i]
            after = allv & others
            key = (len(after), len(polys[i]), len(wv[i] - live))
            if best is None or key < best[0]:
                best = (key, i, others, allv)
        _, i, others, allv = best
        remaining.remove(i)
        acc = mul(acc, polys[i])
        for v in sorted(allv - others):
            acc = integrate(acc, v)
            if not acc:
                return Fraction(0)
        live = allv & others
    return acc.get(0, Fraction(0))


def main():
    with open(sys.argv[1]) as f:
        lines = f.read().splitlines()
    for line in lines:
        t = line.split()
        if not t:
            continue
        rid = t[0]
        words = []
        for tok in t[1:]:
            if tok == "0":
                continue
            words.append([int(x) for x in tok.split(",") if x])
        r = solve(words)
        print(rid, r.numerator, r.denominator)


main()

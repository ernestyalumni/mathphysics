import sys
from fractions import Fraction as Fr
from math import comb
from array import array

def I(x):
    x = Fr(x)
    if x.denominator != 1:
        raise ValueError("non-integer")
    return int(x)

def solve(L, w, C, K):
    V = L ** 3
    xs = [v % L for v in range(V)]
    ys = [v // L % L for v in range(V)]
    zs = [v // (L * L) for v in range(V)]
    nb = [[(x + 1) % L + L * (y + L * z), x + L * ((y + 1) % L + L * z),
           x + L * (y + L * ((z + 1) % L))] for x, y, z in zip(xs, ys, zs)]
    N8 = range(8)
    Rraw = {n: [{} for _ in N8] for n in (4, 6, 8)}
    for a in K.get(L, []):
        n, f, d = a[1], a[2], a[5]
        s = set()
        for e in a[6:]:
            v = e // 3
            s.add(v)
            s.add(nb[v][e % 3])
        s = frozenset(s)
        dd = Rraw[n][f]
        dd[s] = dd.get(s, 0) + d
    Cn = {(n, f): I(C.get((L, n, f), 0)) for n in (4, 6, 8, 10, 12) for f in N8}

    def canon(W):
        best = None
        for t in W:
            tx, ty, tz = xs[t], ys[t], zs[t]
            c = tuple(sorted([(xs[v] - tx) % L + L * ((ys[v] - ty) % L + L * ((zs[v] - tz) % L)) for v in W]))
            if best is None or c < best:
                best = c
        return best

    rows = {}

    def getrow(u):
        r = rows.get(u)
        if r is None:
            ux, uy, uz = xs[u], ys[u], zs[u]
            r = rows[u] = array('H', [(x + ux) % L + L * ((y + uy) % L + L * ((z + uz) % L))
                                      for x, y, z in zip(xs, ys, zs)])
        return r

    ent = {}
    rep = {}
    xw = {}
    for n in (4, 6, 8):
        ent[n] = [[] for _ in N8]
        rep[n] = []
        xw[n] = {}
        cid_of = {}
        for f in N8:
            for W, wt in Rraw[n][f].items():
                cid = -1
                if n < 8:
                    c = canon(W)
                    cid = cid_of.get(c)
                    if cid is None:
                        cid = cid_of[c] = len(rep[n])
                        rep[n].append(W)
                    key = (f, cid)
                    xw[n][key] = xw[n].get(key, 0) + Fr(V * wt, len(W))
                ent[n][f].append((W, wt, cid))

    def bset(S, n2):
        res = []
        for f in N8:
            acc = {}
            lst = ent[n2][f]
            if lst:
                for u in S:
                    g = getrow(u).__getitem__
                    for e in lst:
                        W = frozenset(map(g, e[0]))
                        acc[W] = (W, e[1], e[2])
            res.append(acc)
        return res

    P = {n: [0] * 8 for n in range(0, 13)}
    T = {n: [0] * 8 for n in range(0, 13)}
    M = [[0] * 8 for _ in N8]
    F4 = []
    for n1, n2 in ((4, 4), (4, 6), (4, 8), (6, 6)):
        mult = 2 if n1 < n2 else 1
        for cid in range(len(rep[n1])):
            Bs = bset(rep[n1][cid], n2)
            Fw = [sum(e[1] for e in Bs[f].values()) for f in N8]
            if n1 == 4 and n2 == 4:
                F4.append(Fw)
            for f1 in N8:
                wx = xw[n1].get((f1, cid))
                if wx is None:
                    continue
                for f2 in N8:
                    val = wx * (Cn[(n2, f2)] - Fw[f2])
                    P[n1 + n2][f1 ^ f2] += mult * val
                    if n1 == 4 and n2 == 4:
                        M[f1][f2] += val
    C4 = [Cn[(4, f)] for f in N8]
    for cid in range(len(rep[4])):
        fl = [(f, xw[4][(f, cid)]) for f in N8 if (f, cid) in xw[4]]
        Bl = [list(b.values()) for b in bset(rep[4][cid], 4)]
        cw = []
        for f in N8:
            d = {}
            for e in Bl[f]:
                d[e[2]] = d.get(e[2], 0) + e[1]
            cw.append(d)
        Av = [[sum(x * (C4[g] - F4[c][g]) for c, x in cw[f].items()) for g in N8] for f in N8]
        Dm = [[0] * 8 for _ in N8]
        for f2 in N8:
            if not Bl[f2]:
                continue
            for f3 in range(f2, 8):
                lz = Bl[f3]
                if not lz:
                    continue
                s = 0
                for e in Bl[f2]:
                    isd = e[0].isdisjoint
                    s += e[1] * sum(z[1] for z in lz if isd(z[0]))
                Dm[f2][f3] = Dm[f3][f2] = s
        for f2 in N8:
            for f3 in N8:
                Nv = M[f2][f3] - Av[f2][f3] - Av[f3][f2] + Dm[f2][f3]
                for f1, wx in fl:
                    T[12][f1 ^ f2 ^ f3] += wx * Nv

    prim = {}
    for j in range(1, 13):
        for f in N8:
            s = V * w.get((L, j, f), 0)
            for i in range(1, j):
                if j % i == 0:
                    m = j // i
                    for g in N8:
                        p = prim[(i, g)]
                        if p and (g if m & 1 else 0) == f:
                            s -= 2 * i * p
            q, r = divmod(s, 2 * j)
            if r or q < 0:
                raise ValueError("bad primitive count")
            prim[(j, f)] = q
    co = [[0] * 8 for _ in range(13)]
    co[0][0] = 1
    for (j, g), p in prim.items():
        if p <= 0:
            continue
        new = [[0] * 8 for _ in range(13)]
        for d0 in range(13):
            for f0 in N8:
                c = co[d0][f0]
                if c:
                    for m in range((12 - d0) // j + 1):
                        new[d0 + j * m][f0 ^ (g if m & 1 else 0)] += c * comb(p + m - 1, m)
        co = new

    out = []
    for n in (0, 4, 6, 8, 10, 12):
        for f in N8:
            c = Cn[(n, f)] if n else 0
            pp = I(P[n][f])
            tt = I(T[n][f])
            if pp % 2 or tt % 6:
                raise ValueError("division check failed")
            R = (1 if n == 0 and f == 0 else 0) + c + pp // 2 + tt // 6
            out.append("a %d %d %d %d %d %d %d %d" % (L, n, f, c, pp, tt, R, co[n][f]))
    return out

def main():
    w = {}
    C = {}
    K = {}
    Ls = set()
    for line in sys.stdin:
        t = line.split()
        if not t:
            continue
        c = t[0]
        a = list(map(int, t[1:]))
        L = a[0]
        Ls.add(L)
        if c == 'w':
            k = (L, a[1], a[2])
            w[k] = w.get(k, 0) + a[3]
        elif c == 'r':
            k = (L, a[1], a[2])
            C[k] = C.get(k, 0) + Fr(L ** 3 * a[6], a[3])
        elif c == 'k' and a[1] in (4, 6, 8):
            K.setdefault(L, []).append(a)
    out = []
    for L in sorted(Ls):
        out.extend(solve(L, w, C, K))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))

main()

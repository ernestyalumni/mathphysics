import sys
import struct
from itertools import accumulate, chain
from operator import mul, sub
from math import factorial


def main():
    data = open(sys.argv[1], 'rb').read()
    N = struct.unpack_from('<Q', data, 0)[0]
    words = struct.unpack_from('<%dQ' % N, data, 8)
    off = 8 + 8 * N

    U = 10 ** 18
    Z = 10 ** 14
    D = 420 ** 4
    R0 = (factorial(10) * factorial(6) ** 3) ** 8

    vert_edges = []
    for v in range(8):
        es = []
        for a in range(3):
            es.append(4 * a + ((v >> ((a + 1) % 3)) & 1) + 2 * ((v >> ((a + 2) % 3)) & 1))
        vert_edges.append(es)

    kw = []
    kn = []
    kK = []
    kmax = []
    kRw = []
    pos = [-1] * N
    for idx in range(N):
        W = words[idx]
        lab = [(W >> (4 * e)) & 15 for e in range(12)]
        n = sum(lab)
        if n > 20:
            continue
        K = sum(x * (x + 2) for x in lab) // 2
        num = R0
        for x in lab:
            num *= (x + 1)
        den = 1
        ok = True
        for v in range(8):
            A, B, C = (lab[e] for e in vert_edges[v])
            h = (A + B + C) // 2
            if h - A < 0 or h - B < 0 or h - C < 0:
                ok = False
                break
            den *= factorial(h + 1) * factorial(h - A) * factorial(h - B) * factorial(h - C)
        if ok:
            q, r = divmod(num, den)
            if r:
                raise ValueError("R0*R not integral")
        else:
            q = 0
        pos[idx] = len(kw)
        kw.append(W)
        kn.append(n)
        kK.append(K)
        kmax.append(max(lab))
        kRw.append(q)
    Nk = len(kw)

    rows = [[] for _ in range(Nk)]
    for s, dd, num, den in struct.iter_unpack('<IIiI', memoryview(data)[off:]):
        if s >= N or dd >= N:
            continue
        ps = pos[s]
        pd = pos[dd]
        if ps >= 0 and pd >= 0 and num:
            if D % den:
                raise ValueError("D does not clear S")
            rows[pd].append((ps, num * (D // den)))

    wordpos = {W: p for p, W in enumerate(kw)}

    def rot(W):
        return ((W & 0xFFFF) << 16) | (((W >> 16) & 0xFFFF) << 32) | ((W >> 32) & 0xFFFF)

    cp = [wordpos.get(rot(W), -1) for W in kw]
    epos = wordpos[0]

    facepos = []
    for f in range(6):
        a = f // 2
        bt = f % 2
        edges = set()
        for v in range(8):
            if ((v >> a) & 1) == bt:
                for k in range(3):
                    if k != a:
                        edges.add(vert_edges[v][k])
        W = 0
        for e in edges:
            W |= 1 << (4 * e)
        facepos.append(wordpos[W])

    wcoef = {
        'G': (1, 1, 1, 1, 1, 1),
        'A': (1, 1, 1, 1, 1, 1),
        'E': (1, 1, -1, -1, 0, 0),
        'T': (1, -1, 0, 0, 0, 0),
    }
    tags = "GAET"

    def wvec(tag):
        x = [0] * Nk
        for p, c in zip(facepos, wcoef[tag]):
            x[p] += c
        return x

    def applyC(v):
        out = [0] * Nk
        for p, val in enumerate(v):
            if val:
                q = cp[p]
                if q >= 0:
                    out[q] = val
        return out

    groups = {}
    order = []
    with open(sys.argv[2]) as fh:
        for line in fh:
            tk = line.split()
            if not tk:
                continue
            a = int(tk[0])
            b = int(tk[1])
            d = int(tk[2])
            tag = tk[3]
            t = int(tk[4])
            m = int(tk[7])
            y = [int(s) for s in tk[8:8 + m]]
            if d not in groups:
                groups[d] = []
                order.append(d)
            groups[d].append((a, b, tag, t, y))

    pairs = []
    for i in range(80):
        for j in range(i, 80):
            if i % 4 == j % 4 or (i % 4 < 2 and j % 4 < 2):
                pairs.append((i, j))

    out = []
    for d in (12, 16, 20):
        grp = groups[d]
        Ipos = [p for p in range(Nk) if kK[p] >= 9 and kn[p] <= d]
        cols = [None] * 80
        # zeroth coupling
        for ti, tg in enumerate(tags):
            if tg == 'G':
                x = [0] * Nk
                x[epos] = 1
            else:
                x = wvec(tg)
            cols[ti] = x
        for r, (a, b, tag, t, y) in enumerate(grp):
            col = 4 * (1 + r // 4) + tags.index(tag)
            v = [0] * Nk
            wv = wvec(tag)
            for p in range(Nk):
                if wv[p]:
                    v[p] = U * wv[p]
            for p, yv in zip(Ipos, y):
                v[p] -= yv
            if tag == 'T':
                X = v
            elif tag == 'E':
                c1 = applyC(v)
                c2 = applyC(c1)
                X = [2 * p0 - p1 - p2 for p0, p1, p2 in zip(v, c1, c2)]
            else:
                bt = b * t
                c0 = 3 * a * Z * U
                if tag == 'G':
                    X = [-bt * z for z in v]
                    X[epos] += c0
                else:
                    X = [bt * z for z in v]
                    X[epos] -= c0
            cols[col] = X

        for J in range(1, 6):
            elig = [p for p in range(Nk) if kn[p] <= d and kmax[p] <= J]
            M = len(elig)
            loc = [-1] * Nk
            for l, g in enumerate(elig):
                loc[g] = l
            srcs = []
            coefs = []
            bounds = [0]
            for g in elig:
                for sp, c in rows[g]:
                    l = loc[sp]
                    if l >= 0:
                        srcs.append(l)
                        coefs.append(c)
                bounds.append(len(srcs))
            Rl = [kRw[g] for g in elig]
            Kl = [kK[g] for g in elig]
            xs = []
            As = []
            Bs = []
            Sxs = []
            for c in range(80):
                Xc = cols[c]
                xl = list(map(Xc.__getitem__, elig))
                xs.append(xl)
                ai = list(map(mul, Rl, xl))
                As.append(ai)
                Bs.append(list(map(mul, ai, Kl)))
                if srcs:
                    prods = list(map(mul, coefs, map(xl.__getitem__, srcs)))
                    pf = list(accumulate(chain((0,), prods)))
                    pb = list(map(pf.__getitem__, bounds))
                    Sxs.append(list(map(sub, pb[1:], pb[:-1])))
                else:
                    Sxs.append([0] * M)
            for i, j in pairs:
                xj = xs[j]
                ai = As[i]
                g = sum(map(mul, ai, xj))
                k = sum(map(mul, Bs[i], xj))
                s = sum(map(mul, ai, Sxs[j]))
                out.append("%d %d %d %d %d %d %d" % (d, J, i, j, g, k, s))
            sys.stdout.write("\n".join(out) + "\n")
            out = []


if __name__ == '__main__':
    main()

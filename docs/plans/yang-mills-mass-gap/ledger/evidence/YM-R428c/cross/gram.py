import sys
import struct
from fractions import Fraction
from math import gcd, lcm
from operator import mul


def main():
    path = sys.argv[1]
    tpath = sys.argv[2]
    with open(path, "rb") as f:
        data = f.read()
    N = struct.unpack_from("<Q", data, 0)[0]
    words = list(struct.unpack_from("<%dQ" % N, data, 8))
    off = 8 + 8 * N
    nrows = (len(data) - off) // 16

    # state info
    Kv = [0] * N
    deg = [0] * N
    for s, W in enumerate(words):
        labs = [(W >> (4 * e)) & 15 for e in range(12)]
        deg[s] = sum(labs)
        Kv[s] = sum(i * (i + 2) for i in labs) // 2

    qlist = [s for s in range(N) if Kv[s] >= 9]
    qpos = [-1] * N
    for p, s in enumerate(qlist):
        qpos[s] = p
    nq = len(qlist)
    vlist = [s for s in qlist if deg[s] <= 20]
    vsupp = [False] * N
    for s in vlist:
        vsupp[s] = True

    # faces
    widx = {}
    for s, W in enumerate(words):
        widx.setdefault(W, s)
    faces = []
    for f in range(6):
        a = f // 2
        side = f % 2
        es = set()
        for v in range(8):
            if ((v >> a) & 1) == side:
                for b in range(3):
                    if b != a:
                        e = 4 * b + ((v >> ((b + 1) % 3)) & 1) + 2 * ((v >> ((b + 2) % 3)) & 1)
                        es.add(e)
        W = 0
        for e in es:
            W |= 1 << (4 * e)
        faces.append(widx[W])
    facepos = {}
    for i, s in enumerate(faces):
        facepos.setdefault(s, i)

    # metric R on Q states
    fact = [1]
    for i in range(1, 80):
        fact.append(fact[-1] * i)
    vedges = []
    for v in range(8):
        vedges.append([4 * a + ((v >> ((a + 1) % 3)) & 1) + 2 * ((v >> ((a + 2) % 3)) & 1)
                       for a in range(3)])
    Rfr = []
    for s in qlist:
        W = words[s]
        labs = [(W >> (4 * e)) & 15 for e in range(12)]
        num = 1
        for i in labs:
            num *= i + 1
        den = 1
        ok = True
        for v in range(8):
            A, B, C = (labs[e] for e in vedges[v])
            h = (A + B + C) // 2
            if h < 0 or h - A < 0 or h - B < 0 or h - C < 0:
                ok = False
                break
            den *= fact[h + 1] * fact[h - A] * fact[h - B] * fact[h - C]
        Rfr.append(Fraction(num, den) if ok else Fraction(0))
    M = 1
    for r in Rfr:
        M = lcm(M, r.denominator)
    Rint = [r.numerator * (M // r.denominator) for r in Rfr]

    # edges
    raw_f = []
    raw_v = []
    dens = set()
    for src, dst, num, den in struct.iter_unpack("<IIiI", data[off:off + 16 * nrows]):
        dp = qpos[dst]
        if dp < 0 or num == 0:
            continue
        if src in facepos:
            raw_f.append((dp, src, num, den))
            dens.add(den)
        if vsupp[src]:
            raw_v.append((dp, src, num, den))
            dens.add(den)
    D = 1
    for d in dens:
        D = lcm(D, d)
    ef = [(dp, s, n * (D // d)) for dp, s, n, d in raw_f]
    ev = [(dp, s, n * (D // d)) for dp, s, n, d in raw_v]
    del raw_f, raw_v

    # Y data
    tags = ["G", "A", "E", "T"]
    Y = {}
    with open(tpath, "r") as f:
        for line in f:
            tk = line.split()
            if len(tk) < 8:
                continue
            a = int(tk[0])
            b = int(tk[1])
            d = int(tk[2])
            tag = tk[3]
            if d != 20 or tag not in tags:
                continue
            if (8 * a) % b != 0:
                continue
            k = 8 * a // b
            if k < 5 or k > 16:
                continue
            m = int(tk[7])
            ys = [int(x) for x in tk[8:8 + m]]
            Y[(tag, k)] = ys

    wvec = {
        "G": [1, 1, 1, 1, 1, 1],
        "A": [1, 1, 1, 1, 1, 1],
        "E": [1, 1, -1, -1, 0, 0],
        "T": [1, -1, 0, 0, 0, 0],
    }
    expected = {"G": Fraction(11, 4), "A": Fraction(11, 4),
                "E": Fraction(5, 4), "T": Fraction(5, 4)}

    # x columns
    Xcol = {}
    Nw = {}
    for tag in tags:
        w = wvec[tag]
        Nw[tag] = sum(x * x for x in w)
        wf = {}
        for s, i in facepos.items():
            wf[s] = w[i]
        out = [0] * nq
        for dp, s, c in ef:
            ww = wf[s]
            if ww:
                out[dp] += c * ww
        Xcol[tag] = out

    # per (tag,k) columns
    cache = {}

    def getcols(tag, k):
        key = (tag, k)
        if key in cache:
            return cache[key]
        ys = Y[key]
        yfull = [0] * N
        for s, y in zip(vlist, ys):
            yfull[s] = y
        out = [0] * nq
        for dp, s, c in ev:
            y = yfull[s]
            if y:
                out[dp] += c * y
        ycol = [yfull[s] for s in qlist]
        kcol = [Kv[s] * yfull[s] for s in qlist]
        res = (ycol, kcol, out)
        cache[key] = res
        return res

    lines = []
    for k in range(5, 16):
        for tag in tags:
            y0, k0, s0 = getcols(tag, k)
            y1, k1, s1 = getcols(tag, k + 1)
            c0 = Fraction(-8, k * 10 ** 18)
            c1 = Fraction(-8, (k + 1) * 10 ** 18)
            cols = [Xcol[tag], y0, y1, k0, k1, s0, s1]
            scs = [Fraction(1, 2 * D), c0, c1, c0, c1,
                   c0 / (2 * D), c1 / (2 * D)]
            Rc = [list(map(mul, Rint, c)) for c in cols]
            norm = Fraction(1, M * Nw[tag])
            for i in range(7):
                for j in range(i, 7):
                    tot = sum(map(mul, Rc[i], cols[j]))
                    val = Fraction(tot) * scs[i] * scs[j] * norm
                    if i == 0 and j == 0 and val != expected[tag]:
                        raise ValueError("x norm mismatch for %s: %s" % (tag, val))
                    lines.append("%d %s %d %d %s" % (k, tag, i, j, str(val)))
    sys.stdout.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

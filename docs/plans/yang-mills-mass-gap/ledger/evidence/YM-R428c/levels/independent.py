import sys
import struct
from fractions import Fraction
from math import gcd
from operator import mul, itemgetter


def lcm(a, b):
    return a // gcd(a, b) * b


def main():
    data = open(sys.argv[1], "rb").read()
    N0 = struct.unpack_from("<Q", data, 0)[0]
    states = struct.unpack_from("<%dQ" % N0, data, 8)
    off = 8 + 8 * N0
    ns = N0
    labels = [[(w >> (4 * e)) & 15 for e in range(12)] for w in states]
    nn = [sum(l) for l in labels]
    KK = [sum(x * (x + 2) for x in l) // 2 for l in labels]
    inQ = [k >= 9 for k in KK]
    Qidx = [i for i in range(ns) if inQ[i]]
    widx = {w: i for i, w in enumerate(states)}

    def eid(v, b):
        return 4 * b + ((v >> ((b + 1) % 3)) & 1) + 2 * ((v >> ((b + 2) % 3)) & 1)

    vtrip = [[eid(v, a) for a in range(3)] for v in range(8)]
    fact = [1] * 120
    for i in range(1, 120):
        fact[i] = fact[i - 1] * i

    # metric
    Rnum = {}
    Rden_i = {}
    Rden = 1
    for i in Qidx:
        l = labels[i]
        num = 1
        for x in l:
            num *= x + 1
        den = 1
        for v in range(8):
            A, B, C = (l[e] for e in vtrip[v])
            h = (A + B + C) // 2
            if h - A < 0 or h - B < 0 or h - C < 0:
                raise ValueError("inadmissible state")
            den *= fact[h + 1] * fact[h - A] * fact[h - B] * fact[h - C]
        g = gcd(num, den)
        num //= g
        den //= g
        Rnum[i] = num
        Rden_i[i] = den
        Rden = lcm(Rden, den)
    Rint = [0] * ns
    for i in Qidx:
        Rint[i] = Rnum[i] * (Rden // Rden_i[i])

    # faces
    face_idx = []
    for f in range(6):
        a = f // 2
        bit = f % 2
        edges = set()
        for v in range(8):
            if (v >> a) & 1 == bit:
                for b in range(3):
                    if b != a:
                        edges.add(eid(v, b))
        word = 0
        for e in edges:
            word |= 1 << (4 * e)
        face_idx.append(widx[word])
    face_pos = {}
    for f, si in enumerate(face_idx):
        face_pos[si] = f

    # matrix entries
    raw = list(struct.iter_unpack("<IIiI", memoryview(data)[off:]))
    L = 1
    for d in set(r[3] for r in raw):
        L = lcm(L, d)
    rows_c = {}
    rows_v = {}
    col_face = [dict() for _ in range(6)]
    for src, dst, num, den in raw:
        if num == 0:
            continue
        val = num * (L // den)
        if not inQ[dst]:
            continue
        if src in face_pos:
            col_face[face_pos[src]][dst] = val
        if inQ[src]:
            rows_c.setdefault(dst, []).append(src)
            rows_v.setdefault(dst, []).append(val)
    rows = []
    for dst in rows_c:
        cols = rows_c[dst]
        vals = rows_v[dst]
        if len(cols) < 2:
            cols.append(0)
            vals.append(0)
        rows.append((dst, itemgetter(*cols), tuple(vals)))
    del raw

    Icache = {}
    SWcache = {}
    wvecs = {
        "G": (1, 1, 1, 1, 1, 1),
        "A": (1, 1, 1, 1, 1, 1),
        "E": (1, 1, -1, -1, 0, 0),
        "T": (1, -1, 0, 0, 0, 0),
    }

    E14 = 10 ** 14
    E32 = 10 ** 32
    out = []
    with open(sys.argv[2]) as fh:
        lines = fh.read().split("\n")
    for line in lines:
        p = line.split()
        if not p:
            continue
        a = int(p[0]); b = int(p[1]); d = int(p[2]); tag = p[3]
        t = int(p[4]); g = int(p[5]); hh = int(p[6]); m = int(p[7])
        ys = [int(x) for x in p[8:8 + m]]
        if tag not in wvecs:
            raise ValueError("bad tag")
        if d not in Icache:
            Icache[d] = [i for i in Qidx if nn[i] <= d]
        I = Icache[d]
        if len(I) != m:
            raise ValueError("length mismatch")
        Yv = [0] * ns
        for j, i in enumerate(I):
            Yv[i] = ys[j]
        if tag not in SWcache:
            wv = wvecs[tag]
            SW = [0] * ns
            for f in range(6):
                if wv[f]:
                    for dst, val in col_face[f].items():
                        SW[dst] += wv[f] * val
            SWcache[tag] = SW
        SW = SWcache[tag]
        Nw = sum(x * x for x in wvecs[tag])
        SY = [0] * ns
        for dst, gt, vals in rows:
            SY[dst] = sum(map(mul, vals, gt(Yv)))

        A1 = a * E32
        A2 = 2 * b * L
        Den = A2 * E32
        B0i = 0
        B1i = 0
        le20 = 0
        grp = {}
        sumF = 0
        for i in Qidx:
            sw = SW[i]
            y = Yv[i]
            cn = -A1 * sw
            rn = cn + a * E14 * SY[i]
            if y:
                rn -= (KK[i] * E14 - t) * y * A2
            if rn:
                v = Rint[i] * rn * rn
                if nn[i] <= d:
                    B0i += v
                else:
                    B1i += v
                if nn[i] > 20:
                    k = KK[i]
                    grp[k] = grp.get(k, 0) + v
                else:
                    le20 += v
            if y:
                sumF += Rint[i] * y * (cn + rn)

        W = Rden * Den * Den
        c = Fraction(a, b)
        z = Fraction(t, E14)
        gamma = Fraction(g, hh)
        B0 = Fraction(B0i, W)
        B1 = Fraction(B1i, W)
        gz = gamma - z
        E0 = (B0 + B1) / (Nw * gz)
        E1 = Fraction(le20, W) / (Nw * gz)
        for k, v in grp.items():
            E1 += Fraction(v, W) / (Nw * (gz + k - 33))
        F = 6 - z
        if tag in ("G", "A"):
            F += 3 * c * c / (2 * z)
        F -= Fraction(sumF, Rden * 10 ** 18 * Den) / Nw
        if tag == "G":
            x = -6 * c
            y_ = Fraction(0)
        else:
            x = Fraction(1)
            y_ = Fraction(6)
        low = max(x, z + min(Fraction(0), F - E1))
        high = min(y_, z + max(Fraction(0), F))
        if not (low <= high and 0 <= E1 <= E0 and x <= z <= y_ and z != 0):
            raise ValueError("requirement failed for row: " + line)

        def fl(q):
            return q.numerator // q.denominator

        def ce(q):
            return -((-q.numerator) // q.denominator)

        E18 = 10 ** 18
        E30 = 10 ** 30
        out.append("%s %s %s %s %s %d %d %d %d %d %d" % (
            p[0], p[1], p[2], p[3], p[4],
            fl(E18 * low), ce(E18 * high), ce(E18 * E0), ce(E18 * E1),
            ce(E30 * B0), ce(E30 * B1)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()

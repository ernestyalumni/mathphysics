import sys
import struct
from fractions import Fraction
from math import factorial, lcm


def bit(v, k):
    return (v >> k) & 1


def main():
    path = sys.argv[1]
    omega = Fraction(int(sys.argv[2]), int(sys.argv[3]))
    with open(path, "rb") as f:
        data = f.read()
    N = struct.unpack_from("<Q", data, 0)[0]
    words = struct.unpack_from("<%dQ" % N, data, 8)
    off = 8 + 8 * N
    rem = (len(data) - off) // 16 * 16
    index = {w: i for i, w in enumerate(words)}

    K = [0] * N
    for idx, W in enumerate(words):
        s = 0
        for e in range(12):
            l = (W >> (4 * e)) & 15
            s += l * (l + 2)
        K[idx] = s // 2

    # transitions, keep only rows with K[dst] >= 9 (Q applied after S)
    raw = []
    L = 1
    if rem > 0:
        for src, dst, num, den in struct.iter_unpack("<IIiI", memoryview(data)[off:off + rem]):
            if num != 0 and K[dst] >= 9:
                raw.append((src, dst, num, den))
                if L % den:
                    L = lcm(L, den)
    cols = [[] for _ in range(N)]
    for src, dst, num, den in raw:
        cols[src].append((dst, num * (L // den)))
    raw = None

    def applyS(vec):
        M = 1
        for v in vec.values():
            d = v.denominator
            if M % d:
                M = lcm(M, d)
        out = {}
        get = out.get
        for s, v in vec.items():
            z = v.numerator * (M // v.denominator)
            for d, c in cols[s]:
                out[d] = get(d, 0) + c * z
        den = L * M
        return {d: Fraction(val, den) for d, val in out.items() if val != 0}

    Rcache = {}

    def Rof(idx):
        r = Rcache.get(idx)
        if r is not None:
            return r
        W = words[idx]
        lab = [(W >> (4 * e)) & 15 for e in range(12)]
        num = 1
        for l in lab:
            num *= l + 1
        den = 1
        ok = True
        for v in range(8):
            ls = [lab[4 * a + bit(v, (a + 1) % 3) + 2 * bit(v, (a + 2) % 3)] for a in range(3)]
            A, B, C = ls
            h = (A + B + C) // 2
            if h < A or h < B or h < C:
                ok = False
                break
            den *= factorial(h + 1) * factorial(h - A) * factorial(h - B) * factorial(h - C)
        r = Fraction(num, den) if ok else Fraction(0)
        Rcache[idx] = r
        return r

    # faces
    face_idx = []
    for f in range(6):
        a = f // 2
        side = f % 2
        edges = set()
        for v in range(8):
            if bit(v, a) != side:
                continue
            for b in range(3):
                if b == a:
                    continue
                edges.add(4 * b + bit(v, (b + 1) % 3) + 2 * bit(v, (b + 2) % 3))
        wd = 0
        for e in edges:
            wd += 1 << (4 * e)
        face_idx.append(index.get(wd))

    starts = {
        "A": [1, 1, 1, 1, 1, 1],
        "E": [1, 1, -1, -1, 0, 0],
        "T": [1, -1, 0, 0, 0, 0],
    }
    gh = {"A": (4, 6), "E": (-2, 0), "T": (0, 0)}
    es = [9, 12, 13, 16]

    def masses(name):
        g, h = gh[name]
        return [Fraction(4 + g, 16), Fraction(h - g, 4), Fraction(3 * (4 + g), 16), Fraction(1, 4)]

    sectors = {}
    for name in ("A", "E", "T"):
        w = {}
        for c, idx in zip(starts[name], face_idx):
            if idx is None or c == 0:
                continue
            w[idx] = w.get(idx, 0) + c
        w = {i: Fraction(c) for i, c in w.items() if c != 0}
        t = sum(c * c for c in w.values())
        if t == 0:
            sectors[name] = (Fraction(0), [Fraction(0)] * 5)
            continue
        x = {d: v / 2 for d, v in applyS(w).items()}
        Wv = sum(Rof(i) * v * v for i, v in x.items()) / t
        y = {d: v / (K[d] - 6) for d, v in x.items()}
        ms = []
        for k in range(5):
            ms.append(sum(Rof(i) * (K[i] - 6) * v * v for i, v in y.items()) / t)
            if k < 4:
                y = {d: v / (2 * (K[d] - 6)) for d, v in applyS(y).items()}
        sectors[name] = (Wv, ms)
        q = masses(name)
        if Wv != sum(q) or ms[0] != sum(qq / (e - 6) for qq, e in zip(q, es)):
            sys.stderr.write("warning: mass check mismatch in sector %s\n" % name)
        print(name, str(Wv), *[str(m) for m in ms])

    qA = masses("A")
    sec = [(1 if n == "A" else 0, sectors[n][0], sectors[n][1]) for n in ("A", "E", "T")]

    for j in range(1, 201):
        r = Fraction(j, 100)
        if not r < omega:
            break
        r2 = r * r
        sq = sum(q / (e + r2 / 4) for q, e in zip(qA, es))
        eta = Fraction(3) / (2 * (6 + r2 * max(Fraction(0), Fraction(1, 4) - sq)))
        r4 = r2 * r2
        r6 = r4 * r2
        fac = 1 - r2 / (omega * omega)
        Ps = []
        for delta, Wv, ms in sec:
            Ps.append(ms[1] + r2 * ms[2] + r4 * ms[3] + r6 * ms[4] / fac)

        def pred(i):
            a = eta - Fraction(i, 100000)
            if a <= 0 or 6 - a * r2 <= 0:
                return False
            for (delta, Wv, ms), P in zip(sec, Ps):
                m0 = ms[0]
                den = Wv + a * r2 * m0
                if den == 0:
                    return False
                inner = Fraction(delta) * a / 24 + a * m0 * m0 / den - P
                val = a + Fraction(delta, 4) - m0 + r2 * min(Fraction(0), inner)
                if not val > 0:
                    return False
            return True

        if not pred(0):
            print(j, -1)
            continue
        lo, hi = 0, 2000
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if pred(mid):
                lo = mid
            else:
                hi = mid - 1
        best = lo
        if not (pred(best) and (best == 2000 or not pred(best + 1))):
            best = -1
            for i in range(2001):
                if pred(i):
                    best = i
        print(j, best)


if __name__ == "__main__":
    main()

import sys
from pathlib import Path
from fractions import Fraction
from math import factorial, gcd
import struct


class Ctx:
    pass


def _bit(v, k):
    return (v >> k) & 1


def _edge(v, a):
    return 4 * a + _bit(v, (a + 1) % 3) + 2 * _bit(v, (a + 2) % 3)


def load(path):
    with open(path, "rb") as fh:
        data = fh.read()
    n = struct.unpack_from("<Q", data, 0)[0]
    words = list(struct.unpack_from("<%dQ" % n, data, 8))
    off = 8 + 8 * n
    rows = struct.iter_unpack("<IIiI", memoryview(data)[off:off + ((len(data) - off) // 16) * 16])
    return n, words, rows


def build_ctx(path):
    n, words, rows = load(path)
    ctx = Ctx()
    D = 420 ** 4
    lcm = 1
    for k in range(1, 97):
        lcm = lcm * k // gcd(lcm, k)
    ctx.D = D
    ctx.L = 24 * D * lcm
    ctx.N = n
    ctx.words = words
    index = {w: i for i, w in enumerate(words)}

    K = []
    mx = []
    for w in words:
        labs = [(w >> (4 * e)) & 15 for e in range(12)]
        K.append(sum(x * (x + 2) for x in labs) // 2)
        mx.append(max(labs))
    ctx.K = K
    ctx.maxlabel = mx

    face_words = []
    for f in range(6):
        a, b = f // 2, f % 2
        edges = set()
        for v in range(8):
            if _bit(v, a) == b:
                for d in range(3):
                    if d != a:
                        edges.add(_edge(v, d))
        fw = 0
        for e in edges:
            fw |= 1 << (4 * e)
        face_words.append(fw)
    ctx.face = [index[fw] for fw in face_words]
    fmap = {fw: f for f, fw in enumerate(face_words)}

    ctx.w = [
        {0: 1},
        {ctx.face[f]: 1 for f in range(6)},
        {ctx.face[0]: 1, ctx.face[1]: 1, ctx.face[2]: -1, ctx.face[3]: -1},
        {ctx.face[0]: 1, ctx.face[1]: -1},
    ]

    col = [[] for _ in range(n)]
    colf = [[[] for _ in range(n)] for _ in range(6)]
    pat = 0x111111111111
    for src, dst, num, den in rows:
        if num == 0:
            continue
        t = num * D
        if t % den:
            raise ValueError("non-integer D*S entry")
        v = t // den
        if v == 0:
            continue
        f = fmap.get((words[src] ^ words[dst]) & pat, -1)
        if f < 0:
            raise ValueError("non-face transition")
        col[src].append((dst, f, v))
        if f >= 0:
            colf[f][src].append((dst, v))
    ctx.col = col

    def mul(vec, face=None):
        res = {}
        get = res.get
        if face is None:
            for i, x in vec.items():
                for j, f, v in col[i]:
                    res[j] = get(j, 0) + v * x
        else:
            cf = colf[face]
            for i, x in vec.items():
                for j, v in cf[i]:
                    res[j] = get(j, 0) + v * x
        return {j: y for j, y in res.items() if y}

    ctx.mul = mul
    return ctx


def make_weights(ctx):
    R0 = (factorial(10) * factorial(6) ** 3) ** 8
    words = ctx.words
    fact = [factorial(k) for k in range(100)]
    vedges = [[_edge(v, a) for a in range(3)] for v in range(8)]
    cache = {}

    def W(i):
        r = cache.get(i)
        if r is not None:
            return r
        w = words[i]
        labs = [(w >> (4 * e)) & 15 for e in range(12)]
        num = R0
        for x in labs:
            num *= x + 1
        den = 1
        ok = True
        for v in range(8):
            A, B, C = (labs[e] for e in vedges[v])
            h = (A + B + C) // 2
            if h - A < 0 or h - B < 0 or h - C < 0:
                ok = False
                break
            den *= fact[h + 1] * fact[h - A] * fact[h - B] * fact[h - C]
        if not ok:
            r = 0
        else:
            q, rem = divmod(num, den)
            if rem:
                raise ValueError("weight not integer")
            r = q
        cache[i] = r
        return r

    return W


def main():
    path = sys.argv[1]
    fam = sys.argv[2] if len(sys.argv) > 2 else "ALL"
    if fam.upper() == "ALL":
        req = ["B", "V", "U", "C"]
    else:
        parts = set(p.strip().upper() for p in fam.split(","))
        req = [x for x in "BVUC" if x in parts]
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    ctx = build_ctx(path)
    W = make_weights(ctx)
    Kc = ctx.K
    mx = ctx.maxlabel
    mul = ctx.mul
    block = {0: 0, 1: 0, 2: 1, 3: 2}
    out = sys.stdout
    logp = None

    for fm in req:
        if fm == "B":
            from bv import bloch
            vecs = bloch(ctx)
        elif fm == "V":
            from bv import vacuum
            vecs = vacuum(ctx)
        else:
            if logp is None:
                from logs import logpair
                logp = logpair(ctx)
            vecs = logp[0] if fm == "U" else logp[1]
        for J in range(1, 7):
            X = [{i: x for i, x in v.items() if x and mx[i] <= J} for v in vecs]
            DS = {}

            def getDS(b):
                r = DS.get(b)
                if r is None:
                    r = {i: y for i, y in mul(X[b]).items() if mx[i] <= J}
                    DS[b] = r
                return r

            for a in range(24):
                Xa = X[a]
                for b in range(a, 24):
                    if block[a % 4] != block[b % 4]:
                        continue
                    Xb = X[b]
                    G = 0
                    H = 0
                    if Xa and Xb:
                        if len(Xa) <= len(Xb):
                            s, o = Xa, Xb
                        else:
                            s, o = Xb, Xa
                        for i, x in s.items():
                            y = o.get(i)
                            if y:
                                p = W(i) * x * y
                                G += p
                                H += Kc[i] * p
                    T = 0
                    if Xa and Xb:
                        d = getDS(b)
                        if d:
                            if len(Xa) <= len(d):
                                for i, x in Xa.items():
                                    y = d.get(i)
                                    if y:
                                        T += W(i) * x * y
                            else:
                                for i, y in d.items():
                                    x = Xa.get(i)
                                    if x:
                                        T += W(i) * x * y
                    out.write("%s %d %d %d %d %d %d\n" % (fm, J, a, b, G, H, T))


if __name__ == "__main__":
    main()

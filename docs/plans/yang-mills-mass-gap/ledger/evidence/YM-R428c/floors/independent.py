import sys
import struct
from fractions import Fraction
from math import gcd

D = 420 ** 4


def load(path):
    with open(path, "rb") as f:
        data = f.read()
    if len(data) < 8:
        raise SystemExit("bad graph")
    N = struct.unpack_from("<Q", data, 0)[0]
    off = 8 + 8 * N
    if off > len(data):
        raise SystemExit("truncated states")
    words = struct.unpack_from("<%dQ" % N, data, 8)
    rest = len(data) - off
    if rest % 16:
        raise SystemExit("bad row region")
    nn = []
    kk = []
    for w in words:
        n = 0
        k = 0
        for e in range(12):
            i = (w >> (4 * e)) & 15
            n += i
            k += i * (i + 2)
        nn.append(n)
        kk.append(k // 2)
    adj = {}
    mn = 9
    ok = [(nn[s] <= 20 and kk[s] >= mn) for s in range(N)]
    seen = set()
    for src, dst, num, den in struct.iter_unpack("<IIiI", memoryview(data)[off:]):
        if src >= N or dst >= N or den <= 0:
            raise SystemExit("bad row")
        key = (dst, src)
        if key in seen:
            raise SystemExit("duplicate entry")
        seen.add(key)
        if num == 0 or not (ok[dst] and ok[src]):
            continue
        if D % den:
            raise SystemExit("denominator does not divide D")
        w = abs(num) * (D // den)
        adj.setdefault(dst, []).append((src, w))
    return N, nn, kk, adj


def build_E(E, N, nn, kk, adj):
    I = [s for s in range(N) if nn[s] <= 20 and kk[s] >= E]
    pos = {s: t for t, s in enumerate(I)}
    rows = []
    for s in I:
        lst = []
        for src, w in adj.get(s, ()):
            t = pos.get(src)
            if t is not None:
                lst.append((t, w))
        rows.append(lst)
    Ks = [kk[s] for s in I]
    flags = [1 if nn[s] >= 18 else 0 for s in I]
    return Ks, flags, rows


def verify(a, b, gamma, h, struct_E):
    Ks, flags, rows = struct_E
    if len(h) != len(Ks):
        raise SystemExit("wrong nvalues")
    for x in h:
        if not isinstance(x, int) or x <= 0:
            raise ValueError("h must be strictly positive")
    c = Fraction(a, b)
    p = 36 * c * c / (33 - 6 * c - gamma)
    gd = gamma.denominator
    pd = p.denominator
    scale = 2 * b * D * gd * pd
    cache = {}
    ag = a * gd * pd
    m = None
    for i in range(len(Ks)):
        key = (Ks[i], flags[i])
        T = cache.get(key)
        if T is None:
            t = Ks[i] - gamma - p * flags[i]
            tv = t * scale
            if tv.denominator != 1:
                raise SystemExit("non-integer scale")
            T = tv.numerator
            cache[key] = T
        rs = 0
        for t_, w in rows[i]:
            rs += w * h[t_]
        v = T * h[i] - ag * rs
        if m is None or v < m:
            m = v
    if m is None:
        raise SystemExit("empty index set")
    if m <= 0:
        raise SystemExit("inequality fails")
    return m


def main():
    if len(sys.argv) < 3:
        raise SystemExit("usage")
    N, nn, kk, adj = load(sys.argv[1])
    with open(sys.argv[2], "r") as f:
        lines = [ln for ln in f.read().split("\n") if ln.strip() != ""]
    cs = [Fraction(1, 64), Fraction(1, 32), Fraction(1, 16)]
    cs += [Fraction(j, 8) for j in range(1, 17)]
    Es = (9, 12, 13, 15, 16, 18)
    expected = [(c, E) for c in cs for E in Es]
    if len(lines) != len(expected):
        raise SystemExit("wrong line count")
    structs = {}
    out = []
    control_done = False
    for ln, (c, E) in zip(lines, expected):
        tok = [int(x) for x in ln.split()]
        if len(tok) < 6:
            raise SystemExit("short line")
        a, b, e, gn, gdn, nv = tok[:6]
        h = tok[6:]
        if (a, b) != (c.numerator, c.denominator) or gcd(a, b) != 1 or e != E:
            raise SystemExit("line mismatch")
        if gdn <= 0 or gcd(abs(gn), gdn) != 1:
            raise SystemExit("gamma not reduced")
        gamma = Fraction(gn, gdn)
        if len(h) != nv:
            raise SystemExit("h length mismatch")
        if nv == 0:
            if gamma != E - 6 * c:
                raise SystemExit("gamma mismatch")
            out.append("%d %d %d %d %d 0 0" % (a, b, E, gn, gdn))
            continue
        if not (E - 6 * c < gamma <= E) or not (33 - 6 * c > gamma):
            raise SystemExit("gamma out of range")
        if E not in structs:
            structs[E] = build_E(E, N, nn, kk, adj)
        sE = structs[E]
        if nv != len(sE[0]):
            raise SystemExit("nvalues != |I|")
        m = verify(a, b, gamma, h, sE)
        if not control_done:
            bad = list(h)
            bad[0] = 0
            rejected = False
            try:
                verify(a, b, gamma, bad, sE)
            except ValueError:
                rejected = True
            if not rejected:
                raise SystemExit("negative control failed")
            control_done = True
        out.append("%d %d %d %d %d %d %d" % (a, b, E, gn, gdn, nv, m))
    if not control_done:
        try:
            verify(1, 2, Fraction(0), [0], ([0], [0], [[]]))
        except ValueError:
            pass
        else:
            raise SystemExit("negative control failed")
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

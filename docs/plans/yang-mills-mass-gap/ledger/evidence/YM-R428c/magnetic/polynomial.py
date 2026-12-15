from fractions import Fraction
from math import comb


def build_w(i, l, h):
    w = {}
    for k in range(h + 1):
        key = (h - k + i - h, k, k + l - h, h - k)
        w[key] = w.get(key, 0) + comb(h, k) * (-1) ** k
    return w


def op_pair(poly, idx, sign_type, t):
    # idx = 0 for (X,Y) at positions 0,1; idx = 2 for (U,V) at positions 2,3
    out = {}
    for m, c in poly.items():
        if sign_type == +1:
            pos = idx + t
            nm = list(m)
            nm[pos] += 1
            nm = tuple(nm)
            out[nm] = out.get(nm, 0) + c
        else:
            if t == 0:
                pos, sg = idx + 1, -1   # -d/dY
            else:
                pos, sg = idx, 1        # d/dX
            p = m[pos]
            if p == 0:
                continue
            nm = list(m)
            nm[pos] -= 1
            nm = tuple(nm)
            out[nm] = out.get(nm, 0) + sg * p * c
    return out


def norm2(poly, di, dl):
    total = Fraction(0)
    for (x, y, u, v), c in poly.items():
        if c == 0:
            continue
        assert x + y == di and u + v == dl
        total += Fraction(c * c, 1) / (comb(di, y) * comb(dl, v))
    return total


for i in range(6):
    for l in range(6):
        for e in (-1, 1):
            for f in (-1, 1):
                if i + e < 0 or l + f < 0:
                    continue
                for a in range(abs(i - l), i + l + 1, 2):
                    h = (i + l - a) // 2
                    w = build_w(i, l, h)
                    nw = norm2(w, i, l)
                    total = {}
                    for t1, t2, s in ((0, 1, 1), (1, 0, -1)):
                        p = op_pair(w, 0, e, t1)
                        p = op_pair(p, 2, f, t2)
                        for m, c in p.items():
                            total[m] = total.get(m, 0) + s * c
                    total = {m: c for m, c in total.items() if c != 0}
                    n_out = norm2(total, i + e, l + f)
                    div = 1
                    if e == -1:
                        div *= i * (i + 1)
                    if f == -1:
                        div *= l * (l + 1)
                    val = n_out / nw / div * 4 * (i + 1) * (l + 1)
                    assert val.denominator == 1 and val >= 0, (i, l, e, f, a, val)
                    print(i, l, e, f, a, val.numerator)

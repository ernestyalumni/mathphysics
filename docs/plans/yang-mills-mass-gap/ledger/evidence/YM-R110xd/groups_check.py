#!/usr/bin/env python3
"""YM-R110xd: exact comparison of the finite parts of tubeGroup and sheetGroup.

See registration.md (committed before the first run).  Exact integer arithmetic.
A monomial matrix is a pair (p, f): the basis vector i goes to the basis vector p[i]
with the phase i^f[i] (f in Z_4).  Product: (A B) e_i = A (B e_i).
"""
import sys
from math import gcd
import numpy as np


def mul(a, b):
    pa, fa = a
    pb, fb = b
    return pa[pb], (fb + fa[pb]) % 4


def key(a):
    return a[0].tobytes() + a[1].tobytes()


def ident(n):
    return np.arange(n, dtype=np.int16), np.zeros(n, dtype=np.int16)


# ---------------------------------------------------------------- tube / pauli
# basis: (c1, c2, m1, m2), c in Z_6, m in {0, 1}
def tidx(c1, c2, m1, m2):
    return ((c1 % 6) * 6 + (c2 % 6)) * 4 + m1 * 2 + m2


TN = 144


def block(perm_copy, mu, kappa):
    """blockMat: (c, m) -> (pi c, mu_c m), phase kappa(pi c, mu_c m)."""
    p = np.zeros(TN, dtype=np.int16)
    f = np.zeros(TN, dtype=np.int16)
    for c1 in range(6):
        for c2 in range(6):
            for m1 in range(2):
                for m2 in range(2):
                    d1, d2 = perm_copy(c1, c2)
                    n1, n2 = mu(c1, c2, m1, m2)
                    i = tidx(c1, c2, m1, m2)
                    p[i] = tidx(d1, d2, n1, n2)
                    f[i] = kappa(d1, d2, n1, n2) % 4
    return p, f


def tube_generators(quaternion):
    # phases of "i" and "j" on a vector a of one factor of the multiplicity space
    if quaternion:
        ph_i = lambda a: 1 if a == 0 else 3          # phaseI
        ph_j = lambda a: 0 if a == 0 else 2          # phaseJ
    else:
        ph_i = lambda a: 0 if a == 0 else 2          # sigma_3
        ph_j = lambda a: 0                           # sigma_1
    same = lambda c1, c2, m1, m2: (m1, m2)
    S = block(lambda c1, c2: ((c1 + 1) % 6, c2), same, lambda d1, d2, n1, n2: 0)
    T = block(lambda c1, c2: (c1, (c2 + 1) % 6),
              lambda c1, c2, m1, m2: ((1 - m1, m2) if c2 == 5 else (m1, m2)),
              lambda d1, d2, n1, n2: (ph_j(n1) if d2 == 0 else 0))
    Q1 = block(lambda c1, c2: (c1, c2), same, lambda d1, d2, n1, n2: ph_i(n1))
    Q3 = block(lambda c1, c2: (c1, c2), same, lambda d1, d2, n1, n2: ph_i(n2))
    Q4 = block(lambda c1, c2: (c1, c2), lambda c1, c2, m1, m2: (m1, 1 - m2),
               lambda d1, d2, n1, n2: ph_j(n2))
    return [S, T, Q1, Q3, Q4]


TUBE_COPY = np.array([i // 4 for i in range(TN)], dtype=np.int16)   # 6 c1 + c2

# ---------------------------------------------------------------------- sheet
# basis: y = (s, t, a, b, d) in Z_6 x Z_12 x Z_2 x Z_2 x Z_2
SN = 576


def sidx(s, t, a, b, d):
    return ((((s % 6) * 12 + (t % 12)) * 2 + (a % 2)) * 2 + (b % 2)) * 2 + (d % 2)


def sheet_gen(x):
    xs, xt, xa, xb, xd = x
    p = np.zeros(SN, dtype=np.int16)
    f = np.zeros(SN, dtype=np.int16)
    for s in range(6):
        for t in range(12):
            for a in range(2):
                for b in range(2):
                    for d in range(2):
                        i = sidx(s, t, a, b, d)
                        p[i] = sidx(s + xs, t + xt, a + xa, b + xb, d + xd)
                        th = (xa * (t // 6) + xd * b) % 2      # th x y
                        f[i] = 2 * th
    return p, f


def sheet_generators():
    return [sheet_gen(x) for x in
            [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)]]


def _sheet_copy():
    out = np.zeros(SN, dtype=np.int16)
    for s in range(6):
        for t in range(12):
            for a in range(2):
                for b in range(2):
                    for d in range(2):
                        out[sidx(s, t, a, b, d)] = s * 6 + (t % 6)
    return out


SHEET_COPY = _sheet_copy()


# ------------------------------------------------------------------- analysis
def enumerate_group(gens, n):
    e = ident(n)
    seen = {key(e): e}
    todo = [e]
    while todo:
        nxt = []
        for g in todo:
            for s in gens:
                h = mul(g, s)
                k = key(h)
                if k not in seen:
                    seen[k] = h
                    nxt.append(h)
        todo = nxt
    return seen


def order(g, n, cap=96):
    e = key(ident(n))
    h = g
    for k in range(1, cap + 1):
        if key(h) == e:
            return k
        h = mul(h, g)
    return None


def power(g, k, n):
    h = ident(n)
    for _ in range(k):
        h = mul(h, g)
    return h


def scalar(g, n):
    """+1, -1 or None: is g the identity or minus the identity."""
    p, f = g
    if not np.array_equal(p, np.arange(n)):
        return None
    if np.all(f == 0):
        return +1
    if np.all(f == 2):
        return -1
    return None


def sign_function(g, n, copy):
    """If g fixes every basis vector up to a sign that depends only on the copy:
    the tuple of the 36 signs.  Otherwise None."""
    p, f = g
    if not np.array_equal(p, np.arange(n)):
        return None
    if np.any((f != 0) & (f != 2)):
        return None
    out = [None] * 36
    for i in range(n):
        c = int(copy[i])
        v = 1 if f[i] == 0 else -1
        if out[c] is None:
            out[c] = v
        elif out[c] != v:
            return None
    return tuple(out)


def translation(g, n, copy):
    """The translation (t1, t2) of the copies, or None if g does not act by one."""
    p, _ = g
    d = copy[p]
    t1 = (d // 6 - copy // 6) % 6
    t2 = (d % 6 - copy % 6) % 6
    if np.all(t1 == t1[0]) and np.all(t2 == t2[0]):
        return int(t1[0]), int(t2[0])
    return None


def report(name, gens, n, copy, out):
    G = enumerate_group(gens, n)
    lcm = 1
    hist = {}
    for g in G.values():
        o = order(g, n)
        hist[o] = hist.get(o, 0) + 1
        lcm = lcm * o // gcd(lcm, o)
    S, T, Q1, Q3, Q4 = gens
    signs = set()
    for g in G.values():
        sf = sign_function(g, n, copy)
        if sf is not None:
            signs.add(sf)
    only_c2 = all(all(sf[c] == sf[c % 6] for c in range(36)) for sf in signs)
    out.append(f"== {name}")
    out.append(f"   order of the group: {len(G)}")
    out.append(f"   least common multiple of the orders of the elements: {lcm}")
    out.append(f"   number of elements of each order: {dict(sorted(hist.items()))}")
    out.append(f"   order of S: {order(S, n)}   order of T: {order(T, n)}   T^12 = {scalar(power(T, 12, n), n)} (as a scalar; None = not a scalar)")
    out.append(f"   T^6 is a scalar: {scalar(power(T, 6, n), n)}")
    out.append(f"   q1^2 = {scalar(mul(Q1, Q1), n)}   q3^2 = {scalar(mul(Q3, Q3), n)}   q4^2 = {scalar(mul(Q4, Q4), n)}")
    out.append(f"   sign elements: {len(signs)};  all depend on c2 only: {only_c2}")
    return G, signs


def correspond(nameA, gensA, nA, copyA, nameB, gensB, nB, copyB, out):
    eA, eB = ident(nA), ident(nB)
    table = {key(eA): (eA, eB)}
    todo = [(eA, eB)]
    well_defined = True
    conflicts = 0
    while todo:
        nxt = []
        for a, b in todo:
            for sA, sB in zip(gensA, gensB):
                a2, b2 = mul(a, sA), mul(b, sB)
                k = key(a2)
                if k in table:
                    if key(table[k][1]) != key(b2):
                        well_defined = False
                        conflicts += 1
                else:
                    table[k] = (a2, b2)
                    nxt.append((a2, b2))
        todo = nxt
    out.append(f"== correspondence {nameA} -> {nameB} (S, T, q1, q3, q4 to S, T, q1, q3, q4)")
    out.append(f"   well defined on all products with generators: {well_defined}  (conflicts: {conflicts} of {5 * len(table)})")
    if not well_defined:
        return
    images = {key(b) for _, b in table.values()}
    out.append(f"   elements: {len(table)}   distinct images: {len(images)}   injective: {len(images) == len(table)}")
    same_signs, n_signs, same_shift = True, 0, True
    for a, b in table.values():
        sa = sign_function(a, nA, copyA)
        sb = sign_function(b, nB, copyB)
        if sa is not None or sb is not None:
            n_signs += 1
            if sa != sb:
                same_signs = False
        if translation(a, nA, copyA) != translation(b, nB, copyB) or translation(a, nA, copyA) is None:
            same_shift = False
    out.append(f"   sign elements on either side: {n_signs};  each goes to the same function of the copies: {same_signs}")
    out.append(f"   every element moves the copies by the same translation on both sides: {same_shift}")


def main():
    out = []
    tube = tube_generators(True)
    pauli = tube_generators(False)
    sheet = sheet_generators()
    report("W_tube (TubeGroup.lean, quaternion units)", tube, TN, TUBE_COPY, out)
    report("W_sheet (SheetGroup.lean)", sheet, SN, SHEET_COPY, out)
    report("W_pauli (as W_tube with sigma_3, sigma_1)", pauli, TN, TUBE_COPY, out)
    correspond("W_pauli", pauli, TN, TUBE_COPY, "W_sheet", sheet, SN, SHEET_COPY, out)
    correspond("W_tube", tube, TN, TUBE_COPY, "W_sheet", sheet, SN, SHEET_COPY, out)
    text = "\n".join(out)
    print(text)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as fh:
            fh.write(text + "\n")


if __name__ == "__main__":
    main()

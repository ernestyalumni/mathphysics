#!/usr/bin/env python3
"""Independent cross-family reducer: Z2 gauge theory on the Boolean d-cube (d = 2, 3, 4).

Usage: python3 reducer.py D        (D in {2, 3, 4})

The program writes a JSON report to stdout and the validation lines to stderr.
It exits with status 1 if any structural check fails, or if the Haar gap or any
face or face-sum ratio is not exactly 3. All ratios are exact: they use Python
integers and fractions.Fraction. NumPy is used only for exact integer and boolean
work over the quotient states.

Construction (written from the specification only):
  * Vertices are 0..2^d-1. Coordinate i is bit i.
  * Positive links are v -> v | 2^i for each unset bit i, sorted by v and then by axis i.
  * Faces are listed by axis pair i<j, then by v with bits i and j clear. Each face has the
    links (v,i), (v|2^i, j), (v|2^j, i), (v,j).
  * Spanning tree: the parent of v != 0 is v minus its highest set bit, joined by the link
    (parent, highest-bit axis). The chords (non-tree links, in link order) are the coordinates
    of the quotient. One representative per gauge orbit is the configuration with every
    tree link set to 0.
  * Regauging a full edge vector: set g(0)=0, then g(v) = g(parent) XOR sigma(tree link),
    visiting vertices in increasing order. The chord bits of sigma XOR dg give the quotient
    state.
  * Update at vertex v: toggle each outgoing positive link and regauge. The images span
    the change subspace S_v. The conditional projection averages over each coset of S_v
    with weight r^(#negative faces). Cosets are canonicalized by XOR Gaussian elimination.
  * Haar (r=1) spectrum of sum_v (I - P_v): the character a is touched by v when
    a . m = 1 (mod 2) for some generator m of S_v.
"""
import sys
import json
from fractions import Fraction
from collections import Counter

import numpy as np

QS = (1, 2, 4, 10)


def parity_arr(a):
    a = a.copy()
    for s in (32, 16, 8, 4, 2, 1):
        a ^= a >> s
    return a & 1


def popparity(x):
    return bin(x).count("1") & 1


def xor_insert(basis, x):
    while x:
        p = x.bit_length() - 1
        if p in basis:
            x ^= basis[p]
        else:
            basis[p] = x
            return True
    return False


def gf2_rank(rows):
    basis = {}
    r = 0
    for x in rows:
        if xor_insert(basis, x):
            r += 1
    return r


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("2", "3", "4"):
        sys.stderr.write("usage: reducer.py D   (D in 2,3,4)\n")
        sys.exit(2)
    d = int(sys.argv[1])
    ok = True
    msgs = []

    def check(cond, text):
        nonlocal ok
        if not cond:
            ok = False
            msgs.append("FAIL: " + text)

    # ---------------- geometry ----------------
    V = 1 << d
    edges = [(v, i) for v in range(V) for i in range(d) if not (v >> i) & 1]
    eidx = {e: k for k, e in enumerate(edges)}
    E = len(edges)
    faces = []
    for i in range(d):
        for j in range(i + 1, d):
            for v in range(V):
                if (v >> i) & 1 or (v >> j) & 1:
                    continue
                faces.append((eidx[(v, i)], eidx[(v | (1 << i), j)],
                              eidx[(v | (1 << j), i)], eidx[(v, j)]))
    F = len(faces)
    check(E == d * (1 << (d - 1)), "edge count")
    check(F == (d * (d - 1) // 2) * (1 << (d - 2)), "face count")

    # ---------------- spanning tree / chords ----------------
    parent = [None] * V
    tree_edge = [None] * V
    for v in range(1, V):
        hb = v.bit_length() - 1
        p = v ^ (1 << hb)
        parent[v] = p
        tree_edge[v] = eidx[(p, hb)]
    tree = set(tree_edge[1:])
    check(len(tree) == V - 1, "tree has V-1 links")
    chords = [k for k in range(E) if k not in tree]
    chord_pos = {k: j for j, k in enumerate(chords)}
    n = len(chords)

    inc_rows = []
    for u in range(V):
        row = 0
        for k, (a, i) in enumerate(edges):
            b = a | (1 << i)
            if a == u or b == u:
                row |= 1 << k
        inc_rows.append(row)
    cut_rank = gf2_rank(inc_rows)
    check(cut_rank == V - 1, "incidence rank V-1")
    check(E - cut_rank == n, "cycle rank equals chord count")
    check(n == E - V + 1, "chord count E-V+1")
    chord_rank = n

    def regauge(sigma):
        g = [0] * V
        for v in range(1, V):
            g[v] = g[parent[v]] ^ sigma[tree_edge[v]]
        for v in range(1, V):
            a, i = edges[tree_edge[v]]
            if sigma[tree_edge[v]] ^ g[a] ^ g[a | (1 << i)]:
                raise RuntimeError("regauge failed to clear tree link")
        mask = 0
        for j, k in enumerate(chords):
            a, i = edges[k]
            if sigma[k] ^ g[a] ^ g[a | (1 << i)]:
                mask |= 1 << j
        return mask

    def unit(k):
        s = [0] * E
        s[k] = 1
        return s

    fm = []
    for f in faces:
        m = 0
        for k in f:
            if k in chord_pos:
                m |= 1 << chord_pos[k]
        fm.append(m)

    # Consistency checks of the regauging map.
    for u in range(V):
        sig = [(inc_rows[u] >> k) & 1 for k in range(E)]
        check(regauge(sig) == 0, "pure gauge at vertex %d regauges to 0" % u)
    for k in range(E):
        mk = regauge(unit(k))
        if k in chord_pos:
            check(mk == 1 << chord_pos[k], "chord %d maps to its own bit" % k)
        for p, f in enumerate(faces):
            check((1 if k in f else 0) == popparity(mk & fm[p]),
                  "face parity invariant under regauge (edge %d face %d)" % (k, p))

    # ---------------- quotient states ----------------
    N = 1 << n
    states = np.arange(N, dtype=np.int64)
    fbits = [parity_arr(states & np.int64(fm[p])).astype(np.int64) for p in range(F)]
    nd = np.zeros(N, dtype=np.int64)
    for p in range(F):
        nd += fbits[p]
    hist = np.bincount(nd, minlength=F + 1)
    energy_histogram = [int(c) for c in hist]
    check(sum(energy_histogram) == N, "histogram total")

    w = {q: [q ** (F - k) for k in range(F + 1)] for q in QS}

    def triple(ctr, face, q):
        W = Y = X = 0
        wq = w[q]
        for t, c in ctr.items():
            if face:
                k = t >> 1
                f = 1 - 2 * (t & 1)
            else:
                k = t
                f = F - 2 * k
            ww = wq[k] * c
            W += ww
            Y += ww * f
            X += ww * f * f
        return W, Y, X

    # acc[(q, func)] = [sum count*X, {W: sum count*Y^2}]; func F means the sum of faces
    acc = {(q, fn): [0, {}] for q in QS for fn in range(F + 1)}

    exterior = []
    eig = np.zeros(N, dtype=np.int64)

    for v in range(V):
        gens = [regauge(unit(eidx[(v, i)])) for i in range(d) if not (v >> i) & 1]
        basis = {}
        for g in gens:
            xor_insert(basis, g)
        k = len(basis)
        exterior.append({"vertex": v, "classes": 1 << (n - k), "class_size": 1 << k})

        # Haar: character a is touched when a pairs to 1 with some generator.
        touched = np.zeros(N, dtype=bool)
        for g in gens:
            if g:
                touched |= parity_arr(states & np.int64(g)).astype(bool)
        eig += touched.astype(np.int64)

        if k == 0:
            continue

        rep = states.copy()
        for p in sorted(basis, reverse=True):
            b = np.int64(basis[p])
            rep ^= ((rep >> p) & 1) * b
        order = np.argsort(rep, kind="stable")
        m = 1 << k
        idx = order.reshape(-1, m)
        rr = rep[idx]
        check(idx.shape[0] == (1 << (n - k)), "coset count vertex %d" % v)
        check(bool((rr == rr[:, :1]).all()), "cosets are uniform, vertex %d" % v)
        check(len(np.unique(rr[:, 0])) == idx.shape[0], "coset reps distinct, vertex %d" % v)
        # Each coset must equal rep XOR span(S_v).
        span = [0]
        for b in basis.values():
            span = span + [s ^ b for s in span]
        span_set = set(span)
        sample = idx[0].tolist()
        base = sample[0]
        check(set(s ^ base for s in sample) == span_set, "coset equals translate of S_v, vertex %d" % v)
        del rr

        ndr = nd[idx]
        for fn in range(F + 1):
            if fn == F:
                keys = np.sort(ndr, axis=1)
                face = False
            else:
                keys = np.sort(ndr * 2 + fbits[fn][idx], axis=1)
                face = True
            uk, cnt = np.unique(keys, axis=0, return_counts=True)
            for row, c in zip(uk.tolist(), cnt.tolist()):
                ctr = Counter(row)
                for q in QS:
                    W, Y, X = triple(ctr, face, q)
                    a = acc[(q, fn)]
                    a[0] += c * X
                    a[1][W] = a[1].get(W, 0) + c * Y * Y
            del keys, uk, cnt
        del ndr, idx, order, rep

    # ---------------- Haar spectrum ----------------
    bc = np.bincount(eig)
    haar_spectrum = [{"eigenvalue": int(e), "multiplicity": int(c)}
                     for e, c in enumerate(bc.tolist()) if c]
    check(sum(x["multiplicity"] for x in haar_spectrum) == N, "Haar multiplicities total")
    nonzero = [x["eigenvalue"] for x in haar_spectrum if x["eigenvalue"] > 0]
    haar_gap = min(nonzero) if nonzero else None
    zero_mult = int(bc[0]) if len(bc) else 0
    check(zero_mult == 1, "Haar kernel is constants only")
    check(haar_gap == 3, "Haar gap equals 3 (got %r)" % (haar_gap,))

    # ---------------- ratios ----------------
    global_ctr = {}
    global_ctr[F] = {t: int(c) for t, c in enumerate(hist.tolist()) if c}
    for p in range(F):
        b2 = np.bincount(nd * 2 + fbits[p], minlength=2 * F + 2)
        global_ctr[p] = {t: int(c) for t, c in enumerate(b2.tolist()) if c}

    weights = []
    for q in QS:
        Zq = sum(energy_histogram[kk] * w[q][kk] for kk in range(F + 1))
        ratios = []
        for fn in range(F + 1):
            W, Y, X = triple(global_ctr[fn], fn != F, q)
            check(W == Zq, "partition function consistency")
            varZ = Fraction(X) - Fraction(Y * Y, W)
            a = acc[(q, fn)]
            ev = Fraction(a[0])
            for Wc, s in a[1].items():
                ev -= Fraction(s, Wc)
            check(varZ > 0, "positive variance")
            ratios.append(ev / varZ)
        face_ratios = ratios[:F]
        sum_ratio = ratios[F]
        if q == 1:
            for p, rt in enumerate(face_ratios):
                check(rt == 3, "face %d ratio equals 3 at Haar (got %s)" % (p, rt))
            check(sum_ratio == 3, "face-sum ratio equals 3 at Haar (got %s)" % sum_ratio)
        weights.append({
            "r": [1, q],
            "Z_integer": Zq,
            "sum_face_ratio": [sum_ratio.numerator, sum_ratio.denominator],
            "face_ratios": [[x.numerator, x.denominator] for x in face_ratios],
        })

    out = {
        "dimension": d,
        "vertices": V,
        "edges": E,
        "faces": F,
        "states": N,
        "chord_rank": chord_rank,
        "energy_histogram": energy_histogram,
        "haar_spectrum": haar_spectrum,
        "exterior": exterior,
        "weights": weights,
    }
    sys.stdout.write(json.dumps(out, indent=2) + "\n")
    sys.stdout.flush()
    sys.stderr.write("VALIDATION d=%d haar_gap=%r: %s\n" % (d, haar_gap, "PASS" if ok else "FAIL"))
    for mline in msgs[:50]:
        sys.stderr.write(mline + "\n")
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()

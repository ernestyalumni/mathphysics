#!/usr/bin/env python3
"""YM-R451 independent configuration-space reader (spatial tree-gauge quotient).

Records on stdout, for each q in the given order:
    trace2 Q INTEGER          Tr K^2 summed over all sectors
    vector Q L INTEGER        <e0, K^L e0>,  L = 0..LMAX
K = D^{1/2} M D^{1/2}. All controls go to stderr. Records are printed only
after every control has passed.

Conventions derived here:

Geometry. A periodic 2^dim lattice with distinct (noncollapsed) links. Link
l = dim*s + mu runs from s to s+e_mu. Plaquette (s, mu<nu) has the links
(s,mu), (s+e_mu,nu), (s+e_nu,mu), (s,nu). For dim = 3 there are 8 sites,
24 links and 24 plaquettes.

Quotient. Q = Z2^{nL} / B, where B = {dg : g in Z2^{nS}} and
(dg)_l = g_src + g_dst. A BFS spanning tree T fixes the gauge. The
representative x_c is zero on tree links and carries c in Z2^n on the
non-tree links, with n = nL - nS + 1 = 17 and H = 2^n. Equivalently,
c_i = holonomy of the fundamental cycle C_i of non-tree link e_i.

Measure and characters. <f,g> = H^{-1} sum_c f(c) g(c), and
chi_s(c) = (-1)^{s.c}. chi_s is the electric character of the closed mask
w(s) = XOR_{i in s} C_i. e0 = chi_0 is the constant 1.

Temporal kernel, as an explicit site-gauge sum:
    kappa_q(c) = sum_{g in Z2^{nS}} prod_l (q + (-1)^{(x_c + dg)_l}).
The normalized site-gauge average is G = 2^{-nS} kappa. The raw (counting)
matrix is
    D[x,y] = H^{-1} G(x+y) = kappa_q(x+y) / 2^{nL+1}.
The pairs (y, g) cover Z2^{nL} exactly twice, so
    sum_y kappa(x+y) chi_w(y) = 2 * 2^{nL} q^{nL-|w|} chi_w(x),
that is, WHT(kappa)(s) = 2^{nL+1} q^{nL-|w(s)|}. This holds exactly for
every s, and d(s) = WHT(kappa)(s) / 2^{nL+1} must divide exactly.

Spatial weight: m(c) = prod_P (3 + (-1)^{dP(x_c)}), which is positive.
WHT(m)(s) = H * coef_{w(s)} of prod_P (3 + X_dP).

Second trace:
    Tr K^2 = Tr (MD)^2 = 2^{-2(nL+1)} sum_u kappa(u)^2 A(u),
    with A(u) = sum_x m(x) m(x+u).

Vector moments: <e0, K^l e0> = <1, (MD)^l 1>, because D 1 = q^{nL} 1. With
    F_0 = 1,   F_{j+1} = m * WHT(d * WHT(F_j)),
F_j = H^j (MD)^j 1 exactly, and <e0, K^l e0> = sum(F_l) / H^{l+1}.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import operator
import random
import sys
import time
from collections import Counter
from fractions import Fraction

try:
    popcount = int.bit_count  # Python >= 3.10
except AttributeError:  # Python 3.9
    def popcount(v):
        return bin(v).count("1")

_T0 = time.time()


def log(msg):
    print("[%7.1fs] %s" % (time.time() - _T0, msg), file=sys.stderr, flush=True)


class ControlFailure(RuntimeError):
    pass


def check(cond, what):
    if not cond:
        raise ControlFailure("control failed: " + what)


def parity(v):
    return popcount(v) & 1


def exact_div(num, den, what):
    quo, rem = divmod(num, den)
    check(rem == 0, "exact division (%s)" % what)
    return quo


def exact_div_list(vals, den, what):
    out = []
    append = out.append
    for x in vals:
        quo, rem = divmod(x, den)
        if rem:
            raise ControlFailure("control failed: exact division (%s)" % what)
        append(quo)
    return out


def wht(v):
    """Unnormalized Walsh-Hadamard transform in natural order:
    out[s] = sum_c v[c] (-1)^{popcount(s & c)}. Uses constant-geometry passes."""
    n = len(v)
    k = n.bit_length() - 1
    check(n == 1 << k, "WHT length is a power of two")
    if k == 0:
        return list(v)
    add, sub = operator.add, operator.sub
    for _ in range(k):
        ev = v[0::2]
        od = v[1::2]
        v = list(map(add, ev, od))
        v.extend(map(sub, ev, od))
    return v


def wht_naive(v):
    n = len(v)
    return [sum(-v[c] if parity(s & c) else v[c] for c in range(n))
            for s in range(n)]


def gf2_rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            top = v.bit_length() - 1
            if top in basis:
                v ^= basis[top]
            else:
                basis[top] = v
                break
    return len(basis)


def plaquette_polynomial(plaq):
    """Coefficients of prod_P (3 + X_dP) as {closed mask: integer}."""
    poly = {0: 1}
    for P in plaq:
        new = {}
        get = new.get
        for k, v in poly.items():
            new[k] = get(k, 0) + 3 * v
            k2 = k ^ P
            new[k2] = get(k2, 0) + v
        poly = new
    return poly


class Geometry:
    """Periodic L^dim lattice, L = 2, with distinct (noncollapsed) links."""

    def __init__(self, dim):
        check(dim >= 2, "dimension >= 2")
        L = 2
        self.dim = dim
        self.nS = L ** dim
        self.coord = [tuple((s // L ** a) % L for a in range(dim))
                      for s in range(self.nS)]

        def site(x):
            return sum((x[a] % L) * L ** a for a in range(dim))

        def step(s, mu):
            x = list(self.coord[s])
            x[mu] += 1
            return site(x)

        self.links = []  # (src, dst, mu)
        for s in range(self.nS):
            for mu in range(dim):
                self.links.append((s, step(s, mu), mu))
        self.nL = len(self.links)

        def lid(s, mu):
            l = dim * s + mu
            check(self.links[l][0] == s and self.links[l][2] == mu, "link index")
            return l

        self.plaq = []
        for s in range(self.nS):
            for mu in range(dim):
                for nu in range(mu + 1, dim):
                    ls = (lid(s, mu), lid(step(s, mu), nu),
                          lid(step(s, nu), mu), lid(s, nu))
                    check(len(set(ls)) == 4, "plaquette has four distinct links")
                    mask = 0
                    for l in ls:
                        mask |= 1 << l
                    self.plaq.append(mask)
        self.nP = len(self.plaq)

        self.inc = [0] * self.nS
        for l, (a, b, _mu) in enumerate(self.links):
            check(a != b, "no self-loop link")
            self.inc[a] |= 1 << l
            self.inc[b] |= 1 << l

        # Center cut masks: links of direction mu leaving the x_mu = 0 plane.
        self.cut = []
        for mu in range(dim):
            mask = 0
            for l, (a, _b, nu) in enumerate(self.links):
                if nu == mu and self.coord[a][mu] == 0:
                    mask |= 1 << l
            self.cut.append(mask)

        # BFS spanning tree from site 0, scanning links in index order.
        self.tree_parent = {0: None}
        path = {0: 0}
        order = [0]
        tree = 0
        i = 0
        while i < len(order):
            s = order[i]
            i += 1
            for l, (a, b, _mu) in enumerate(self.links):
                if s != a and s != b:
                    continue
                t = b if a == s else a
                if t in path:
                    continue
                path[t] = path[s] ^ (1 << l)
                tree |= 1 << l
                self.tree_parent[t] = (l, s)
                order.append(t)
        check(len(order) == self.nS, "lattice connected")
        self.order = order
        self.tree_mask = tree
        self.path = [path[s] for s in range(self.nS)]
        self.nontree = [l for l in range(self.nL) if not (tree >> l) & 1]
        self.nontree_mask = ((1 << self.nL) - 1) ^ tree
        self.n = len(self.nontree)
        self.H = 1 << self.n
        self.cyc = []
        for e in self.nontree:
            a, b, _mu = self.links[e]
            self.cyc.append((1 << e) ^ self.path[a] ^ self.path[b])

    def closed(self, w):
        return all(parity(w & im) == 0 for im in self.inc)

    def coboundary(self, g):
        out = 0
        for s in range(self.nS):
            if (g >> s) & 1:
                out ^= self.inc[s]
        return out

    def holonomy(self, z):
        c = 0
        for i, C in enumerate(self.cyc):
            if parity(z & C):
                c |= 1 << i
        return c

    def tree_gauge(self, z):
        """Explicit site gauge transformation of z into the tree gauge."""
        g = [0] * self.nS
        for t in self.order[1:]:
            l, s = self.tree_parent[t]
            g[t] = g[s] ^ ((z >> l) & 1)
        gb = 0
        for s, bit in enumerate(g):
            gb |= bit << s
        y = z ^ self.coboundary(gb)
        check(y & self.tree_mask == 0, "tree gauge reached")
        c = 0
        for i, e in enumerate(self.nontree):
            if (y >> e) & 1:
                c |= 1 << i
        return c

    @staticmethod
    def span_table(gens):
        tab = [0] * (1 << len(gens))
        for c in range(1, len(tab)):
            low = c & -c
            tab[c] = tab[c ^ low] ^ gens[low.bit_length() - 1]
        return tab

    def controls(self, rng, ngauge):
        dim, nS, nL, nP, n = self.dim, self.nS, self.nL, self.nP, self.n
        check(nL == dim * nS, "link count")
        check(nP == math.comb(dim, 2) * nS, "plaquette count")
        check(len(set(self.plaq)) == nP, "plaquettes distinct")
        for l in range(nL):
            check(sum((P >> l) & 1 for P in self.plaq) == 2 * (dim - 1),
                  "each link in 2(dim-1) plaquettes")
        for s in range(nS):
            check(popcount(self.inc[s]) == 2 * dim, "site degree 2*dim")
        check(popcount(self.tree_mask) == nS - 1, "tree has nS-1 links")
        check(n == nL - nS + 1, "quotient dimension nL-nS+1")
        for i, C in enumerate(self.cyc):
            check(self.closed(C), "fundamental cycle closed")
            check(C & self.nontree_mask == 1 << self.nontree[i],
                  "fundamental cycle has one non-tree link")
        for P in self.plaq:
            check(self.closed(P), "plaquette boundary closed")
            check(all(parity(P & cm) == 0 for cm in self.cut),
                  "plaquette carries no center cut flux")
        check(gf2_rank(self.cyc) == n, "cycle space rank")
        check(gf2_rank(self.plaq) == n - dim, "plaquette span rank n-dim")
        DG = [self.coboundary(g) for g in range(1 << nS)]
        mult = Counter(DG)
        check(len(mult) == 1 << (nS - 1) and set(mult.values()) == {2},
              "site gauge group acts with kernel {1, global flip}")
        check(gf2_rank(DG) == nS - 1, "coboundary rank")
        for b in mult:
            check(self.holonomy(b) == 0, "holonomy gauge invariant")
            check(all(parity(b & P) == 0 for P in self.plaq),
                  "plaquette gauge invariant")
        if nL <= 16:
            zs = range(1 << nL)
        else:
            zs = [rng.getrandbits(nL) for _ in range(ngauge)]
        for z in zs:
            check(self.tree_gauge(z) == self.holonomy(z),
                  "tree gauge coordinate == fundamental holonomies")
        log("geometry dim=%d sites=%d links=%d plaquettes=%d tree=%d "
            "quotient=2^%d sectors=%d gauge-checks=%d"
            % (dim, nS, nL, nP, nS - 1, n, 1 << dim, len(zs)))
        return DG


def temporal_kernels(rep, DG, qs, nL):
    """kappa_q(c) = sum over all site gauges g of prod_l (q + (-1)^{(x_c+dg)_l})."""
    fac = {q: [(q + 1) ** (nL - k) * (q - 1) ** k for k in range(nL + 1)]
           for q in qs}
    cache = {}
    vals = []
    ids = []
    ng = len(DG)
    for xc in rep:
        key = tuple(sorted(Counter(map(popcount, map(xc.__xor__, DG))).items()))
        i = cache.get(key)
        if i is None:
            check(sum(cnt for _k, cnt in key) == ng, "gauge histogram total")
            i = cache[key] = len(vals)
            vals.append(tuple(sum(cnt * fac[q][k] for k, cnt in key) for q in qs))
        ids.append(i)
    log("temporal kernel: %d distinct gauge-orbit weight histograms" % len(vals))
    return {q: [vals[i][j] for i in ids] for j, q in enumerate(qs)}


def read(geo, qs, lmax, rng, nsample):
    dim, nS, nL, nP, n, H = geo.dim, geo.nS, geo.nL, geo.nP, geo.n, geo.H
    DG = geo.controls(rng, 64 * nsample)
    rep = geo.span_table([1 << e for e in geo.nontree])
    wfull = geo.span_table(geo.cyc)
    check(len(set(wfull)) == H, "closed masks distinct")
    check(all(geo.closed(w) for w in wfull), "w(s) closed for all s")
    xs = sorted(set([0, H - 1] + [rng.randrange(H) for _ in range(nsample)]))
    for c in xs:
        check(geo.holonomy(rep[c]) == c and geo.tree_gauge(rep[c]) == c,
              "representative coordinates")
    for _ in range(64 * nsample):
        s, c = rng.randrange(H), rng.randrange(H)
        check(parity(wfull[s] & rep[c]) == parity(s & c),
              "chi_w(s)(x_c) == (-1)^{s.c}")
    flux = list(map(popcount, wfull))
    sector = [sum(parity(w & cm) << mu for mu, cm in enumerate(geo.cut))
              for w in wfull]
    sc = Counter(sector)
    check(len(sc) == 1 << dim and set(sc.values()) == {H >> dim},
          "center sectors equally populated")

    # Spatial multiplication.
    pw = [(3 + 1) ** (nP - k) * (3 - 1) ** k for k in range(nP + 1)]
    PL = geo.plaq
    m = [pw[sum(popcount(x & P) & 1 for P in PL)] for x in rep]
    mhat = wht(m)
    check(wht(mhat) == [H * x for x in m], "Walsh round trip")
    coef = exact_div_list(mhat, H, "WHT(m)/H")
    poly = plaquette_polynomial(PL)
    check(all(geo.closed(k) for k in poly), "polynomial support closed")
    check(all(coef[s] == poly.get(wfull[s], 0) for s in range(H)),
          "WHT(m)/H == coefficients of prod_P(3+X_dP)")
    check(sum(poly.values()) == 4 ** nP and m[0] == 4 ** nP, "m(0) = 4^nP")
    A = exact_div_list(wht([x * x for x in mhat]), H, "autocorrelation")
    check(A[0] == sum(x * x for x in m), "A(0)")
    for u in xs:
        check(A[u] == sum(m[c] * m[c ^ u] for c in range(H)), "A(u) direct")
    coef2hat = wht([x * x for x in coef])
    log("spatial weights: H=%d, %d nonzero electric coefficients"
        % (H, len(poly)))

    # Temporal kernel by explicit site gauge sum.
    kap = temporal_kernels(rep, DG, qs, nL)
    for c in xs[:4]:
        for q in qs:
            lit = 0
            for b in DG:
                z = rep[c] ^ b
                prod = 1
                for l in range(nL):
                    prod *= q + (-1) ** ((z >> l) & 1)
                lit += prod
            check(lit == kap[q][c], "literal site-gauge sum spot check")

    scale = 1 << (nL + 1)
    check(scale == (1 << nS) * H, "2^{nL+1} == 2^{nS} H")
    res = {"trace": {}, "mom": {}, "kap": kap, "m": m}
    for q in qs:
        kq = kap[q]
        check(all(x > 0 for x in kq), "kernel positive")
        khat = wht(kq)
        check(wht(khat) == [H * x for x in kq], "kernel Walsh round trip")
        d = exact_div_list(khat, scale, "kernel character / 2^{nL+1}")
        qp = [q ** (nL - k) for k in range(nL + 1)]
        check(all(d[s] == qp[flux[s]] for s in range(H)),
              "electric eigenvalue q^(nL-|flow|)")
        log("q=%d temporal negative face weight %s; kernel eigenvalues ok"
            % (q, Fraction(q - 1, q + 1)))

        # Second trace (positional), with electric per-sector control.
        S = sum(k * k * a for k, a in zip(kq, A))
        T = exact_div(S, scale * scale, "trace2 / 2^{2(nL+1)}")
        conv = exact_div_list(
            wht(list(map(operator.mul, coef2hat, wht(d)))), H, "electric conv")
        per = [0] * (1 << dim)
        for s in range(H):
            per[sector[s]] += d[s] * conv[s]
        check(sum(per) == T, "electric per-sector trace sum == positional trace")
        for sec_id, val in enumerate(per):
            log("q=%d trace2 sector %s = %d"
                % (q, "".join(str((sec_id >> mu) & 1) for mu in range(dim)), val))

        # Vector moments.
        qn = q ** nL
        mom = []
        pair = [None] * (lmax + 1)
        F = [1] * H
        for j in range(lmax + 1):
            total = sum(F)
            mom.append(exact_div(total, H ** (j + 1), "vector moment %d" % j))
            if j == lmax:
                break
            Fh = wht(F)
            check(Fh[0] == total, "WHT(F)[0] == sum F")
            P = wht(list(map(operator.mul, d, Fh)))  # P = H^{j+1} D g_j
            del Fh
            if j <= 1:
                for x in xs:
                    direct = sum(kq[x ^ y] * F[y] for y in range(H))
                    check(direct == P[x] << nS, "direct convolution at j=%d" % j)
            if 2 * j <= lmax:
                pair[2 * j] = exact_div(sum(map(operator.mul, P, F)),
                                        H ** (2 * j + 2) * qn, "pair even")
            if 2 * j + 1 <= lmax:
                pair[2 * j + 1] = exact_div(
                    sum(mm * pp * pp for mm, pp in zip(m, P)),
                    H ** (2 * j + 3) * qn, "pair odd")
            F = list(map(operator.mul, m, P))
            del P
        if lmax >= 1:
            check(all(p is not None for p in pair), "pairing complete")
        check(all(p is None or p == x for p, x in zip(pair, mom)),
              "symmetric pairing <D g_a, g_a>, <D g_a, M D g_a> == moments")
        check(mom[0] == 1, "moment 0")
        if lmax >= 1:
            check(mom[1] == qn * coef[0], "moment 1 == q^nL mean(m)")
        check(all(x > 0 for x in mom), "moments positive")
        for l in range(1, lmax):
            check(mom[l] ** 2 <= mom[l - 1] * mom[l + 1], "log-convexity")
        for l in range(lmax):
            check(mom[l + 1] ** 2 <= T * mom[l] ** 2, "Rayleigh^2 <= Tr K^2")
        for k in range(lmax):
            if 2 * k + 3 > lmax:
                break
            B, C, Dd = mom[2 * k + 1], mom[2 * k + 2], mom[2 * k + 3]
            check(T * B * B - 2 * Dd * B + C * C >= 0,
                  "Schur residual Tr E^2 >= 0 (k=%d)" % k)
        res["trace"][q] = T
        res["mom"][q] = mom
        log("q=%d done" % q)
    return res


def small_controls(qs, lmax, rng, nsample):
    """Full brute-force and dense-electric controls on the 2^2 lattice."""
    geo = Geometry(2)
    res = read(geo, qs, lmax, rng, nsample)
    H, nL = geo.H, geo.nL
    check(wht([3, -1, 4, 1, -5, 9, 2, -6]) == wht_naive([3, -1, 4, 1, -5, 9, 2, -6]),
          "WHT vs naive (8)")
    v = [rng.randrange(-50, 50) for _ in range(32)]
    check(wht(v) == wht_naive(v), "WHT vs naive (32)")
    m = res["m"]
    closed = [w for w in range(1 << nL) if geo.closed(w)]
    check(len(closed) == H, "closed masks == H")
    poly = plaquette_polynomial(geo.plaq)
    i0 = closed.index(0)
    den = 1 << (nL + 1)
    for q in qs:
        kq = res["kap"][q]
        kb = [0] * H
        for z in range(1 << nL):
            prod = 1
            for l in range(nL):
                prod *= q + (-1) ** ((z >> l) & 1)
            kb[geo.holonomy(z)] += 2 * prod
        check(kb == kq, "kernel via all link configurations")
        dd = [q ** (nL - popcount(w)) for w in closed]
        MD = [[poly.get(wi ^ wj, 0) * dd[j] for j, wj in enumerate(closed)]
              for wi in closed]
        tr = sum(MD[i][j] * MD[j][i] for i in range(H) for j in range(H))
        check(tr == res["trace"][q], "dense electric trace2")
        vec = [0] * H
        vec[i0] = 1
        for l in range(lmax + 1):
            check(vec[i0] == res["mom"][q][l], "dense electric moment %d" % l)
            vec = [sum(MD[i][j] * vec[j] for j in range(H)) for i in range(H)]
        trp = Fraction(sum(m[x] * m[y] * kq[x ^ y] ** 2
                           for x in range(H) for y in range(H)), den * den)
        check(trp == res["trace"][q], "brute positional trace2")
        g = [Fraction(1)] * H
        for l in range(lmax + 1):
            check(sum(g) / H == res["mom"][q][l], "brute positional moment %d" % l)
            g = [m[x] * sum(Fraction(kq[x ^ y], den) * g[y] for y in range(H))
                 for x in range(H)]
    log("small 2^2 control passed (brute kernel, dense electric, brute positional)")


def main(argv=None):
    ap = argparse.ArgumentParser(description="YM-R451 independent "
                                 "configuration-space reader (records on stdout)")
    ap.add_argument("--q", default="2,4,15", help="comma list of q (default 2,4,15)")
    ap.add_argument("--lmax", type=int, default=11, help="max degree (default 11)")
    ap.add_argument("--dim", type=int, default=3, help="lattice dimension (default 3)")
    ap.add_argument("--seed", type=int, default=451, help="control sampling seed")
    ap.add_argument("--samples", type=int, default=4, help="spot-check sample count")
    ap.add_argument("--skip-small-control", action="store_true")
    args = ap.parse_args(argv)
    try:
        qs = [int(t) for t in args.q.split(",") if t.strip()]
        check(len(qs) > 0 and all(q >= 2 for q in qs), "q >= 2")
        check(args.lmax >= 0, "lmax >= 0")
        rng = random.Random(args.seed)
        log("python %s; q=%s lmax=%d dim=%d"
            % (sys.version.split()[0], qs, args.lmax, args.dim))
        if not args.skip_small_control:
            small_controls(qs, args.lmax, rng, args.samples)
        geo = Geometry(args.dim)
        if args.dim == 3:
            check((geo.nS, geo.nL, geo.nP, geo.H) == (8, 24, 24, 1 << 17),
                  "design geometry 8/24/24/2^17")
        res = read(geo, qs, args.lmax, rng, args.samples)
        lines = []
        for q in qs:
            lines.append("trace2 %d %d" % (q, res["trace"][q]))
            for l in range(args.lmax + 1):
                lines.append("vector %d %d %d" % (q, l, res["mom"][q][l]))
        check(len(lines) == len(qs) * (args.lmax + 2), "record count")
        if args.dim == 3 and qs == [2, 4, 15] and args.lmax == 11:
            check(len(lines) == 39, "39 design records")
    except ControlFailure as exc:
        log(str(exc))
        return 2
    text = "\n".join(lines) + "\n"
    sys.stdout.write(text)
    sys.stdout.flush()
    log("records=%d sha256=%s" % (len(lines), hashlib.sha256(text.encode()).hexdigest()))
    try:
        import resource
        log("max RSS %.1f MiB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0))
    except Exception:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""YM-R454 blind independent exact configuration-space reader.

Registered design: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R454/design.md
at 246eca8c.  Standard library only, Python 3.9.  No inputs.  Stdout: exactly 160
rows "CASE PERIOD SECTOR INTEGER" (cases A,B,C,Z; periods 1,2,3,4,8; e=0..7).
All checks and diagnostics go to stderr.

Model (derived in code, not assumed):
  * spatial shape (Lx,Ly,Lz) = (1,1,2), periodic; links (site, axis); x and y
    links are self-loops, the two z links are distinct;
  * group Z_2, normalized counting Haar (weight 1/2 per link variable);
  * face weight c0 + c1*chi(U_P), chi = +-1, i.e. c0 +- c1; all indexed spatial
    faces (site, a<b) with incidences reduced mod 2 (collapsed x/y faces kept as
    constant factors), and one temporal face (site, time, k) per spatial link;
  * original time action: temporal links V at every slice, periodic closure,
    optionally with an inserted cut involution Omega_m (product of the cut
    involutions of the spatial axes in the bit set m; axis k <-> bit k);
  * sector partition functions by Walsh inversion
        Z_e(t) = (1/8) sum_m (-1)^{e.m} Tr[ T^t Omega_m ].

Producer: dense transfer on the root-fixed tree gauge (tree link from the root
site fixed to +1, temporal site gauge summed with the root site fixed).
Cross-checks (stderr): the same traces from the full ungauged 64-state transfer
with the unrestricted site-gauge sum; direct 4D field sums at periods 1 and 2
using the alternative cut position; zero-coupling controls; exact sizes;
integrality; positivity.
"""
import math
import sys
import time
from fractions import Fraction
from itertools import product

SHAPE = (1, 1, 2)
CASES = (("A", 16, 1), ("B", 3, 1), ("C", 3, 2), ("Z", 2, 0))
PERIODS = (1, 2, 3, 4, 8)
DIRECT_PERIODS = (1, 2)
NAXES = len(SHAPE)
NTWIST = 1 << NAXES


def log(msg):
    sys.stderr.write(msg + "\n")


def popcount(v):
    return bin(v).count("1")


def parity(v):
    return bin(v).count("1") & 1


def check(cond, msg):
    if not cond:
        log("CHECK FAILED: " + msg)
        sys.exit(1)


class Lattice:
    """Periodic hypercubic lattice; links (site, axis); faces (site, a<b)."""

    def __init__(self, shape):
        self.shape = tuple(shape)
        self.dim = len(self.shape)
        self.sites = list(product(*(range(n) for n in self.shape)))
        self.links = [(s, a) for s in self.sites for a in range(self.dim)]
        self.index = {l: i for i, l in enumerate(self.links)}
        self.faces = []
        for s in self.sites:
            for a in range(self.dim):
                for b in range(a + 1, self.dim):
                    inc = ((s, a), (self.shift(s, a), b),
                           (self.shift(s, b), a), (s, b))
                    mask = 0
                    for link in inc:
                        mask ^= 1 << self.index[link]  # Z_2: multiplicity mod 2
                    self.faces.append((s, a, b, mask))

    def shift(self, s, a):
        t = list(s)
        t[a] = (t[a] + 1) % self.shape[a]
        return tuple(t)

    def head(self, i):
        s, a = self.links[i]
        return self.shift(s, a)

    def site_gauge_mask(self, site):
        """Links flipped by g = -1 at `site` (tail and head, mod 2)."""
        m = 0
        for i, (s, _a) in enumerate(self.links):
            if s == site:
                m ^= 1 << i
            if self.head(i) == site:
                m ^= 1 << i
        return m

    def cut_mask(self, axis, pos):
        """Links of direction `axis` crossing the plane axis = pos + 1/2."""
        m = 0
        for i, (s, a) in enumerate(self.links):
            if a == axis and s[axis] == pos:
                m |= 1 << i
        return m


def matmul(X, Y):
    cols = list(zip(*Y))
    return [[sum(a * b for a, b in zip(row, col)) for col in cols] for row in X]


def trace_prod(X, Y):
    n = len(X)
    return sum(X[i][j] * Y[j][i] for i in range(n) for j in range(n))


def spatial_setup():
    lat = Lattice(SHAPE)
    ns, nl = len(lat.sites), len(lat.links)
    nconf = 1 << nl
    check(ns == 2 and nl == 6, "two sites and six spatial links")

    site_masks = [lat.site_gauge_mask(s) for s in lat.sites]

    def act(g):
        m = 0
        for k in range(ns):
            if (g >> k) & 1:
                m ^= site_masks[k]
        return m

    root = 0
    full_group = list(range(1 << ns))
    root_group = [g for g in full_group if not (g >> root) & 1]
    full_acts = [act(g) for g in full_group]
    root_acts = [act(g) for g in root_group]
    check(act((1 << ns) - 1) == 0, "global center acts trivially")
    root_mult = len(full_group) // len(root_group)
    check(root_mult * len(root_group) == len(full_group), "root quotient exact")
    hist_full, hist_root = {}, {}
    for v in full_acts:
        hist_full[v] = hist_full.get(v, 0) + 1
    for v in root_acts:
        hist_root[v] = hist_root.get(v, 0) + 1
    check(hist_full == {k: root_mult * c for k, c in hist_root.items()},
          "full site-gauge sum = root multiplicity x root-fixed sum")

    # spatial faces
    sfaces = [f[3] for f in lat.faces]
    check(len(sfaces) == ns * NAXES * (NAXES - 1) // 2 == 6, "six indexed spatial faces")
    n_collapsed = sum(1 for m in sfaces if m == 0)
    check(n_collapsed == 2, "two collapsed x/y faces")
    for m in sfaces:
        for v in full_acts:
            check(parity(m & v) == 0, "spatial face boundary gauge invariant")

    # maximal tree from the root (self-loops excluded), BFS
    reached = [lat.sites[root]]
    tree_links = []
    frontier = [lat.sites[root]]
    while frontier:
        nxt = []
        for s in frontier:
            for i, (tail, _a) in enumerate(lat.links):
                hd = lat.head(i)
                if tail == hd:
                    continue
                for p, q in ((tail, hd), (hd, tail)):
                    if p == s and q not in reached:
                        reached.append(q)
                        tree_links.append(i)
                        nxt.append(q)
        frontier = nxt
    check(len(reached) == ns and len(tree_links) == ns - 1, "spanning tree")
    tree_mask = 0
    for i in tree_links:
        tree_mask |= 1 << i
    reps = [u for u in range(nconf) if u & tree_mask == 0]
    check(len(reps) == 1 << (nl - (ns - 1)) == 32, "32 tree-gauge representatives")
    orbit_sizes = set()
    for u in range(nconf):
        orb = {u ^ v for v in root_acts}
        orbit_sizes.add(len(orb))
        check(sum(1 for w in orb if w & tree_mask == 0) == 1,
              "one tree representative per root-fixed orbit")
    check(len(orbit_sizes) == 1, "uniform orbits")
    orbit = orbit_sizes.pop()
    check(orbit * len(reps) == nconf, "orbit x reps = configurations")

    # cut involutions, sorted axes -> ascending bits; primary cut at pos L-1
    cuts = [lat.cut_mask(k, SHAPE[k] - 1) for k in range(NAXES)]
    alt_cuts = [lat.cut_mask(k, 0) for k in range(NAXES)]
    check([popcount(c) for c in cuts] == [2, 2, 1], "cut sizes (2,2,1)")
    acts_set = set(full_acts)
    for k in range(NAXES):
        check(cuts[k] not in acts_set, "cut involution not a gauge transformation")
        check(cuts[k] ^ alt_cuts[k] in acts_set, "cut positions gauge equivalent")
    twists = []
    for m in range(NTWIST):
        tw = 0
        for k in range(NAXES):
            if (m >> k) & 1:
                tw ^= cuts[k]
        twists.append(tw)

    # per-slice normalization: nl spatial + ns temporal links, Haar 1/2 each;
    # tree fixing multiplies by the orbit size, root fixing by root_mult
    haar = Fraction(1, 2 ** (nl + ns))
    F_primary = haar * orbit * root_mult
    F_full = haar
    check(F_primary == Fraction(1, 64), "derived primary slice factor 1/64")
    faces_per_slice = len(sfaces) + nl  # one temporal face per spatial link

    log("sizes: sites=%d links=%d configs=%d reps=%d orbit=%d root_mult=%d "
        "spatial_faces=%d collapsed=%d faces/slice=%d F=%s"
        % (ns, nl, nconf, len(reps), orbit, root_mult, len(sfaces),
           n_collapsed, faces_per_slice, F_primary))
    return dict(nl=nl, nconf=nconf, sfaces=sfaces, reps=reps,
                root_acts=root_acts, full_acts=full_acts, twists=twists,
                F_primary=F_primary, F_full=F_full,
                faces_per_slice=faces_per_slice)


def twisted_traces(rows, gauge_acts, twists, A, Bw, F, periods):
    """Tr[N_0^(t-1) N_m] * F^t, N_m[u][u'] = A(u) sum_V B(u, V.Omega_m u')."""
    n = len(rows)
    Ns = []
    for tw in twists:
        Ns.append([[A[u] * sum(Bw[popcount(u ^ w ^ tw ^ v)] for v in gauge_acts)
                    for w in rows] for u in rows])
    powers = {1: Ns[0]}
    for k in range(2, max(periods)):
        powers[k] = matmul(powers[k - 1], Ns[0])
    out = {}
    for t in periods:
        for m, Nm in enumerate(Ns):
            tr = sum(Nm[i][i] for i in range(n)) if t == 1 else trace_prod(powers[t - 1], Nm)
            out[(t, m)] = F ** t * tr
    return out


def case_tables(S, c0, c1):
    wp, wm = c0 + c1, c0 - c1
    nl = S["nl"]
    A = [math.prod(wm if parity(u & m) else wp for m in S["sfaces"])
         for u in range(S["nconf"])]
    for u in range(S["nconf"]):
        for v in S["full_acts"]:
            check(A[u ^ v] == A[u], "spatial weight gauge invariant")
    # temporal face on spatial link i: parity U_i + U'_i + V_tail + V_head
    Bw = [wp ** (nl - k) * wm ** k for k in range(nl + 1)]
    return A, Bw


def walsh_sectors(tr, t, label):
    sectors = []
    for m in range(NTWIST):
        check(tr[(t, m)].denominator == 1, "integral twisted trace %s t=%d m=%d" % (label, t, m))
    for e in range(NTWIST):
        s = sum((-1) ** popcount(e & m) * tr[(t, m)].numerator for m in range(NTWIST))
        check(s % NTWIST == 0, "Walsh divisibility %s t=%d e=%d" % (label, t, e))
        sectors.append(s // NTWIST)
    check(sum(sectors) == tr[(t, 0)].numerator, "sectors sum to ordinary trace")
    for m in range(NTWIST):
        check(abs(tr[(t, m)]) <= tr[(t, 0)], "twisted |trace| <= ordinary trace")
    return sectors


def direct_traces(t, cases):
    """Direct 4D field sums, shape (t,1,1,2), alternative cut position 0."""
    lat = Lattice((t,) + SHAPE)
    nl = len(lat.links)
    check(nl == 8 * t and len(lat.faces) == 12 * t, "direct lattice sizes t=%d" % t)
    groups = [[] for _ in range(NAXES + 1)]
    for (s, a, b, mask) in lat.faces:
        g = 0
        if a == 0 and s[0] == t - 1 and s[b] == 0:
            g = b  # temporal face at the closure on a link crossing cut b-1
        groups[g].append(mask)
    sizes = [len(x) for x in groups]
    check(sizes == [12 * t - 5, 2, 2, 1], "direct twist groups t=%d" % t)
    hist = {}
    for f in range(1 << nl):
        key = tuple(sum(parity(f & m) for m in grp) for grp in groups)
        hist[key] = hist.get(key, 0) + 1
    norm = Fraction(1, 2 ** nl)
    out = {}
    for name, c0, c1 in cases:
        wp, wm = c0 + c1, c0 - c1
        for m in range(NTWIST):
            tot = 0
            for key, cnt in hist.items():
                w = wp ** (sizes[0] - key[0]) * wm ** key[0]
                for k in range(NAXES):
                    neg, size = key[k + 1], sizes[k + 1]
                    if (m >> k) & 1:
                        neg = size - neg
                    w *= wp ** (size - neg) * wm ** neg
                tot += cnt * w
            out[(name, m)] = norm * tot
    return out


def main():
    t_start = time.time()
    S = spatial_setup()
    fps = S["faces_per_slice"]
    results = {}
    prim_all = {}
    for name, c0, c1 in CASES:
        A, Bw = case_tables(S, c0, c1)
        prim = twisted_traces(S["reps"], S["root_acts"], S["twists"], A, Bw,
                              S["F_primary"], PERIODS)
        full = twisted_traces(list(range(S["nconf"])), S["full_acts"], S["twists"],
                              A, Bw, S["F_full"], PERIODS)
        check(prim == full, "tree/root-fixed transfer = full ungauged transfer, case %s" % name)
        prim_all[name] = prim
        for t in PERIODS:
            sec = walsh_sectors(prim, t, name)
            if name == "Z":
                check(all(z >= 0 for z in sec), "Z sectors nonnegative")
            else:
                check(all(z > 0 for z in sec), "positive sectors in case %s t=%d" % (name, t))
            results[(name, t)] = sec
        log("case %s: transfer traces agree with full 64-state transfer (t=%s)"
            % (name, ",".join(str(t) for t in PERIODS)))

    # zero-coupling controls (registered Z plus unit control)
    for t in PERIODS:
        sec = results[("Z", t)]
        check(sec[0] == 2 ** (fps * t) and all(z == 0 for z in sec[1:]),
              "zero-coupling control Z t=%d" % t)
    A1, B1 = case_tables(S, 1, 0)
    unit = twisted_traces(S["reps"], S["root_acts"], S["twists"], A1, B1,
                          S["F_primary"], PERIODS)
    for t in PERIODS:
        sec = walsh_sectors(unit, t, "unit")
        check(sec == [1] + [0] * (NTWIST - 1), "unit zero-coupling control t=%d" % t)
    log("zero-coupling controls: ok")

    # direct independent field sums
    for t in DIRECT_PERIODS:
        d = direct_traces(t, CASES)
        for name, _c0, _c1 in CASES:
            for m in range(NTWIST):
                check(d[(name, m)] == prim_all[name][(t, m)],
                      "direct field sum = transfer, case %s t=%d m=%d" % (name, t, m))
        log("direct 4D field sums agree at t=%d (alternative cut position)" % t)

    rows = []
    for name, _c0, _c1 in CASES:
        for t in PERIODS:
            for e in range(NTWIST):
                rows.append("%s %d %d %d" % (name, t, e, results[(name, t)][e]))
    check(len(rows) == len(CASES) * len(PERIODS) * NTWIST == 160, "160 rows")
    log("all checks passed in %.2f s" % (time.time() - t_start))
    sys.stdout.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()

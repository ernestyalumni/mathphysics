#!/usr/bin/env python3
"""YM-R450b independent CPU cycle-space reader.

Written from docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R450b/design.md
at ba3e7af7 only.

usage:  python3 ym_r450b_cycle_reader.py pilot|full
stdout: rows "GEOMETRY FIELD SAMPLE RANK MASK64", no header, ordered by
        geometry, then field, then sample.  MASK64 bit z <-> class z; bit k of
        z <-> plane k in the order 01,02,03,12,13,23 (bit 0 = plane 01).
stderr: controls.  Exit 0 iff every control passes, 1 otherwise, 2 on usage.

Method (cycle space, no affine solve).  The boundaries of the active faces
(bitmasks over the 4V links) are reduced in face order.  Each row also carries
its face-coefficient bitmask and a tracked evaluation tag.  A row reducing to
zero is a dependency: a mod-2 2-cycle c on active faces.  Its tag holds the six
seam periods h(c) and the pairings s_f(c) of the three sign fields.  Class z is
allowed iff h(c).z = s_f(c) for every dependency.  The dependencies are
triangular in face order (independent) and number |A| - rank, so they span all
relations among active boundaries.  The mask is certified by testing all 64
classes against every distinct dependency equation, and cross-checked by ranks.

Seam stacks: the design cites the R447/R450 canonical stacks without restating
them.  Seam A: plane-k faces with x_i = L_i-1, x_j = L_j-1 (all other coords).
Seam B: x_i = x_j = 0.  Rows depend only on each stack's class (its periods on
the coordinate tori), so both give identical rows; this is checked per cycle.
"""
import sys
import time

M64 = (1 << 64) - 1
ALL_CLASSES = M64
C_MUL = 0x9E3779B97F4A7C15
D_MUL = 0xD1B54A32D192ED03
SHAPES = ((1, 1, 2, 2), (2, 2, 2, 2), (2, 2, 2, 3))
PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PLANE_NAMES = ("01", "02", "03", "12", "13", "23")
PLANE_INDEX = dict((pl, k) for k, pl in enumerate(PLANES))
TRIPLES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
THRESHOLDS = (16, 64, 128, 192, 240)
TWIST = 37
EXPECTED_ROWS = {"pilot": 3939, "full": 12393}
TIME_BUDGET_S = 180.0
MEM_BUDGET_MIB = 256.0

# Tracked evaluation tag carried by every row (bit offsets).
T_HA, T_SA, T_HB, T_SB, T_DX, TAGW = 0, 6, 9, 15, 18, 19
TAGMASK = (1 << TAGW) - 1


def mix(x):
    x &= M64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & M64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & M64
    return x ^ (x >> 31)


def popcount(x):
    return bin(x).count("1")


PAR6 = [popcount(h) & 1 for h in range(64)]


def classes_where(pred):
    m = 0
    for z in range(64):
        if pred(z):
            m |= 1 << z
    return m


# SAT[h | s << 6] = set of classes z with parity(h & z) == s (brute force).
SAT = [classes_where(lambda z, v=v: PAR6[(v & 63) & z] == (v >> 6))
       for v in range(128)]


def xor_shift(mask, t):
    out = 0
    for z in range(64):
        if (mask >> z) & 1:
            out |= 1 << (z ^ t)
    return out


def rank_gf2(vectors):
    basis = {}
    for v in vectors:
        while v:
            hb = v.bit_length() - 1
            w = basis.get(hb)
            if w is None:
                basis[hb] = v
                break
            v ^= w
    return len(basis)


def affine_count(eqs):
    """Size of {z : h.z = s for all equations}, from ranks alone."""
    hr = rank_gf2([v & 63 for v in eqs])
    if rank_gf2(list(eqs)) > hr:
        return 0
    return 1 << (6 - hr)


def certify(eqs):
    """Intersect brute-force class sets over every distinct equation."""
    m = ALL_CLASSES
    for v in eqs:
        m &= SAT[v]
    return m


def swap01_23(h):
    """Wrap mutant: exchange the plane-01 and plane-23 period columns."""
    return (h & 0b011110) | ((h & 1) << 5) | ((h >> 5) & 1)


def bit_indices(m):
    out = []
    while m:
        lb = m & -m
        out.append(lb.bit_length() - 1)
        m ^= lb
    return out


class Controls(object):
    def __init__(self):
        self.stats = {}
        self.order = []
        self.examples = {}

    def check(self, label, ok, *detail):
        st = self.stats.get(label)
        if st is None:
            st = self.stats[label] = [0, 0]
            self.order.append(label)
        if ok:
            st[0] += 1
        else:
            st[1] += 1
            ex = self.examples.setdefault(label, [])
            if len(ex) < 3:
                ex.append(" ".join(str(d) for d in detail))
        return ok

    def failed(self):
        return sum(st[1] for st in self.stats.values())

    def report(self, err):
        for label in self.order:
            ok, bad = self.stats[label]
            err.write("CONTROL %-58s pass=%-8d fail=%d\n" % (label, ok, bad))
            for ex in self.examples.get(label, []):
                err.write("    first failure: %s\n" % ex)


class Geometry(object):
    def __init__(self, gid, shape):
        self.gid = gid
        self.L = L = shape
        self.coords = [(a, b, c, d) for a in range(L[0]) for b in range(L[1])
                       for c in range(L[2]) for d in range(L[3])]
        self.V = len(self.coords)
        self.NL = 4 * self.V
        self.F = 6 * self.V
        self.LMASK = (1 << self.NL) - 1
        self.xbits = 0
        for e in range(self.NL):
            self.xbits |= (mix((e + 1) * D_MUL) & 1) << e
        self.bound, self.tag, self.row = [], [], []
        self.stackA = [0] * 6
        self.stackB = [0] * 6
        self.S1A = self.S2A = self.S1B = self.S2B = self.DX = 0
        for s, x in enumerate(self.coords):
            for k, (i, j) in enumerate(PLANES):
                p = 6 * s + k
                b = ((1 << self.link(x, i))
                     ^ (1 << self.link(self.shift(x, i), j))
                     ^ (1 << self.link(self.shift(x, j), i))
                     ^ (1 << self.link(x, j)))
                hA = (1 << k) if (x[i] == L[i] - 1 and x[j] == L[j] - 1) else 0
                hB = (1 << k) if (x[i] == 0 and x[j] == 0) else 0
                dx = popcount(b & self.xbits) & 1
                org = 1 if p == 0 else 0
                s1A = dx ^ PAR6[hA & TWIST]
                s1B = dx ^ PAR6[hB & TWIST]
                sA = (0, s1A, s1A ^ org)
                sB = (0, s1B, s1B ^ org)
                t = (hA << T_HA) | (hB << T_HB) | (dx << T_DX)
                for f in range(3):
                    t |= (sA[f] << (T_SA + f)) | (sB[f] << (T_SB + f))
                if hA:
                    self.stackA[k] |= 1 << p
                if hB:
                    self.stackB[k] |= 1 << p
                self.S1A |= sA[1] << p
                self.S2A |= sA[2] << p
                self.S1B |= sB[1] << p
                self.S2B |= sB[2] << p
                self.DX |= dx << p
                self.bound.append(b)
                self.tag.append(t)
                self.row.append(b | (t << self.NL) | (1 << (self.NL + TAGW + p)))

    def site(self, x):
        L = self.L
        return ((x[0] * L[1] + x[1]) * L[2] + x[2]) * L[3] + x[3]

    def shift(self, x, mu):
        y = list(x)
        y[mu] = (y[mu] + 1) % self.L[mu]
        return tuple(y)

    def link(self, x, mu):
        return 4 * self.site(x) + mu

    def face(self, x, k):
        return 6 * self.site(x) + k

    def torus(self, k):
        i, j = PLANES[k]
        out = []
        for a in range(self.L[i]):
            for b in range(self.L[j]):
                x = [0, 0, 0, 0]
                x[i] = a
                x[j] = b
                out.append(self.face(tuple(x), k))
        return sorted(out)

    def cube_chains(self):
        """Mod-2 face chains of all cube boundaries (repeated faces XOR)."""
        out = []
        for x in self.coords:
            for (i, j, k) in TRIPLES:
                pij = PLANE_INDEX[(i, j)]
                pik = PLANE_INDEX[(i, k)]
                pjk = PLANE_INDEX[(j, k)]
                m = 0
                for y, q in ((x, pij), (self.shift(x, k), pij),
                             (x, pik), (self.shift(x, j), pik),
                             (x, pjk), (self.shift(x, i), pjk)):
                    m ^= 1 << self.face(y, q)
                out.append(m)
        return out

    def samples(self):
        F = self.F
        out = [[], list(range(F))]
        out.extend([p] for p in range(F))
        tori = [self.torus(k) for k in range(6)]
        out.extend(tori)
        out.append(sorted(set().union(*tori)))
        low = [[mix((j + 1) * C_MUL + (p + 1) * D_MUL) & 0xFF for p in range(F)]
               for j in range(256)]
        for a in THRESHOLDS:
            for j in range(256):
                lj = low[j]
                out.append([p for p in range(F) if lj[p] < a])
        return out


def geometry_controls(g, ctl, err):
    gid, V, F = g.gid, g.V, g.F
    err.write("GEOMETRY %d shape=%s V=%d links=%d faces=%d\n"
              % (gid, g.L, V, g.NL, F))
    ctl.check("geom.links<=96 and faces<=144", g.NL <= 96 and F <= 144, gid)
    zero_faces = sum(1 for b in g.bound if b == 0)
    err.write("  faces with zero mod-2 boundary: %d\n" % zero_faces)
    cubes = g.cube_chains()
    for m in cubes:
        acc = 0
        for q in bit_indices(m):
            acc ^= g.bound[q]
        ctl.check("geom.boundary(cube boundary)==0", acc == 0, gid, m)

    def n_delta(w):
        return sum(1 for m in cubes if popcount(m & w) & 1)

    for k in range(6):
        ctl.check("geom.seam A stack is a cocycle", n_delta(g.stackA[k]) == 0, gid, k)
        ctl.check("geom.seam B stack is a cocycle", n_delta(g.stackB[k]) == 0, gid, k)
    ctl.check("geom.field1 is a cocycle (seams A,B)",
              n_delta(g.S1A) == 0 and n_delta(g.S1B) == 0, gid)
    n2a, n2b = n_delta(g.S2A), n_delta(g.S2B)
    err.write("  field2 noncocycle: cubes with odd coboundary A=%d B=%d\n" % (n2a, n2b))
    ctl.check("geom.field2 is NOT a cocycle", n2a > 0 and n2a == n2b, gid, n2a, n2b)
    b37 = 0
    for k in range(6):
        if (TWIST >> k) & 1:
            b37 ^= g.stackA[k]
    ctl.check("geom.field1 == dx + sum of listed stacks (37)", g.S1A == (g.DX ^ b37), gid)
    ctl.check("geom.field2 == field1 + origin 01 face", g.S2A == (g.S1A ^ 1), gid)
    s1vec = s2vec = s1vecB = s2vecB = 0
    for l in range(6):
        tor = g.torus(l)
        tmask = 0
        acc = 0
        for q in tor:
            tmask |= 1 << q
            acc ^= g.bound[q]
        ctl.check("geom.coordinate torus is a cycle", acc == 0, gid, l)
        hA = hB = 0
        for k in range(6):
            hA |= (popcount(tmask & g.stackA[k]) & 1) << k
            hB |= (popcount(tmask & g.stackB[k]) & 1) << k
        err.write("  periods of stacks on torus %s: A=%s B=%s\n"
                  % (PLANE_NAMES[l], format(hA, "06b")[::-1], format(hB, "06b")[::-1]))
        ctl.check("geom.stack periods == delta (seam A)", hA == (1 << l), gid, l, hA)
        ctl.check("geom.stack periods == delta (seam B)", hB == (1 << l), gid, l, hB)
        ctl.check("geom.dx period == 0", (popcount(tmask & g.DX) & 1) == 0, gid, l)
        s1vec |= (popcount(tmask & g.S1A) & 1) << l
        s2vec |= (popcount(tmask & g.S2A) & 1) << l
        s1vecB |= (popcount(tmask & g.S1B) & 1) << l
        s2vecB |= (popcount(tmask & g.S2B) & 1) << l
    err.write("  field1 torus periods=%d field2 torus periods=%d\n" % (s1vec, s2vec))
    ctl.check("geom.field1 class shift (torus periods) == 37",
              s1vec == TWIST and s1vecB == TWIST, gid, s1vec, s1vecB)
    ctl.check("geom.field2 torus periods == 37 xor 1",
              s2vec == (TWIST ^ 1) and s2vecB == (TWIST ^ 1), gid, s2vec, s2vecB)
    cols = [0] * g.NL
    for p, b in enumerate(g.bound):
        for e in bit_indices(b):
            cols[e] |= 1 << p
    rt = rank_gf2(cols)
    err.write("  whole-geometry rank by link-column elimination=%d, 3V-3=%d\n" % (rt, 3 * V - 3))
    ctl.check("geom.whole rank (transposed elimination) == 3V-3", rt == 3 * V - 3, gid, rt)


def reduce_sample(g, active):
    NL, LMASK = g.NL, g.LMASK
    piv = {}
    cyc = []
    row = g.row
    for p in active:
        r = row[p]
        while True:
            b = r & LMASK
            if not b:
                cyc.append((p, r >> NL))
                break
            lb = b & -b
            q = piv.get(lb)
            if q is None:
                piv[lb] = r
                break
            r ^= q
    return len(piv), cyc


def cycle_equations(g, active, cyc, ctl, sid):
    gid = g.gid
    actbits = 0
    for p in active:
        actbits |= 1 << p
    eqs = (set(), set(), set())
    for p, c in cyc:
        tag = c & TAGMASK
        coef = c >> TAGW
        ctl.check("cycle.triangular (top face == own face)",
                  (coef.bit_length() - 1) == p, gid, sid, p)
        ctl.check("cycle.support within active set", (coef & ~actbits) == 0, gid, sid, p)
        bsum = 0
        tsum = 0
        cc = coef
        while cc:
            lb = cc & -cc
            q = lb.bit_length() - 1
            bsum ^= g.bound[q]
            tsum ^= g.tag[q]
            cc ^= lb
        ctl.check("cycle.boundary from coefficients == 0", bsum == 0, gid, sid, p)
        ctl.check("cycle.tracked evaluation == recomputed", tsum == tag, gid, sid, p)
        ctl.check("cycle.dx pairing == 0", ((tag >> T_DX) & 1) == 0, gid, sid, p)
        hA = (tag >> T_HA) & 63
        hB = (tag >> T_HB) & 63
        ctl.check("cycle.seam A periods == seam B periods", hA == hB, gid, sid, p)
        for f in range(3):
            sA = (tag >> (T_SA + f)) & 1
            sB = (tag >> (T_SB + f)) & 1
            ctl.check("cycle.seam A signs == seam B signs", sA == sB, gid, sid, p, f)
            eqs[f].add(hA | (sA << 6))
    return eqs


def run_geometry(g, ctl, err):
    gid, V, F = g.gid, g.V, g.F
    samples = g.samples()
    ctl.check("geom.sample count == F + 1289", len(samples) == F + 1289, gid, len(samples))
    sid_tor = F + 2
    results = []
    torus_eq0 = {}
    for sid, active in enumerate(samples):
        rank, cyc = reduce_sample(g, active)
        eqs = cycle_equations(g, active, cyc, ctl, sid)
        masks = []
        for f in range(3):
            m = certify(eqs[f])
            ctl.check("row.mask size == affine rank count",
                      popcount(m) == affine_count(eqs[f]), gid, f, sid)
            masks.append(m)
        ctl.check("row.field1 == field0 xor 37 (rank shared)",
                  masks[1] == xor_shift(masks[0], TWIST), gid, sid)
        ctl.check("row.field2 empty or |field2| == |field0|",
                  masks[2] == 0 or popcount(masks[2]) == popcount(masks[0]), gid, sid)
        if sid_tor <= sid < sid_tor + 6:
            torus_eq0[sid - sid_tor] = eqs[0]
        results.append((rank, masks))

    r, m = results[0]
    ctl.check("fixed.empty: rank 0 and all 64 classes",
              r == 0 and m == [ALL_CLASSES] * 3, gid, r, m)
    r, m = results[1]
    err.write("  all faces: rank=%d masks=%s\n" % (r, m))
    ctl.check("fixed.all faces: rank == 3V-3", r == 3 * V - 3, gid, r)
    ctl.check("fixed.all faces: field0={0} field1={37} field2=empty",
              m == [1, 1 << TWIST, 0], gid, m)
    for p in range(F):
        r, m = results[2 + p]
        ctl.check("fixed.singleton rank == [boundary != 0]",
                  r == (1 if g.bound[p] else 0), gid, p, r)
    clear = [classes_where(lambda z, k=k: ((z >> k) & 1) == 0) for k in range(6)]
    fix37 = [classes_where(lambda z, k=k: ((z >> k) & 1) == ((TWIST >> k) & 1))
             for k in range(6)]
    flagged = []
    for k in range(6):
        i, j = PLANES[k]
        r, m = results[sid_tor + k]
        area = g.L[i] * g.L[j]
        err.write("  torus %s: area=%d rank=%d masks=%s\n" % (PLANE_NAMES[k], area, r, m))
        ctl.check("fixed.torus rank == area - 1", r == area - 1, gid, k, r)
        ctl.check("fixed.torus field0 enforces its bit = 0", m[0] == clear[k], gid, k)
        ctl.check("fixed.torus field1 enforces its bit = bit of 37", m[1] == fix37[k], gid, k)
        exp2 = clear[0] if k == 0 else fix37[k]
        ctl.check("fixed.torus field2 (origin flips plane 01 only)", m[2] == exp2, gid, k)
        mut = certify(set(swap01_23(v & 63) | (v & 64) for v in torus_eq0[k]))
        if mut != clear[k]:
            flagged.append(PLANE_NAMES[k])
        ctl.check("mutant swap01/23 flags exactly tori 01 and 23",
                  (mut != clear[k]) == (k in (0, 5)), gid, k)
    err.write("  wrap mutant (swap 01/23 period columns) flags tori: %s\n" % flagged)
    ctl.check("mutant flags at least one matching torus", len(flagged) > 0, gid)
    return results


def peak_rss_mib():
    try:
        import resource
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return r / (1024.0 * 1024.0) if sys.platform == "darwin" else r / 1024.0
    except Exception:
        return -1.0


def main(argv):
    if len(argv) != 2 or argv[1] not in ("pilot", "full"):
        sys.stderr.write("usage: %s pilot|full\n" % argv[0])
        return 2
    mode = argv[1]
    err = sys.stderr
    t0 = time.perf_counter()
    ctl = Controls()
    err.write("YM-R450b CPU cycle-space reader, mode=%s; stdout columns: "
              "GEOMETRY FIELD SAMPLE RANK MASK64\n" % mode)
    lines = []
    for gid in ([0] if mode == "pilot" else [0, 1, 2]):
        tg = time.perf_counter()
        g = Geometry(gid, SHAPES[gid])
        geometry_controls(g, ctl, err)
        results = run_geometry(g, ctl, err)
        for f in range(3):
            for sid, (rank, masks) in enumerate(results):
                lines.append("%d %d %d %d %d" % (gid, f, sid, rank, masks[f]))
        err.write("  geometry %d done in %.2f s\n" % (gid, time.perf_counter() - tg))
    ctl.check("rows.total == registered count",
              len(lines) == EXPECTED_ROWS[mode], len(lines), EXPECTED_ROWS[mode])
    sys.stdout.write("\n".join(lines) + "\n")
    sys.stdout.flush()
    elapsed = time.perf_counter() - t0
    rss = peak_rss_mib()
    ctl.check("budget.elapsed < 180 s", elapsed < TIME_BUDGET_S, elapsed)
    ctl.check("budget.peak RSS < 256 MiB", 0 <= rss < MEM_BUDGET_MIB, rss)
    ctl.report(err)
    nfail = ctl.failed()
    err.write("ROWS %d  ELAPSED %.2f s  PEAK_RSS %.1f MiB  CONTROLS %s (%d failures)\n"
              % (len(lines), elapsed, rss, "PASS" if nfail == 0 else "FAIL", nfail))
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))

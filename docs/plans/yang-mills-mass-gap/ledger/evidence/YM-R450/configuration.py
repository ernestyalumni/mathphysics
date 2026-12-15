#!/usr/bin/env python3
"""YM-R450 blind exact independent configuration reader (Python standard library only).

Written from docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R450/design.md at c5f30717
and notes/YM-R450-active-twist-oracle.md.  No primary code, generated rows or results consulted.

  python3 ym_r450_reader.py pilot [--no-check] > pilot.rows   # L = 1, 2     ->  12,480 rows
  python3 ym_r450_reader.py full  [--no-check] > full.rows    # L = 1, 2, 3  -> 798,912 rows

stdout: "L FIELD ACTIVE_MASK RANK MASK64" (unsigned decimal), ordered by L, FIELD, ACTIVE_MASK.
stderr: geometry, exact face half-traces, histograms, internal check results.
Exit status 2 on any failed internal check, 64 on bad usage.

Reader's conventions (interpretation of the design):
  site    lexicographic index of (x0,x1,x2,x3) in shape (1,1,1,L), x3 fastest
  link    4*site + axis;   face = 6*site + plane, planes ordered 01,02,03,12,13,23
  plaq    U_i(x) U_j(x+i) U_i(x+j)^-1 U_j(x)^-1; repeated links counted mod 2
  class   z = sum_k z_k 2^k, bit k <-> plane k in the order above; MASK64 bit z <=> z in S
  RANK    F2 rank of the link-sign (center-curvature) map restricted to P (link part only)
  s_p     1 iff h_p < 0 (so s_p = 0 on zero-trace faces)
  seam k  faces of plane k=(i,j) with x_i = L_i-1, x_j = L_j-1, all other coordinates free.
          S and RANK are unchanged if any seam is replaced by a cohomologous representative
          (b -> b + delta c shifts the restricted RHS inside im delta_P), so any R447 stack of
          the same plane gives identical rows; only the plane <-> bit labeling matters.
"""
import sys
import time
from fractions import Fraction

MODES = {"pilot": (1, 2), "full": (1, 2, 3)}
EXPECTED_ROWS = {"pilot": 12480, "full": 798912}
PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PLANE_INDEX = {pl: k for k, pl in enumerate(PLANES)}
CUBES = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
NCLASS = 64
ALL_CLASSES = (1 << NCLASS) - 1
EVEN_Z01 = sum(1 << z for z in range(NCLASS) if not z & 1)   # {z : z_01 = 0}
EVEN_Z02 = sum(1 << z for z in range(NCLASS) if not z & 2)   # {z : z_02 = 0}
NFIELD = 3
KSLOT = NFIELD          # extra slot: homogeneous system (zero right-hand side) -> K
NSLOT = NFIELD + 1


def log(*args):
    print(*args, file=sys.stderr, flush=True)


def check(cond, msg):
    if not cond:
        log("CHECK FAILED: " + msg)
        sys.exit(2)


def popcount(v):
    return bin(v).count("1")


# ---------------- exact quaternions (a, b, c, d) = a + b i + c j + d k,  i j = k ----------------
def Q(a, b, c, d):
    return (Fraction(a), Fraction(b), Fraction(c), Fraction(d))


def qmul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def qconj(q):
    return (q[0], -q[1], -q[2], -q[3])


def qneg(q):
    return (-q[0], -q[1], -q[2], -q[3])


def qnorm2(q):
    return q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]


HALF = Fraction(1, 2)
QONE = Q(1, 0, 0, 0)
QI, QJ, QK = Q(0, 1, 0, 0), Q(0, 0, 1, 0), Q(0, 0, 0, 1)
UNITS = (QONE, QI, QJ, QK, Q(HALF, HALF, HALF, HALF), Q(HALF, HALF, -HALF, HALF))
HALF_TRACE_SUPPORT = frozenset(Fraction(v, 2) for v in (-2, -1, 0, 1, 2))


def quaternion_selftest():
    m1 = qneg(QONE)
    check(qmul(QI, QJ) == QK and qmul(QJ, QK) == QI and qmul(QK, QI) == QJ, "ij=k, jk=i, ki=j")
    check(qmul(QJ, QI) == qneg(QK), "ji=-k")
    check(all(qmul(u, u) == m1 for u in (QI, QJ, QK)), "i^2=j^2=k^2=-1")
    check(qmul(qmul(QI, QJ), QK) == m1, "ijk=-1")
    for u in UNITS:
        check(qnorm2(u) == 1, "unit norm of listed quaternion %r" % (u,))
        check(qmul(u, qconj(u)) == QONE and qmul(qconj(u), u) == QONE, "conjugate is inverse")
    for a in UNITS:
        for b in UNITS:
            for c in UNITS:
                check(qmul(qmul(a, b), c) == qmul(a, qmul(b, c)), "associativity")


def link_quat(f, x, i):
    """Signed lift of link (site x, axis i) in field f."""
    if f == 0:
        return QONE
    return UNITS[((2 * f + 1) * x + (f + 1) * i + x * i + f) % 6]


# ---------------- geometry ----------------
class Geometry:
    def __init__(self, L):
        self.L = L
        self.shape = (1, 1, 1, L)
        n = 1
        for e in self.shape:
            n *= e
        self.nsite = n
        self.nlink = 4 * n
        self.nface = 6 * n

    def coords(self, s):
        c = [0, 0, 0, 0]
        for a in (3, 2, 1, 0):
            c[a] = s % self.shape[a]
            s //= self.shape[a]
        return c

    def site(self, c):
        s = 0
        for a in range(4):
            s = s * self.shape[a] + c[a] % self.shape[a]
        return s

    def shift(self, s, a):
        c = self.coords(s)
        c[a] += 1
        return self.site(c)

    def face_word(self, s, k):
        """((link, inverse?), ...) for U_i(x) U_j(x+i) U_i(x+j)^-1 U_j(x)^-1."""
        i, j = PLANES[k]
        return ((4 * s + i, False),
                (4 * self.shift(s, i) + j, False),
                (4 * self.shift(s, j) + i, True),
                (4 * s + j, True))

    def seam(self, k):
        i, j = PLANES[k]
        m = 0
        for s in range(self.nsite):
            c = self.coords(s)
            if c[i] == self.shape[i] - 1 and c[j] == self.shape[j] - 1:
                m |= 1 << (6 * s + k)
        return m

    def cube_faces(self, s, i, j, l):
        out = []
        for (a, b), o in (((i, j), l), ((i, l), j), ((j, l), i)):
            k = PLANE_INDEX[(a, b)]
            out.append(6 * s + k)
            out.append(6 * self.shift(s, o) + k)
        return out

    def is_cocycle(self, fm):
        for s in range(self.nsite):
            for cube in CUBES:
                par = 0
                for p in self.cube_faces(s, *cube):
                    par ^= (fm >> p) & 1
                if par:
                    return False
        return True


def face_half_traces(g, f, words):
    hs = []
    for p, word in enumerate(words):
        prod = QONE
        for l, inv in word:
            u = link_quat(f, *divmod(l, 4))
            prod = qmul(prod, qconj(u) if inv else u)
        check(qnorm2(prod) == 1, "plaquette not unit: L=%d f=%d p=%d" % (g.L, f, p))
        check(prod[0] in HALF_TRACE_SUPPORT,
              "half-trace %s outside {0,+-1/2,+-1}: L=%d f=%d p=%d" % (prod[0], g.L, f, p))
        hs.append(prod[0])
    return hs


def class_vectors(seams):
    bz = [0] * NCLASS
    for z in range(1, NCLASS):
        low = z & -z
        bz[z] = bz[z ^ low] ^ seams[low.bit_length() - 1]
    return bz


def is_coset_of(S, K):
    if S == 0:
        return True
    z0 = (S & -S).bit_length() - 1
    T = 0
    for z in range(NCLASS):
        if (S >> z) & 1:
            T |= 1 << (z ^ z0)
    return T == K


def is_subgroup(K):
    if not K & 1:
        return False
    els = [z for z in range(NCLASS) if (K >> z) & 1]
    return all((K >> (a ^ b)) & 1 for a in els for b in els)


# ---------------- one shape ----------------
def run_shape(L, do_check, write):
    t0 = time.time()
    g = Geometry(L)
    words = [g.face_word(*divmod(p, 6)) for p in range(g.nface)]
    full = (1 << g.nface) - 1

    # center-curvature column of each link: faces using it an odd number of times
    col = [0] * g.nlink
    for p, word in enumerate(words):
        for l, _inv in word:
            col[l] ^= 1 << p

    # syndromes of all indexed link-sign vectors; distinct values = F2^{4L}/ker = im(delta)
    syn = [0] * (1 << g.nlink)
    for x in range(1, 1 << g.nlink):
        low = x & -x
        syn[x] = syn[x ^ low] ^ col[low.bit_length() - 1]
    mult = {}
    for v in syn:
        mult[v] = mult.get(v, 0) + 1
    image = sorted(mult)
    nimg = len(image)
    r_full = nimg.bit_length() - 1
    check(1 << r_full == nimg, "|im delta| not a power of two")
    check(len(set(mult.values())) == 1 and mult[0] == (1 << g.nlink) // nimg,
          "fibers of delta not of equal size")
    D = 0
    for v in image:
        D |= v
    N = full & ~D

    seams = [g.seam(k) for k in range(6)]
    bz = class_vectors(seams)
    hs = [face_half_traces(g, f, words) for f in range(NFIELD)]
    smask = []
    for f in range(NFIELD):
        m = 0
        for p, hp in enumerate(hs[f]):
            if hp < 0:
                m |= 1 << p
        smask.append(m)
    cvec = [[s ^ b for b in bz] for s in smask] + [list(bz)]   # slots 0..2 fields, 3 = K

    log("L=%d shape=%s sites=%d links=%d faces=%d masks=%d" %
        (L, g.shape, g.nsite, g.nlink, g.nface, full + 1))
    log("  |im delta|=%d rank(delta)=%d |ker delta|=%d curvature support D=%#x (%d faces)" %
        (nimg, r_full, (1 << g.nlink) // nimg, D, popcount(D)))
    log("  seams(01,02,03,12,13,23)=%s" % [hex(s) for s in seams])
    for f in range(NFIELD):
        twice = [int(2 * h) for h in hs[f]]
        hist = {v: twice.count(v) for v in sorted(set(twice))}
        log("  field %d: 2h_p by face=%s  s=%#x  2h histogram=%s" % (f, twice, smask[f], hist))

    memoD, memoN = {}, {}

    def row(P, slot):
        pd = P & D
        e = memoD.get(pd)
        if e is None:
            R = {v & pd for v in image}
            n = len(R)
            r = n.bit_length() - 1
            check(1 << r == n, "restricted image not a power of two")
            e = (r, tuple(sum(1 << z for z in range(NCLASS) if (cv[z] & pd) in R)
                          for cv in cvec))
            memoD[pd] = e
        pn = P & N
        a = memoN.get(pn)
        if a is None:
            a = tuple(sum(1 << z for z in range(NCLASS) if not cv[z] & pn) for cv in cvec)
            memoN[pn] = a
        return e[0], a[slot] & e[1][slot]

    if do_check:
        heavy_checks(g, words, col, syn, image, seams, bz, hs, smask, cvec, row, full, D, N)

    rank_hist = {}
    size_hist = [{} for _ in range(NFIELD)]
    buf = []
    nrows = 0
    for f in range(NFIELD):
        sh = size_hist[f]
        for P in range(full + 1):
            r, S = row(P, f)
            nS = popcount(S)
            sh[nS] = sh.get(nS, 0) + 1
            if f == 0:
                rank_hist[r] = rank_hist.get(r, 0) + 1
            if do_check:
                _, K = row(P, KSLOT)
                nK = popcount(K)
                if (nK & (nK - 1)) or not K & 1 or (S and nS != nK) or ((S & 1) and S != K):
                    check(False, "affine shape violated at L=%d f=%d P=%d" % (L, f, P))
            buf.append("%d %d %d %d %d\n" % (L, f, P, r, S))
            nrows += 1
            if len(buf) >= 65536:
                write("".join(buf))
                buf = []
    write("".join(buf))
    log("  rank histogram (per field)=%s" % dict(sorted(rank_hist.items())))
    for f in range(NFIELD):
        log("  field %d |S| histogram=%s" % (f, dict(sorted(size_hist[f].items()))))
    log("  rows=%d  memo |P&D|=%d |P&~D|=%d  %.1fs" % (nrows, len(memoD), len(memoN), time.time() - t0))
    return nrows


def heavy_checks(g, words, col, syn, image, seams, bz, hs, smask, cvec, row, full, D, N):
    t0 = time.time()
    nl = g.nlink
    # cohomology: delta2 delta1 = 0, seams closed, 64 classes independent mod im delta
    for l in range(nl):
        check(g.is_cocycle(col[l]), "delta2 delta1 != 0 at link %d" % l)
    for k in range(6):
        check(g.is_cocycle(seams[k]), "seam %s not a cocycle" % (PLANES[k],))
    imset = set(image)
    for z in range(1, NCLASS):
        check(bz[z] not in imset, "class %d is a coboundary" % z)

    # center signs act on exact traces by (-1)^{occurrence count}; compatibility <=> positive
    patterns = sorted({0, (1 << nl) - 1} |
                      {(0x9E3779B97F4A7C15 * (t + 1)) % (1 << nl) for t in range(6)})
    for f in range(NFIELD):
        for x in patterns:
            for p, word in enumerate(words):
                prod, cnt = QONE, 0
                for l, inv in word:
                    u = link_quat(f, *divmod(l, 4))
                    if (x >> l) & 1:
                        u = qneg(u)
                        cnt += 1
                    prod = qmul(prod, qconj(u) if inv else u)
                check(prod[0] == (-1) ** cnt * hs[f][p], "center-sign trace identity")
                check(((syn[x] >> p) & 1) == (cnt & 1), "syndrome parity vs occurrence count")
                if hs[f][p] != 0:
                    for z in (0, 21, 42, 63):
                        signed = prod[0] * (-1) ** ((bz[z] >> p) & 1)
                        compat = (((syn[x] ^ bz[z]) >> p) & 1) == ((smask[f] >> p) & 1)
                        check((signed > 0) == compat, "compatibility != positive signed trace")

    # occurrence-count curvature of every link-sign vector (separate code path from syn)
    occ = []
    for x in range(1 << nl):
        m = 0
        for p, word in enumerate(words):
            c = 0
            for l, _ in word:
                c += (x >> l) & 1
            if c & 1:
                m |= 1 << p
        occ.append(m)
    check(occ == syn, "occurrence curvature != column syndromes")

    if g.nface <= 12:
        sample = range(full + 1)
    else:
        sample = sorted(set(range(0, full + 1, 509)) | {full, D, N, full ^ 1} |
                        {1 << p for p in range(g.nface)})
    sub_memo = {}
    nsamp = 0
    for P in sample:
        nsamp += 1
        R = {v & P for v in image}
        r_dir = len(R).bit_length() - 1
        kern = sum(1 for o in occ if not o & P)
        target = {}
        for z in range(NCLASS):
            key = bz[z] & P
            target[key] = target.get(key, 0) | (1 << z)
        _, K = row(P, KSLOT)
        for slot in range(NSLOT):
            r_fac, S_fac = row(P, slot)
            sm = smask[slot] if slot < NFIELD else 0
            S_dir = sum(1 << z for z in range(NCLASS) if (cvec[slot][z] & P) in R)
            S_bru = 0
            for o in occ:
                S_bru |= target.get((o ^ sm) & P, 0)
            check(S_fac == S_dir == S_bru,
                  "S mismatch L=%d slot=%d P=%d: fac=%d dir=%d brute=%d" %
                  (g.L, slot, P, S_fac, S_dir, S_bru))
            check(r_fac == r_dir, "rank mismatch L=%d P=%d" % (g.L, P))
            check(kern == 1 << (nl - r_fac), "kernel count != 2^(4L-r) at L=%d P=%d" % (g.L, P))
            check(is_coset_of(S_fac, K), "S not a coset of K at L=%d slot=%d P=%d" % (g.L, slot, P))
        if K not in sub_memo:
            sub_memo[K] = is_subgroup(K)
        check(sub_memo[K], "K not a subgroup at L=%d P=%d" % (g.L, P))

    # predicted rows
    for f in range(NFIELD):
        check(row(0, f) == (0, ALL_CLASSES), "empty mask must give r=0, S=all")
    check(row(full, 0) == (len(image).bit_length() - 1, 1), "identity field, all faces: S={0}")

    # seam mutants on identity field, single activation of (site 0, plane 01)
    P1 = 1 << PLANE_INDEX[(0, 1)]

    def S_with(sv):
        bzm = class_vectors(sv)
        R = {v & P1 for v in image}
        return sum(1 << z for z in range(NCLASS) if ((smask[0] ^ bzm[z]) & P1) in R)

    normal = S_with(seams)
    unmapped = S_with([0] + seams[1:])
    swapped = S_with([seams[1], seams[0]] + seams[2:])
    check(normal == EVEN_Z01 and row(P1, 0)[1] == normal, "plane-01 activation must give z_01=0")
    check(unmapped == ALL_CLASSES and unmapped != normal, "unmapped seam-01 mutant not detected")
    check(swapped == EVEN_Z02 and swapped != normal, "swapped seam 01/02 mutant not detected")
    log("  checks OK: cocycles, class independence, trace signs, %d sampled masks x %d slots "
        "(factorized=direct=brute, kernel 2^(4L-r), coset/subgroup), mutants "
        "[normal=%d unmapped=%d swapped=%d]  %.1fs" %
        (nsamp, NSLOT, normal, unmapped, swapped, time.time() - t0))


def main(argv):
    args = argv[1:]
    if not args or args[0] not in MODES or any(a != "--no-check" for a in args[1:]):
        log(__doc__)
        return 64
    mode = args[0]
    do_check = "--no-check" not in args[1:]
    quaternion_selftest()
    t0 = time.time()
    total = 0
    for L in MODES[mode]:
        total += run_shape(L, do_check, sys.stdout.write)
    sys.stdout.flush()
    check(total == EXPECTED_ROWS[mode], "row count %d != %d" % (total, EXPECTED_ROWS[mode]))
    log("mode=%s rows=%d checks=%s total %.1fs OK" %
        (mode, total, "on" if do_check else "off", time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

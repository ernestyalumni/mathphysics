#!/usr/bin/env python3
"""YM-R447 independent exact oracle: tree-gauge configuration-space transfer.

Model
-----
Pure Z2 gauge theory on the periodic 4D box L0 x L1 x L2 x L3, L_i in {1,2}.
A link carries a in F2 (group element (-1)^a) with normalized counting Haar
measure.  The argument of a face is the mod-2 sum of its four link
incidences: incidences that coincide on a length-one axis cancel in pairs
before the face factor is formed.  No face is ever deleted, so there are 6V faces.
Face weight w(s) = c0 + c1*(-1)^s: c0+c1 unflipped, c0-c1 flipped.
Bit k of MASK (least significant first) belongs to plane 01,02,03,12,13,23 and
flips the faces of that plane based at x_mu = L_mu-1, x_nu = L_nu-1, with all
other coordinates free.

Independent derivation (it confirms design.md, and no discrepancy was found)
-------------------------------------------------------------------------
Time = axis 0, T = L0.  The spatial torus L1 x L2 x L3 has Vs sites, E = 3Vs
links and P = 3Vs faces.  Slice t has spatial links a_t in F2^E and temporal links
b_t in F2^Vs.  The temporal face over spatial link l has argument
    a_t(l) + a_{t+1}(l) + (d b_t)(l) + e_t(l),
where (dg)(l) = g(s) + g(s+mu), which vanishes on loop links.  The electric cut e_t is
nonzero only for t = T-1, on the links (s,mu) with s_mu = L_mu-1 for each set
electric bit.  Therefore
    Z = 2^{-TE} sum_a prod_t M(a_t) K(a_t + a_{t+1} + e_t),
    K(r) = 2^{-(Vs-1)} sum_{g: g(root)=0} prod_l w(r_l + (dg)_l).
The temporal-link average 2^{-Vs} sum_g equals the root-fixed average,
because the global flip has zero coboundary, also on loop links.  M and K are
gauge invariant (checked: B d = 0), and the cut e is a 1-cocycle (checked:
B e = 0).  So e acts on Q = F2^E / im d as a shift tau that commutes with M.  Q is
realized by spanning-tree gauge fixing (tree links set to 0), with |im d| = 2^{Vs-1}
and H = |Q| = 2^{E-Vs+1}.
  T = 1: a_t + a_{t+1} = 0 mod 2, so Z_1 = K(tau)/H * sum_x M(x).
  T = 2: with v = a_0 + a_1, Z_2 = H^-2 sum_v K(v)K(v+tau) sum_x M(x)M(x+v).
Points design.md leaves implicit, and how this code handles them: the
root-fixed and full gauge averages are equal; the cut must be a cocycle,
which is asserted at run time; at T = 1 the slice-to-itself incidences cancel
mod 2, so no autocorrelation is formed.

Integer normalization
---------------------
For integer c0, c1, Z is an integer: averaging prod_p (c0 + c1 sigma_p) over
link signs keeps only closed face sets.  Only integer numerators are kept:
    Kt(r) = 2^{Vs-1} K(r)    (explicit sum over the root-fixed gauges),
    T=1: Z = Kt(tau) * sum_x M(x) / (H * 2^{Vs-1}),
    T=2: C = WHT(WHT(M)^2) / H  (unnormalized Walsh transform, exact),
         Z = sum_v Kt(v) Kt(v^tau) C(v) / (H^2 * 4^{Vs-1}).
Every division is checked to be exact, and a remainder aborts the program.

Self-checks, run before any row is emitted
------------------------------------------
Brute-force 4D enumeration on every shape with at most 16 links.  The unsorted
shapes put length 2 on the time axis, so the Z_2 path is tested.  Further
checks: B d = 0, B e = 0, the tree gauge fix, the gauge invariance of K at
tau, a direct O(H^2) autocorrelation when H <= 1024, and positivity (ordinary)
or nonnegativity (--dual).
"""
import argparse
import sys
import time
from collections import Counter
from operator import add, mul, sub

PLANES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
# spatial axes 0,1,2 are 4D axes 1,2,3; spatial plane j carries mask bit 3+j
SPATIAL_PLANES = ((0, 1), (0, 2), (1, 2))
CASES = (("A", 16, 1), ("B", 3, 1), ("Z", 2, 0))
FULL_SHAPES = ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (2, 2, 2, 2))
PILOT_SHAPES = ((1, 1, 1, 1), (2, 2, 2, 2))
CHECK_SHAPES = ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 1, 1),
                (2, 1, 1, 1), (2, 1, 1, 2), (2, 1, 2, 1), (2, 2, 1, 1))
BRUTE_MAX_LINKS = 16
DIRECT_AUTOCORR_MAX = 1 << 10


class OracleError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise OracleError(msg)


def log(msg):
    sys.stderr.write(msg + "\n")
    sys.stderr.flush()


def exact_div(num, den, what):
    q, r = divmod(num, den)
    require(r == 0, "non-integral %s: %d / %d" % (what, num, den))
    return q


def face_weights(c0, c1, dual):
    if dual:
        c0, c1 = c0 + c1, c0 - c1
    wp, wm = c0 + c1, c0 - c1
    if dual:
        require(wp >= 0 and wm >= 0, "dual face weights must be nonnegative")
    else:
        require(wp > 0 and wm > 0, "ordinary face weights must be positive")
    return wp, wm


def power_table(wp, wm, n):
    """Weight of n factors of which k are flipped: wp^(n-k) * wm^k."""
    return [wp ** (n - k) * wm ** k for k in range(n + 1)]


def xor_span(gens):
    """All XOR combinations; bit j of the index selects gens[j]."""
    out = [0]
    for g in gens:
        out += [x ^ g for x in out]
    return out


def walsh(a):
    """Unnormalized Walsh-Hadamard transform: out[chi] = sum_x (-1)^(chi.x) a[x]."""
    n = len(a)
    require(n > 0 and n & (n - 1) == 0, "Walsh length must be a power of two")
    h = n >> 1
    a = list(a)
    for _ in range(n.bit_length() - 1):
        lo, hi = a[:h], a[h:]
        out = [0] * n
        out[0::2] = list(map(add, lo, hi))
        out[1::2] = list(map(sub, lo, hi))
        a = out
    return a


def mixed_index(x, L):
    i = 0
    for m in reversed(range(len(L))):
        i = i * L[m] + x[m]
    return i


def mixed_coords(i, L):
    x = []
    for Lm in L:
        x.append(i % Lm)
        i //= Lm
    return tuple(x)


def shifted(x, m, d, L):
    y = list(x)
    y[m] = (y[m] + d) % L[m]
    return tuple(y)


def bits_of(mask):
    l = 0
    while mask:
        if mask & 1:
            yield l
        mask >>= 1
        l += 1


# ---------------------------------------------------------------------------
# Brute-force 4D enumeration (self-check only)
# ---------------------------------------------------------------------------
def brute_force(shape, weights_list):
    L = tuple(shape)
    V = L[0] * L[1] * L[2] * L[3]
    N = 4 * V
    require(N <= BRUTE_MAX_LINKS, "brute force limited to %d links" % BRUTE_MAX_LINKS)

    def link(x, m):
        return 4 * mixed_index(x, L) + m

    col = [0] * N
    twist = [0] * 6
    for s in range(V):
        x = mixed_coords(s, L)
        for k, (m, n) in enumerate(PLANES):
            p = 6 * s + k
            inc = ((1 << link(x, m)) ^ (1 << link(shifted(x, m, 1, L), n))
                   ^ (1 << link(shifted(x, n, 1, L), m)) ^ (1 << link(x, n)))
            for l in bits_of(inc):
                col[l] ^= 1 << p
            if x[m] == L[m] - 1 and x[n] == L[n] - 1:
                twist[k] ^= 1 << p
    hist = Counter(xor_span(col))
    out = []
    for wp, wm in weights_list:
        W = power_table(wp, wm, 6 * V)
        z = {}
        for mask in range(64):
            t = 0
            for k in range(6):
                if mask >> k & 1:
                    t ^= twist[k]
            num = sum(c * W[(s ^ t).bit_count()] for s, c in hist.items())
            z[mask] = exact_div(num, 1 << N, "brute Z %s mask %d" % (L, mask))
        out.append(z)
    return out


# ---------------------------------------------------------------------------
# Spatial configuration quotient fixed on a spanning tree
# ---------------------------------------------------------------------------
class SpatialQuotient:
    def __init__(self, Ls):
        Ls = tuple(Ls)
        Vs = Ls[0] * Ls[1] * Ls[2]
        E = 3 * Vs
        self.Ls, self.Vs, self.E, self.P = Ls, Vs, E, 3 * Vs
        X = [mixed_coords(s, Ls) for s in range(Vs)]

        def fwd(s, m):
            return mixed_index(shifted(X[s], m, 1, Ls), Ls)

        def bwd(s, m):
            return mixed_index(shifted(X[s], m, -1, Ls), Ls)

        def link(s, m):
            return 3 * s + m

        # face-link incidence (mod 2): col[l] = set of spatial faces containing l
        col = [0] * E
        for s in range(Vs):
            for j, (m, n) in enumerate(SPATIAL_PLANES):
                inc = ((1 << link(s, m)) ^ (1 << link(fwd(s, m), n))
                       ^ (1 << link(fwd(s, n), m)) ^ (1 << link(s, n)))
                for l in bits_of(inc):
                    col[l] ^= 1 << (3 * s + j)
        self.col = col

        # site-gauge coboundaries (zero on loop links)
        delta = []
        for s in range(Vs):
            d = 0
            for m in range(3):
                d ^= 1 << link(s, m)
                d ^= 1 << link(bwd(s, m), m)
            require(self.syndrome(d) == 0, "gauge direction changes a face")
            delta.append(d)
        self.delta = delta

        # spanning tree: BFS from root site 0 over forward links, axes 2,1,0
        seen = [False] * Vs
        seen[0] = True
        queue, tree, qi = [0], [], 0
        while qi < len(queue):
            u = queue[qi]
            qi += 1
            for m in (2, 1, 0):
                w = fwd(u, m)
                if not seen[w]:
                    seen[w] = True
                    queue.append(w)
                    tree.append((u, w, link(u, m)))
        require(all(seen) and len(tree) == Vs - 1, "spanning tree failed")
        self.tree = tree
        self.treemask = 0
        for _, _, l in tree:
            self.treemask |= 1 << l
        self.cotree = [l for l in range(E) if not self.treemask >> l & 1]
        require(len(self.cotree) == E - Vs + 1, "cotree size")
        self.H = 1 << len(self.cotree)

        self.emb = xor_span([1 << l for l in self.cotree])   # quotient rep -> link mask
        self.syn = xor_span([col[l] for l in self.cotree])   # quotient rep -> face syndrome
        self.gauges = xor_span(delta[1:])                    # root site 0 held fixed

        for j, l in enumerate(self.cotree):
            require(self.quotient_index(1 << l) == 1 << j, "tree gauge fix (cotree)")
        for d in delta:
            require(self.quotient_index(d) == 0, "tree gauge fix (pure gauge)")

        # magnetic twist face vectors, index mm = MASK >> 3
        self.mvec = []
        for mm in range(8):
            v = 0
            for j, (m, n) in enumerate(SPATIAL_PLANES):
                if mm >> j & 1:
                    for s in range(Vs):
                        if X[s][m] == Ls[m] - 1 and X[s][n] == Ls[n] - 1:
                            v ^= 1 << (3 * s + j)
            self.mvec.append(v)

        # electric cut link vectors, index ee = MASK & 7 (bit m <-> plane 0,m+1)
        self.evec = []
        for ee in range(8):
            v = 0
            for m in range(3):
                if ee >> m & 1:
                    for s in range(Vs):
                        if X[s][m] == Ls[m] - 1:
                            v ^= 1 << link(s, m)
            require(self.syndrome(v) == 0, "electric cut is not a cocycle")
            self.evec.append(v)
        self.tau = [self.quotient_index(v) for v in self.evec]

    def syndrome(self, a):
        s = 0
        for l in bits_of(a):
            s ^= self.col[l]
        return s

    def quotient_index(self, a):
        """Gauge-fix link mask a on the tree; return compressed cotree index."""
        g = [0] * self.Vs
        for u, w, l in self.tree:
            g[w] = g[u] ^ (a >> l & 1)
        b = a
        for s in range(self.Vs):
            if g[s]:
                b ^= self.delta[s]
        require(b & self.treemask == 0, "tree links not gauged away")
        x = 0
        for j, l in enumerate(self.cotree):
            if b >> l & 1:
                x |= 1 << j
        return x

    def kernel_sum(self, r, Pw):
        """Kt(r) = sum over root-fixed gauges g of prod_l w(r_l + (dg)_l)."""
        return sum(Pw[(r ^ g).bit_count()] for g in self.gauges)

    def kernel_keys(self):
        """Per quotient rep: packed histogram of |r + dg| over all root-fixed g."""
        B = self.Vs  # each count <= 2^(Vs-1) < 2^Vs
        SH = [1 << (B * k) for k in range(self.E + 1)]
        G = self.gauges
        return [sum([SH[(r ^ g).bit_count()] for g in G]) for r in self.emb]


def kernel_from_key(key, Pw, B):
    mask = (1 << B) - 1
    total, k = 0, 0
    while key:
        total += (key & mask) * Pw[k]
        key >>= B
        k += 1
    return total


def transfer_shape(shape, weights_list):
    T = shape[0]
    require(T in (1, 2), "time length must be 1 or 2")
    Q = SpatialQuotient(shape[1:])
    H, Vs = Q.H, Q.Vs
    klists = [[(s ^ mv).bit_count() for s in Q.syn] for mv in Q.mvec]
    keys = Q.kernel_keys() if T == 2 else None
    out = []
    for wp, wm in weights_list:
        Pw = power_table(wp, wm, Q.E)
        Wm = power_table(wp, wm, Q.P)
        Ktau = []
        for ee in range(8):
            k_rep = Q.kernel_sum(Q.emb[Q.tau[ee]], Pw)
            require(k_rep == Q.kernel_sum(Q.evec[ee], Pw), "kernel not gauge invariant")
            Ktau.append(k_rep)
        z = {}
        if T == 1:
            den = H << (Vs - 1)
            for mm in range(8):
                SM = sum(c * Wm[k] for k, c in Counter(klists[mm]).items())
                for ee in range(8):
                    mask = ee | mm << 3
                    z[mask] = exact_div(Ktau[ee] * SM, den, "Z_1 %s mask %d" % (shape, mask))
        else:
            cache, Kt = {}, []
            for key in keys:
                val = cache.get(key)
                if val is None:
                    val = kernel_from_key(key, Pw, Vs)
                    cache[key] = val
                Kt.append(val)
            for ee in range(8):
                require(Kt[Q.tau[ee]] == Ktau[ee], "kernel table mismatch")
            F = [list(map(mul, Kt, [Kt[v ^ t] for v in range(H)])) for t in Q.tau]
            den = (H * H) << (2 * (Vs - 1))
            shift = H.bit_length() - 1
            for mm in range(8):
                M = [Wm[k] for k in klists[mm]]
                Mh = walsh(M)
                D = walsh(list(map(mul, Mh, Mh)))
                del Mh
                require(not any(d & (H - 1) for d in D), "autocorrelation not integral")
                C = [d >> shift for d in D]
                del D
                if H <= DIRECT_AUTOCORR_MAX:
                    for v in range(H):
                        require(C[v] == sum(M[x] * M[x ^ v] for x in range(H)),
                                "Walsh autocorrelation mismatch")
                for ee in range(8):
                    mask = ee | mm << 3
                    z[mask] = exact_div(sum(map(mul, F[ee], C)), den,
                                        "Z_2 %s mask %d" % (shape, mask))
            del F
        out.append(z)
    return out


def self_check(weights_list):
    for shape in CHECK_SHAPES:
        a = transfer_shape(shape, weights_list)
        b = brute_force(shape, weights_list)
        require(a == b, "self-check: transfer != brute force at %s" % (shape,))


def main(argv=None):
    ap = argparse.ArgumentParser(description="YM-R447 tree-gauge exact oracle")
    ap.add_argument("mode", choices=("pilot", "full"))
    ap.add_argument("--dual", action="store_true",
                    help="use (c0+c1, c0-c1) in place of (c0, c1) for every case")
    args = ap.parse_args(argv)
    try:
        require(hasattr(int, "bit_count"), "Python 3.10+ required")
        weights_list = [face_weights(c0, c1, args.dual) for _, c0, c1 in CASES]
        t_start = time.perf_counter()
        self_check(weights_list)
        log("self-check ok: %.2f s" % (time.perf_counter() - t_start))
        shapes = PILOT_SHAPES if args.mode == "pilot" else FULL_SHAPES
        results = {}
        for shape in shapes:
            t0 = time.perf_counter()
            zs = transfer_shape(shape, weights_list)
            for ci, z in enumerate(zs):
                for mask in range(64):
                    val = z[mask]
                    if args.dual:
                        require(val >= 0, "negative Z %s %s %d" % (CASES[ci][0], shape, mask))
                    else:
                        require(val > 0, "nonpositive Z %s %s %d" % (CASES[ci][0], shape, mask))
                    results[(ci, shape, mask)] = val
            log("shape %s: %.2f s" % (" ".join(map(str, shape)), time.perf_counter() - t0))
        lines = []
        for ci, (name, _, _) in enumerate(CASES):
            for shape in shapes:
                for mask in range(64):
                    lines.append("%s %d %d %d %d %d %d" % ((name,) + tuple(shape)
                                 + (mask, results[(ci, shape, mask)])))
        sys.stdout.write("\n".join(lines) + "\n")
        log("total %.2f s" % (time.perf_counter() - t_start))
        try:
            import resource
            log("peak RSS %d KiB" % resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        except Exception:
            pass
    except OracleError as exc:
        log("ORACLE FAILURE: %s" % exc)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

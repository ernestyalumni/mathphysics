#!/usr/bin/env python3
"""
Exact weighted quaternion Gram test (standard library only, no floating point).

Usage:  python3 gram_test.py features.csv local.csv gram.csv

Model
-----
* Three independent unit quaternions q = (q0, q1, q2, q3), each Haar on SU(2) ~ S^3.
* Each quaternion has weight exp(s*q0)/Z(s), for s in {0, 3/10, 1, 2, 11949/5000}.
* The Haar moments are derived independently from two pieces:
    - a radial part: q0 has density proportional to (1-t^2)^(1/2) on [-1,1],
      which gives Beta-function moments;
    - an angular part: (q1,q2,q3) = sqrt(1-q0^2) * u, with u uniform on S^2
      and independent of q0.
  A closed-form formula and a normalization identity are used as cross-checks.

Output
------
* local.csv : s,exponent,lo_int,hi_int
    Single-chord moment bounds at scale 2^80, rounded outward with floor/ceil.
    5 values of s x 70 exponents = 350 rows.
* gram.csv  : s,i,j,lo,hi
    Rigorous interval for E[f_i f_j], written as reduced Fractions whose
    denominator divides 2^240. 5 values of s x 1128 state pairs = 5640 rows.
"""
import sys
import csv
import re
import time
from fractions import Fraction
from math import factorial
from functools import lru_cache
from itertools import product

SCALE_BITS = 80
SCALE = 1 << SCALE_BITS
GRAM_DEN = 1 << (3 * SCALE_BITS)          # 2^240
S_VALUES = [Fraction(0), Fraction(3, 10), Fraction(1), Fraction(2),
            Fraction(11949, 5000)]
KMAX = 64                                  # series terms k = 0..64
NSTATES = 47
NQUAT = 3
EXPECTED_LOCAL = 350
EXPECTED_GRAM = 5640


def die(msg):
    sys.stderr.write("ERROR: " + msg + "\n")
    sys.exit(1)


def fstr(x):
    """Canonical exact string form of a Fraction: 'n' or 'n/d'."""
    return str(Fraction(x))


def floor_scaled(x, scale):
    x = Fraction(x)
    return (x.numerator * scale) // x.denominator


def ceil_scaled(x, scale):
    x = Fraction(x)
    return -((-x.numerator * scale) // x.denominator)


# ---------------------------------------------------------------------------
# Haar moments on S^3, built from a radial part and an S^2 angular part
# ---------------------------------------------------------------------------
def odd_dfact(n):
    """(2n-1)!! = 1*3*5*...*(2n-1); this equals 1 when n = 0."""
    r = 1
    for t in range(1, 2 * n, 2):
        r *= t
    return r


@lru_cache(maxsize=None)
def radial_moment(a, m):
    """
    E[q0^a (1-q0^2)^m] for q0 with density (2/pi) sqrt(1-t^2) on [-1,1].

    By symmetry this is 0 when a is odd. For a = 2n it equals
        B(n+1/2, m+3/2) / B(1/2, 3/2)
      = (2n-1)!! (2m+1)!! / (2^(n+m) (n+m+1)!).
    """
    if a % 2:
        return Fraction(0)
    n = a // 2
    return Fraction(odd_dfact(n) * odd_dfact(m + 1),
                    (1 << (n + m)) * factorial(n + m + 1))


@lru_cache(maxsize=None)
def sphere2_moment(b, c, d):
    """
    E[u1^b u2^c u3^d] for u uniform on S^2.

    This is 0 unless b, c and d are all even. With b=2p, c=2q, d=2r and
    m = p+q+r it equals
        (2p-1)!! (2q-1)!! (2r-1)!! / (3*5*...*(2m+1)).
    """
    if b % 2 or c % 2 or d % 2:
        return Fraction(0)
    p, q, r = b // 2, c // 2, d // 2
    m = p + q + r
    den = 1
    for k in range(m):
        den *= 3 + 2 * k
    return Fraction(odd_dfact(p) * odd_dfact(q) * odd_dfact(r), den)


@lru_cache(maxsize=None)
def haar(e):
    """Haar moment E[q0^a q1^b q2^c q3^d] on S^3."""
    a, b, c, d = e
    ang = sphere2_moment(b, c, d)
    if ang == 0:
        return Fraction(0)
    # The spatial degree b+c+d is even here; |q_spatial|^(b+c+d) = (1-q0^2)^m.
    m = (b + c + d) // 2
    return radial_moment(a, m) * ang


def haar_closed(e):
    """Independent closed form, used only as a cross-check."""
    if any(x % 2 for x in e):
        return Fraction(0)
    n, p, q, r = (x // 2 for x in e)
    m = p + q + r
    return Fraction(odd_dfact(n) * odd_dfact(p) * odd_dfact(q) * odd_dfact(r),
                    (1 << (n + m)) * factorial(n + m + 1))


def self_check_haar(tuples):
    if haar((0, 0, 0, 0)) != 1:
        die("Haar normalization failed: E[1] != 1")
    if haar((2, 0, 0, 0)) != Fraction(1, 4) or haar((0, 2, 0, 0)) != Fraction(1, 4):
        die("Haar second moments are not 1/4")
    if haar((4, 0, 0, 0)) != Fraction(1, 8):
        die("Haar E[q0^4] is not 1/8")
    rng = range(0, 9)
    for e in product(rng, repeat=4):
        h = haar(e)
        if h != haar_closed(e):
            die("Haar radial*angular disagrees with closed form at %r" % (e,))
        if any(x % 2 for x in e) and h != 0:
            die("Haar parity violation at %r" % (e,))
        if h < 0 or h > 1:
            die("Haar moment out of [0,1] at %r" % (e,))
    # On S^3, |q|^2 = 1, so E[(q0^2+q1^2+q2^2+q3^2) m] = E[m] for every monomial m.
    for e in tuples:
        a, b, c, d = e
        s = (haar((a + 2, b, c, d)) + haar((a, b + 2, c, d)) +
             haar((a, b, c + 2, d)) + haar((a, b, c, d + 2)))
        if s != haar(e):
            die("Sphere identity |q|^2=1 failed at %r" % (e,))
    # Uniform on S^2: the moment depends only on the multiset of b, c, d.
    for e in tuples:
        a, b, c, d = e
        if haar((a, b, c, d)) != haar((a, d, b, c)) or \
           haar((a, b, c, d)) != haar((a, c, b, d)):
            die("Spatial permutation symmetry failed at %r" % (e,))


# ---------------------------------------------------------------------------
# Weighted single-chord moments under Haar * exp(s q0) / Z(s)
# ---------------------------------------------------------------------------
class LocalMoments:
    def __init__(self, s):
        self.s = Fraction(s)
        self.cache = {}
        if self.s < 0:
            die("negative s is not supported by the tail argument")
        if self.s > 0:
            if self.s >= KMAX + 2:
                die("tail bound needs s < %d" % (KMAX + 2))
            # w_k = s^k / k!
            w = [Fraction(1)]
            for k in range(1, KMAX + 1):
                w.append(w[-1] * self.s / k)
            self.w = w
            # R = s^65/65! / (1 - s/66), which bounds sum_{k>=65} s^k/k! * |H| (|H| <= 1).
            nxt = w[-1] * self.s / (KMAX + 1)
            self.R = nxt / (1 - self.s / (KMAX + 2))
            if self.R <= 0:
                die("non-positive tail bound")
            zl = self._series((0, 0, 0, 0))
            self.ZL = zl
            self.ZU = zl + self.R
            if self.ZL <= 0:
                die("non-positive Z lower bound")

    def _series(self, e):
        a, b, c, d = e
        tot = Fraction(0)
        w = self.w
        for k in range(KMAX + 1):
            h = haar((a + k, b, c, d))
            if h:
                if h < 0:
                    die("negative contributing Haar term (parity argument broken)")
                tot += w[k] * h
        return tot

    def interval(self, e):
        """Return (lo_int, hi_int) at scale 2^80, rounded outward."""
        r = self.cache.get(e)
        if r is not None:
            return r
        a, b, c, d = e
        if e == (0, 0, 0, 0):
            r = (SCALE, SCALE)                       # exactly 1
        elif b % 2 or c % 2 or d % 2:
            r = (0, 0)                               # spatial odd moment is exactly 0
        elif self.s == 0:
            h = haar(e)
            r = (floor_scaled(h, SCALE), ceil_scaled(h, SCALE))
        else:
            # Every nonzero term s^k/k! * H(a+k,b,c,d) is >= 0, since s > 0 and
            # Haar moments with all-even exponents are positive. So the true
            # numerator lies in [L, L+R], whether a is even or odd.
            L = self._series(e)
            low = L / self.ZU
            high = (L + self.R) / self.ZL
            if high > 1:
                high = Fraction(1)
            if low < 0 or low > high:
                die("bad local interval at s=%s e=%r" % (fstr(self.s), e))
            r = (floor_scaled(low, SCALE), ceil_scaled(high, SCALE))
        if r[0] > r[1] or r[0] < 0:
            die("invalid integer interval at s=%s e=%r" % (fstr(self.s), e))
        self.cache[e] = r
        return r


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------
EXP_RE = re.compile(r"^[0-9]{12}$")


def parse_exact(txt, what, lineno):
    try:
        return Fraction(txt.strip())     # parses decimal strings exactly; no float
    except (ValueError, ZeroDivisionError):
        die("line %d: cannot parse %s %r" % (lineno, what, txt))


def read_features(path):
    with open(path, newline="") as fh:
        rd = csv.reader(fh)
        try:
            header = [h.strip() for h in next(rd)]
        except StopIteration:
            die("features file is empty")
        need = ["state", "exponent", "coef_real", "coef_imag"]
        for n in need:
            if n not in header:
                die("missing column %r in header %r" % (n, header))
        idx = {n: header.index(n) for n in need}
        states = {}
        order = []
        for lineno, row in enumerate(rd, start=2):
            if not row or all(not x.strip() for x in row):
                continue
            if len(row) < len(header):
                die("line %d: too few fields" % lineno)
            st = row[idx["state"]].strip()
            ex = row[idx["exponent"]].strip()        # kept as a string: leading zeros preserved
            if st == "":
                die("line %d: empty state key" % lineno)
            if not EXP_RE.match(ex):
                die("line %d: exponent %r must be exactly 12 digits" % (lineno, ex))
            cr = parse_exact(row[idx["coef_real"]], "coef_real", lineno)
            ci = parse_exact(row[idx["coef_imag"]], "coef_imag", lineno)
            if cr.denominator != 1:
                die("line %d: coef_real %r is not an integer" % (lineno, row[idx["coef_real"]]))
            if ci != 0:
                die("line %d: coef_imag must be zero" % lineno)
            if st not in states:
                states[st] = {}
                order.append(st)
            # Repeated exponents within a state are combined (sparse polynomial).
            states[st][ex] = states[st].get(ex, 0) + int(cr)
    if len(states) != NSTATES:
        die("expected %d distinct states, found %d" % (NSTATES, len(states)))
    if all(re.match(r"^[+-]?[0-9]+$", k) for k in states):
        nums = [int(k) for k in states]
        if len(set(nums)) != len(nums):
            die("state keys collide numerically")
        keys = sorted(states, key=lambda k: int(k))
    else:
        keys = sorted(states)
    polys = []
    for k in keys:
        terms = []
        for ex in sorted(states[k]):
            c = states[k][ex]
            if c == 0:
                continue
            q = tuple(tuple(int(ch) for ch in ex[4 * t:4 * t + 4]) for t in range(NQUAT))
            terms.append((c, q))
        polys.append(terms)
    return keys, polys


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main(argv):
    if len(argv) != 4:
        die("usage: %s features.csv local.csv gram.csv" % argv[0])
    t0 = time.monotonic()
    feat_path, local_path, gram_path = argv[1], argv[2], argv[3]

    tuples = [e for e in product(range(5), repeat=4) if sum(e) <= 4]   # lex order
    if len(tuples) != 70:
        die("internal: expected 70 local exponents")
    self_check_haar(tuples)

    keys, polys = read_features(feat_path)

    locs = [LocalMoments(s) for s in S_VALUES]

    # Local table
    nloc = 0
    with open(local_path, "w", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["s", "exponent", "lo_int", "hi_int"])
        for s, lm in zip(S_VALUES, locs):
            for e in tuples:
                lo, hi = lm.interval(e)
                if e == (0, 0, 0, 0) and (lo, hi) != (SCALE, SCALE):
                    die("zero exponent is not exactly 1")
                wr.writerow([fstr(s), "".join(str(x) for x in e), lo, hi])
                nloc += 1
    if nloc != EXPECTED_LOCAL:
        die("local table has %d rows, expected %d" % (nloc, EXPECTED_LOCAL))

    # Gram entries
    ngram = 0
    n = len(keys)
    with open(gram_path, "w", newline="") as fh:
        wr = csv.writer(fh, lineterminator="\n")
        wr.writerow(["s", "i", "j", "lo", "hi"])
        for s, lm in zip(S_VALUES, locs):
            interval = lm.interval
            pcache = {}
            for i in range(n):
                Ti = polys[i]
                for j in range(i, n):
                    Tj = polys[j]
                    lo_sum = 0
                    hi_sum = 0
                    for ca, qa in Ti:
                        for cb, qb in Tj:
                            c = ca * cb
                            key = (qa, qb)
                            pr = pcache.get(key)
                            if pr is None:
                                plo = 1
                                phi = 1
                                for t in range(NQUAT):
                                    ea, eb = qa[t], qb[t]
                                    e = (ea[0] + eb[0], ea[1] + eb[1],
                                         ea[2] + eb[2], ea[3] + eb[3])
                                    l, h = interval(e)
                                    plo *= l
                                    phi *= h
                                pr = (plo, phi)
                                pcache[key] = pr
                            if c >= 0:
                                lo_sum += c * pr[0]
                                hi_sum += c * pr[1]
                            else:
                                lo_sum += c * pr[1]
                                hi_sum += c * pr[0]
                    if lo_sum > hi_sum:
                        die("inverted Gram interval")
                    wr.writerow([fstr(s), keys[i], keys[j],
                                 fstr(Fraction(lo_sum, GRAM_DEN)),
                                 fstr(Fraction(hi_sum, GRAM_DEN))])
                    ngram += 1
    if ngram != EXPECTED_GRAM:
        die("gram has %d rows, expected %d" % (ngram, EXPECTED_GRAM))

    sys.stderr.write("ok: %d local rows, %d gram rows, %.2fs\n"
                     % (nloc, ngram, time.monotonic() - t0))


if __name__ == "__main__":
    main(sys.argv)

#!/usr/bin/env python3
"""Independent exact-rational evaluator for the sharp two-period purity envelope.

Usage:  python3 envelope_eval.py RECORDS_FILE

Input: whitespace-separated records  CASE PERIOD SECTOR INTEGER
       CASE in {A,B,C,Z}, PERIOD in {1,2,3,4,8}, SECTOR in 0..7,
       exactly 160 distinct keys; zero moments allowed only in case Z.

Output (stdout only, nothing else):
       ENV CASE s EPS MASK DIGITS          for CASE A,B,C,Z; s 1,2,3;
                                           EPS 0,1/10000,1/1000,1/100,1/20; MASK 0..8
       ENV S 3 0 0 DIGITS                  exact abstract two-eigenvalue control (1, 8/25)

DIGITS = floor(10^12 * lower endpoint). The envelope is a bound evaluated at
deliberately adverse endpoints; it is not a confidence bound on the true purity.

All arithmetic is exact (fractions.Fraction / int). No floating point is used.
Period-8 rows are validated as keys but never enter the envelope.
On any validation or interval-consistency failure the script writes an error to
stderr, writes nothing to stdout, and exits with status 2.
"""

import math
import re
import sys
from fractions import Fraction

CASES = ("A", "B", "C", "Z")
PERIODS = (1, 2, 3, 4, 8)
SECTORS = tuple(range(8))
EXPECTED_RECORDS = len(CASES) * len(PERIODS) * len(SECTORS)  # 160
ZERO_ALLOWED_CASES = ("Z",)

TARGET_T = 4
SOURCES = (1, 2, 3)
EPSILONS = (
    Fraction(0),
    Fraction(1, 10000),
    Fraction(1, 1000),
    Fraction(1, 100),
    Fraction(1, 20),
)
MASKS = tuple(range(9))  # 0 scalar, 1..7 cut masks, 8 full split
ENVELOPE_PERIODS = (1, 2, 3, 4)  # period 8 is deliberately excluded

BISECTION_STEPS = 96  # "96 or more"
SCALE = 10 ** 12
MAX_WIDTH = Fraction(1, 10 ** 14)  # interval must be strictly shorter than 1e-14

CONTROL_SPECTRUM = (Fraction(1), Fraction(8, 25))
CONTROL_S = 3
CONTROL_EPS = Fraction(0)
CONTROL_MASK = 0

_INT_RE = re.compile(r"[+-]?[0-9]+", re.ASCII)


class CertificateError(Exception):
    pass


def fail(message):
    raise CertificateError(message)


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------

def parse_int(token, where, field):
    if _INT_RE.fullmatch(token) is None:
        fail("%s: %s %r is not an integer" % (where, field, token))
    return int(token)


def parse_input(path):
    try:
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
    except (OSError, UnicodeDecodeError) as exc:
        fail("cannot read input %r: %s" % (path, exc))

    tokens = text.split()
    if len(tokens) % 4 != 0:
        fail("token count %d is not a multiple of 4 (CASE PERIOD SECTOR INTEGER)"
             % len(tokens))
    nrec = len(tokens) // 4
    if nrec != EXPECTED_RECORDS:
        fail("expected %d records, found %d" % (EXPECTED_RECORDS, nrec))

    table = {}
    for i in range(nrec):
        case, ptok, stok, vtok = tokens[4 * i: 4 * i + 4]
        where = "record %d (%s %s %s %s)" % (i + 1, case, ptok, stok, vtok)
        if case not in CASES:
            fail("%s: unknown CASE %r" % (where, case))
        period = parse_int(ptok, where, "PERIOD")
        if period not in PERIODS:
            fail("%s: PERIOD %d not in %s" % (where, period, PERIODS))
        sector = parse_int(stok, where, "SECTOR")
        if sector not in SECTORS:
            fail("%s: SECTOR %d not in 0..7" % (where, sector))
        value = parse_int(vtok, where, "INTEGER")
        if value < 0:
            fail("%s: negative moment %d" % (where, value))
        if value == 0 and case not in ZERO_ALLOWED_CASES:
            fail("%s: zero moment is allowed only in case Z" % where)
        key = (case, period, sector)
        if key in table:
            fail("%s: duplicate key %s" % (where, key))
        table[key] = value

    missing = [(c, p, e) for c in CASES for p in PERIODS for e in SECTORS
               if (c, p, e) not in table]
    if missing:
        fail("missing keys: %s" % missing[:10])
    if len(table) != EXPECTED_RECORDS:
        fail("internal: key count %d != %d" % (len(table), EXPECTED_RECORDS))
    return table


# --------------------------------------------------------------------------
# Exact helpers
# --------------------------------------------------------------------------

def sign(x):
    return (x > 0) - (x < 0)


def iroot_floor(n, d):
    """Largest integer x >= 0 with x**d <= n (n >= 0 integer, d >= 1)."""
    if d < 1 or n < 0:
        fail("iroot_floor: bad arguments n=%d d=%d" % (n, d))
    if n < 2:
        return n
    hi = 1
    while hi ** d <= n:
        hi <<= 1
    lo = hi >> 1  # lo**d <= n < hi**d
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** d <= n:
            lo = mid
        else:
            hi = mid
    return lo


def solve_k(Y, d):
    """Unique positive integer k with k^d * Y <= 1 < (k+1)^d * Y."""
    inv = 1 / Y
    n = inv.numerator // inv.denominator  # floor(1/Y); k^d <= 1/Y  iff  k^d <= floor(1/Y)
    k = iroot_floor(n, d)
    if k < 1:
        fail("no positive k for Y=%s" % Y)
    if not (Fraction(k) ** d * Y <= 1 < Fraction(k + 1) ** d * Y):
        fail("k=%d fails its defining inequality for Y=%s" % (k, Y))
    return k


def residual(r, Y, k, s, t):
    """F(r) = (k + r^t)^s - Y (k + r^s)^t, exact Fraction."""
    return (k + r ** t) ** s - Y * (k + r ** s) ** t


def residual_sign_dyadic(m, n, k, s, t, P, Q):
    """sign F(m / 2^n) with Y = P/Q, computed in pure integers.

    Q * D^(st) * F(m/D) = Q (k D^t + m^t)^s - P (k D^s + m^s)^t,  D = 2^n,
    and Q * D^(st) > 0, so the signs agree.
    """
    D = 1 << n
    lhs = Q * (k * D ** t + m ** t) ** s
    rhs = P * (k * D ** s + m ** s) ** t
    return sign(lhs - rhs)


def solve_r(Y, k, s, t, steps):
    """Enclose the root r in [0,1] of (k+r^t)^s = Y (k+r^s)^t by dyadic bisection.

    Invariant: F(lo) >= 0 > F(hi).  Returns (r_lo, r_hi, exact).
    """
    P, Q = Y.numerator, Y.denominator
    f0 = residual_sign_dyadic(0, 0, k, s, t, P, Q)
    f1 = residual_sign_dyadic(1, 0, k, s, t, P, Q)
    if f0 < 0:
        fail("F(0) < 0 for Y=%s k=%d s=%d t=%d" % (Y, k, s, t))
    if f1 >= 0:
        fail("F(1) >= 0 for Y=%s k=%d s=%d t=%d" % (Y, k, s, t))
    if f0 == 0:
        return Fraction(0), Fraction(0), True  # endpoint r = 0 is the exact root

    lo, hi, n = 0, 1, 0
    for _ in range(steps):
        lo <<= 1
        hi <<= 1
        n += 1
        mid = lo + 1
        sg = residual_sign_dyadic(mid, n, k, s, t, P, Q)
        if sg == 0:
            r = Fraction(mid, 1 << n)
            return r, r, True
        if sg > 0:
            lo = mid
        else:
            hi = mid
    if hi - lo != 1:
        fail("internal: bisection bracket width corrupted")
    return Fraction(lo, 1 << n), Fraction(hi, 1 << n), False


def verify_root_enclosure(r_lo, r_hi, exact, Y, k, s, t, steps):
    """Independent Fraction re-check of the integer bisection."""
    if not (0 <= r_lo <= r_hi <= 1):
        fail("root enclosure out of order: [%s, %s]" % (r_lo, r_hi))
    f_lo = residual(r_lo, Y, k, s, t)
    f_hi = residual(r_hi, Y, k, s, t)
    if exact:
        if r_lo != r_hi or f_lo != 0:
            fail("claimed exact root %s has residual %s" % (r_lo, f_lo))
        return
    if not (f_lo > 0 and f_hi < 0):
        fail("root enclosure lost sign change: F(%s)=%s, F(%s)=%s"
             % (r_lo, f_lo, r_hi, f_hi))
    if r_hi - r_lo != Fraction(1, 1 << steps):
        fail("root enclosure width %s is not 2^-%d" % (r_hi - r_lo, steps))


def two_level_purity(r, k, t):
    """g(r) = (k + r^(2t)) / (k + r^t)^2, decreasing in r on [0,1]."""
    x = r ** t
    return (k + x * x) / (k + x) ** 2


def group_labels(mask, nsec):
    if mask == 0:
        return [0] * nsec
    if mask == 8:
        return list(range(nsec))
    if not (1 <= mask <= 7):
        fail("bad mask %d" % mask)
    return [bin(e & mask).count("1") & 1 for e in range(nsec)]


# --------------------------------------------------------------------------
# Envelope
# --------------------------------------------------------------------------

def envelope(moments_s, moments_t, s, t, eps, mask):
    nsec = len(moments_s)
    if len(moments_t) != nsec or nsec == 0:
        fail("moment vectors have inconsistent length")
    if eps < 0:
        fail("negative eps %s" % eps)
    labels = group_labels(mask, nsec)
    keys = sorted(set(labels))
    one_plus = 1 + eps

    A, B = [], []
    for g in keys:
        a = Fraction(0)
        b = Fraction(0)
        for e in range(nsec):
            if labels[e] == g:
                a += moments_s[e]
                b += moments_t[e]
        if a < 0 or b < 0:
            fail("negative group trace (mask %d group %d)" % (mask, g))
        A.append(a)
        B.append(b)

    A_up = [a * one_plus for a in A]
    B_lo = [b / one_plus for b in B]
    B_up = [b * one_plus for b in B]
    for i in range(len(keys)):
        if not (B_lo[i] <= B[i] <= B_up[i]) or not (A[i] <= A_up[i]):
            fail("trace enclosure inconsistent (mask %d group %d)" % (mask, keys[i]))
    total_B_up = sum(B_up, Fraction(0))

    lower = Fraction(0)
    upper = Fraction(0)
    p_sum = Fraction(0)
    exact = True
    details = []
    for i, g in enumerate(keys):
        if B_lo[i] == 0:
            details.append(None)  # zero B_lower contributes exactly zero
            continue
        if A_up[i] <= 0:
            fail("group %d (mask %d): positive target trace with zero source trace"
                 % (g, mask))
        Y = B_lo[i] ** s / A_up[i] ** t
        if not (0 < Y <= 1):
            fail("group %d (mask %d, s=%d, eps=%s): Y=%s outside (0,1]"
                 % (g, mask, s, eps, Y))
        k = solve_k(Y, t - s)
        r_lo, r_hi, ex = solve_r(Y, k, s, t, BISECTION_STEPS)
        verify_root_enclosure(r_lo, r_hi, ex, Y, k, s, t, BISECTION_STEPS)

        g_lower = two_level_purity(r_hi, k, t)
        g_upper = two_level_purity(r_lo, k, t)
        if not (Fraction(1, k + 1) <= g_lower <= g_upper <= 1):
            fail("purity enclosure inconsistent: [%s, %s] k=%d" % (g_lower, g_upper, k))

        denom = B_lo[i] + (total_B_up - B_up[i])
        p_lower = B_lo[i] / denom
        if not (0 < p_lower <= 1):
            fail("p_lower=%s outside (0,1]" % p_lower)
        p_sum += p_lower

        w = p_lower * p_lower
        lower += w * g_lower
        upper += w * g_upper
        exact = exact and ex
        details.append({"Y": Y, "k": k, "r_lo": r_lo, "r_hi": r_hi, "exact": ex,
                        "p_lower": p_lower, "g_lower": g_lower, "g_upper": g_upper})

    if p_sum > 1:
        fail("sum of p_lower %s exceeds 1" % p_sum)
    if not (0 <= lower <= upper <= 1):
        fail("envelope interval inconsistent: [%s, %s]" % (lower, upper))
    if exact and lower != upper:
        fail("exact envelope has nondegenerate interval")
    return {"lower": lower, "upper": upper, "exact": exact, "groups": details}


def render_digits(lower, upper, exact, label):
    width = upper - lower
    if width < 0:
        fail("%s: inverted interval" % label)
    if not (width < MAX_WIDTH):
        fail("%s: interval width %s is not shorter than 1e-14" % (label, width))
    value = upper if exact else lower  # exact => lower == upper
    return math.floor(value * SCALE)


# --------------------------------------------------------------------------
# Control S: abstract two-eigenvalue spectrum (1, 8/25)
# --------------------------------------------------------------------------

def control_row():
    s, t = CONTROL_S, TARGET_T
    spectrum = CONTROL_SPECTRUM

    def moment(p):
        return sum((lam ** p for lam in spectrum), Fraction(0))

    env = envelope([moment(s)], [moment(t)], s, t, CONTROL_EPS, CONTROL_MASK)
    label = "control S"

    top = max(spectrum)
    if top <= 0:
        fail("%s: nonpositive top eigenvalue" % label)
    k_exact = sum(1 for lam in spectrum if lam == top)
    rest = [lam / top for lam in spectrum if lam != top]
    if len(rest) != 1:
        fail("%s: not a two-level spectrum" % label)
    r_exact = rest[0]

    grp = env["groups"][0]
    if grp is None:
        fail("%s: unexpected zero group" % label)
    if grp["k"] != k_exact:
        fail("%s: solver k=%d, analytic k=%d" % (label, grp["k"], k_exact))
    if residual(r_exact, grp["Y"], k_exact, s, t) != 0:
        fail("%s: analytic root %s does not satisfy the moment equation" % (label, r_exact))
    if not (grp["r_lo"] <= r_exact <= grp["r_hi"]):
        fail("%s: analytic root %s outside enclosure [%s, %s]"
             % (label, r_exact, grp["r_lo"], grp["r_hi"]))
    if grp["p_lower"] != 1:
        fail("%s: single scalar group must have p_lower = 1" % label)

    exact_value = two_level_purity(r_exact, k_exact, t)
    if not (env["lower"] <= exact_value <= env["upper"]):
        fail("%s: exact value outside numerical enclosure" % label)
    # Enclosure must still meet the width rule; the emitted digits come from the
    # analytically exact value, which may sit exactly on a 12-digit boundary.
    render_digits(env["lower"], env["upper"], env["exact"], label)
    digits = math.floor(exact_value * SCALE)
    return "ENV S %d %s %d %d" % (s, CONTROL_EPS, CONTROL_MASK, digits)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def run(path):
    table = parse_input(path)
    out = []
    for case in CASES:
        mom = {p: [Fraction(table[(case, p, e)]) for e in SECTORS]
               for p in ENVELOPE_PERIODS}
        for s in SOURCES:
            for eps in EPSILONS:
                for mask in MASKS:
                    env = envelope(mom[s], mom[TARGET_T], s, TARGET_T, eps, mask)
                    label = "case %s s=%d eps=%s mask=%d" % (case, s, eps, mask)
                    digits = render_digits(env["lower"], env["upper"], env["exact"], label)
                    out.append("ENV %s %d %s %d %d" % (case, s, eps, mask, digits))
    expected_rows = len(CASES) * len(SOURCES) * len(EPSILONS) * len(MASKS)
    if len(out) != expected_rows:
        fail("internal: produced %d rows, expected %d" % (len(out), expected_rows))
    out.append(control_row())
    return out


def main(argv):
    if len(argv) != 2:
        sys.stderr.write("usage: %s RECORDS_FILE\n" % (argv[0] if argv else "envelope_eval.py"))
        return 2
    try:
        rows = run(argv[1])
    except CertificateError as exc:
        sys.stderr.write("ERROR: %s\n" % exc)
        return 2
    sys.stdout.write("\n".join(rows) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

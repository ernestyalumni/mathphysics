#!/usr/bin/env python3
"""YM-R445 independent exact rational reducer (design frozen at fca971cc).

Directed enclosure of the full-spin purity  Pi = Tr T^4 / (Tr T^2)^2  for the
collapsed (1,1,2) two-site SU(2) transfer T = D^{1/2} e^{sM} D^{1/2}, from the
sealed exact R441 Gram / first / second magnetic moment records.

usage:  python3 -I r445_reduce_opus.py MOMENTS
stdout  registered rows (trace ..., purity ...), 12 decimals, rounded outward
stderr  seal, conventions, controls (s=0 trace, hand leakage), predictions, timing
exit    0 all controls passed; 1 abort (input or precondition), no rows emitted;
        3 rows emitted but a registered control failed (see stderr)

Only int and Fraction arithmetic is used. Irrational inputs (Bessel ratios,
exponentials, square roots, thresholds) enter as rational endpoints rounded
outward. Frozen interval scale: ROUND, SERIES_TERMS, DIGITS below.
"""

import argparse
import hashlib
import itertools
import re
import sys
import time
from dataclasses import dataclass
from fractions import Fraction as F
from math import factorial, isqrt, lcm

SEAL = "699a068f4834a5b2d6c8cd08d52febeacd2d4d94096492b45a4645a30ec324b5"
T_GRID = (("0.15", F(3, 20)), ("0.18", F(9, 50)), ("0.24", F(6, 25)),
          ("2.3898", F(23898, 10000)))
S_GRID = (("0", F(0)), ("0.002", F(1, 500)), ("0.005", F(1, 200)),
          ("0.01", F(1, 100)))
MOMENTS = (2, 4)
K_CAP = 8            # retained electric cap; first omitted twice-spin is 9
FACES = 6            # ||M|| <= 6: six faces, each |Tr U_p| / 2 <= 1
ROUND = 10 ** 40     # outward grid for special-function endpoints
SERIES_TERMS = 40
DIGITS = 12
LINKS = ("X0", "Y0", "Z0", "X1", "Y1", "Z1")
CATALAN = (1, 1, 2, 5)
EXPECTED_DIMS = {(0, 0, 0): 7, (1, 0, 0): 6, (0, 1, 0): 6, (1, 1, 0): 6,
                 (0, 0, 1): 34, (1, 0, 1): 24, (0, 1, 1): 24, (1, 1, 1): 18}
THRESHOLDS = (("1/45", F(-1, 45)), ("1/80", F(-1, 80)))
PREDICTION = {"0.15": ("pass", "pass"), "0.18": ("pass", "exclude"),
              "0.24": ("exclude", "exclude"), "2.3898": ("exclude", "exclude")}


class Abort(Exception):
    """Input or precondition failure: no measurement rows are emitted."""


def log(*parts):
    print(*parts, file=sys.stderr, flush=True)


# ------------------------------------------------------------ outward rationals

def round_down(x):
    return F(x.numerator * ROUND // x.denominator, ROUND)


def round_up(x):
    return F(-((-x.numerator) * ROUND // x.denominator), ROUND)


def directed(x, upward):
    """Decimal string with DIGITS places, rounded down (or up if upward)."""
    scale = 10 ** DIGITS
    num = x.numerator * scale
    q = -((-num) // x.denominator) if upward else num // x.denominator
    sign = "-" if q < 0 else ""
    q = abs(q)
    return f"{sign}{q // scale}.{q % scale:0{DIGITS}d}"


def exp_enclosure(x):
    """[lo, hi] containing e^x for rational |x| <= 1."""
    if x < 0:
        lo, hi = exp_enclosure(-x)
        return round_down(1 / hi), round_up(1 / lo)
    if x > 1:
        raise Abort(f"exp_enclosure argument {x} outside [-1, 1]")
    term, total = F(1), F(0)
    for k in range(SERIES_TERMS):
        total += term
        term = term * x / (k + 1)
    # term = x^N/N!; later terms have ratio <= x/(N+1) < 1.
    tail = term / (1 - x / (SERIES_TERMS + 1))
    return round_down(total), round_up(total + tail)


def bessel_i_enclosure(nu, t):
    """[lo, hi] containing I_nu(t), t > 0, from the positive power series."""
    half = t / 2
    x = half * half
    term = half ** nu / factorial(nu)
    total = F(0)
    for k in range(SERIES_TERMS):
        total += term
        term = term * x / ((k + 1) * (k + 1 + nu))
    # term is the k = N term; ratios of later terms decrease from this one.
    ratio = x / ((SERIES_TERMS + 1) * (SERIES_TERMS + 1 + nu))
    if ratio >= 1:
        raise Abort("Bessel series tail ratio not below one")
    return total, total + term / (1 - ratio)


def wilson_enclosures(t):
    """[lo, hi] for a_i(t) = I_{i+1}(t)/I_1(t), twice-spin i = 0..K_CAP."""
    i1_lo, i1_hi = bessel_i_enclosure(1, t)
    out = [(F(1), F(1))]
    for i in range(1, K_CAP + 1):
        lo, hi = bessel_i_enclosure(i + 1, t)
        a_lo, a_hi = round_down(lo / i1_hi), round_up(hi / i1_lo)
        cap = (t / 2) ** i / factorial(i + 1)
        if not (0 < a_lo <= a_hi and a_lo <= cap):
            raise Abort(f"inconsistent enclosure of a_{i}({t})")
        out.append((a_lo, a_hi))
    return out


def sqrt_up(x):
    """Rational upper bound of sqrt(x) for rational x >= 0."""
    if x < 0:
        raise Abort("square root of a negative bound")
    n, d = x.numerator, x.denominator
    return F(isqrt(n * d * ROUND * ROUND) + 1, d * ROUND)


# ------------------------------------------------------------ electric traces

def triangle_count(u, v, b, c):
    """sum over w in b (x) c of N_uv^w (twice-spins; triangle and parity)."""
    return sum(1 for w in range(abs(b - c), b + c + 1, 2)
               if abs(u - v) <= w <= u + v and (u + v + w) % 2 == 0)


def site_multiplicity_table(kmax):
    """m(h,k;b,c): invariants at a site with self-loops h, k and z legs b, c."""
    table = {}
    for h, k, b, c in itertools.product(range(kmax + 1), repeat=4):
        if (b + c) % 2:
            continue
        table[h, k, b, c] = sum(triangle_count(u, v, b, c)
                                for u in range(0, 2 * h + 1, 2)
                                for v in range(0, 2 * k + 1, 2))
    return table


def electric_trace(powers, cap, mult):
    """Z_{D,n}^{(cap)}, where powers[i] = a_i^n (a positive polynomial)."""
    total = F(0)
    for b in range(cap + 1):
        for c in range(cap + 1):
            if (b + c) % 2:
                continue
            site = sum(powers[h] * powers[k] * mult[h, k, b, c]
                       for h in range(cap + 1) for k in range(cap + 1))
            total += powers[b] * powers[c] * site * site
    return total


def tail_fraction_upper(t, n):
    """tau >= 6 sum_{i>K} (i+1)^2 a_i^n, with a_i <= (t/2)^i/(i+1)!."""
    half = t / 2
    first = K_CAP + 1

    def bound(i):
        return (i + 1) ** 2 * (half ** i / factorial(i + 1)) ** n

    # bound(i+1)/bound(i) = ((i+2)/(i+1))^2 (half/(i+2))^n, decreasing in i.
    ratio = F(first + 2, first + 1) ** 2 * (half / (first + 2)) ** n
    if ratio >= 1:
        raise Abort("electric tail ratio not below one")
    tau = 6 * bound(first) / (1 - ratio)
    if tau >= 1:
        raise Abort("electric tail fraction not below one")
    return tau


# ------------------------------------------------------------ retained tags

def retained_weights(x0_is_low_bit):
    """Sector (x, y, z) -> electric weight |S| of each basis row, in order of
    ascending support mask, with Catalan multiplicity at each site."""
    sectors = {}
    for mask in range(64):
        bit = {}
        for j, name in enumerate(LINKS):
            shift = j if x0_is_low_bit else 5 - j
            bit[name] = (mask >> shift) & 1
        # Self-loops count at both ends; both z bonds touch both sites.
        legs0 = 2 * bit["X0"] + 2 * bit["Y0"] + bit["Z0"] + bit["Z1"]
        legs1 = 2 * bit["X1"] + 2 * bit["Y1"] + bit["Z0"] + bit["Z1"]
        if legs0 % 2 or legs1 % 2:
            continue
        mult = CATALAN[legs0 // 2] * CATALAN[legs1 // 2]
        key = (bit["X0"] ^ bit["X1"], bit["Y0"] ^ bit["Y1"], bit["Z1"])
        sectors.setdefault(key, []).extend([sum(bit.values())] * mult)
    return sectors


def check_retained_polynomials(mult):
    """K=1: m-formula = hand polynomial = Catalan tags (degree 6, 8 points)."""
    tags = retained_weights(True)
    dims = {k: len(v) for k, v in tags.items()}
    if dims != EXPECTED_DIMS:
        raise Abort(f"retained sector dimensions {dims}")
    for xi in range(8):
        x = F(xi)
        by_formula = electric_trace([F(1), x], 1, mult)
        by_hand = (1 + 2 * x + 2 * x ** 2) ** 2 + x ** 2 * (1 + 4 * x + 5 * x ** 2) ** 2
        by_tags = sum(x ** w for ws in tags.values() for w in ws)
        if not by_formula == by_hand == by_tags:
            raise Abort(f"K=1 retained polynomial mismatch at x={x}")
    log("control K=1 retained polynomial: m-formula = hand = Catalan tags: ok;",
        "dims", sorted(dims.items()), "total", sum(dims.values()))


# ------------------------------------------------------------ input

def parse_int(tok, where):
    if not re.fullmatch(r"0|[1-9][0-9]*", tok):
        raise Abort(f"{where}: bad integer {tok!r}")
    return int(tok)


def parse_value(tok, where):
    try:
        v = F(tok)
    except (ValueError, ZeroDivisionError):
        raise Abort(f"{where}: bad fraction {tok!r}") from None
    if str(v) != tok:
        raise Abort(f"{where}: non-canonical fraction {tok!r}")
    return v


def parse_kind(tok, where):
    m = re.fullmatch(r"[CcMm]?([012])", tok)
    if m:
        return int(m.group(1))
    if tok.lower() in ("g", "gram"):
        return 0
    raise Abort(f"{where}: unknown matrix kind {tok!r}")


def read_moments(path):
    with open(path, "rb") as fh:
        raw = fh.read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != SEAL:
        raise Abort(f"seal mismatch: sha256 {digest}")
    log(f"seal ok: sha256 {digest}")
    counts, cells, seen = {}, {}, set()
    for lineno, line in enumerate(raw.decode("utf-8").splitlines(), 1):
        fields = line.split()
        where = f"line {lineno}"
        if not fields or fields[0].startswith("#"):
            continue
        if fields[0] == "rank" and len(fields) == 3:
            if fields[1] in counts:
                raise Abort(f"{where}: duplicate rank row")
            counts[fields[1]] = parse_int(fields[2], where)
        elif fields[0] == "entry" and len(fields) == 6:
            kind = parse_kind(fields[1], where)
            sec = fields[2]
            r, c = parse_int(fields[3], where), parse_int(fields[4], where)
            v = parse_value(fields[5], where)
            if (kind, sec, r, c) in seen:
                raise Abort(f"{where}: duplicate entry")
            seen.add((kind, sec, r, c))
            key = (kind, sec, min(r, c), max(r, c))
            if key in cells and cells[key] != v:
                raise Abort(f"{where}: asymmetric entry")
            cells[key] = v
        else:
            raise Abort(f"{where}: unrecognized row {line!r}")
    if len(counts) != 8:
        raise Abort(f"expected 8 rank rows, found {len(counts)}")
    if not cells:
        raise Abort("no entries")
    base = min(key[2] for key in cells)
    if base not in (0, 1):
        raise Abort(f"index base {base}")
    mats = {sec: [[[None] * n for _ in range(n)] for _ in range(3)]
            for sec, n in counts.items()}
    for (kind, sec, r, c), v in cells.items():
        if sec not in counts:
            raise Abort(f"entry for unknown sector {sec!r}")
        i, j = r - base, c - base
        if not 0 <= i <= j < counts[sec]:
            raise Abort(f"entry index out of range in sector {sec!r}")
        mats[sec][kind][i][j] = v
        mats[sec][kind][j][i] = v
    for sec, triple in mats.items():
        if any(v is None for A in triple for row in A for v in row):
            raise Abort(f"incomplete upper triangle in sector {sec!r}")
    log(f"input: 8 sectors, counts {sorted(counts.items())}, "
        f"{len(cells)} distinct upper cells, index base {base}, symmetric")
    return counts, mats


def sector_code(token):
    named = {k.lower(): int(v)
             for k, v in re.findall(r"([xyzXYZ])\s*[=:_]?\s*([01])", token)}
    if set(named) == {"x", "y", "z"}:
        return "named", (named["x"], named["y"], named["z"])
    if re.fullmatch(r"[0-7]", token):
        v = int(token)
        return "bits", (v & 1, (v >> 1) & 1, (v >> 2) & 1)
    if re.fullmatch(r"[01]{3}", token):
        return "bits", tuple(int(ch) for ch in token)
    raise Abort(f"cannot read sector token {token!r}")


def commutes_with_gram(weights, mats):
    for tok, ws in weights.items():
        G = mats[tok][0]
        n = len(ws)
        for i in range(n):
            for j in range(n):
                if ws[i] != ws[j] and G[i][j] != 0:
                    return False
    return True


def resolve_weights(counts, mats):
    """Fix the sector-label and mask-bit conventions by the counts and by the
    exact commutation of D_0 with G; abort unless one weight assignment survives."""
    codes = {tok: sector_code(tok) for tok in counts}
    styles = {style for style, _ in codes.values()}
    if len(styles) != 1:
        raise Abort("mixed sector token styles")
    perms = [(0, 1, 2)] if styles == {"named"} else list(itertools.permutations(range(3)))
    survivors = {}
    for x0_low in (True, False):
        tags = retained_weights(x0_low)
        for perm in perms:
            assign = {tok: tuple(bits[p] for p in perm) for tok, (_, bits) in codes.items()}
            if sorted(assign.values()) != sorted(tags):
                continue
            if any(counts[tok] != len(tags[sec]) for tok, sec in assign.items()):
                continue
            weights = {tok: tuple(tags[sec]) for tok, sec in assign.items()}
            if not commutes_with_gram(weights, mats):
                continue
            key = tuple(sorted(weights.items()))
            survivors.setdefault(key, []).append((x0_low, perm, assign))
    if len(survivors) != 1:
        raise Abort(f"electric tagging not unique: {len(survivors)} candidate assignments")
    (key, conventions), = survivors.items()
    for x0_low, perm, assign in conventions:
        log(f"tagging: X0 {'low' if x0_low else 'high'} bit, token bit roles {perm}, "
            f"sectors {sorted(assign.items())}; D_0 commutes with G exactly")
    return dict(key)


# ------------------------------------------------------------ exact linear algebra

def matmul(A, B):
    cols = list(zip(*B))
    return [[sum((x * y for x, y in zip(row, col)), F(0)) for col in cols] for row in A]


def int_matmul(A, B):
    cols = list(zip(*B))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in A]


def transpose(A):
    return [list(col) for col in zip(*A)]


def add(A, B):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(A, B)]


def trace(A):
    return sum((A[i][i] for i in range(len(A))), F(0))


def hs2(A):
    return sum((v * v for row in A for v in row), F(0))


def positive_definite(A):
    """Symmetric A > 0 iff all pivots of elimination without pivoting are > 0."""
    M = [list(row) for row in A]
    n = len(M)
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / p
            if f:
                for j in range(k, n):
                    M[i][j] -= f * M[k][j]
    return True


def inverse(A):
    n = len(A)
    M = [list(row) + [F(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            raise Abort("singular Gram matrix")
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        M[col] = [v / p for v in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [row[n:] for row in M]


def integer_matrix(A):
    den = 1
    for row in A:
        for v in row:
            den = lcm(den, v.denominator)
    return [[v.numerator * (den // v.denominator) for v in row] for row in A], den


@dataclass
class Sector:
    token: str
    weights: tuple
    gram: list
    first: list
    second: list
    l_diag: list
    n1: list
    d1: int
    n2: list
    d2: int


def prepare_sector(token, G, C1, C2, weights):
    n = len(G)
    if not positive_definite(G):
        raise Abort(f"Gram matrix of sector {token!r} not positive definite")
    Ginv = inverse(G)
    ident = [[F(int(i == j)) for j in range(n)] for i in range(n)]
    if matmul(G, Ginv) != ident:
        raise Abort(f"exact inverse check failed in sector {token!r}")
    A1, A2 = matmul(Ginv, C1), matmul(Ginv, C2)
    # Coordinate representative of P M Q M P: L = G^-1 C2 - (G^-1 C1)^2.
    l_diag = [A2[i][i] - sum((A1[i][j] * A1[j][i] for j in range(n)), F(0))
              for i in range(n)]
    n1, d1 = integer_matrix(A1)
    n2, d2 = integer_matrix(A2)
    return Sector(token, tuple(weights), G, C1, C2, l_diag, n1, d1, n2, d2)


def sector_traces(sec, s, a):
    """Exact (Tr Y^2, Tr Y^4), Y = D_0(a) G^-1 W_2 = D_0(a)(I + s A1 + s^2 A2/2)."""
    p, q = s.numerator, s.denominator
    al, be = a.numerator, a.denominator
    n, ws = len(sec.weights), sec.weights
    wmax = max(ws)
    dx = 2 * q * q * sec.d1 * sec.d2
    c1, c2 = 2 * p * q * sec.d2, p * p * sec.d1
    Y = []
    for i in range(n):
        di = al ** ws[i] * be ** (wmax - ws[i])
        Y.append([di * (c1 * sec.n1[i][j] + c2 * sec.n2[i][j] + (dx if i == j else 0))
                  for j in range(n)])
    den = dx * be ** wmax
    tr2 = sum(Y[i][j] * Y[j][i] for i in range(n) for j in range(n))
    Y2 = int_matmul(Y, Y)
    tr4 = sum(Y2[i][j] * Y2[j][i] for i in range(n) for j in range(n))
    return F(tr2, den ** 2), F(tr4, den ** 4)


def total_traces(sectors, s, a):
    out = {2: F(0), 4: F(0)}
    for sec in sectors:
        tr2, tr4 = sector_traces(sec, s, a)
        out[2] += tr2
        out[4] += tr4
    return out


def check_magnetic_quadratic(sectors):
    for sec in sectors:
        for s_tok, s in S_GRID:
            W2 = [[g + s * c1 + s * s / 2 * c2 for g, c1, c2 in zip(rg, r1, r2)]
                  for rg, r1, r2 in zip(sec.gram, sec.first, sec.second)]
            if not positive_definite(W2):
                raise Abort(f"W_2 not positive definite: sector {sec.token!r}, s={s_tok}")
    log("check: G and W_2 positive definite exactly in all sectors at all s")


def omitted_variance_by_weight(sectors):
    totals = {}
    for sec in sectors:
        per = {}
        for w, v in zip(sec.weights, sec.l_diag):
            per[w] = per.get(w, F(0)) + v
        for w, v in per.items():
            if v < 0:
                raise Abort(f"negative omitted variance: sector {sec.token!r}, degree {w}")
            totals[w] = totals.get(w, F(0)) + v
    if any(v < 0 for v in totals.values()) or not any(v > 0 for v in totals.values()):
        raise Abort("omitted magnetic variance totals fail positivity")
    log("check omitted magnetic variance by electric degree (all >= 0, one > 0):",
        ", ".join(f"deg {w}: {v}" for w, v in sorted(totals.items())))
    return totals


# ------------------------------------------------------------ hand controls

def frac_matrix(rows, scale=1):
    return [[F(v, scale) for v in row] for row in rows]


def hand_controls():
    # (a) Nonorthogonal retained basis f0=e0, f1=e1, f2=e1+e2 in R^4, Q = span(e3);
    #     D = diag(1, a, a) on P.  The production coordinate oracle must match the
    #     orthonormal truth, and Tr(D L) must equal sum_{i in P} d_i M_{i3}^2.
    a, s = F(1, 3), F(1, 5)
    V = frac_matrix([[1, 0, 0], [0, 1, 1], [0, 0, 1], [0, 0, 0]])
    M = frac_matrix([[0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 1, 1], [1, 0, 1, 0]])
    M2 = matmul(M, M)
    Vt = transpose(V)
    G, C1, C2 = matmul(Vt, V), matmul(matmul(Vt, M), V), matmul(matmul(Vt, M2), V)
    sec = prepare_sector("hand", G, C1, C2, (0, 1, 1))
    coord = sector_traces(sec, s, a)
    d = [F(1), a, a]
    O = [[F(int(i == j)) + s * M[i][j] + s * s / 2 * M2[i][j] for j in range(3)]
         for i in range(3)]
    DO = [[d[i] * O[i][j] for j in range(3)] for i in range(3)]
    DO2 = matmul(DO, DO)
    orth = (trace(DO2), trace(matmul(DO2, DO2)))
    var_coord = sum((a ** w * v for w, v in zip(sec.weights, sec.l_diag)), F(0))
    var_orth = sum((d[i] * M[i][3] ** 2 for i in range(3)), F(0))
    ok_a = coord == orth and var_coord == var_orth and var_orth > 0
    log(f"control hand oracle: coordinate traces {coord} vs orthonormal {orth}; "
        f"Tr(D L) {var_coord} vs {var_orth}: {'ok' if ok_a else 'FAIL'}")

    # (b) Leakage block identities on T = [[3,1,1],[1,2,1],[1,1,2]]/4, P = {0,1}.
    T = frac_matrix([[3, 1, 1], [1, 2, 1], [1, 1, 2]], 4)
    T2 = matmul(T, T)
    z2, z4 = trace(T2), trace(matmul(T2, T2))
    z4_alt = sum((T2[i][j] * T2[j][i] for i in range(3) for j in range(3)), F(0))
    B = [row[:2] for row in T[:2]]
    E = [[T[2][2]]]
    C = [T[2][:2]]
    Cs = transpose(C)
    B2, E2 = matmul(B, B), matmul(E, E)
    ell = hs2(C)
    ident2 = z2 == trace(B2) + trace(E2) + 2 * ell
    top, bot = add(B2, matmul(Cs, C)), add(E2, matmul(C, Cs))
    off = add(matmul(C, B), matmul(E, C))
    ident4 = z4 == trace(matmul(top, top)) + trace(matmul(bot, bot)) + 2 * hs2(off)
    trb4 = trace(matmul(B2, B2))
    gap = z4 - trb4 - trace(matmul(E2, E2))
    b, e = sqrt_up(trace(B2)), sqrt_up(trace(E2))       # HS norms bound op norms
    bound = 2 * ell ** 2 + 2 * (b ** 2 + e ** 2 + (b + e) ** 2) * ell
    leak = ell > 0 and z4 / z2 ** 2 != trb4 / trace(B2) ** 2
    ok_b = z4 == z4_alt and ident2 and ident4 and 0 <= gap <= bound and leak
    log(f"control hand leakage: ||C||^2={ell}, Z2 identity {ident2}, Z4 identity {ident4}, "
        f"0 <= {gap} <= {float(bound):.6g}, purity full {z4 / z2 ** 2} vs B-only "
        f"{trb4 / trace(B2) ** 2}: {'ok' if ok_b else 'FAIL'}")
    return ok_a and ok_b


# ------------------------------------------------------------ main reduction

def outcome(purity, thr):
    if purity[0] > thr[1]:
        return "pass"
    if purity[1] < thr[0]:
        return "exclude"
    return "unresolved"


def run(path):
    controls_ok = hand_controls()
    mult = site_multiplicity_table(K_CAP)
    check_retained_polynomials(mult)
    counts, mats = read_moments(path)
    weights = resolve_weights(counts, mats)
    sectors = [prepare_sector(tok, *mats[tok], weights[tok]) for tok in sorted(counts)]
    check_magnetic_quadratic(sectors)
    variance = omitted_variance_by_weight(sectors)
    thresholds = {name: exp_enclosure(x) for name, x in THRESHOLDS}
    for name, (lo, hi) in thresholds.items():
        log(f"threshold exp(-{name}) in [{directed(lo, False)}, {directed(hi, True)}]")

    rows, bonly_hits, misses = [], [], []
    for t_tok, t in T_GRID:
        a = wilson_enclosures(t)
        a1, a2_hi = a[1], a[2][1]
        direct, retained, q_trace = {}, {}, {}
        for n in MOMENTS:
            lo_pow = [lo ** n for lo, _ in a]
            hi_pow = [hi ** n for _, hi in a]
            z8 = (electric_trace(lo_pow, K_CAP, mult), electric_trace(hi_pow, K_CAP, mult))
            z1 = (electric_trace(lo_pow, 1, mult), electric_trace(hi_pow, 1, mult))
            tau = tail_fraction_upper(t, n)
            direct[n] = (z8[0], z8[1] / (1 - tau))           # all-spin electric trace
            retained[n] = z1
            q_trace[n] = (max(F(0), direct[n][0] - z1[1]), direct[n][1] - z1[0])
        tr_d0_up = sum((a1[1] ** w for sec in sectors for w in sec.weights), F(0))
        tr_dl_up = sum((v * a1[1] ** w for w, v in variance.items()), F(0))

        for s_tok, s in S_GRID:
            mat_lo, mat_hi = total_traces(sectors, s, a1[0]), total_traces(sectors, s, a1[1])
            x = FACES * abs(s)
            e_up = exp_enclosure(x)[1]
            delta3 = e_up * x ** 3 / 6
            delta2 = e_up * x ** 2 / 2
            if 2 * delta3 >= 1:
                raise Abort(f"2 delta3 >= 1 at s={s_tok}")
            tr_b = {n: ((1 - 2 * delta3) ** n * mat_lo[n], (1 + 2 * delta3) ** n * mat_hi[n])
                    for n in MOMENTS}
            tr_e = {n: (exp_enclosure(-n * x)[0] * q_trace[n][0],
                        exp_enclosure(n * x)[1] * q_trace[n][1]) for n in MOMENTS}
            ell = a2_hi * (abs(s) * sqrt_up(tr_dl_up) + delta2 * sqrt_up(tr_d0_up)) ** 2
            b, e_star = e_up, e_up * a2_hi
            z2 = (tr_b[2][0] + tr_e[2][0], tr_b[2][1] + tr_e[2][1] + 2 * ell)
            z4 = (tr_b[4][0] + tr_e[4][0],
                  tr_b[4][1] + tr_e[4][1] + 2 * ell ** 2
                  + 2 * (b ** 2 + e_star ** 2 + (b + e_star) ** 2) * ell)
            purity = (max(F(0), z4[0] / z2[1] ** 2), min(F(1), z4[1] / z2[0] ** 2))
            verdict = tuple(outcome(purity, thresholds[name]) for name, _ in THRESHOLDS)
            for n, z in ((2, z2), (4, z4)):
                rows.append(f"trace {t_tok} {s_tok} {n} {directed(z[0], False)} {directed(z[1], True)}")
            rows.append(f"purity {t_tok} {s_tok} {directed(purity[0], False)} "
                        f"{directed(purity[1], True)} {verdict[0]} {verdict[1]}")

            if s == 0:
                for n, z in ((2, z2), (4, z4)):
                    exact = mat_lo[n] == retained[n][0] and mat_hi[n] == retained[n][1]
                    encl = z[0] <= direct[n][0] and direct[n][1] <= z[1]
                    good = exact and encl and ell == 0
                    controls_ok &= good
                    log(f"control trace s=0 t={t_tok} n={n}: direct "
                        f"[{directed(direct[n][0], False)}, {directed(direct[n][1], True)}] "
                        f"block [{directed(z[0], False)}, {directed(z[1], True)}]; "
                        f"matrix = retained polynomial {exact}; block encloses direct {encl}; "
                        f"off-block zero {ell == 0}: {'ok' if good else 'FAIL'}")
            b_only = (tr_b[4][0] / tr_b[2][1] ** 2, tr_b[4][1] / tr_b[2][0] ** 2)
            disjoint = b_only[1] < purity[0] or purity[1] < b_only[0]
            if disjoint and "unresolved" not in verdict:
                bonly_hits.append(f"t={t_tok} s={s_tok} B-only "
                                  f"[{directed(b_only[0], False)}, {directed(b_only[1], True)}]")
            if s <= F(1, 200) and verdict != PREDICTION[t_tok]:
                misses.append(f"t={t_tok} s={s_tok}: observed {verdict}, predicted {PREDICTION[t_tok]}")

    if bonly_hits:
        log(f"control B-only differs from resolved full interval at {len(bonly_hits)} points; "
            f"first: {bonly_hits[0]}: ok")
    else:
        controls_ok = False
        log("control B-only comparison: FAIL (no resolved point with a disjoint B-only interval)")
    if misses:
        log("prediction MISSED (result preserved):")
        for m in misses:
            log("  " + m)
    else:
        log("prediction: all registered s <= 1/200 verdicts as predicted; s = 1/100 is observed")
    return rows, controls_ok


def main():
    parser = argparse.ArgumentParser(description="YM-R445 independent exact reducer")
    parser.add_argument("moments", help="sealed R441 moment records")
    args = parser.parse_args()
    start = time.process_time()
    try:
        rows, controls_ok = run(args.moments)
    except Abort as exc:
        log(f"ABORT: {exc}")
        return 1
    print("\n".join(rows))
    log(f"timing: {time.process_time() - start:.1f} s CPU; controls {'ok' if controls_ok else 'FAILED'}")
    return 0 if controls_ok else 3


if __name__ == "__main__":
    sys.exit(main())

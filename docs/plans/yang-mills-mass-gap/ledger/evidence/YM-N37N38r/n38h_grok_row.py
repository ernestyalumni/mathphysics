#!/usr/bin/env python3
"""Independent outward-interval checker for the N38e/N39d row-bound packet.

CLI:  python3 independent_row_bounds.py gram.csv feature_directory output.csv

All bounds are rational or dyadic and directed.  Square roots use integer
isqrt.  Bessel ratios, Z(s), and exp use positive series with a first-omitted
term / geometric majorant.  Digests of the three inputs are written to stderr.
"""

from __future__ import annotations

import csv
import hashlib
import os
import sys
from fractions import Fraction
from math import isqrt
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Exact constants
# ---------------------------------------------------------------------------

BETA_T = Fraction(11949, 5000)
X_T = BETA_T / 2  # series argument for a_n
S_VALUES = (
    Fraction(0),
    Fraction(3, 10),
    Fraction(1),
    Fraction(2),
    Fraction(11949, 5000),
)
EDGE_PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
EDGE_LENGTHS = (1, 1, 1, 2, 2, 2)
MEAN_FLOOR = Fraction(307147677, 1000000000)
THRESHOLD = Fraction(1, 8)
N_MAX_ENUM = 7
BESSEL_MIN_INCREMENTS = 48
EXP_MIN_TERMS = 64
Z_MIN_TERMS = 48
SQRT_BITS = 96
PRINT_DIGITS = 18

QI = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
QMI = (Fraction(-1), Fraction(0), Fraction(0), Fraction(0))
MAT_B = (
    (Fraction(1, 5), Fraction(2, 5), Fraction(2, 5), Fraction(4, 5)),
    (Fraction(2, 5), Fraction(1, 5), Fraction(-4, 5), Fraction(2, 5)),
    (Fraction(2, 5), Fraction(-4, 5), Fraction(2, 5), Fraction(1, 5)),
)
MAT_C = (
    (Fraction(-4, 5), Fraction(1, 5), Fraction(2, 5), Fraction(-2, 5)),
    (Fraction(2, 5), Fraction(4, 5), Fraction(-1, 5), Fraction(2, 5)),
    (Fraction(-1, 5), Fraction(-2, 5), Fraction(4, 5), Fraction(2, 5)),
)
MAT_D = (
    (Fraction(0), Fraction(1), Fraction(0), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(1), Fraction(0)),
    (Fraction(0), Fraction(0), Fraction(0), Fraction(1)),
)

# ---------------------------------------------------------------------------
# Interval arithmetic over Q
# ---------------------------------------------------------------------------


class Ival:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        lo = lo if isinstance(lo, Fraction) else Fraction(lo)
        hi = hi if isinstance(hi, Fraction) else Fraction(hi)
        if lo > hi:
            raise ValueError("interval with lo > hi")
        self.lo = lo
        self.hi = hi

    def __repr__(self) -> str:
        return f"Ival({self.lo}, {self.hi})"

    def __add__(self, other: "Ival") -> "Ival":
        other = as_ival(other)
        return Ival(self.lo + other.lo, self.hi + other.hi)

    def __radd__(self, other) -> "Ival":
        return self.__add__(other)

    def __sub__(self, other: "Ival") -> "Ival":
        other = as_ival(other)
        return Ival(self.lo - other.hi, self.hi - other.lo)

    def __rsub__(self, other) -> "Ival":
        return as_ival(other).__sub__(self)

    def __neg__(self) -> "Ival":
        return Ival(-self.hi, -self.lo)

    def __mul__(self, other: "Ival") -> "Ival":
        other = as_ival(other)
        cands = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Ival(min(cands), max(cands))

    def __rmul__(self, other) -> "Ival":
        return self.__mul__(other)

    def __truediv__(self, other: "Ival") -> "Ival":
        other = as_ival(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("interval division through zero")
        rec = Ival(1 / other.hi, 1 / other.lo) if other.lo > 0 else Ival(1 / other.hi, 1 / other.lo)
        # 1/other.hi < 1/other.lo when other is negative, so rebuild carefully
        inv_lo = min(1 / other.lo, 1 / other.hi)
        inv_hi = max(1 / other.lo, 1 / other.hi)
        return self * Ival(inv_lo, inv_hi)

    def __rtruediv__(self, other) -> "Ival":
        return as_ival(other).__truediv__(self)

    def sq(self) -> "Ival":
        if self.lo >= 0:
            return Ival(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return Ival(self.hi * self.hi, self.lo * self.lo)
        m = max(-self.lo, self.hi)
        return Ival(0, m * m)

    def abs(self) -> "Ival":
        if self.lo >= 0:
            return Ival(self.lo, self.hi)
        if self.hi <= 0:
            return Ival(-self.hi, -self.lo)
        return Ival(0, max(-self.lo, self.hi))

    def pow_int(self, n: int) -> "Ival":
        if n < 0:
            return Ival(1) / self.pow_int(-n)
        if n == 0:
            return Ival(1)
        if self.lo >= 0:
            return Ival(self.lo ** n, self.hi ** n)
        if n % 2 == 0:
            return self.sq() if n == 2 else self.abs().pow_int(n)
        return Ival(self.lo ** n, self.hi ** n)

    def hull(self, other: "Ival") -> "Ival":
        other = as_ival(other)
        return Ival(min(self.lo, other.lo), max(self.hi, other.hi))


def as_ival(x) -> Ival:
    return x if isinstance(x, Ival) else Ival(x)


def isqrt_bounds(x: Fraction, bits: int = SQRT_BITS) -> Tuple[Fraction, Fraction]:
    """Outward dyadic bounds for sqrt(x), x >= 0, via integer isqrt."""
    if x < 0:
        raise ValueError("sqrt of negative")
    if x == 0:
        return Fraction(0), Fraction(0)
    num, den = x.numerator, x.denominator
    scale = 1 << bits
    y_num = num * scale * scale
    n = y_num // den
    r = isqrt(n)
    # r/scale <= sqrt(x); if exact, both ends agree
    if r * r * den == num * scale * scale:
        v = Fraction(r, scale)
        return v, v
    lo = Fraction(r, scale)
    hi = Fraction(r + 1, scale)
    return lo, hi


def sqrt_ival(v: Ival) -> Ival:
    if v.hi < 0:
        raise ValueError("sqrt interval strictly negative")
    lo_src = v.lo if v.lo > 0 else Fraction(0)
    lo, _ = isqrt_bounds(lo_src)
    _, hi = isqrt_bounds(v.hi)
    return Ival(lo, hi)


def parse_number(text: str) -> Fraction:
    s = text.strip()
    if not s:
        raise ValueError("empty number")
    s = s.replace("D", "E")
    if "/" in s and "e" not in s.lower():
        a, b = s.split("/", 1)
        return Fraction(a.strip()) / Fraction(b.strip())
    return Fraction(s)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Special functions
# ---------------------------------------------------------------------------


def bessel_ratio_series(n: int, x: Fraction, min_increments: int) -> Ival:
    """I_{n+1}(2x)/x = sum_k x^{n+2k} / (k! (k+n+1)!), outward interval."""
    if x < 0:
        raise ValueError("series argument must be nonnegative")
    if x == 0:
        return Ival(0) if n > 0 else Ival(1)
    # at least min_increments beyond k=0, then continue until the remainder
    # is tiny relative to the partial sum
    k_last = min_increments
    fact_k = 1
    fact_kn = 1
    for t in range(1, n + 2):
        fact_kn *= t
    x_pow = x ** n
    term = x_pow / fact_kn
    partial = term
    k = 0
    while True:
        # next term k -> k+1
        k += 1
        fact_k *= k
        fact_kn *= k + n + 1
        x_pow *= x * x
        term = x_pow / (fact_k * fact_kn)
        if k <= k_last:
            partial += term
            continue
        # first omitted term is `term` at this k; geometric majorant
        # ratio_{j+1}/j = x^2 / ((j+1)(j+n+2)) <= x^2 / ((k+1)(k+n+2))
        ratio = (x * x) / ((k + 1) * (k + n + 2))
        if ratio >= 1:
            k_last += 8
            partial += term
            continue
        rem = term / (1 - ratio)
        # also keep going a little if remainder still large
        if rem > partial / (10 ** 24) and k < min_increments + 80:
            partial += term
            k_last = k
            continue
        return Ival(partial, partial + rem)


def a_n_bounds(beta: Fraction) -> List[Ival]:
    x = beta / 2
    s0 = bessel_ratio_series(0, x, BESSEL_MIN_INCREMENTS)
    out = [Ival(1)]  # a_0 = 1 exactly
    for n in range(1, N_MAX_ENUM + 1):
        sn = bessel_ratio_series(n, x, BESSEL_MIN_INCREMENTS)
        # a_n = S_n / S_0
        out.append(Ival(sn.lo / s0.hi, sn.hi / s0.lo))
    return out


def exp_bounds(z: Fraction, min_terms: int = EXP_MIN_TERMS) -> Ival:
    if z < 0:
        raise ValueError("exp implemented for z >= 0")
    if z == 0:
        return Ival(1)
    term = Fraction(1)
    partial = term
    k = 0
    while True:
        k += 1
        term = term * z / k
        if k < min_terms:
            partial += term
            continue
        partial += term
        # next term index k+1; remainder after including k
        # r = z/(k+1); if r<1, rem <= term * r / (1-r) wait:
        # omitted starts at k+1: first omitted = term * z/(k+1)
        first_omit = term * z / (k + 1)
        ratio = z / (k + 2)
        if ratio >= 1:
            continue
        rem = first_omit / (1 - ratio)
        if rem > partial / (10 ** 24) and k < min_terms + 80:
            continue
        return Ival(partial, partial + rem)


def Z_bounds(s: Fraction) -> Ival:
    """Z(s) = 2 I_1(s)/s with Z(0)=1.  2 I_1(s)/s = I_1(2y)/y, y=s/2."""
    if s == 0:
        return Ival(1)
    y = s / 2
    return bessel_ratio_series(0, y, max(Z_MIN_TERMS, BESSEL_MIN_INCREMENTS))


def S0_lower(x: Fraction) -> Fraction:
    return bessel_ratio_series(0, x, BESSEL_MIN_INCREMENTS).lo


def exp_upper_small(z: Fraction) -> Fraction:
    return exp_bounds(z).hi


def tail_D(p: int, x: Fraction, a_hi: Optional[Sequence[Fraction]] = None) -> Fraction:
    """Upper bound for sum_{n>=8} (n+1) a_n^p.

    Uses a_n <= [x^n / (n+1)!] * exp(x^2/(n+2)) / S_0, S_0 = I_1(2x)/x,
    and the geometric ratio for n>=8.  The packet formula
    9 (x^8/9!)^p / [1 - (10/9)(x/10)^p] is the corresponding first-term
    skeleton; the extra exp and 1/S_0 factors make the bound rigorous.
    """
    s0_lo = S0_lower(x)
    # n=8: dimension 9, a_8 <= (x^8/9!) * exp(x^2/10) / S0
    fact9 = 362880  # 9!
    a8_hi = (x ** 8) / fact9 * exp_upper_small((x * x) / 10) / s0_lo
    u8 = 9 * (a8_hi ** p)
    # ratio u_{n+1}/u_n for n>=8:
    # (n+2)/(n+1) <= 10/9
    # a_{n+1}/a_n <= (x/(n+2)) * exp(x^2/(n+3)) <= (x/10) * exp(x^2/11)
    a_ratio = (x / 10) * exp_upper_small((x * x) / 11)
    ratio = Fraction(10, 9) * (a_ratio ** p)
    if ratio >= 1:
        raise RuntimeError("tail geometric ratio is not < 1")
    return u8 / (1 - ratio)


def included_S(p: int, a: Sequence[Ival]) -> Fraction:
    total = Fraction(0)
    for n in range(0, N_MAX_ENUM + 1):
        total += (n + 1) * (a[n].hi ** p)
    return total


# ---------------------------------------------------------------------------
# K4 combinatorics: 16 spanning trees, 8^6 labels
# ---------------------------------------------------------------------------


def _connected_tree(edge_ids: Sequence[int]) -> bool:
    parent = [0, 1, 2, 3]

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for e in edge_ids:
        u, v = EDGE_PAIRS[e]
        ru, rv = find(u), find(v)
        if ru == rv:
            return False
        parent[ru] = rv
    roots = {find(i) for i in range(4)}
    return len(roots) == 1


def spanning_trees() -> List[Tuple[int, int, int]]:
    trees = []
    for a in range(6):
        for b in range(a + 1, 6):
            for c in range(b + 1, 6):
                if _connected_tree((a, b, c)):
                    trees.append((a, b, c))
    if len(trees) != 16:
        raise RuntimeError(f"expected 16 spanning trees, got {len(trees)}")
    return trees


TREES = spanning_trees()
OFF_TREE = []
for t in TREES:
    mask = set(t)
    OFF_TREE.append(tuple(e for e in range(6) if e not in mask))


def even_triangle(a: int, b: int, c: int) -> bool:
    return ((a + b + c) & 1) == 0 and abs(a - b) <= c <= a + b


def admissible(labs: Sequence[int]) -> bool:
    n01, n02, n03, n12, n13, n23 = labs
    return (
        even_triangle(n01, n02, n03)
        and even_triangle(n01, n12, n13)
        and even_triangle(n02, n12, n23)
        and even_triangle(n03, n13, n23)
    )


def U_of(labs: Sequence[int]) -> int:
    dims = [n + 1 for n in labs]
    prod_all = 1
    for d in dims:
        prod_all *= d
    min_off = None
    for off in OFF_TREE:
        p = dims[off[0]] * dims[off[1]] * dims[off[2]]
        if min_off is None or p < min_off:
            min_off = p
    return min(prod_all, min_off * min_off)


def C_of(labs: Sequence[int], a: Sequence[Ival]) -> Ival:
    acc = Ival(1)
    for e, n in enumerate(labs):
        acc = acc * a[n].pow_int(EDGE_LENGTHS[e])
    return acc


def enumerate_tail_sum(a: Sequence[Ival]) -> Fraction:
    """Sum of upper C^2 U over admissible six-tuples in 0..7 with max > 2."""
    total = Fraction(0)
    a_hi = [ai.hi for ai in a]
    # precompute a_n^length upper powers for n=0..7, length 1 or 2
    pow1 = a_hi[:]
    pow2 = [v * v for v in a_hi]
    rng = range(0, N_MAX_ENUM + 1)
    for n01 in rng:
        for n02 in rng:
            for n03 in rng:
                if not even_triangle(n01, n02, n03):
                    continue
                for n12 in rng:
                    if not even_triangle(n01, n12, n13 := 0) and False:
                        pass
                    for n13 in rng:
                        if not even_triangle(n01, n12, n13):
                            continue
                        for n23 in rng:
                            labs = (n01, n02, n03, n12, n13, n23)
                            if max(labs) <= 2:
                                continue
                            if not even_triangle(n02, n12, n23):
                                continue
                            if not even_triangle(n03, n13, n23):
                                continue
                            c_hi = (
                                pow1[n01]
                                * pow1[n02]
                                * pow1[n03]
                                * pow2[n12]
                                * pow2[n13]
                                * pow2[n23]
                            )
                            total += (c_hi * c_hi) * U_of(labs)
    return total


def union_allowance(a: Sequence[Ival], x: Fraction) -> Fraction:
    d2 = tail_D(2, x)
    d4 = tail_D(4, x)
    s2 = included_S(2, a) + d2
    s4 = included_S(4, a) + d4
    return 3 * d2 * (s2 ** 2) * (s4 ** 3) + 3 * d4 * (s2 ** 3) * (s4 ** 2)


def delta_of_s(s: Fraction, tail_core: Fraction) -> Fraction:
    z = Z_bounds(s)
    e = exp_bounds(3 * s)
    # exp(3s) / Z(s)^3 upper
    weight_hi = e.hi / (z.lo ** 3)
    var_tail_hi = tail_core * weight_hi
    _, delta = isqrt_bounds(var_tail_hi)
    return delta


# ---------------------------------------------------------------------------
# CSV readers
# ---------------------------------------------------------------------------


def read_csv_rows(path: str) -> Tuple[List[str], List[List[str]]]:
    with open(path, newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.reader(f, dialect)
        rows = [row for row in reader if any(c.strip() for c in row)]
    if not rows:
        raise ValueError(f"empty CSV: {path}")
    header = [c.strip() for c in rows[0]]
    body = rows[1:]
    # headerless numeric matrix
    if all(_looks_numberish(c) or _looks_interval(c) for c in header):
        body = rows
        header = [f"c{i}" for i in range(len(header))]
    return header, body


def _looks_numberish(s: str) -> bool:
    t = s.strip()
    if not t:
        return False
    try:
        parse_number(t)
        return True
    except Exception:
        return False


def _looks_interval(s: str) -> bool:
    t = s.strip()
    if t.startswith("[") and t.endswith("]") and "," in t:
        return True
    if ":" in t and t.count(":") == 1:
        a, b = t.split(":")
        return _looks_numberish(a) and _looks_numberish(b)
    return False


def parse_interval_cell(s: str) -> Ival:
    t = s.strip()
    if t.startswith("[") and t.endswith("]"):
        t = t[1:-1]
    if "," in t and not _looks_numberish(t):
        a, b = t.split(",", 1)
        return Ival(parse_number(a), parse_number(b))
    if ":" in t:
        a, b = t.split(":", 1)
        return Ival(parse_number(a), parse_number(b))
    v = parse_number(t)
    return Ival(v, v)


def load_gram(path: str) -> List[List[Ival]]:
    header, body = read_csv_rows(path)
    hlow = [h.lower() for h in header]

    def col(*names):
        for n in names:
            if n in hlow:
                return hlow.index(n)
        return None

    i_col = col("i", "row", "r")
    j_col = col("j", "col", "c")
    lo_col = col("lo", "g_lo", "lower", "low", "left")
    hi_col = col("hi", "g_hi", "upper", "high", "right")
    g_col = col("g", "value", "interval", "gij", "g_ij")

    if i_col is not None and j_col is not None and (lo_col is not None or g_col is not None):
        entries: Dict[Tuple[int, int], Ival] = {}
        nmax = 0
        for row in body:
            i = int(parse_number(row[i_col]))
            j = int(parse_number(row[j_col]))
            if lo_col is not None and hi_col is not None:
                iv = Ival(parse_number(row[lo_col]), parse_number(row[hi_col]))
            else:
                iv = parse_interval_cell(row[g_col])
            entries[(i, j)] = iv
            nmax = max(nmax, i, j)
        n = nmax + 1
        G = [[Ival(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if (i, j) in entries:
                    G[i][j] = entries[(i, j)]
                elif (j, i) in entries:
                    G[i][j] = entries[(j, i)]
                else:
                    raise ValueError(f"gram missing entry {(i, j)}")
        return G

    # matrix layout: n rows of n interval cells, or n rows of 2n (lo then hi)
    mat_rows = [header] + body if all(_looks_numberish(c) or _looks_interval(c) for c in header) else body
    # if first read treated header as names, body is the matrix
    if not mat_rows:
        raise ValueError("unrecognised gram.csv")
    width = len(mat_rows[0])
    n = len(mat_rows)
    if width == n:
        G = []
        for r in mat_rows:
            G.append([parse_interval_cell(c) for c in r])
        return G
    if width == 2 * n:
        G = []
        for r in mat_rows:
            row = []
            for j in range(n):
                row.append(Ival(parse_number(r[j]), parse_number(r[n + j])))
            G.append(row)
        return G
    # named columns G00_lo, G00_hi or g_0_0
    # fallback: try to interpret every numeric header
    raise ValueError("unrecognised gram.csv layout")


def _norm_header(h: str) -> str:
    return h.strip().lower().replace(" ", "").replace("-", "_")


def load_features(directory: str) -> List[dict]:
    path = os.path.join(directory, "features.csv")
    header, body = read_csv_rows(path)
    h = [_norm_header(x) for x in header]

    def idx(*names):
        for n in names:
            if n in h:
                return h.index(n)
        return None

    id_col = idx("i", "id", "feature", "feature_id", "index", "row")
    n_col = idx("n", "norm", "n_i", "haar", "norm2", "nsq", "n_sq")
    nlo_col = idx("n_lo", "norm_lo")
    nhi_col = idx("n_hi", "norm_hi")
    lab_cols = []
    for key in ("n01", "n02", "n03", "n12", "n13", "n23"):
        c = idx(key, "l" + key[1:], "lab_" + key, key.replace("n", "e"))
        lab_cols.append(c)
    labels_col = idx("labels", "label", "six", "six_label", "tuple")
    poly_col = idx("polynomial", "poly", "f", "expr", "formula")
    coeff_col = idx("coeff", "coefficient", "c", "value")
    pow_cols = []
    for k in range(12):
        c = idx(f"p{k}", f"e{k}", f"x{k}", f"pow{k}", f"a{k}")
        pow_cols.append(c)

    features: Dict[int, dict] = {}

    def ensure(i: int) -> dict:
        if i not in features:
            features[i] = {
                "i": i,
                "N": None,
                "labels": None,
                "terms": [],  # list of (coeff, exps[12])
            }
        return features[i]

    long_monomial = coeff_col is not None and all(c is not None for c in pow_cols)

    if long_monomial or (coeff_col is not None and poly_col is None):
        if not all(c is not None for c in pow_cols):
            # maybe powers packed in one column
            packed = idx("powers", "exponents", "monomial", "mono")
            if packed is None:
                raise ValueError("features.csv monomial powers not found")
        for ridx, row in enumerate(body):
            i = int(parse_number(row[id_col])) if id_col is not None else ridx
            feat = ensure(i)
            if n_col is not None and row[n_col].strip():
                feat["N"] = Ival(parse_number(row[n_col]))
            elif nlo_col is not None:
                feat["N"] = Ival(parse_number(row[nlo_col]), parse_number(row[nhi_col]))
            if all(c is not None for c in lab_cols) and row[lab_cols[0]].strip():
                feat["labels"] = tuple(int(parse_number(row[c])) for c in lab_cols)
            elif labels_col is not None and row[labels_col].strip():
                feat["labels"] = parse_labels(row[labels_col])
            coeff = parse_number(row[coeff_col]) if coeff_col is not None else Fraction(1)
            if all(c is not None for c in pow_cols):
                exps = tuple(int(parse_number(row[c])) for c in pow_cols)
            else:
                packed = idx("powers", "exponents", "monomial", "mono")
                exps = parse_exps(row[packed])
            feat["terms"].append((coeff, exps))
    else:
        for ridx, row in enumerate(body):
            i = int(parse_number(row[id_col])) if id_col is not None else ridx
            feat = ensure(i)
            if n_col is not None and row[n_col].strip():
                feat["N"] = parse_interval_cell(row[n_col])
            elif nlo_col is not None:
                feat["N"] = Ival(parse_number(row[nlo_col]), parse_number(row[nhi_col]))
            if all(c is not None for c in lab_cols):
                feat["labels"] = tuple(int(parse_number(row[c])) for c in lab_cols)
            elif labels_col is not None:
                feat["labels"] = parse_labels(row[labels_col])
            if poly_col is None:
                raise ValueError("features.csv has neither monomial columns nor a polynomial column")
            feat["terms"] = parse_polynomial(row[poly_col])

    out = [features[i] for i in sorted(features)]
    for feat in out:
        if feat["N"] is None:
            raise ValueError(f"feature {feat['i']} missing Haar norm squared")
        if feat["N"].lo <= 0:
            raise ValueError(f"feature {feat['i']} Haar norm squared is not positive")
        if feat["labels"] is None:
            raise ValueError(f"feature {feat['i']} missing six-edge labels")
        if not feat["terms"]:
            raise ValueError(f"feature {feat['i']} has empty polynomial")
    return out


def parse_labels(text: str) -> Tuple[int, ...]:
    t = text.strip().strip("()[]")
    for sep in (";", ",", " ", ":"):
        if sep in t:
            parts = [p for p in t.replace(";", ",").replace(":", ",").replace(" ", ",").split(",") if p]
            if len(parts) == 6:
                return tuple(int(parse_number(p)) for p in parts)
    raise ValueError(f"cannot parse labels: {text}")


def parse_exps(text: str) -> Tuple[int, ...]:
    t = text.strip().strip("()[]")
    parts = [p for p in t.replace(";", ",").replace(" ", ",").split(",") if p]
    if len(parts) != 12:
        raise ValueError(f"expected 12 exponents, got {text}")
    return tuple(int(parse_number(p)) for p in parts)


def parse_polynomial(text: str) -> List[Tuple[Fraction, Tuple[int, ...]]]:
    """Parse a signed polynomial in x0..x11.  Accepts ** or ^, optional *."""
    s = text.strip()
    if not s:
        return []
    s = s.replace("**", "^").replace(" ", "")
    if s[0] not in "+-":
        s = "+" + s
    terms = []
    i = 0
    n = len(s)
    while i < n:
        sign = 1
        if s[i] == "+":
            i += 1
        elif s[i] == "-":
            sign = -1
            i += 1
        j = i
        while j < n and s[j] not in "+-":
            j += 1
        raw = s[i:j]
        i = j
        if not raw:
            continue
        coeff, exps = parse_monomial(raw)
        terms.append((sign * coeff, exps))
    return terms


def parse_monomial(raw: str) -> Tuple[Fraction, Tuple[int, ...]]:
    exps = [0] * 12
    parts = [p for p in raw.split("*") if p]
    coeff = Fraction(1)
    for p in parts:
        if p[0] in "xX" and (len(p) == 1 or p[1].isdigit() or p[1] == "^"):
            name = p
            exp = 1
            if "^" in p:
                name, e = p.split("^", 1)
                exp = int(e)
            idx = int(name[1:])
            if idx < 0 or idx > 11:
                raise ValueError(f"coordinate {name} out of range")
            exps[idx] += exp
        else:
            coeff *= parse_number(p)
    return coeff, tuple(exps)


def eval_poly(terms: Sequence[Tuple[Fraction, Tuple[int, ...]]], x: Sequence[Fraction]) -> Fraction:
    acc = Fraction(0)
    for coeff, exps in terms:
        mon = coeff
        for k, e in enumerate(exps):
            if e:
                mon *= x[k] ** e
        acc += mon
    return acc


def generated_cases() -> Dict[str, Tuple[Fraction, ...]]:
    cases = {}
    for mask in range(8):
        coords: List[Fraction] = []
        for bit, chord in enumerate((0, 1, 2)):
            q = QMI if (mask & (1 << bit)) else QI
            coords.extend(q)
        cases[f"mask{mask}"] = tuple(coords)
    for name, mat in (("B", MAT_B), ("C", MAT_C), ("D", MAT_D)):
        coords = []
        for q in mat:
            coords.extend(q)
        cases[name] = tuple(coords)
    return cases


def load_states(directory: str) -> Dict[str, Tuple[Fraction, ...]]:
    path = os.path.join(directory, "states.csv")
    generated = generated_cases()
    if not os.path.isfile(path):
        return generated
    header, body = read_csv_rows(path)
    h = [_norm_header(x) for x in header]
    case_col = None
    for name in ("case", "name", "label", "id", "state"):
        if name in h:
            case_col = h.index(name)
            break
    coord_cols = []
    for k in range(12):
        for cand in (f"x{k}", f"c{k}", f"q{k}", f"coord{k}", str(k)):
            if cand in h:
                coord_cols.append(h.index(cand))
                break
    if len(coord_cols) != 12:
        # numeric columns excluding case
        coord_cols = [i for i, name in enumerate(h) if i != case_col and (_looks_numberish(body[0][i]) if body else False)]
        if len(coord_cols) > 12:
            coord_cols = coord_cols[:12]
    if len(coord_cols) != 12:
        raise ValueError("states.csv: need 12 coordinate columns")

    found: Dict[str, Tuple[Fraction, ...]] = {}
    default_order = [f"mask{m}" for m in range(8)] + ["B", "C", "D"]
    for ridx, row in enumerate(body):
        coords = tuple(parse_number(row[c]) for c in coord_cols)
        if case_col is not None and row[case_col].strip():
            name = row[case_col].strip()
            key = name.lower().replace(" ", "")
            if key.startswith("mask"):
                name = "mask" + key[4:]
            elif key in ("b", "c", "d"):
                name = key.upper()
            found[name] = coords
        else:
            if ridx < len(default_order):
                found[default_order[ridx]] = coords
    # prefer file coordinates when present; fill missing from generators
    out = dict(generated)
    out.update(found)
    return out


# ---------------------------------------------------------------------------
# Bounds
# ---------------------------------------------------------------------------


def covariance(G: List[List[Ival]]) -> Tuple[List[Ival], List[List[Ival]]]:
    n = len(G)
    m = [G[0][j] for j in range(n)]
    Sigma = [[Ival(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            if i == 0 or j == 0:
                Sigma[i][j] = Ival(0)
                Sigma[j][i] = Ival(0)
            else:
                g = G[i][j]
                # symmetry: hull with G[j][i]
                g = g.hull(G[j][i])
                sig = g - m[i] * m[j]
                Sigma[i][j] = sig
                Sigma[j][i] = sig
    return m, Sigma


def quadratic_form(v: Sequence[Ival], Sigma: List[List[Ival]]) -> Ival:
    n = len(v)
    acc = Ival(0)
    for i in range(n):
        acc = acc + v[i] * v[i] * Sigma[i][i]
        for j in range(i + 1, n):
            acc = acc + Ival(2) * v[i] * v[j] * Sigma[i][j]
    return acc


def outward_std_from_var(var: Ival) -> Ival:
    if var.hi < 0:
        raise RuntimeError("truncated variance upper bound is strictly negative")
    lo = var.lo if var.lo > 0 else Fraction(0)
    return sqrt_ival(Ival(lo, var.hi))


def ratio_interval(std: Ival, mean: Ival) -> Ival:
    if mean.lo <= 0:
        raise RuntimeError("mean lower bound is not positive")
    r_lo = (std.lo * std.lo) / (mean.hi * mean.hi)
    r_hi = (std.hi * std.hi) / (mean.lo * mean.lo)
    return Ival(r_lo, r_hi)


def decide(case: str, ratio: Ival) -> str:
    if case == "global":
        if ratio.hi <= THRESHOLD:
            return "GLOBAL_PASS"
        return "UNRESOLVED"
    if ratio.hi <= THRESHOLD:
        return "LOCAL_PASS"
    if ratio.lo > THRESHOLD:
        return "EXCLUDES_CRITERION"
    return "UNRESOLVED"


def fmt_outward(x: Fraction, upper: bool) -> str:
    """Directed decimal print with PRINT_DIGITS places."""
    scale = 10 ** PRINT_DIGITS
    # x = p/q; directed n/scale
    p, q = x.numerator, x.denominator
    if not upper:
        n = (p * scale) // q  # floor
        # floor for negative: Python // is floor
    else:
        n = -((-p * scale) // q)  # ceil
    sign = "-" if n < 0 else ""
    nabs = abs(n)
    whole = nabs // scale
    frac = nabs % scale
    return f"{sign}{whole}.{frac:0{PRINT_DIGITS}d}"


def local_row(
    s: Fraction,
    case: str,
    delta: Fraction,
    feats: List[dict],
    Cvals: List[Ival],
    coords: Sequence[Fraction],
    m: List[Ival],
    Sigma: List[List[Ival]],
) -> dict:
    v = []
    for feat, Ci in zip(feats, Cvals):
        Fi = eval_poly(feat["terms"], coords)
        Ni = feat["N"]
        # v_i = C_i F_i / N_i ; F and N keep their signs / positivity
        v.append((Ci * Fi) / Ni)
    mu = Ival(0)
    for vi, mi in zip(v, m):
        mu = mu + vi * mi
    var = quadratic_form(v, Sigma)
    std_tr = outward_std_from_var(var)
    mean_lo = mu.lo - delta
    if mean_lo < MEAN_FLOOR:
        mean_lo = MEAN_FLOOR
    mean_hi = mu.hi + delta
    std_lo = std_tr.lo - delta
    if std_lo < 0:
        std_lo = Fraction(0)
    std_hi = std_tr.hi + delta
    mean = Ival(mean_lo, mean_hi)
    std = Ival(std_lo, std_hi)
    ratio = ratio_interval(std, mean)
    return {
        "s": s,
        "case": case,
        "delta_up": delta,
        "mean_lo": mean.lo,
        "mean_hi": mean.hi,
        "std_lo": std.lo,
        "std_hi": std.hi,
        "ratio2_lo": ratio.lo,
        "ratio2_hi": ratio.hi,
        "decision": decide(case, ratio),
    }


def global_row(
    s: Fraction,
    delta: Fraction,
    feats: List[dict],
    Cvals: List[Ival],
    Uvals: List[int],
    m: List[Ival],
    Sigma: List[List[Ival]],
) -> dict:
    n = len(feats)
    B = [Ival(0)]
    for i in range(1, n):
        # B_i = C_i sqrt(U_i / N_i)
        Ni = feats[i]["N"]
        u_over_n = Ival(Fraction(Uvals[i]) / Ni.hi, Fraction(Uvals[i]) / Ni.lo)
        B.append(Cvals[i] * sqrt_ival(u_over_n))
    dep = Ival(0)
    for i in range(1, n):
        dep = dep + B[i] * m[i].abs()
    mean_tr = Ival(1) - dep  # truncated mean departs from 1 by at most dep
    # dep is an upper magnitude; truncated mean lies in [1-dep.hi, 1+dep.hi]
    mean_tr = Ival(1 - dep.hi, 1 + dep.hi)
    var_hi = Fraction(0)
    for i in range(1, n):
        for j in range(1, n):
            var_hi += B[i].hi * B[j].hi * Sigma[i][j].abs().hi
    _, std_tr_hi = isqrt_bounds(var_hi)
    mean_lo = mean_tr.lo - delta
    if mean_lo < MEAN_FLOOR:
        mean_lo = MEAN_FLOOR
    mean_hi = mean_tr.hi + delta
    std_lo = Fraction(0)
    std_hi = std_tr_hi + delta
    mean = Ival(mean_lo, mean_hi)
    std = Ival(std_lo, std_hi)
    ratio = ratio_interval(std, mean)
    return {
        "s": s,
        "case": "global",
        "delta_up": delta,
        "mean_lo": mean.lo,
        "mean_hi": mean.hi,
        "std_lo": std.lo,
        "std_hi": std.hi,
        "ratio2_lo": ratio.lo,
        "ratio2_hi": ratio.hi,
        "decision": decide("global", ratio),
    }


def write_output(path: str, rows: List[dict]) -> None:
    header = [
        "s",
        "case",
        "delta_up",
        "mean_lo",
        "mean_hi",
        "std_lo",
        "std_hi",
        "ratio2_lo",
        "ratio2_hi",
        "decision",
    ]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow(
                [
                    fmt_s(r["s"]),
                    r["case"],
                    fmt_outward(r["delta_up"], True),
                    fmt_outward(r["mean_lo"], False),
                    fmt_outward(r["mean_hi"], True),
                    fmt_outward(r["std_lo"], False),
                    fmt_outward(r["std_hi"], True),
                    fmt_outward(r["ratio2_lo"], False),
                    fmt_outward(r["ratio2_hi"], True),
                    r["decision"],
                ]
            )


def fmt_s(s: Fraction) -> str:
    if s == Fraction(3, 10):
        return "0.3"
    if s.denominator == 1:
        return str(s.numerator)
    return f"{s.numerator}/{s.denominator}"


def find_registration(feature_directory: str, gram_path: str) -> Optional[str]:
    cands = [
        os.path.join(feature_directory, "registration.md"),
        os.path.join(os.path.dirname(os.path.abspath(feature_directory)), "registration.md"),
        os.path.join(os.path.dirname(os.path.abspath(gram_path)), "registration.md"),
        os.path.join(os.getcwd(), "registration.md"),
    ]
    for p in cands:
        if os.path.isfile(p):
            return p
    return None


def maybe_check_digests(reg_path: Optional[str], digests: Dict[str, str]) -> None:
    sys.stderr.write("input digests (sha256):\n")
    for k, v in digests.items():
        sys.stderr.write(f"  {k}: {v}\n")
    if not reg_path:
        return
    text = open(reg_path, encoding="utf-8", errors="replace").read().lower()
    for k, v in digests.items():
        if v not in text:
            sys.stderr.write(f"warning: digest for {k} not found in {reg_path}\n")


def main(argv: Sequence[str]) -> int:
    if len(argv) != 4:
        sys.stderr.write(
            "usage: independent_row_bounds.py gram.csv feature_directory output.csv\n"
        )
        return 2
    gram_path, feature_directory, output_csv = argv[1], argv[2], argv[3]
    feat_csv = os.path.join(feature_directory, "features.csv")
    states_csv = os.path.join(feature_directory, "states.csv")
    digests = {
        "gram.csv": sha256_file(gram_path),
        "features.csv": sha256_file(feat_csv),
    }
    if os.path.isfile(states_csv):
        digests["states.csv"] = sha256_file(states_csv)
    maybe_check_digests(find_registration(feature_directory, gram_path), digests)

    G = load_gram(gram_path)
    feats = load_features(feature_directory)
    if len(G) != len(feats):
        raise RuntimeError(f"gram order {len(G)} != feature count {len(feats)}")
    states = load_states(feature_directory)
    m, Sigma = covariance(G)

    a = a_n_bounds(BETA_T)
    Cvals = [C_of(feat["labels"], a) for feat in feats]
    Uvals = [U_of(feat["labels"]) for feat in feats]

    enum_sum = enumerate_tail_sum(a)
    union_sum = union_allowance(a, X_T)
    tail_core = enum_sum + union_sum

    case_order = ["global"] + [f"mask{k}" for k in range(8)] + ["B", "C", "D"]
    rows = []
    for s in S_VALUES:
        delta = delta_of_s(s, tail_core)
        rows.append(global_row(s, delta, feats, Cvals, Uvals, m, Sigma))
        for case in case_order[1:]:
            if case not in states:
                raise RuntimeError(f"missing state {case}")
            rows.append(
                local_row(s, case, delta, feats, Cvals, states[case], m, Sigma)
            )
    if len(rows) != 60:
        raise RuntimeError(f"expected 60 rows, got {len(rows)}")
    write_output(output_csv, rows)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

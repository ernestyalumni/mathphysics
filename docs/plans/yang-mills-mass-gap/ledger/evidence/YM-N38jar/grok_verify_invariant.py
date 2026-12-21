#!/usr/bin/env python3
"""Standalone directed-rational verifier for a signed pair-polynomial cover."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

SCALE_BITS = 80
SCALE = 1 << SCALE_BITS
BETA = Fraction(11949, 5000)
X_BESSEL = BETA / 2
D_SHIFT = Fraction(7116, 1000000)
FOUR_D = 4 * D_SHIFT
H0 = 1 - FOUR_D
SERIES_K = 48
TIME_LIMIT = 240.0
GRAM_ROWS_EXPECTED = 1128
INVARIANT_STATES_EXPECTED = 47
INVARIANT_TERMS_EXPECTED = 349
LENGTHS = (1, 1, 1, 2, 2, 2)
GEN_A = ("a1", "a2", "a3")
GEN_G = ("g11", "g12", "g13", "g22", "g23", "g33")
A_KEY_LEN = 10
B_KEY_LEN = 7

Interval = Tuple[int, int]
FracInterval = Tuple[Fraction, Fraction]
AKey = Tuple[int, ...]
BKey = Tuple[int, ...]


class VerifyError(Exception):
    pass


def parse_fraction(text: str) -> Fraction:
    s = str(text).strip()
    if not s:
        raise VerifyError("empty rational")
    if "/" in s:
        num, den = s.split("/", 1)
        return Fraction(int(num.strip()), int(den.strip()))
    if "." in s:
        return Fraction(s)
    return Fraction(int(s))


def frac_out(value: Optional[Fraction]) -> Optional[str]:
    if value is None:
        return None
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def floor_div(numer: int, denom: int) -> int:
    return numer // denom


def ceil_div(numer: int, denom: int) -> int:
    return -((-numer) // denom)


def scaled_from_fraction_lo(value: Fraction) -> int:
    return floor_div(value.numerator * SCALE, value.denominator)


def scaled_from_fraction_hi(value: Fraction) -> int:
    return ceil_div(value.numerator * SCALE, value.denominator)


def scaled_interval_from_fraction(value: Fraction) -> Interval:
    return (scaled_from_fraction_lo(value), scaled_from_fraction_hi(value))


def scaled_interval_from_frac_iv(bounds: FracInterval) -> Interval:
    return (scaled_from_fraction_lo(bounds[0]), scaled_from_fraction_hi(bounds[1]))


def iv_add(left: Interval, right: Interval) -> Interval:
    return (left[0] + right[0], left[1] + right[1])


def iv_neg(bounds: Interval) -> Interval:
    return (-bounds[1], -bounds[0])


def iv_mul(left: Interval, right: Interval) -> Interval:
    products = (
        left[0] * right[0],
        left[0] * right[1],
        left[1] * right[0],
        left[1] * right[1],
    )
    lo = min(products)
    hi = max(products)
    return (floor_div(lo, SCALE), ceil_div(hi, SCALE))


def iv_mul_exact_int(bounds: Interval, factor: int) -> Interval:
    if factor >= 0:
        return (bounds[0] * factor, bounds[1] * factor)
    return (bounds[1] * factor, bounds[0] * factor)


def frac_iv_add(left: FracInterval, right: FracInterval) -> FracInterval:
    return (left[0] + right[0], left[1] + right[1])


def frac_iv_mul(left: FracInterval, right: FracInterval) -> FracInterval:
    products = (
        left[0] * right[0],
        left[0] * right[1],
        left[1] * right[0],
        left[1] * right[1],
    )
    return (min(products), max(products))


def frac_iv_mul_frac(bounds: FracInterval, factor: Fraction) -> FracInterval:
    if factor >= 0:
        return (bounds[0] * factor, bounds[1] * factor)
    return (bounds[1] * factor, bounds[0] * factor)


def frac_iv_from_fraction(value: Fraction) -> FracInterval:
    return (value, value)


def directed_sqrt_interval(mag2: Fraction) -> Interval:
    if mag2 < 0:
        raise VerifyError("negative square for square root")
    if mag2 == 0:
        return (0, 0)
    numer = mag2.numerator * SCALE * SCALE
    denom = mag2.denominator
    lo = math.isqrt(numer // denom)
    ceil_arg = (numer + denom - 1) // denom
    hi = math.isqrt(ceil_arg)
    if hi * hi < ceil_arg:
        hi += 1
    return (lo, hi)


def signed_sqrt_interval(mag2: Fraction, sign: int) -> Interval:
    root = directed_sqrt_interval(mag2)
    if sign >= 0:
        return root
    return iv_neg(root)


def bessel_series_bounds(n: int) -> FracInterval:
    total = Fraction(0)
    term = None
    x = X_BESSEL
    x2 = x * x
    fact_k = 1
    fact_kn = math.factorial(n + 1)
    power = x ** n
    for k in range(SERIES_K + 1):
        if k > 0:
            fact_k *= k
            fact_kn *= k + n + 1
            power *= x2
        term = power / (fact_k * fact_kn)
        total += term
    assert term is not None
    first_tail = term * x2 / ((SERIES_K + 1) * (SERIES_K + n + 2))
    ratio = x2 / ((SERIES_K + 2) * (SERIES_K + n + 3))
    if ratio >= 1:
        raise VerifyError("Bessel tail ratio is not contractive")
    tail = first_tail / (1 - ratio)
    return (total, total + tail)


def invert_positive_frac_iv(bounds: FracInterval) -> FracInterval:
    if bounds[0] <= 0:
        raise VerifyError("non-positive interval inversion")
    return (1 / bounds[1], 1 / bounds[0])


def compute_a_n_bounds(max_n: int) -> List[FracInterval]:
    i1 = bessel_series_bounds(0)
    values = [frac_iv_from_fraction(Fraction(1))]
    for n in range(1, max_n + 1):
        numer = bessel_series_bounds(n)
        values.append(frac_iv_mul(numer, invert_positive_frac_iv(i1)))
    return values


def frac_iv_pow(bounds: FracInterval, exponent: int) -> FracInterval:
    if exponent < 0:
        raise VerifyError("negative power")
    result = frac_iv_from_fraction(Fraction(1))
    base = bounds
    exp = exponent
    while exp:
        if exp & 1:
            result = frac_iv_mul(result, base)
        exp >>= 1
        if exp:
            base = frac_iv_mul(base, base)
    return result


def parse_labels(text: str) -> Tuple[int, ...]:
    digits = [int(ch) for ch in str(text).strip() if ch.isdigit()]
    if len(digits) != 6:
        raise VerifyError(f"labels must contain six digits: {text!r}")
    return tuple(digits)


def read_csv_rows(path: str) -> List[Dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise VerifyError(f"missing header in {path}")
        return list(reader)


def load_gram(path: str) -> Tuple[Dict[Tuple[int, int], FracInterval], List[int], int]:
    rows = read_csv_rows(path)
    gram: Dict[Tuple[int, int], FracInterval] = {}
    indices = set()
    for row in rows:
        s = parse_fraction(row["s"])
        if s != BETA:
            continue
        i = int(row["i"])
        j = int(row["j"])
        lo = parse_fraction(row["lo"])
        hi = parse_fraction(row["hi"])
        if lo > hi:
            raise VerifyError("Gram interval is reversed")
        a, b = (i, j) if i <= j else (j, i)
        if (a,b) in gram:
            raise VerifyError("duplicate isotropic Gram key")
        gram[(a, b)] = (lo, hi)
        indices.add(i)
        indices.add(j)
    ordered = sorted(indices)
    return gram, ordered, len(gram)


def gram_get(gram: Dict[Tuple[int, int], FracInterval], i: int, j: int) -> FracInterval:
    key = (i, j) if i <= j else (j, i)
    if key not in gram:
        raise VerifyError(f"missing Gram entry {(i, j)}")
    return gram[key]


def load_states(path: str) -> Dict[int, Tuple[Tuple[int, ...], Fraction]]:
    states: Dict[int, Tuple[Tuple[int, ...], Fraction]] = {}
    for row in read_csv_rows(path):
        state = int(row["state"])
        labels = parse_labels(row["labels"])
        norm2 = parse_fraction(row["norm2"])
        if norm2 <= 0:
            raise VerifyError("norm2 must be positive")
        states[state] = (labels, norm2)
    return states


def load_invariant(path: str) -> Tuple[Dict[int, Dict[AKey, Fraction]], int, int]:
    features: Dict[int, Dict[AKey, Fraction]] = {}
    terms = 0
    for row in read_csv_rows(path):
        state = int(row["state"])
        key = (
            int(row["a1"]),
            int(row["a2"]),
            int(row["a3"]),
            int(row["g11"]),
            int(row["g12"]),
            int(row["g13"]),
            int(row["g22"]),
            int(row["g23"]),
            int(row["g33"]),
            int(row["T"]),
        )
        coeff = parse_fraction(row["coefficient"])
        bucket = features.setdefault(state, {})
        bucket[key] = bucket.get(key, Fraction(0)) + coeff
        terms += 1
    for state, bucket in list(features.items()):
        features[state] = {key: coeff for key, coeff in bucket.items() if coeff != 0}
    return features, len(features), terms


def add_keys(left: AKey, right: AKey) -> AKey:
    return tuple(a + b for a, b in zip(left, right))


def t2_terms() -> List[Tuple[AKey, Fraction]]:
    return [
        ((0, 0, 0, 1, 0, 0, 1, 0, 1, 0), Fraction(1)),
        ((0, 0, 0, 0, 1, 1, 0, 1, 0, 0), Fraction(2)),
        ((0, 0, 0, 1, 0, 0, 0, 2, 0, 0), Fraction(-1)),
        ((0, 0, 0, 0, 0, 2, 1, 0, 0, 0), Fraction(-1)),
        ((0, 0, 0, 0, 2, 0, 0, 0, 1, 0), Fraction(-1)),
    ]


def reduce_representation_b(poly_a: Dict[AKey, FracInterval]) -> Dict[BKey, FracInterval]:
    reduced_t: Dict[AKey, FracInterval] = {}
    t2 = t2_terms()
    stack = list(poly_a.items())
    while stack:
        key, coeff = stack.pop()
        if coeff[0] == 0 and coeff[1] == 0:
            continue
        k = key[9]
        if k >= 2:
            base = key[:9] + (k - 2,)
            for tkey, tcoeff in t2:
                stack.append((add_keys(base, tkey), frac_iv_mul_frac(coeff, tcoeff)))
            continue
        reduced_t[key] = frac_iv_add(reduced_t.get(key, (Fraction(0), Fraction(0))), coeff)

    expanded: Dict[AKey, FracInterval] = {}
    for key, coeff in reduced_t.items():
        partial = {(key[0], key[1], key[2], 0, key[4], key[5], 0, key[7], 0, key[9]): coeff}
        for a_index, g_index in ((0, 3), (1, 6), (2, 8)):
            exponent = key[g_index]
            if exponent == 0:
                continue
            next_partial: Dict[AKey, FracInterval] = {}
            for pkey, pcoeff in partial.items():
                for r in range(exponent + 1):
                    binom = math.comb(exponent, r)
                    sign = -1 if (r & 1) else 1
                    nkey_list = list(pkey)
                    nkey_list[a_index] += 2 * r
                    nkey = tuple(nkey_list)
                    add = frac_iv_mul_frac(pcoeff, Fraction(sign * binom))
                    next_partial[nkey] = frac_iv_add(
                        next_partial.get(nkey, (Fraction(0), Fraction(0))), add
                    )
            partial = next_partial
        for pkey, pcoeff in partial.items():
            expanded[pkey] = frac_iv_add(expanded.get(pkey, (Fraction(0), Fraction(0))), pcoeff)

    poly_b: Dict[BKey, FracInterval] = {}
    for key, coeff in expanded.items():
        if key[3] or key[6] or key[8]:
            raise VerifyError("representation B still contains diagonal Gram exponents")
        if key[9] > 2:
            raise VerifyError("representation B has T exponent above 2")
        bkey = (key[0], key[1], key[2], key[4], key[5], key[7], key[9])
        poly_b[bkey] = frac_iv_add(poly_b.get(bkey, (Fraction(0), Fraction(0))), coeff)
    return {key: coeff for key, coeff in poly_b.items() if coeff != (0, 0)}


def a_monomial_data(key: AKey) -> Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int], int]:
    p = (key[0], key[1], key[2])
    h = (key[4], key[5], key[7])
    k = key[9]
    q = (
        2 * key[3] + key[4] + key[5] + k,
        2 * key[6] + key[4] + key[7] + k,
        2 * key[8] + key[5] + key[7] + k,
    )
    return p, q, h, k


def b_monomial_data(key: BKey) -> Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int], int]:
    p = (key[0], key[1], key[2])
    h = (key[3], key[4], key[5])
    k = key[6]
    q = (
        h[0] + h[1] + k,
        h[0] + h[2] + k,
        h[1] + h[2] + k,
    )
    return p, q, h, k


def critical_a_square(p: int, q: int) -> Optional[Fraction]:
    if p <= 0 or q <= 0:
        return None
    return Fraction(p, p + q)


def a_factor_candidates(lo: Fraction, hi: Fraction, p: int, q: int) -> List[Fraction]:
    points = [lo, hi]
    if lo <= 0 <= hi:
        points.append(Fraction(0))
    crit2 = critical_a_square(p, q)
    if crit2 is not None and 0 < crit2 < 1:
        for sign in (1, -1):
            target2 = crit2
            for endpoint in (lo, hi, Fraction(0)):
                if endpoint * endpoint == target2 and lo <= endpoint <= hi:
                    points.append(endpoint)
            # Include the exact critical abscissa when it is dyadic-comparable by enclosure later.
            # The critical value itself is evaluated from the rational square, not from a float root.
    unique = []
    seen = set()
    for point in points:
        if point not in seen:
            seen.add(point)
            unique.append(point)
    return unique


def a_factor_value_interval(a: Fraction, p: int, q: int) -> Interval:
    if a == 0:
        if p == 0:
            return scaled_interval_from_fraction(Fraction(1))
        return (0, 0)
    one_minus = 1 - a * a
    if one_minus < 0:
        raise VerifyError("a outside [-1,1]")
    if q % 2 == 0:
        value = (a ** p) * (one_minus ** (q // 2))
        return scaled_interval_from_fraction(value)
    mag2 = (a ** (2 * p)) * (one_minus ** q)
    sign = -1 if (a < 0 and (p & 1)) else 1
    return signed_sqrt_interval(mag2, sign)


def a_factor_critical_interval(p: int, q: int, sign: int) -> Interval:
    mag2 = (Fraction(p, p + q) ** p) * (Fraction(q, p + q) ** q)
    value_sign = sign if (p & 1) else 1
    if sign < 0 and (p & 1) == 0:
        value_sign = 1
    if sign < 0 and (p & 1):
        value_sign = -1
    return signed_sqrt_interval(mag2, value_sign)


def a_factor_range(lo: Fraction, hi: Fraction, p: int, q: int) -> Interval:
    if p == 0 and q == 0:
        return scaled_interval_from_fraction(Fraction(1))
    lowers: List[int] = []
    uppers: List[int] = []
    for point in a_factor_candidates(lo, hi, p, q):
        bounds = a_factor_value_interval(point, p, q)
        lowers.append(bounds[0])
        uppers.append(bounds[1])
    crit2 = critical_a_square(p, q)
    if crit2 is not None:
        if hi >= 0 and max(lo, Fraction(0))**2 <= crit2 <= hi**2:
            bounds = a_factor_critical_interval(p, q, 1)
            lowers.append(bounds[0])
            uppers.append(bounds[1])
        if lo <= 0 and min(hi, Fraction(0))**2 <= crit2 <= lo**2:
            bounds = a_factor_critical_interval(p, q, -1)
            lowers.append(bounds[0])
            uppers.append(bounds[1])
    return (min(lowers), max(uppers))


def dot_power_range(lo: Fraction, hi: Fraction, exponent: int) -> Interval:
    if exponent == 0:
        return scaled_interval_from_fraction(Fraction(1))
    values = [lo ** exponent, hi ** exponent]
    if (exponent & 1) == 0 and lo <= 0 <= hi:
        values.append(Fraction(0))
    scaled = [scaled_interval_from_fraction(value) for value in values]
    return (min(item[0] for item in scaled), max(item[1] for item in scaled))


def d_value(b12: Fraction, b13: Fraction, b23: Fraction) -> Fraction:
    return 1 + 2 * b12 * b13 * b23 - b12 * b12 - b13 * b13 - b23 * b23


def d_range(box: Sequence[Tuple[Fraction, Fraction]]) -> FracInterval:
    b12, b13, b23 = box[3], box[4], box[5]
    candidates: List[Fraction] = []

    def add_point(x: Fraction, y: Fraction, z: Fraction) -> None:
        if b12[0] <= x <= b12[1] and b13[0] <= y <= b13[1] and b23[0] <= z <= b23[1]:
            candidates.append(d_value(x, y, z))

    for x in b12:
        for y in b13:
            for z in b23:
                add_point(x, y, z)

    add_point(Fraction(0), Fraction(0), Fraction(0))
    for signs in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        add_point(Fraction(signs[0]), Fraction(signs[1]), Fraction(signs[2]))

    for z in b23:
        if z * z != 1:
            add_point(Fraction(0), Fraction(0), z)
    for y in b13:
        if y * y != 1:
            add_point(Fraction(0), y, Fraction(0))
    for x in b12:
        if x * x != 1:
            add_point(x, Fraction(0), Fraction(0))

    for y in b13:
        for z in b23:
            vertex = y * z
            if b12[0] <= vertex <= b12[1]:
                add_point(vertex, y, z)
    for x in b12:
        for z in b23:
            vertex = x * z
            if b13[0] <= vertex <= b13[1]:
                add_point(x, vertex, z)
    for x in b12:
        for y in b13:
            vertex = x * y
            if b23[0] <= vertex <= b23[1]:
                add_point(x, y, vertex)

    if not candidates:
        raise VerifyError("empty D candidate set")
    return (min(candidates), max(candidates))


def d_power_range(bounds: FracInterval, exponent: int) -> Interval:
    lo = max(bounds[0], Fraction(0))
    hi = min(bounds[1], Fraction(1))
    if lo > hi:
        lo, hi = Fraction(0), Fraction(0)
    if exponent == 0:
        return scaled_interval_from_fraction(Fraction(1))
    if exponent % 2 == 0:
        half = exponent // 2
        return (
            scaled_from_fraction_lo(lo ** half),
            scaled_from_fraction_hi(hi ** half),
        )
    half = exponent // 2
    lo_pow = lo ** half
    hi_pow = hi ** half
    lo_sqrt = directed_sqrt_interval(lo)
    hi_sqrt = directed_sqrt_interval(hi)
    lo_iv = iv_mul(scaled_interval_from_fraction(lo_pow), lo_sqrt)
    hi_iv = iv_mul(scaled_interval_from_fraction(hi_pow), hi_sqrt)
    return (min(lo_iv[0], hi_iv[0]), max(lo_iv[1], hi_iv[1]))


def reconstruct_box(path: Sequence[int]) -> List[Tuple[Fraction, Fraction]]:
    box = [(Fraction(-1), Fraction(1)) for _ in range(6)]
    for bit in path:
        if bit not in (0, 1):
            raise VerifyError("path bit must be 0 or 1")
        widths = [hi - lo for lo, hi in box]
        widest = max(widths)
        coord = widths.index(widest)
        lo, hi = box[coord]
        mid = (lo + hi) / 2
        if bit == 0:
            box[coord] = (lo, mid)
        else:
            box[coord] = (mid, hi)
    return box


def normalize_path(raw) -> Tuple[int, ...]:
    if raw is None:
        return tuple()
    if isinstance(raw, str):
        text = raw.strip()
        if text == "":
            return tuple()
        if all(ch in "01" for ch in text):
            return tuple(int(ch) for ch in text)
        raise VerifyError(f"unrecognized path string {raw!r}")
    if isinstance(raw, (list, tuple)):
        if any(bit not in (0,1) for bit in raw):
            raise VerifyError("invalid path bit")
        return tuple(int(bit) for bit in raw)
    raise VerifyError("unrecognized path")


def partition_complete(paths: Sequence[Tuple[int, ...]]) -> Tuple[bool, str]:
    if not paths:
        return False, "empty partition"
    ordered = sorted(paths)
    for i in range(1, len(ordered)):
        prev = ordered[i - 1]
        cur = ordered[i]
        if cur[: len(prev)] == prev:
            return False, "overlapping or duplicate prefixes"
    leaf_set = set(paths)

    def covered(prefix: Tuple[int, ...]) -> bool:
        if prefix in leaf_set:
            return True
        if len(prefix) > 256:
            return False
        return covered(prefix + (0,)) and covered(prefix + (1,))

    if not covered(tuple()):
        return False, "incomplete root partition"
    return True, ""


class FactorCache:
    def __init__(self) -> None:
        self.a_cache: Dict[Tuple[Fraction, Fraction, int, int], Interval] = {}
        self.b_cache: Dict[Tuple[Fraction, Fraction, int], Interval] = {}
        self.d_cache: Dict[Tuple[Fraction, Fraction, int], Interval] = {}

    def a_range(self, bounds: Tuple[Fraction, Fraction], p: int, q: int) -> Interval:
        key = (bounds[0], bounds[1], p, q)
        cached = self.a_cache.get(key)
        if cached is None:
            cached = a_factor_range(bounds[0], bounds[1], p, q)
            self.a_cache[key] = cached
        return cached

    def b_range(self, bounds: Tuple[Fraction, Fraction], exponent: int) -> Interval:
        key = (bounds[0], bounds[1], exponent)
        cached = self.b_cache.get(key)
        if cached is None:
            cached = dot_power_range(bounds[0], bounds[1], exponent)
            self.b_cache[key] = cached
        return cached

    def d_range_power(self, bounds: FracInterval, exponent: int) -> Interval:
        key = (bounds[0], bounds[1], exponent)
        cached = self.d_cache.get(key)
        if cached is None:
            cached = d_power_range(bounds, exponent)
            self.d_cache[key] = cached
        return cached


def bound_polynomial(
    terms: Sequence[Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int], int, Interval]],
    box: Sequence[Tuple[Fraction, Fraction]],
    d_bounds: FracInterval,
    sign: int,
    cache: FactorCache,
) -> Fraction:
    total_lo = 0
    d_iv = (max(d_bounds[0], Fraction(0)), min(d_bounds[1], Fraction(1)))
    if d_iv[0] > d_iv[1]:
        d_iv = (Fraction(0), Fraction(0))
    for p, q, h, k, coeff_iv in terms:
        factor = coeff_iv
        for idx in range(3):
            factor = iv_mul(factor, cache.a_range(box[idx], p[idx], q[idx]))
        factor = iv_mul(factor, cache.b_range(box[3], h[0]))
        factor = iv_mul(factor, cache.b_range(box[4], h[1]))
        factor = iv_mul(factor, cache.b_range(box[5], h[2]))
        d_factor = cache.d_range_power(d_iv, k)
        if sign < 0 and (k & 1):
            d_factor = iv_neg(d_factor)
        factor = iv_mul(factor, d_factor)
        total_lo += factor[0]
    return Fraction(total_lo, SCALE)


def prepare_terms_a(poly: Dict[AKey, FracInterval]) -> List[Tuple]:
    prepared = []
    for key, coeff in poly.items():
        p, q, h, k = a_monomial_data(key)
        prepared.append((p, q, h, k, scaled_interval_from_frac_iv(coeff)))
    return prepared


def prepare_terms_b(poly: Dict[BKey, FracInterval]) -> List[Tuple]:
    prepared = []
    for key, coeff in poly.items():
        p, q, h, k = b_monomial_data(key)
        prepared.append((p, q, h, k, scaled_interval_from_frac_iv(coeff)))
    return prepared


def build_pair_polynomial(
    states: Dict[int, Tuple[Tuple[int, ...], Fraction]],
    features: Dict[int, Dict[AKey, Fraction]],
    gram: Dict[Tuple[int, int], FracInterval],
    indices: Sequence[int],
) -> Tuple[Dict[AKey, FracInterval], int, Dict[int, FracInterval], Dict[int, FracInterval]]:
    max_label = 0
    for labels, _norm2 in states.values():
        max_label = max(max_label, max(labels))
    a_bounds = compute_a_n_bounds(max_label)

    c_bounds: Dict[int, FracInterval] = {}
    for state, (labels, norm2) in states.items():
        weight = frac_iv_from_fraction(Fraction(1))
        for label, length in zip(labels, LENGTHS):
            weight = frac_iv_mul(weight, frac_iv_pow(a_bounds[label], length))
        c_bounds[state] = frac_iv_mul_frac(weight, 1 / norm2)
    if 0 not in c_bounds:
        c_bounds[0] = frac_iv_from_fraction(Fraction(1))
    else:
        c_bounds[0] = frac_iv_from_fraction(Fraction(1))

    m_bounds: Dict[int, FracInterval] = {0: frac_iv_from_fraction(Fraction(1))}
    for state in indices:
        if state == 0:
            continue
        m_bounds[state] = gram_get(gram, 0, state)

    h_bounds: Dict[int, FracInterval] = {0: frac_iv_from_fraction(H0)}
    for state in indices:
        if state == 0:
            continue
        h_bounds[state] = frac_iv_mul(c_bounds[state], m_bounds[state])

    feature_ids = sorted(set(indices) | set(features) | set(states) | {0})
    raw_terms = 0
    poly: Dict[AKey, FracInterval] = {}
    zero_key = (0,) * 10
    if 0 not in features:
        features = dict(features)
        features[0] = {zero_key: Fraction(1)}

    for i_pos, i in enumerate(feature_ids):
        poly_i = features.get(i, {})
        if not poly_i:
            continue
        for j in feature_ids[i_pos:]:
            poly_j = features.get(j, {})
            if not poly_j:
                continue
            delta = 1 if i == j else 0
            hij = frac_iv_mul(h_bounds[i], h_bounds[j])
            if i == 0 or j == 0:
                sigma = frac_iv_from_fraction(Fraction(0))
            else:
                gij = gram_get(gram, i, j)
                mimj = frac_iv_mul(m_bounds[i], m_bounds[j])
                sigma = (gij[0] - mimj[1], gij[1] - mimj[0])
            corr = frac_iv_mul(frac_iv_mul(c_bounds[i], c_bounds[j]), sigma)
            corr8 = frac_iv_mul_frac(corr, Fraction(8))
            pair = (hij[0] - corr8[1], hij[1] - corr8[0])
            pair = frac_iv_mul_frac(pair, Fraction(2 - delta))
            # Enclose each exact pair once before expansion to limit denominator growth.
            plo, phi = scaled_interval_from_frac_iv(pair)
            pair = (Fraction(plo,SCALE),Fraction(phi,SCALE))
            for key_i, coeff_i in poly_i.items():
                for key_j, coeff_j in poly_j.items():
                    raw_terms += 1
                    key = add_keys(key_i, key_j)
                    contrib = frac_iv_mul_frac(pair, coeff_i * coeff_j)
                    poly[key] = frac_iv_add(poly.get(key, (Fraction(0), Fraction(0))), contrib)
    poly = {key: coeff for key, coeff in poly.items() if coeff != (0, 0)}
    return poly, raw_terms, c_bounds, h_bounds


def load_cover(path: str) -> dict:
    with open(path) as handle:
        return json.load(handle)


def check_time(start: float) -> None:
    if time.monotonic() - start > TIME_LIMIT:
        raise VerifyError("time limit exceeded")


def main(argv: Sequence[str]) -> int:
    start = time.monotonic()
    issues: List[str] = []
    counts = {
        "gram_rows": 0,
        "states": 0,
        "invariant_states": 0,
        "invariant_terms": 0,
        "raw_terms": 0,
        "reduced_terms_A": 0,
        "reduced_terms_B": 0,
        "passed": 0,
        "passed_verified": 0,
        "exterior_verified": 0,
        "exterior": 0,
        "depth_stop": 0,
        "pending": 0,
        "processed_cover": None,
    }
    digests = {}
    min_independent = None
    verdict = "unresolved"
    global_claim = False

    def emit() -> int:
        payload = {
            "counts": counts,
            "digests": digests,
            "min_independent": frac_out(min_independent) if isinstance(min_independent, Fraction) else min_independent,
            "verdict": verdict,
            "global_claim": global_claim,
            "issues": issues,
        }
        json.dump(payload, sys.stdout, indent=2, sort_keys=True)
        sys.stdout.write("\n")
        return 0 if verdict == "complete" else (2 if verdict == "PARTIAL" else 1)

    if len(argv) != 5:
        issues.append("usage: verifier.py GRAM_CSV STATES_CSV INVARIANT_CSV COVER_JSON")
        return emit()

    gram_path, states_path, invariant_path, cover_path = argv[1:]
    try:
        for label, path in (
            ("gram", gram_path),
            ("states", states_path),
            ("invariant", invariant_path),
            ("cover", cover_path),
        ):
            digests[label] = sha256_file(path)

        expected = {"gram": "8d0b5a13d9b213cce2da7e6bfc958ede56ca4b5c885e7117315bf802a10cf90f",
                    "states": "eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7",
                    "invariant": "777ab980542e324ef884b38153ac63fd4d8943e75642f0e74d461281f5ae936b"}
        if any(digests[key] != value for key,value in expected.items()):
            raise VerifyError("pinned input mismatch")
        gram, indices, gram_rows = load_gram(gram_path)
        counts["gram_rows"] = gram_rows
        if gram_rows != GRAM_ROWS_EXPECTED:
            issues.append(f"gram rows {gram_rows} != {GRAM_ROWS_EXPECTED}")
        if indices != list(range(47)):
            issues.append("Gram indices do not cover 0..46")

        states = load_states(states_path)
        counts["states"] = len(states)
        features, inv_states, inv_terms = load_invariant(invariant_path)
        counts["invariant_states"] = inv_states
        counts["invariant_terms"] = inv_terms
        if inv_states != INVARIANT_STATES_EXPECTED:
            issues.append(f"invariant states {inv_states} != {INVARIANT_STATES_EXPECTED}")
        if inv_terms != INVARIANT_TERMS_EXPECTED:
            issues.append(f"invariant terms {inv_terms} != {INVARIANT_TERMS_EXPECTED}")

        poly_a, raw_terms, _c_bounds, _h_bounds = build_pair_polynomial(states, features, gram, indices)
        poly_b = reduce_representation_b(poly_a)
        counts["raw_terms"] = raw_terms
        counts["reduced_terms_A"] = len(poly_a)
        counts["reduced_terms_B"] = len(poly_b)
        terms_a = prepare_terms_a(poly_a)
        terms_b = prepare_terms_b(poly_b)

        cover = load_cover(cover_path)
        passed = cover.get("passed", [])
        exterior = cover.get("exterior", [])
        depth_stop = cover.get("depth_stop", [])
        pending = cover.get("pending", [])
        counts["passed"] = len(passed)
        counts["exterior"] = len(exterior)
        counts["depth_stop"] = len(depth_stop)
        counts["pending"] = len(pending)
        counts["processed_cover"] = cover.get("processed")
        counts["cover_status"] = cover.get("status")
        counts["cover_raw_terms"] = cover.get("raw_terms")
        counts["cover_reduced_terms"] = cover.get("reduced_terms")
        counts["cap"] = cover.get("cap")
        counts["depth_cap"] = cover.get("depth_cap")
        counts["min_pass_lower"] = cover.get("min_pass_lower")

        # Independent algebra may combine terms differently; the counts are informational.

        cache = FactorCache()
        leaves_by_mask: Dict[int, List[Tuple[int, ...]]] = {0: [], 1: []}
        independent_lowers: List[Fraction] = []

        def record_leaf(mask: int, path: Tuple[int, ...]) -> None:
            if mask not in (0, 1):
                raise VerifyError(f"invalid mask {mask}")
            leaves_by_mask[mask].append(path)

        for entry in passed:
            check_time(start)
            mask = int(entry[0])
            path = normalize_path(entry[1])
            record_leaf(mask, path)
            box = reconstruct_box(path)
            d_bounds = d_range(box)
            sign = 1 if mask == 0 else -1
            lower_a = bound_polynomial(terms_a, box, d_bounds, sign, cache)
            lower_b = bound_polynomial(terms_b, box, d_bounds, sign, cache)
            independent = lower_a if lower_a >= lower_b else lower_b
            independent_lowers.append(independent)
            if independent < 0:
                issues.append(
                    f"pass mask={mask} path={''.join(str(b) for b in path)} independent lower {frac_out(independent)} < 0"
                )
            else:
                counts["passed_verified"] += 1

        for entry in exterior:
            check_time(start)
            mask = int(entry[0])
            path = normalize_path(entry[1])
            record_leaf(mask, path)
            box = reconstruct_box(path)
            d_bounds = d_range(box)
            if not (d_bounds[1] < 0):
                issues.append(
                    f"exterior mask={mask} path={''.join(str(b) for b in path)} D_upper {frac_out(d_bounds[1])} is not < 0"
                )
            else:
                counts["exterior_verified"] += 1

        for entry in depth_stop:
            mask = int(entry[0])
            path = normalize_path(entry[1])
            record_leaf(mask, path)

        for entry in pending:
            mask = int(entry[0])
            path = normalize_path(entry[1])
            record_leaf(mask, path)

        if independent_lowers:
            min_independent = min(independent_lowers)

        partition_ok = True
        for mask in (0, 1):
            ok, reason = partition_complete(leaves_by_mask[mask])
            if not ok:
                partition_ok = False
                issues.append(f"mask {mask} partition: {reason}")

        depth_cap = cover.get("depth_cap")
        if depth_cap is not None:
            for mask, paths in leaves_by_mask.items():
                for path in paths:
                    if len(path) > int(depth_cap):
                        issues.append(f"mask {mask} path deeper than depth_cap")
                        partition_ok = False

        invalid = bool(issues) or not partition_ok
        unresolved_cover = bool(depth_stop) or bool(pending)
        if invalid:
            verdict = "unresolved"
            global_claim = False
        elif unresolved_cover:
            verdict = "PARTIAL"
            global_claim = False
        else:
            verdict = "complete"
            global_claim = True
    except VerifyError as exc:
        issues.append(str(exc))
        verdict = "unresolved"
        global_claim = False
    except Exception as exc:
        issues.append(f"{type(exc).__name__}: {exc}")
        verdict = "unresolved"
        global_claim = False
    return emit()


if __name__ == "__main__":
    sys.exit(main(sys.argv))

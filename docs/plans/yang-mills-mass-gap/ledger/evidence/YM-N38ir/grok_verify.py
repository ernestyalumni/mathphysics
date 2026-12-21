#!/usr/bin/env python3
"""Independent verifier for a rational-chart cover of P = (u-4d)^2 - 8V >= 0."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
from fractions import Fraction
from math import factorial

SHIFT = 80
SCALE = 1 << SHIFT
B_COUPLING = Fraction(11949, 5000)
S_EXPECTED = Fraction(11949, 5000)
D_TAIL = Fraction(7116, 10**6)
FOUR_D = 4 * D_TAIL
X_BESSEL = B_COUPLING / 2
PAIR_ORDER = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
PAIR_LENGTH = (1, 1, 1, 2, 2, 2)
ROOTS = (
    (Fraction(0), Fraction(1)),
    (Fraction(-1), Fraction(1)),
    (Fraction(0), Fraction(1)),
    (Fraction(-1), Fraction(1)),
    (Fraction(-1), Fraction(1)),
    (Fraction(-1), Fraction(1)),
)
GROUPS = ((0,), (1, 2), (3, 4, 5))
ZERO_FIXED = (2, 3, 7)  # q1_j, q1_k, q2_k
KEEP_FROM_12 = (0, 1, 4, 5, 6, 8, 9, 10, 11)
LAST_IN_GROUP = ((0, 1), (2, 3, 4), (5, 6, 7, 8))  # vars in 9-coord; last is reduced
N_STATES_EXPECTED = 47
N_TERMS_EXPECTED = 1838
N_GRAM_EXPECTED = 1128


def die_report(issues, extra=None):
    out = {
        "verdict": "UNRESOLVED",
        "complete_cover": False,
        "issues": issues,
    }
    if extra:
        out.update(extra)
    sys.stdout.write(json.dumps(out, indent=2, sort_keys=True) + "\n")
    return 1


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_fraction(text):
    s = str(text).strip()
    if s == "":
        raise ValueError("empty rational")
    return Fraction(s)


def floor_div(n, d):
    return n // d


def ceil_div(n, d):
    return -((-n) // d)


def iv_from_frac(fr):
    n = fr.numerator << SHIFT
    d = fr.denominator
    return (floor_div(n, d), ceil_div(n, d))


def iv_from_int(k):
    v = int(k) << SHIFT
    return (v, v)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    p0 = a[0] * b[0]
    p1 = a[0] * b[1]
    p2 = a[1] * b[0]
    p3 = a[1] * b[1]
    lo = p0
    hi = p0
    if p1 < lo:
        lo = p1
    if p2 < lo:
        lo = p2
    if p3 < lo:
        lo = p3
    if p1 > hi:
        hi = p1
    if p2 > hi:
        hi = p2
    if p3 > hi:
        hi = p3
    return (floor_div(lo, SCALE), ceil_div(hi, SCALE))


def iv_mul_int(a, k):
    if k >= 0:
        return (a[0] * k, a[1] * k)
    return (a[1] * k, a[0] * k)


def iv_div_pos(num, den):
    if den[0] <= 0:
        raise ValueError("non-positive denominator in interval division")
    cands_lo = []
    cands_hi = []
    for n in (num[0], num[1]):
        for d in (den[0], den[1]):
            # n/d as dyadic outward, then keep SCALE
            if n >= 0:
                cands_lo.append(floor_div(n * SCALE, d))
                cands_hi.append(ceil_div(n * SCALE, d))
            else:
                cands_lo.append(floor_div(n * SCALE, d))
                cands_hi.append(ceil_div(n * SCALE, d))
    return (min(cands_lo), max(cands_hi))


def iv_clip_unit(a):
    lo = a[0] if a[0] > -SCALE else -SCALE
    hi = a[1] if a[1] < SCALE else SCALE
    if lo > hi:
        lo, hi = hi, lo
    return (lo, hi)


def iv_square_even_base(x):
    # x^2 with outward rounding, nonnegative
    a = abs(x[0])
    b = abs(x[1])
    mx = a if a > b else b
    hi = ceil_div(mx * mx, SCALE)
    if x[0] <= 0 <= x[1]:
        lo = 0
    else:
        mn = a if a < b else b
        lo = floor_div(mn * mn, SCALE)
    return (lo, hi)


def frac_to_iv_z(fr):
    return iv_from_frac(fr)


def pack9(exps):
    k = 0
    for e in exps:
        if e < 0 or e > 15:
            raise ValueError("exponent out of pack range")
        k = (k << 4) | e
    return k


def unpack9(k):
    exps = [0] * 9
    for i in range(8, -1, -1):
        exps[i] = k & 15
        k >>= 4
    return exps


def header_map(fieldnames):
    return {name.strip().lower(): name for name in fieldnames}


def read_csv_rows(path):
    with open(path, "r", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames is None:
            raise ValueError("missing CSV header: " + path)
        rows = list(reader)
        return header_map(reader.fieldnames), rows


def parse_labels(text):
    s = str(text).strip()
    if not s:
        raise ValueError("empty labels")
    if any(ch in s for ch in ",;| "):
        parts = [p for p in s.replace(";", ",").replace("|", ",").replace(" ", ",").split(",") if p]
        vals = [int(p, 10) for p in parts]
        if len(vals) != 6:
            raise ValueError("labels must contain six indices")
        return vals
    if s.startswith("[") and s.endswith("]"):
        return parse_labels(s[1:-1])
    if s.isdigit() and len(s) == 6:
        return [int(ch) for ch in s]
    if s.isdigit() and len(s) == 12:
        return [int(s[i : i + 2]) for i in range(0, 12, 2)]
    digits = []
    cur = ""
    for ch in s:
        if ch.isdigit():
            cur += ch
        elif cur:
            digits.append(int(cur))
            cur = ""
    if cur:
        digits.append(int(cur))
    if len(digits) == 6:
        return digits
    raise ValueError("unrecognized labels field: " + s)


def bessel_series_sum(n):
    # S_n = sum_{k=0}^{48} x^{n+2k} / (k! (k+n+1)!)  with geometric tail
    partial_lo = 0
    partial_hi = 0
    x = X_BESSEL
    for k in range(0, 49):
        term = (x ** (n + 2 * k)) / (factorial(k) * factorial(k + n + 1))
        iv = iv_from_frac(term)
        partial_lo += iv[0]
        partial_hi += iv[1]
    t49 = (x ** (n + 2 * 49)) / (factorial(49) * factorial(49 + n + 1))
    ratio = (x * x) / (49 * (50 + n))
    if ratio >= 1:
        raise ValueError("geometric tail ratio is not subunit")
    tail_hi_frac = t49 / (1 - ratio)
    tail_hi = iv_from_frac(tail_hi_frac)[1]
    return (partial_lo, partial_hi + tail_hi)


def compute_a_intervals(max_n):
    s_vals = [bessel_series_sum(n) for n in range(0, max_n + 1)]
    s0 = s_vals[0]
    a = [iv_from_int(1)]
    for n in range(1, max_n + 1):
        a.append(iv_div_pos(s_vals[n], s0))
    return a, s_vals


def load_states(path):
    headers, rows = read_csv_rows(path)
    for need in ("state", "labels", "norm2"):
        if need not in headers:
            raise ValueError("states.csv missing column " + need)
    states = {}
    for row in rows:
        sid = int(str(row[headers["state"]]).strip())
        labels = parse_labels(row[headers["labels"]])
        norm2 = parse_fraction(row[headers["norm2"]])
        if norm2 == 0:
            raise ValueError("norm2 is zero for state " + str(sid))
        if sid in states:
            raise ValueError("duplicate state " + str(sid))
        states[sid] = {"labels": labels, "norm2": norm2}
    return states


def parse_exponent12(text):
    s = str(text).strip()
    if s.startswith("+"):
        s = s[1:]
    if not s.isdigit():
        raise ValueError("exponent is not digits: " + s)
    if len(s) > 12:
        raise ValueError("exponent longer than 12 digits")
    s = s.zfill(12)
    return [int(ch) for ch in s]


def load_features(path, state_ids):
    headers, rows = read_csv_rows(path)
    for need in ("state", "exponent", "coef_real", "coef_imag"):
        if need not in headers:
            raise ValueError("features.csv missing column " + need)
    feats = {sid: {} for sid in state_ids}
    n_terms = 0
    for row in rows:
        sid = int(str(row[headers["state"]]).strip())
        if sid not in feats:
            raise ValueError("feature state not in states.csv: " + str(sid))
        exp12 = parse_exponent12(row[headers["exponent"]])
        cre = parse_fraction(row[headers["coef_real"]])
        cim = parse_fraction(row[headers["coef_imag"]])
        if cre.denominator != 1 or cim != 0:
            raise ValueError("feature coefficients must be real integers")
        coeff = int(cre)
        for q in range(3):
            deg = sum(exp12[4 * q : 4 * q + 4])
            if deg > 4:
                raise ValueError("feature degree exceeds 4 in a quaternion")
        if any(exp12[i] for i in ZERO_FIXED):
            # reduced-coordinate expansion drops these later; keep raw count only
            pass
        key12 = tuple(exp12)
        feats[sid][key12] = feats[sid].get(key12, 0) + coeff
        n_terms += 1
    return feats, n_terms


def reduce_feature_poly(raw_terms):
    out = {}
    for exp12, coeff in raw_terms.items():
        if coeff == 0:
            continue
        if any(exp12[i] for i in ZERO_FIXED):
            continue
        ex9 = [exp12[i] for i in KEEP_FROM_12]
        key = pack9(ex9)
        out[key] = out.get(key, 0) + coeff
    return {k: v for k, v in out.items() if v != 0}


def load_gram(path, state_ids):
    headers, rows = read_csv_rows(path)
    for need in ("s", "i", "j", "lo", "hi"):
        if need not in headers:
            raise ValueError("gram.csv missing column " + need)
    idset = set(state_ids)
    gram = {}
    s_seen = set()
    selected_count = 0
    seen = set()
    for row in rows:
        s = parse_fraction(row[headers["s"]])
        if s != S_EXPECTED:
            continue
        selected_count += 1
        s_seen.add(s)
        i = int(str(row[headers["i"]]).strip())
        j = int(str(row[headers["j"]]).strip())
        lo = parse_fraction(row[headers["lo"]])
        hi = parse_fraction(row[headers["hi"]])
        if lo > hi:
            raise ValueError("gram interval with lo > hi")
        if i not in idset or j not in idset:
            raise ValueError("gram index outside state set")
        a, b = (i, j) if i <= j else (j, i)
        if i > j or (a, b) in seen:
            raise ValueError("invalid or duplicate upper-triangular gram entry")
        seen.add((a, b))
        gram[(a, b)] = (lo, hi)
        if a != b:
            gram[(b, a)] = (lo, hi)
    return gram, s_seen, selected_count


def gram_iv(gram, i, j):
    lo, hi = gram[(i, j)]
    a = iv_from_frac(lo)
    b = iv_from_frac(hi)
    return (a[0], b[1])


def mul_int_polys(a, b):
    out = {}
    items_b = list(b.items())
    for ka, ca in a.items():
        ea = unpack9(ka)
        for kb, cb in items_b:
            eb = unpack9(kb)
            ec = [ea[t] + eb[t] for t in range(9)]
            key = pack9(ec)
            out[key] = out.get(key, 0) + ca * cb
    return {k: v for k, v in out.items() if v != 0}


def add_iv_poly_scaled(dst, src_int, scale_iv):
    for key, coeff in src_int.items():
        term = iv_mul_int(scale_iv, coeff)
        prev = dst.get(key)
        if prev is None:
            dst[key] = term
        else:
            dst[key] = (prev[0] + term[0], prev[1] + term[1])


def add_iv_poly(dst, src):
    for key, iv in src.items():
        prev = dst.get(key)
        if prev is None:
            dst[key] = iv
        else:
            dst[key] = (prev[0] + iv[0], prev[1] + iv[1])


def square_iv_poly(u):
    out = {}
    items = list(u.items())
    n = len(items)
    for i in range(n):
        ki, ci = items[i]
        ei = unpack9(ki)
        # diagonal
        key2 = pack9([2 * e for e in ei])
        term = iv_mul(ci, ci)
        prev = out.get(key2)
        out[key2] = term if prev is None else (prev[0] + term[0], prev[1] + term[1])
        for j in range(i + 1, n):
            kj, cj = items[j]
            ej = unpack9(kj)
            key = pack9([ei[t] + ej[t] for t in range(9)])
            term = iv_mul_int(iv_mul(ci, cj), 2)
            prev = out.get(key)
            out[key] = term if prev is None else (prev[0] + term[0], prev[1] + term[1])
    return out


def binom(n, k):
    if k < 0 or k > n:
        return 0
    return factorial(n) // (factorial(k) * factorial(n - k))


def reduce_last_power_q1(ea, eb):
    # returns list of (ea', eb', coeff)
    m = eb // 2
    odd = eb % 2
    terms = []
    # (1 - a^2)^m = sum_{t=0}^m C(m,t) (-1)^t a^{2t}
    for t in range(m + 1):
        coeff = binom(m, t) * ((-1) ** t)
        terms.append((ea + 2 * t, odd, coeff))
    return terms


def reduce_last_power_q2(ec, ed, ee):
    m = ee // 2
    odd = ee % 2
    terms = []
    # (1 - c^2 - d^2)^m
    for i in range(m + 1):
        for j in range(m - i + 1):
            r = m - i - j
            coeff = factorial(m) // (factorial(i) * factorial(j) * factorial(r))
            coeff *= (-1) ** (i + j)
            terms.append((ec + 2 * i, ed + 2 * j, odd, coeff))
    return terms


def reduce_last_power_q3(ef, eg, eh, ek):
    m = ek // 2
    odd = ek % 2
    terms = []
    for i in range(m + 1):
        for j in range(m - i + 1):
            for k in range(m - i - j + 1):
                r = m - i - j - k
                coeff = factorial(m) // (
                    factorial(i) * factorial(j) * factorial(k) * factorial(r)
                )
                coeff *= (-1) ** (i + j + k)
                terms.append((ef + 2 * i, eg + 2 * j, eh + 2 * k, odd, coeff))
    return terms


def sphere_reduce_poly(raw):
    out = {}
    for key, iv in raw.items():
        e = unpack9(key)
        for ea, eb, c1 in reduce_last_power_q1(e[0], e[1]):
            for ec, ed, ee, c2 in reduce_last_power_q2(e[2], e[3], e[4]):
                for ef, eg, eh, ek, c3 in reduce_last_power_q3(e[5], e[6], e[7], e[8]):
                    c = c1 * c2 * c3
                    if c == 0:
                        continue
                    nk = pack9((ea, eb, ec, ed, ee, ef, eg, eh, ek))
                    term = iv_mul_int(iv, c)
                    prev = out.get(nk)
                    out[nk] = term if prev is None else (prev[0] + term[0], prev[1] + term[1])
    return out


def max_degrees(poly):
    md = [0] * 9
    for key in poly:
        e = unpack9(key)
        for i in range(9):
            if e[i] > md[i]:
                md[i] = e[i]
    return md


def build_trie(poly):
    root = {}
    for key, iv in poly.items():
        if iv[0] == 0 and iv[1] == 0:
            continue
        node = root
        e = unpack9(key)
        for i in range(8):
            nxt = node.get(e[i])
            if nxt is None:
                nxt = {}
                node[e[i]] = nxt
            node = nxt
        prev = node.get(e[8])
        node[e[8]] = iv if prev is None else (prev[0] + iv[0], prev[1] + iv[1])
    return root


def ipow_table(x, max_p):
    tabs = [iv_from_int(1)]
    if max_p <= 0:
        return tabs
    # directed powers via successive multiply
    cur_odd_base = x
    # even-power tables from abs
    abs_hi = abs(x[0]) if abs(x[0]) > abs(x[1]) else abs(x[1])
    if x[0] <= 0 <= x[1]:
        abs_lo = 0
    else:
        abs_lo = abs(x[0]) if abs(x[0]) < abs(x[1]) else abs(x[1])
    even_lo = SCALE
    even_hi = SCALE
    odd_lo = x[0]
    odd_hi = x[1]
    for p in range(1, max_p + 1):
        if p % 2 == 0:
            # recompute from abs^p with directed rounding for soundness
            # abs_lo^p and abs_hi^p
            lo_v = SCALE
            hi_v = SCALE
            for _ in range(p):
                lo_v = floor_div(lo_v * abs_lo, SCALE)
                hi_v = ceil_div(hi_v * abs_hi, SCALE)
            tabs.append((0 if abs_lo == 0 else lo_v, hi_v))
        else:
            # increasing: [lo^p, hi^p]
            lo_v = x[0]
            hi_v = x[1]
            for _ in range(p - 1):
                # multiply current enclosure of x^{p} wait: iterate from x
                pass
            # successive: start from x, multiply (p-1) times with directed mul by x
            acc = x
            for _ in range(p - 1):
                acc = iv_mul(acc, x)
            tabs.append(acc)
    return tabs


def eval_trie(node, var, powers):
    total_lo = 0
    total_hi = 0
    if var == 8:
        for e, iv in node.items():
            term = iv_mul(iv, powers[8][e])
            total_lo += term[0]
            total_hi += term[1]
        return (total_lo, total_hi)
    for e, child in node.items():
        sub = eval_trie(child, var + 1, powers)
        term = iv_mul(powers[var][e], sub)
        total_lo += term[0]
        total_hi += term[1]
    return (total_lo, total_hi)


def reconstruct_box(path):
    box = [list(iv) for iv in ROOTS]
    box = [(lo, hi) for lo, hi in ROOTS]
    box = [list(ROOTS[i]) for i in range(6)]
    cur = [[ROOTS[i][0], ROOTS[i][1]] for i in range(6)]
    for bit in path:
        widths = [cur[i][1] - cur[i][0] for i in range(6)]
        widest = 0
        best_w = widths[0]
        for i in range(1, 6):
            if widths[i] > best_w:
                best_w = widths[i]
                widest = i
        lo, hi = cur[widest]
        mid = (lo + hi) / 2
        if bit == "0":
            cur[widest][1] = mid
        elif bit == "1":
            cur[widest][0] = mid
        else:
            raise ValueError("path bit is not 0/1")
    return [(c[0], c[1]) for c in cur]


def group_lower_norm2(box, idxs):
    s = Fraction(0)
    for i in idxs:
        lo, hi = box[i]
        if lo <= 0 <= hi:
            m = Fraction(0)
        else:
            al = abs(lo)
            ah = abs(hi)
            m = al if al < ah else ah
        s += m * m
    return s


def is_exterior(box):
    for g in GROUPS:
        if group_lower_norm2(box, g) > 1:
            return True
    return False


def enclose_chart_coords(box, signs):
    coords = [None] * 9
    z_iv = [None] * 6
    for i in range(6):
        lo = iv_from_frac(box[i][0])
        hi = iv_from_frac(box[i][1])
        z_iv[i] = (lo[0], hi[1])
    q_index = 0
    z_base = 0
    for gi, g in enumerate(GROUPS):
        s_lo = 0
        s_hi = 0
        for zi in g:
            sq = iv_square_even_base(z_iv[zi])
            s_lo += sq[0]
            s_hi += sq[1]
        denom = (SCALE + s_lo, SCALE + s_hi)
        q0 = ((SCALE - s_hi) * SCALE // (SCALE + s_hi),
              ceil_div((SCALE - s_lo) * SCALE, SCALE + s_lo))
        if signs[gi] < 0:
            q0 = iv_neg(q0)
        coords[q_index] = iv_clip_unit(q0)
        q_index += 1
        for zi in g:
            twoz = (2 * z_iv[zi][0], 2 * z_iv[zi][1])
            im = iv_div_pos(twoz, denom)
            coords[q_index] = iv_clip_unit(im)
            q_index += 1
        z_base += len(g)
    return coords


def eval_poly_on_coords(trie, coords, maxdeg):
    powers = [ipow_table(coords[v], maxdeg[v]) for v in range(9)]
    return eval_trie(trie, 0, powers)


def normalize_path(p):
    if p is None:
        raise ValueError("missing path")
    if isinstance(p, list):
        return "".join(str(int(b)) for b in p)
    if isinstance(p, int):
        return str(p)
    s = str(p).strip()
    if s in ("", "root", "ROOT"):
        return ""
    if all(ch in "01" for ch in s):
        return s
    if all(ch in "01, []" for ch in s):
        return "".join(ch for ch in s if ch in "01")
    raise ValueError("unrecognized binary path: " + s)


def parse_passed_entry(item):
    if isinstance(item, dict):
        mask = item.get("mask", item.get("chart", item.get("sign")))
        path = item.get("path", item.get("binarypath", item.get("binary_path")))
        best = item.get("best")
        raw = item.get("raw")
        red = item.get("red", item.get("reduced"))
        return int(mask), normalize_path(path), best, raw, red
    if not isinstance(item, (list, tuple)) or len(item) < 2:
        raise ValueError("passed entry schema")
    mask = int(item[0])
    path = normalize_path(item[1])
    best = item[2] if len(item) > 2 else None
    raw = item[3] if len(item) > 3 else None
    red = item[4] if len(item) > 4 else None
    return mask, path, best, raw, red


def parse_exterior_entry(item):
    if isinstance(item, dict):
        mask = item.get("mask", item.get("chart", item.get("sign")))
        path = item.get("path", item.get("binarypath", item.get("binary_path")))
        return int(mask), normalize_path(path)
    if not isinstance(item, (list, tuple)) or len(item) < 2:
        raise ValueError("exterior entry schema")
    return int(item[0]), normalize_path(item[1])


def pending_nonempty(pending):
    if pending is None:
        return False
    if isinstance(pending, dict):
        return len(pending) > 0
    if isinstance(pending, list):
        return len(pending) > 0
    return bool(pending)


def depth_stop_nonempty(depth_stop):
    if depth_stop is None:
        return False
    if isinstance(depth_stop, dict):
        return len(depth_stop) > 0
    if isinstance(depth_stop, list):
        return len(depth_stop) > 0
    return bool(depth_stop)


def signs_from_mask(mask, bit_negative, lsb_first):
    signs = []
    for q in range(3):
        bit = q if lsb_first else (2 - q)
        setbit = (mask >> bit) & 1
        negative = bool(setbit) if bit_negative else (not bool(setbit))
        signs.append(-1 if negative else 1)
    return signs


def try_parse_number(x):
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip()
    if s == "":
        return None
    try:
        return float(Fraction(s))
    except Exception:
        try:
            return float(s)
        except Exception:
            return None


def prefix_complete(paths):
    leaf = set(paths)
    if len(leaf) != len(paths):
        return False, "duplicate path"
    # overlap: a leaf that is prefix of another
    for p in leaf:
        for k in range(len(p)):
            if p[:k] in leaf:
                return False, "overlapping paths"
    def rec(prefix):
        if prefix in leaf:
            return True
        left = rec(prefix + "0")
        right = rec(prefix + "1")
        return left and right
    # empty cover is incomplete
    if not leaf:
        return False, "no leaves"
    # guard deep recursion by iterative completeness using uncovered search
    # A node is covered if it is a leaf or both children are covered.
    # Detect uncovered by walking all prefixes of leaves and checking siblings fill.
    nodes = set([""])
    for p in leaf:
        for k in range(len(p) + 1):
            nodes.add(p[:k])
    # Any non-leaf node that appears must have both children covered.
    # Compute covered set bottom-up by length.
    covered = set(leaf)
    changed = True
    internals = sorted((n for n in nodes if n not in leaf), key=len, reverse=True)
    for n in internals:
        if (n + "0") in covered and (n + "1") in covered:
            covered.add(n)
    if "" not in covered:
        return False, "uncovered path"
    # Also ensure no leaf is an ancestor of another node outside its own path
    return True, ""


def convention_score(sample, trie_raw, trie_red, md_raw, md_red, bit_negative, lsb_first):
    score = 0.0
    used = 0
    for mask, path, best, raw, red in sample:
        signs = signs_from_mask(mask, bit_negative, lsb_first)
        box = reconstruct_box(path)
        if is_exterior(box):
            continue
        coords = enclose_chart_coords(box, signs)
        raw_iv = eval_poly_on_coords(trie_raw, coords, md_raw)
        red_iv = eval_poly_on_coords(trie_red, coords, md_red)
        raw_lo = raw_iv[0] / SCALE
        red_lo = red_iv[0] / SCALE
        best_lo = raw_lo if raw_lo > red_lo else red_lo
        target = try_parse_number(best)
        if target is None:
            target = try_parse_number(raw)
        if target is None:
            continue
        used += 1
        denom = 1.0 + abs(target)
        score += abs(best_lo - target) / denom
        rt = try_parse_number(raw)
        rd = try_parse_number(red)
        if rt is not None:
            score += abs(raw_lo - rt) / (1.0 + abs(rt))
        if rd is not None:
            score += abs(red_lo - rd) / (1.0 + abs(rd))
    if used == 0:
        return None
    return score / used


def dyadic_decimal_floor(lo_scaled, digits=24):
    # decimal lower bound of lo_scaled / 2^80
    sign = "-" if lo_scaled < 0 else ""
    n = abs(lo_scaled)
    whole = n >> SHIFT
    frac = n & (SCALE - 1)
    # produce digits of frac/SCALE, then if original negative, this trunc toward zero
    # so for negative numbers truncation toward zero is an upper bound of the value;
    # convert carefully.
    if lo_scaled >= 0:
        acc = []
        x = frac
        for _ in range(digits):
            x *= 10
            acc.append(str(x >> SHIFT))
            x &= SCALE - 1
        return sign + str(whole) + "." + "".join(acc)
    # negative: floor = -ceil(abs)
    # compute ceil of n/SCALE to `digits`
    acc = []
    x = frac
    extra = 1 if (n & (SCALE - 1)) else 0
    # generate extra digits then add one ulp if remainder
    digs = []
    for _ in range(digits):
        x *= 10
        digs.append(x >> SHIFT)
        x &= SCALE - 1
    if x != 0 or extra:
        # add one unit in last place
        i = digits - 1
        while i >= 0:
            digs[i] += 1
            if digs[i] < 10:
                break
            digs[i] = 0
            i -= 1
        if i < 0:
            whole += 1
    return "-" + str(whole) + "." + "".join(str(d) for d in digs)


def main(argv):
    if len(argv) != 4:
        return die_report(["usage: verifier.py features_directory gram.csv cover.json"])
    feat_dir, gram_path, cover_path = argv[1], argv[2], argv[3]
    features_csv = os.path.join(feat_dir, "features.csv")
    states_csv = os.path.join(feat_dir, "states.csv")
    issues = []
    digests = {}
    try:
        for p, label in (
            (features_csv, "features.csv"),
            (states_csv, "states.csv"),
            (gram_path, "gram.csv"),
            (cover_path, "cover.json"),
        ):
            if not os.path.isfile(p):
                raise ValueError("missing input " + label)
            digests[label] = sha256_file(p)
        expected = {
            "gram.csv": "8d0b5a13d9b213cce2da7e6bfc958ede56ca4b5c885e7117315bf802a10cf90f",
            "features.csv": "213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684",
            "states.csv": "eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7",
        }
        if any(digests[k] != value for k,value in expected.items()):
            raise ValueError("pinned input digest mismatch")
        states = load_states(states_csv)
        if len(states) != N_STATES_EXPECTED:
            issues.append("state count is %d, expected %d" % (len(states), N_STATES_EXPECTED))
        state_ids = sorted(states)
        feats_raw, n_terms = load_features(features_csv, state_ids)
        if n_terms != N_TERMS_EXPECTED:
            issues.append("feature term count is %d, expected %d" % (n_terms, N_TERMS_EXPECTED))
        gram, s_seen, n_gram_rows = load_gram(gram_path, state_ids)
        if n_gram_rows != N_GRAM_EXPECTED:
            issues.append("gram row count is %d, expected %d" % (n_gram_rows, N_GRAM_EXPECTED))
        if s_seen != {S_EXPECTED}:
            issues.append("gram s is not uniquely 11949/5000")
        for i in state_ids:
            for j in state_ids:
                if i <= j and (i, j) not in gram:
                    raise ValueError("missing gram upper-triangle entry")
        with open(cover_path, "r", encoding="utf-8") as f:
            cover = json.load(f)
        if not isinstance(cover, dict):
            raise ValueError("cover.json must be an object")
    except Exception as exc:
        return die_report(["input error: " + str(exc)], {"digests": digests})

    pending = cover.get("pending", [])
    depth_stop = cover.get("depth_stop", [])
    incomplete = pending_nonempty(pending) or depth_stop_nonempty(depth_stop)
    passed_raw = cover.get("passed", [])
    exterior_raw = cover.get("exterior", [])
    if not isinstance(passed_raw, list) or not isinstance(exterior_raw, list):
        return die_report(["cover passed/exterior must be lists"], {"digests": digests})

    try:
        passed = [parse_passed_entry(x) for x in passed_raw]
        exterior = [parse_exterior_entry(x) for x in exterior_raw]
    except Exception as exc:
        return die_report(["cover leaf schema error: " + str(exc)], {"digests": digests})

    max_label = 0
    for sid in state_ids:
        for n in states[sid]["labels"]:
            if n < 0:
                return die_report(["negative representation label"], {"digests": digests})
            if n > max_label:
                max_label = n
    try:
        a_iv, _series = compute_a_intervals(max_label)
    except Exception as exc:
        return die_report(["Bessel interval failure: " + str(exc)], {"digests": digests})

    # coefficients c_i
    c_iv = {}
    for sid in state_ids:
        labels = states[sid]["labels"]
        acc = iv_from_int(1)
        for t in range(6):
            an = a_iv[labels[t]]
            for _ in range(PAIR_LENGTH[t]):
                acc = iv_mul(acc, an)
        n2 = states[sid]["norm2"]
        if n2 < 0:
            issues.append("negative norm2")
        # divide by exact norm2
        den = iv_from_frac(n2)
        if den[0] <= 0 <= den[1] and not (den[0] == den[1]):
            # norm2 should be exact positive
            pass
        if n2 > 0:
            c_iv[sid] = iv_div_pos(acc, (den[0], den[1]) if den[0] > 0 else iv_from_frac(n2))
        else:
            return die_report(["non-positive norm2"], {"digests": digests})

    # identify vacuum index: prefer state 0
    if 0 in states:
        vac = 0
    else:
        vac = state_ids[0]
        issues.append("state 0 absent; using smallest state id as vacuum")

    c_iv[vac] = iv_from_int(1)

    # m_i = G_0i, exact m0=1, Sigma0i=0
    m_iv = {}
    m_iv[vac] = iv_from_int(1)
    for sid in state_ids:
        if sid == vac:
            continue
        m_iv[sid] = gram_iv(gram, vac, sid)

    sigma = {}
    for i in state_ids:
        for j in state_ids:
            if i == vac or j == vac:
                sigma[(i, j)] = iv_from_int(0)
            else:
                gij = gram_iv(gram, i, j)
                mm = iv_mul(m_iv[i], m_iv[j])
                sigma[(i, j)] = iv_sub(gij, mm)

    feats = {sid: reduce_feature_poly(feats_raw[sid]) for sid in state_ids}

    # u = sum c_i m_i F_i
    u_poly = {}
    for sid in state_ids:
        scale = iv_mul(c_iv[sid], m_iv[sid])
        add_iv_poly_scaled(u_poly, feats[sid], scale)

    # P = (u - 4d)^2 - 8V = u^2 - 8 d u + 16 d^2 - 8V
    try:
        u2 = square_iv_poly(u_poly)
    except Exception as exc:
        return die_report(["u^2 expansion failed: " + str(exc)], {"digests": digests})

    V_poly = {}
    nonvac = [sid for sid in state_ids if sid != vac]
    try:
        for a_i, i in enumerate(nonvac):
            Fi = feats[i]
            for j in nonvac[a_i:]:
                Fj = feats[j]
                prod = mul_int_polys(Fi, Fj)
                cij = iv_mul(c_iv[i], c_iv[j])
                scale = iv_mul(cij, sigma[(i, j)])
                if i != j:
                    scale = iv_mul_int(scale, 2)
                add_iv_poly_scaled(V_poly, prod, scale)
    except Exception as exc:
        return die_report(["V expansion failed: " + str(exc)], {"digests": digests})

    P_raw = {}
    add_iv_poly(P_raw, u2)
    # - 8 d u
    eight_d = iv_from_frac(8 * D_TAIL)
    for key, iv in u_poly.items():
        term = iv_neg(iv_mul(eight_d, iv))
        prev = P_raw.get(key)
        P_raw[key] = term if prev is None else (prev[0] + term[0], prev[1] + term[1])
    # + 16 d^2
    const_key = pack9([0] * 9)
    c16 = iv_from_frac(16 * D_TAIL * D_TAIL)
    prev = P_raw.get(const_key, (0, 0))
    P_raw[const_key] = (prev[0] + c16[0], prev[1] + c16[1])
    # - 8 V
    for key, iv in V_poly.items():
        term = iv_neg(iv_mul_int(iv, 8))
        prev = P_raw.get(key)
        P_raw[key] = term if prev is None else (prev[0] + term[0], prev[1] + term[1])

    raw_terms = sum(1 for iv in P_raw.values() if not (iv[0] == 0 and iv[1] == 0))
    try:
        P_red = sphere_reduce_poly(P_raw)
    except Exception as exc:
        return die_report(["sphere reduction failed: " + str(exc)], {"digests": digests})
    red_terms = sum(1 for iv in P_red.values() if not (iv[0] == 0 and iv[1] == 0))

    md_raw = max_degrees(P_raw)
    md_red = max_degrees(P_red)
    trie_raw = build_trie(P_raw)
    trie_red = build_trie(P_red)
    # drop bulky dicts
    del P_raw
    del P_red
    del u2
    del V_poly

    # The registered primary orientation: set bit means negative
    # scalar coordinate, least-significant bit for the first chord.
    # This convention is fixed before loading any cover results.
    bit_negative, lsb_first, conv_name = True, True, "bit_set_negative_lsb_q1"

    # path bookkeeping
    leaves_by_mask = {m: [] for m in range(8)}
    seen = {m: set() for m in range(8)}
    overlap_issues = []
    for mask, path, *_rest in passed:
        if mask not in leaves_by_mask:
            overlap_issues.append("passed mask out of range: " + str(mask))
            continue
        if path in seen[mask]:
            overlap_issues.append("duplicate path mask %d path %s" % (mask, path))
        seen[mask].add(path)
        leaves_by_mask[mask].append(path)
    for mask, path in exterior:
        if mask not in leaves_by_mask:
            overlap_issues.append("exterior mask out of range: " + str(mask))
            continue
        if path in seen[mask]:
            overlap_issues.append("duplicate/overlap path mask %d path %s" % (mask, path))
        seen[mask].add(path)
        leaves_by_mask[mask].append(path)

    for mask in range(8):
        paths = leaves_by_mask[mask]
        leafset = set(paths)
        for p in paths:
            for k in range(len(p)):
                if p[:k] in leafset:
                    overlap_issues.append("overlapping paths on mask %d" % mask)
                    break

    n_pass_ok = 0
    n_pass_bad = 0
    n_ext_ok = 0
    n_ext_bad = 0
    min_bound = None
    min_u4d = None
    leaf_failures = []

    # evaluate u separately for the prior-floor diagnostic
    u_trie = build_trie(u_poly)
    md_u = max_degrees(u_poly)
    four_d_iv = iv_from_frac(FOUR_D)

    for mask, path, best, raw_s, red_s in passed:
        try:
            if mask < 0 or mask > 7:
                raise ValueError("mask out of range")
            box = reconstruct_box(path)
            if is_exterior(box):
                raise ValueError("passed leaf is exterior")
            signs = signs_from_mask(mask, bit_negative, lsb_first)
            coords = enclose_chart_coords(box, signs)
            raw_iv = eval_poly_on_coords(trie_raw, coords, md_raw)
            red_iv = eval_poly_on_coords(trie_red, coords, md_red)
            best_lo = raw_iv[0] if raw_iv[0] > red_iv[0] else red_iv[0]
            u_iv = eval_poly_on_coords(u_trie, coords, md_u)
            u4 = u_iv[0] - four_d_iv[1]
            if min_u4d is None or u4 < min_u4d:
                min_u4d = u4
            if best_lo < 0:
                n_pass_bad += 1
                leaf_failures.append(
                    {
                        "kind": "INCONCLUSIVE",
                        "mask": mask,
                        "path": path,
                        "raw_lo": raw_iv[0],
                        "red_lo": red_iv[0],
                        "best_lo": best_lo,
                    }
                )
            else:
                n_pass_ok += 1
                if min_bound is None or best_lo < min_bound:
                    min_bound = best_lo
        except Exception as exc:
            n_pass_bad += 1
            leaf_failures.append(
                {"kind": "INVALID", "mask": mask, "path": path, "error": str(exc)}
            )

    for mask, path in exterior:
        try:
            if mask < 0 or mask > 7:
                raise ValueError("mask out of range")
            box = reconstruct_box(path)
            if not is_exterior(box):
                raise ValueError("exterior leaf is not exterior")
            n_ext_ok += 1
        except Exception as exc:
            n_ext_bad += 1
            leaf_failures.append(
                {"kind": "INVALID_EXTERIOR", "mask": mask, "path": path, "error": str(exc)}
            )

    # Include pending and stopped subtrees in partition integrity.
    # They carry no positive certificate, so any such subtree leaves
    # the global sign unresolved even if its prefix partition is valid.
    all_paths = {m:list(leaves_by_mask[m]) for m in range(8)}
    for record in list(pending or []) + list(depth_stop or []):
        try:
            mask, path = int(record[0]), normalize_path(record[1])
            if mask not in all_paths:
                raise ValueError("mask outside chart range")
            all_paths[mask].append(path)
        except Exception as exc:
            overlap_issues.append("pending/stopped schema: " + str(exc))
    coverage = {}
    missing = []
    for mask in range(8):
        ok, why = prefix_complete(all_paths[mask])
        coverage[str(mask)] = {"partition_complete": ok, "reason": why,
                               "leaves": len(all_paths[mask])}
        if not ok:
            missing.append("mask %d: %s" % (mask, why))

    cover_raw_terms = cover.get("raw_terms")
    cover_red_terms = cover.get("reduced_terms")

    counts = {
        "states": len(states),
        "feature_terms": n_terms,
        "gram_rows": n_gram_rows,
        "passed_listed": len(passed),
        "exterior_listed": len(exterior),
        "passed_verified": n_pass_ok,
        "passed_failed": n_pass_bad,
        "exterior_verified": n_ext_ok,
        "exterior_failed": n_ext_bad,
        "raw_terms": raw_terms,
        "reduced_terms": red_terms,
        "cover_raw_terms": cover_raw_terms,
        "cover_reduced_terms": cover_red_terms,
        "cover_processed": cover.get("processed"),
        "pending_nonempty": pending_nonempty(pending),
        "depth_stop_nonempty": depth_stop_nonempty(depth_stop),
    }

    issues.extend(overlap_issues)
    if n_pass_bad or n_ext_bad:
        issues.append("one or more leaves failed independent verification")
    if missing:
        issues.append("missing coverage")
        issues.extend(missing)

    complete_cover = (not incomplete) and (not missing) and (not overlap_issues)
    known_ok = (n_pass_bad == 0 and n_ext_bad == 0 and not issues)

    if incomplete and known_ok:
        verdict = "PARTIAL"
        exit_code = 2
    elif complete_cover and known_ok and n_pass_ok == len(passed) and n_ext_ok == len(exterior):
        verdict = "VERIFIED"
        exit_code = 0
    else:
        verdict = "UNRESOLVED"
        exit_code = 1

    report = {
        "verdict": verdict,
        "complete_cover": complete_cover and verdict == "VERIFIED",
        "global_claim": verdict == "VERIFIED",
        "mask_convention": conv_name,
        "counts": counts,
        "coverage": coverage,
        "min_verified_bound_scaled": min_bound,
        "min_verified_bound_dyadic": None
        if min_bound is None
        else ("%d/2^80" % min_bound),
        "min_verified_bound_decimal_floor": None
        if min_bound is None
        else dyadic_decimal_floor(min_bound),
        "min_u_minus_4d_scaled": min_u4d,
        "digests": digests,
        "cover_status_field": cover.get("status"),
        "issues": issues,
        "leaf_failures": leaf_failures[:50],
        "pending_schema": type(pending).__name__,
        "depth_stop_schema": type(depth_stop).__name__,
    }
    if verdict == "PARTIAL":
        report["note"] = "incomplete cover; known leaves checked; no global claim"
    sys.stdout.write(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return exit_code


if __name__ == "__main__":
    sys.exit(main(sys.argv))

#!/usr/bin/env python3
"""
Exact weighted Gram integration of sparse quaternion polynomials.

Usage:
    python3 gram.py features.csv states.csv > gram.csv

features.csv  header: state,exponent,coef_real,coef_imag
    state     integer 0..46
    exponent  exactly 12 decimal digits, (scalar,i,j,k) for q1, q2, q3
              (leading zeros preserved; each chord has total degree <= 2)
    coef_*    signed integers; coef_imag must be 0

states.csv    header: state,labels,norm2
    labels    six-digit string
    norm2     exact rational Haar norm (independent check)

For beta in {0, 1/10, 1/2}, with A = 1 + beta/2 and B = beta/2, computes

    G_ij(beta) = E[ F_i F_j prod_{l=1..3} (A + B q_l0)^2 ],   i <= j,

with q_1, q_2, q_3 independent and Haar (uniform probability) on S^3.
There is no normalization of the Gram matrix.

Analytic Haar moments on S^3:
    E[x0^e0 x1^e1 x2^e2 x3^e3] = 0 if any e_j is odd, otherwise
                               = prod_j (1/2)_{a_j} / (2)_{sum a_j},  e_j = 2 a_j.

The weight factorizes over chords:
    (A + B x0)^2 = A^2 + 2AB x0 + B^2 x0^2.
Each single-chord weighted moment is cached. For each beta, all weighted
chord moments are integerized over a common denominator D, so the pair
sums run in pure integer arithmetic. Fraction is used only for the final
division by D^3.

Output (stdout): CSV header beta,i,j,real,imag followed by 3 * 47*48/2 = 3384
rows. All values are canonical Fraction strings, and imag is always 0.
"""

import csv
import sys
from fractions import Fraction
from math import gcd

NUM_STATES = 47
NUM_CHORDS = 3
COMPONENTS = 4                      # scalar, i, j, k
EXPONENT_LEN = NUM_CHORDS * COMPONENTS
MAX_CHORD_DEGREE = 2                # per term
MAX_PAIR_CHORD_DEGREE = 2 * MAX_CHORD_DEGREE
CHORD_BASE = MAX_PAIR_CHORD_DEGREE + 1      # 5: per-component digit <= 4 after pairing
CHORD_SPAN = CHORD_BASE ** COMPONENTS       # 625 chord keys
CHORD_SPAN2 = CHORD_SPAN * CHORD_SPAN
BETAS = (Fraction(0), Fraction(1, 10), Fraction(1, 2))
EXPECTED_ROWS = len(BETAS) * NUM_STATES * (NUM_STATES + 1) // 2   # 3384

FEATURE_HEADER = ["state", "exponent", "coef_real", "coef_imag"]
STATE_HEADER = ["state", "labels", "norm2"]
DIGITS = frozenset("0123456789")

HALF = Fraction(1, 2)
TWO = Fraction(2)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def require(cond, msg):
    """Assertion that cannot be disabled with -O."""
    if not cond:
        raise ValueError(msg)


def lcm(a, b):
    return a // gcd(a, b) * b


def pochhammer(x, n):
    """Rising factorial (x)_n as an exact Fraction."""
    r = Fraction(1)
    for t in range(n):
        r *= x + t
    return r


_haar_cache = {}


def haar_moment(e):
    """E[x0^e0 x1^e1 x2^e2 x3^e3] for x uniform (probability) on S^3."""
    m = _haar_cache.get(e)
    if m is None:
        if any(v & 1 for v in e):
            m = Fraction(0)
        else:
            a = [v // 2 for v in e]
            num = Fraction(1)
            for aj in a:
                num *= pochhammer(HALF, aj)
            m = num / pochhammer(TWO, sum(a))
        _haar_cache[e] = m
    return m


def decode_chord(key):
    """Chord key (base-5, scalar digit most significant) -> exponent 4-tuple."""
    digits = [0] * COMPONENTS
    for c in range(COMPONENTS - 1, -1, -1):
        key, digits[c] = divmod(key, CHORD_BASE)
    return tuple(digits)


def parse_int(text, what, lineno):
    t = text.strip()
    body = t[1:] if t[:1] in "+-" else t
    require(body != "" and set(body) <= DIGITS,
            f"line {lineno}: {what} is not a signed integer: {text!r}")
    return int(t)


def clean_header(row):
    return [h.strip().lstrip("\ufeff") for h in row]


# --------------------------------------------------------------------------
# input
# --------------------------------------------------------------------------

def read_features(path):
    """Return {state: {exponent_string: int coefficient}}."""
    terms = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        require(header is not None, f"{path}: empty file")
        require(clean_header(header) == FEATURE_HEADER,
                f"{path}: header must be {','.join(FEATURE_HEADER)}, got {header}")
        for lineno, row in enumerate(reader, start=2):
            if not row or all(not c.strip() for c in row):
                continue
            require(len(row) == 4, f"{path} line {lineno}: expected 4 fields, got {row}")
            s_txt, exp_txt, re_txt, im_txt = row
            state = parse_int(s_txt, "state", lineno)
            require(0 <= state < NUM_STATES,
                    f"{path} line {lineno}: state {state} out of range 0..{NUM_STATES - 1}")
            exp = exp_txt.strip()           # string: leading zeros preserved
            require(len(exp) == EXPONENT_LEN and set(exp) <= DIGITS,
                    f"{path} line {lineno}: exponent must be {EXPONENT_LEN} digits, got {exp_txt!r}")
            for l in range(NUM_CHORDS):
                deg = sum(int(ch) for ch in exp[COMPONENTS * l:COMPONENTS * (l + 1)])
                require(deg <= MAX_CHORD_DEGREE,
                        f"{path} line {lineno}: chord {l + 1} degree {deg} > {MAX_CHORD_DEGREE}")
            c_re = parse_int(re_txt, "coef_real", lineno)
            c_im = parse_int(im_txt, "coef_imag", lineno)
            require(c_im == 0, f"{path} line {lineno}: coef_imag must be 0, got {c_im}")
            bucket = terms.setdefault(state, {})
            require(exp not in bucket,
                    f"{path} line {lineno}: duplicate exponent {exp} for state {state}")
            bucket[exp] = c_re
    require(set(terms) == set(range(NUM_STATES)),
            f"{path}: states present {sorted(terms)} != 0..{NUM_STATES - 1}")
    return terms


def read_states(path):
    """Return {state: Fraction norm2}."""
    norms = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        require(header is not None, f"{path}: empty file")
        require(clean_header(header) == STATE_HEADER,
                f"{path}: header must be {','.join(STATE_HEADER)}, got {header}")
        for lineno, row in enumerate(reader, start=2):
            if not row or all(not c.strip() for c in row):
                continue
            require(len(row) == 3, f"{path} line {lineno}: expected 3 fields, got {row}")
            s_txt, labels, n_txt = row
            state = parse_int(s_txt, "state", lineno)
            require(0 <= state < NUM_STATES,
                    f"{path} line {lineno}: state {state} out of range")
            lab = labels.strip()
            require(len(lab) == 6 and set(lab) <= DIGITS,
                    f"{path} line {lineno}: labels must be six digits, got {labels!r}")
            require(state not in norms, f"{path} line {lineno}: duplicate state {state}")
            try:
                norms[state] = Fraction(n_txt.strip())
            except (ValueError, ZeroDivisionError) as exc:
                raise ValueError(f"{path} line {lineno}: bad norm2 {n_txt!r}") from exc
    require(set(norms) == set(range(NUM_STATES)),
            f"{path}: states present {sorted(norms)} != 0..{NUM_STATES - 1}")
    return norms


# --------------------------------------------------------------------------
# sparse polynomial structure (beta independent, integers only)
# --------------------------------------------------------------------------

def encode_terms(terms):
    """
    For each state, group its nonzero terms by the parity mask of the nine
    imaginary exponents. Each term becomes (K, coef), where K packs the three
    chord keys as K = (k1*625 + k2)*625 + k3 and each chord key is base 5.
    Per-component digits are at most 2 per term and at most 4 per pair, so
    K_a + K_b is exactly the packed key of the product monomial (no carries).
    """
    encoded = {}
    for state in range(NUM_STATES):
        groups = {}
        for exp, coef in terms[state].items():
            if coef == 0:
                continue
            K = 0
            mask = 0
            for l in range(NUM_CHORDS):
                ck = 0
                for c in range(COMPONENTS):
                    d = ord(exp[COMPONENTS * l + c]) - 48
                    ck = ck * CHORD_BASE + d
                    if c and (d & 1):
                        mask |= 1 << (3 * l + c - 1)
                K = K * CHORD_SPAN + ck
            groups.setdefault(mask, []).append((K, coef))
        encoded[state] = groups
    return encoded


def build_pair_polys(encoded):
    """
    For i <= j, aggregate F_i F_j as {K: int coef}.
    Pairs whose imaginary parities differ always integrate to zero, because
    the weight depends only on the scalar components. Those pairs are pruned.
    """
    polys = {}
    for i in range(NUM_STATES):
        gi = encoded[i]
        for j in range(i, NUM_STATES):
            gj = encoded[j]
            acc = {}
            get = acc.get
            for mask, ti in gi.items():
                tj = gj.get(mask)
                if not tj:
                    continue
                for Ka, ca in ti:
                    for Kb, cb in tj:
                        K = Ka + Kb
                        acc[K] = get(K, 0) + ca * cb
            polys[(i, j)] = [(K, c) for K, c in acc.items() if c]
    return polys


# --------------------------------------------------------------------------
# chord moment tables (integerized)
# --------------------------------------------------------------------------

def integerize(values):
    """Fractions -> (list of ints, common denominator D)."""
    D = 1
    for v in values:
        D = lcm(D, v.denominator)
    ints = [v.numerator * (D // v.denominator) for v in values]
    return ints, D


def weighted_chord_table(beta):
    """
    M(e) = E[x^e (A + B x0)^2] for every chord key reachable by a term pair
    (chord degree <= 4). Unreachable keys are set to 0.
    """
    A = 1 + beta / 2
    B = beta / 2
    w0, w1, w2 = A * A, 2 * A * B, B * B
    vals = []
    for key in range(CHORD_SPAN):
        e = decode_chord(key)
        if sum(e) > MAX_PAIR_CHORD_DEGREE:
            vals.append(Fraction(0))
            continue
        e0, e1, e2, e3 = e
        m = w0 * haar_moment(e)
        if w1:
            m += w1 * haar_moment((e0 + 1, e1, e2, e3))
        if w2:
            m += w2 * haar_moment((e0 + 2, e1, e2, e3))
        vals.append(m)
    return integerize(vals)


def haar_chord_table():
    """Independent table of plain Haar moments (no weight)."""
    vals = []
    for key in range(CHORD_SPAN):
        e = decode_chord(key)
        if sum(e) > MAX_PAIR_CHORD_DEGREE:
            vals.append(Fraction(0))
        else:
            vals.append(haar_moment(e))
    return integerize(vals)


def evaluate(polys, table, D):
    """Integer accumulation per pair; a single Fraction per pair at the end."""
    memo = {}
    D3 = D * D * D
    out = {}
    for pair, items in polys.items():
        total = 0
        for K, c in items:
            p = memo.get(K)
            if p is None:
                k1, rest = divmod(K, CHORD_SPAN2)
                k2, k3 = divmod(rest, CHORD_SPAN)
                p = table[k1] * table[k2] * table[k3]
                memo[K] = p
            if p:
                total += c * p
        out[pair] = Fraction(total, D3)
    return out


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main(argv):
    if len(argv) != 3:
        sys.stderr.write(f"usage: {argv[0]} features.csv states.csv\n")
        return 2

    terms = read_features(argv[1])
    norms = read_states(argv[2])

    encoded = encode_terms(terms)
    polys = build_pair_polys(encoded)
    require(len(polys) == NUM_STATES * (NUM_STATES + 1) // 2, "pair count mismatch")

    # Independent Haar check against norm2.
    h_table, h_D = haar_chord_table()
    haar = evaluate(polys, h_table, h_D)
    for (i, j), v in haar.items():
        if i == j:
            require(v == norms[i],
                    f"Haar diagonal mismatch state {i}: computed {v}, norm2 {norms[i]}")
            require(v > 0, f"Haar diagonal not positive for state {i}: {v}")
        else:
            require(v == 0, f"Haar off-diagonal ({i},{j}) nonzero: {v}")

    lines = ["beta,i,j,real,imag"]
    for beta in BETAS:
        table, D = weighted_chord_table(beta)
        gram = evaluate(polys, table, D)
        if beta == 0:
            for pair, v in gram.items():
                require(v == haar[pair], f"beta=0 disagrees with Haar at {pair}: {v} vs {haar[pair]}")
        beta_s = str(beta)
        for i in range(NUM_STATES):
            for j in range(i, NUM_STATES):
                v = gram[(i, j)]
                if i == j:
                    require(v > 0, f"diagonal not positive: beta={beta_s} state {i}: {v}")
                lines.append(f"{beta_s},{i},{j},{v},{Fraction(0)}")

    require(len(lines) - 1 == EXPECTED_ROWS,
            f"row count {len(lines) - 1} != {EXPECTED_ROWS}")
    sys.stdout.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

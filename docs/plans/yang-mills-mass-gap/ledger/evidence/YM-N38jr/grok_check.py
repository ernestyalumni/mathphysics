#!/usr/bin/env python3
"""Expand generator monomials and check them against Cartesian source polynomials."""

import csv
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
from math import gcd
from pathlib import Path

NSTATE = 47
NTERM = 1838
NVAR = 12
GENS = ("a1", "a2", "a3", "g11", "g12", "g13", "g22", "g23", "g33", "T")
OUT_COLS = ("state",) + GENS + ("coefficient",)
ZERO = (0,) * NVAR


def die(payload, code=1):
    json.dump(payload, sys.stdout, indent=2, sort_keys=True)
    sys.stdout.write("\n")
    sys.exit(code)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_int(text, what):
    s = str(text).strip()
    if not s or s[0] in "+-" and not s[1:].isdigit() or s[0] not in "+-" and not s.isdigit():
        raise ValueError("%s is not an integer: %r" % (what, text))
    return int(s)


def parse_fraction(text):
    s = str(text).strip()
    if not s:
        raise ValueError("empty rational")
    if "/" in s:
        num, den = s.split("/", 1)
        return Fraction(parse_int(num, "numerator"), parse_int(den, "denominator"))
    return Fraction(parse_int(s, "coefficient"))


def add_exp(a, b):
    return tuple(x + y for x, y in zip(a, b))


def var_exp(q, c):
    e = [0] * NVAR
    e[4 * q + c] = 1
    return tuple(e)


def padd(dst, src, scale=1):
    for exp, coef in src.items():
        v = dst.get(exp, 0) + scale * coef
        if v:
            dst[exp] = v
        elif exp in dst:
            del dst[exp]


def pmul(a, b):
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            exp = add_exp(ea, eb)
            v = out.get(exp, 0) + ca * cb
            if v:
                out[exp] = v
            elif exp in out:
                del out[exp]
    return out


def ppow(p, n):
    out = {ZERO: Fraction(1)}
    for _ in range(n):
        out = pmul(out, p)
    return out


def generators():
    g = {}
    for i in range(3):
        g["a%d" % (i + 1)] = {var_exp(i, 0): Fraction(1)}
    pairs = (("g11", 0, 0), ("g12", 0, 1), ("g13", 0, 2),
             ("g22", 1, 1), ("g23", 1, 2), ("g33", 2, 2))
    for name, i, j in pairs:
        poly = {}
        for k in (1, 2, 3):
            padd(poly, {add_exp(var_exp(i, k), var_exp(j, k)): Fraction(1)})
        g[name] = poly
    tpoly = {}
    for perm in permutations(range(3)):
        inv = sum(perm[a] > perm[b] for a in range(3) for b in range(a + 1, 3))
        exp = ZERO
        for row, col in enumerate(perm):
            exp = add_exp(exp, var_exp(row, col + 1))
        padd(tpoly, {exp: Fraction(-1 if inv % 2 else 1)})
    g["T"] = tpoly
    return g


def expand_monomial(exps, coef, gens):
    poly = {ZERO: coef}
    for name, n in zip(GENS, exps):
        if n:
            poly = pmul(poly, ppow(gens[name], n))
    return poly


def weighted_degrees(exps):
    a1, a2, a3, g11, g12, g13, g22, g23, g33, t = exps
    return (a1 + 2 * g11 + g12 + g13 + t,
            a2 + 2 * g22 + g12 + g23 + t,
            a3 + 2 * g33 + g13 + g23 + t)


def drop_zeros(d):
    return {k: v for k, v in d.items() if v}


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main(argv):
    errors = []
    counts = {}
    hashes = {}
    if len(argv) != 3:
        die({"success": False, "errors": ["usage: check.py SOURCE_DIRECTORY OUTPUT_CSV"]}, 2)

    src = Path(argv[1])
    out_path = Path(argv[2])
    feat_path = src / "features.csv"
    states_path = src / "states.csv"
    for p in (feat_path, states_path, out_path):
        if not p.is_file():
            errors.append("missing file: %s" % p)

    if errors:
        die({"success": False, "errors": errors, "counts": counts, "sha256": hashes})

    hashes = {
        "features.csv": sha256_file(feat_path),
        "states.csv": sha256_file(states_path),
        "output_csv": sha256_file(out_path),
    }

    try:
        feat_rows = read_csv(feat_path)
        state_rows = read_csv(states_path)
        out_rows = read_csv(out_path)
    except Exception as exc:
        die({"success": False, "errors": ["csv read failed: %s" % exc],
             "counts": counts, "sha256": hashes})

    source = {s: {} for s in range(NSTATE)}
    unique_exps = set()
    source_keys = set()
    coefs_for_gcd = []
    for i, row in enumerate(feat_rows, 2):
        try:
            st = parse_int(row["state"], "state")
            exp_s = str(row["exponent"]).strip()
            cre = parse_fraction(row["coef_real"])
            cim = parse_fraction(row["coef_imag"])
        except Exception as exc:
            errors.append("features.csv line %d: %s" % (i, exc))
            continue
        if st < 0 or st >= NSTATE:
            errors.append("features.csv line %d: state %d out of range" % (i, st))
            continue
        if len(exp_s) != 12 or any(ch < "0" or ch > "9" for ch in exp_s):
            errors.append("features.csv line %d: exponent is not 12 digits" % i)
            continue
        if cim != 0:
            errors.append("features.csv line %d: coefficient is not real" % i)
        if cre.denominator != 1:
            errors.append("features.csv line %d: coefficient is not integer" % i)
        exp = tuple(int(ch) for ch in exp_s)
        key = (st, exp)
        if key in source_keys:
            errors.append("features.csv line %d: duplicate state/exponent" % i)
        source_keys.add(key)
        unique_exps.add(exp)
        if cre:
            source[st][exp] = source[st].get(exp, 0) + cre
            coefs_for_gcd.append(abs(int(cre)))

    for st in range(NSTATE):
        source[st] = drop_zeros(source[st])

    labels = {}
    seen_states = set()
    for i, row in enumerate(state_rows, 2):
        try:
            st = parse_int(row["state"], "state")
            lab = str(row["labels"]).strip()
            if parse_fraction(row["norm2"]) <= 0:
                raise ValueError("nonpositive norm")
        except Exception as exc:
            errors.append("states.csv line %d: %s" % (i, exc))
            continue
        if st < 0 or st >= NSTATE:
            errors.append("states.csv line %d: state %d out of range" % (i, st))
            continue
        if st in seen_states:
            errors.append("states.csv line %d: duplicate state %d" % (i, st))
        seen_states.add(st)
        if len(lab) != 6 or any(ch < "0" or ch > "9" for ch in lab):
            errors.append("states.csv line %d: labels is not six digits" % i)
            continue
        labels[st] = tuple(int(ch) for ch in lab[3:])

    if seen_states != set(range(NSTATE)):
        errors.append("states.csv does not cover states 0..46")
    if set(source) != set(range(NSTATE)):
        errors.append("features.csv does not cover states 0..46")
    if len(source_keys) != NTERM or len(feat_rows) != NTERM:
        errors.append("expected %d unique Cartesian terms, found %d" % (NTERM, len(source_keys)))
    if coefs_for_gcd:
        g = 0
        for c in coefs_for_gcd:
            g = gcd(g, c)
        if g != 1:
            errors.append("source coefficients are not primitive (gcd=%d)" % g)

    for st, dictionary in source.items():
        if st not in labels or not dictionary:
            errors.append("missing feature %d" % st)
            continue
        for exp in dictionary:
            degree = tuple(sum(exp[4*j:4*j+4]) for j in range(3))
            if degree != labels[st]:
                errors.append("source multidegree mismatch in state %d" % st)
    expected = {
        "features.csv": "213c0bffcc16d64634324f3ea9b9c10df45814afd8ce8f829f115d4819138684",
        "states.csv": "eabd3fbfe65bfcadfc9ee0724e3856971bdbe808c30c19565a607894ada637d7",
    }
    for key, digest in expected.items():
        if hashes[key] != digest:
            errors.append("wrong pinned input: " + key)

    gens = generators()
    expanded = {s: {} for s in range(NSTATE)}
    out_keys = set()
    out_states = set()
    for i, row in enumerate(out_rows, 2):
        try:
            st = parse_int(row["state"], "state")
            exps = tuple(parse_int(row[name], name) for name in GENS)
            coef = parse_fraction(row["coefficient"])
        except Exception as exc:
            errors.append("output line %d: %s" % (i, exc))
            continue
        if st < 0 or st >= NSTATE:
            errors.append("output line %d: state %d out of range" % (i, st))
            continue
        out_states.add(st)
        key = (st,) + exps
        if key in out_keys:
            errors.append("output line %d: duplicate output key" % i)
        out_keys.add(key)
        if any(e < 0 or e > 2 for e in exps):
            errors.append("output line %d: generator exponent outside 0..2" % i)
        if exps[-1] > 1 or exps[-1] < 0:
            errors.append("output line %d: T exponent exceeds 1" % i)
        if st in labels and weighted_degrees(exps) != labels[st]:
            errors.append("output line %d: weighted degree %s != labels[3:] %s"
                          % (i, weighted_degrees(exps), labels[st]))
        if any(e < 0 or e > 2 for e in exps) or exps[-1] > 1:
            continue
        padd(expanded[st], expand_monomial(exps, coef, gens))

    if out_states != set(range(NSTATE)):
        errors.append("output CSV does not cover states 0..46")

    for st in range(NSTATE):
        expanded[st] = drop_zeros(expanded[st])
        if expanded[st] != source[st]:
            errors.append("state %d coefficient dictionary mismatch" % st)

    if source[0] != {ZERO: Fraction(1)} or expanded[0] != {ZERO: Fraction(1)}:
        errors.append("state 0 is not the constant 1")

    counts = {
        "states": NSTATE,
        "feature_rows": len(feat_rows),
        "unique_cartesian_terms": len(source_keys),
        "state_rows": len(state_rows),
        "output_rows": len(out_rows),
        "output_keys": len(out_keys),
        "mismatch_states": sum(1 for st in range(NSTATE) if expanded[st] != source[st]),
    }
    payload = {
        "success": not errors,
        "counts": counts,
        "sha256": hashes,
        "errors": errors,
    }
    die(payload, 0 if not errors else 1)


if __name__ == "__main__":
    main(sys.argv)

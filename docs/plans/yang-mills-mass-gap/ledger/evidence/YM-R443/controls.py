#!/usr/bin/env python3
"""R443 exact inputs and electric trace ratio reduction."""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isqrt, prod
from pathlib import Path

Q = 10**45
S = 10**22
T = F("2.3898")
MODES = ("full", "ext")


def require(test, message):
    if not test:
        raise ValueError(message)


def bessel_series(order):
    z = (T / 2) ** 2
    term = lo = F(1, factorial(order))
    for k in range(1, 81):
        term *= z / (k * (k + order))
        lo += term
    ratio = z / (81 * (81 + order))
    return lo, lo + term * ratio / (1 - ratio)


@lru_cache(None)
def bessel_bounds(i):
    if i == 0:
        return F(1), F(1)
    lo, hi = bessel_series(i + 1)
    dlo, dhi = bessel_series(1)
    mult = Q * (T / 2) ** i
    m = (mult * lo / dhi).__floor__()
    require(m == (mult * hi / dlo).__floor__(), f"Bessel rounding undecided at {i}")
    return F(m, Q), F(m + 1, Q)


@lru_cache(None)
def primes(k, weights):
    threshold = sum((i + 1) ** 2 * w for i, w in enumerate(weights)) ** 24
    step = 6 * k + 4
    p = (2**25 // step) * step + 1
    modulus, out = 1, []
    while modulus <= threshold:
        require(p > 3, "ran out of admissible primes")
        if all(p % j for j in range(3, isqrt(p) + 1, 2)):
            modulus *= p
            out.append(p)
        p -= step
    return tuple(out)


def cases(phase):
    if phase == "pilot":
        return {0: (1, 0, (1, 1)), 1: (2, 0, (1, 1, 1)), 2: (2, 0, (4, 2, 1))}
    return {
        100 * n + k: (k, n, tuple((S * bessel_bounds(i)[0] ** n).__floor__()
                                 for i in range(k + 1)))
        for n in (2, 4, 6) for k in (4, 6, 8)
    }


def input_rows(specs):
    for label, (k, _, weights) in specs.items():
        for p in primes(k, weights):
            print(label, k, p, *weights)


def parse(paths, specs):
    out = {}
    for path in paths:
        for line in path.read_text(encoding="ascii").splitlines():
            tag, case, p, *raw = line.split()
            case, p, v = int(case), int(p), tuple(map(int, raw))
            key = (tag, case, p)
            require(tag in MODES and case in specs and key not in out, f"unexpected row {key}")
            require(len(v) == 8 and all(0 <= x < p for x in v), "bad residue")
            out[key] = v
    return out


def parity(a, b):
    return 1 - 2 * ((a & b).bit_count() % 2)


def crt_sectors(out, tag, label, k, weights):
    combined, modulus = [0] * 8, 1
    for p in primes(k, weights):
        v = out[tag, label, p]
        unit = pow(modulus, -1, p) * pow(8, -1, p)
        for s, c in enumerate(combined):
            rhs = sum(parity(m, s) * x for m, x in enumerate(v))
            update = ((rhs - 8 * c) * unit) % p
            combined[s] += update * modulus
        modulus *= p
    require(sum(combined) <= sum((i + 1) ** 2 * w for i, w in enumerate(weights)) ** 24,
            "CRT exceeded unrestricted trace")
    for p in primes(k, weights):
        reconstructed = tuple(
            sum(parity(m, s) * x for s, x in enumerate(combined)) % p for m in range(8)
        )
        require(reconstructed == out[tag, label, p], "twist reconstruction failed")
    return combined


def exact_k1(mode):
    """Independent rank control from even flows and local Catalan multiplicities."""
    edges = [(v, v ^ (1 << a), a) for v in range(8) for a in range(3)
             if not (mode == "ext" and v < 4 and a < 2 and (v >> a) & 1 == 0)]
    adj = [[] for _ in range(8)]
    edge_masks, seam = [0] * 8, [0] * 3
    for i, (v, w, a) in enumerate(edges):
        adj[v].append((w, i))
        adj[w].append((v, i))
        edge_masks[v] |= 1 << i
        edge_masks[w] |= 1 << i
        if (v >> a) & 1:
            seam[a] |= 1 << i
    tree, todo, route = set(), [0], {0: 0}
    for v in todo:
        for w, i in adj[v]:
            if w not in route:
                tree.add(i)
                todo.append(w)
                route[w] = route[v] ^ (1 << i)
    require(len(route) == 8, "disconnected patch complement")
    even = [0]
    for i, (v, w, _) in enumerate(edges):
        if i not in tree:
            cycle = route[v] ^ route[w] ^ (1 << i)
            even += [mask ^ cycle for mask in even]
    catalan = [comb(2 * l, l) // (l + 1) for l in range(4)]
    result = [0] * 8
    for mask in even:
        degrees = [(mask & m).bit_count() for m in edge_masks]
        require(all(deg % 2 == 0 for deg in degrees), "nonzero incidence boundary")
        sector = sum(((mask & m).bit_count() % 2) << a for a, m in enumerate(seam))
        result[sector] += prod(catalan[deg // 2] for deg in degrees)
    return result


def tail(edges, k, n):
    i = k + 1
    b = (T / 2) ** i / factorial(i + 1)
    r = F(i + 2, i + 1) ** 2 * (T / (2 * (i + 2))) ** n
    first = (i + 1) ** 2 * b ** n
    require(r < 1, "invalid factorial tail estimate")
    rounding = sum((j + 1) ** 2 for j in range(1, k + 1)) * (F(n, Q) + F(1, S))
    return edges * (rounding + first / (1 - r))


def coefficient(a, n):
    d = a ** 4
    return d * sum(d ** j for j in range(n)) / (4 * (1 - d))


def rounding(x, high, digits=14):
    scale = 10**digits
    num = (scale * x).__ceil__() if high else (scale * x).__floor__()
    a, b = divmod(num, scale)
    return f"{a}.{b:0{digits}d}"


def compare(args):
    specs = cases(args.phase)
    expected = {(g, c, p) for g in MODES for c, (k, _, w) in specs.items() for p in primes(k, w)}
    orig = parse([args.original], specs)
    other = parse(args.independent, specs)
    require(set(orig) == set(other) == expected, "incomplete twist tables")
    for key in expected:
        require(orig[key] == other[key], f"independent mismatch at {key}")
    print("matched", len(orig), "records", 8 * len(orig), "twists", sep="\t")
    for filename, keep in ((args.drop_both, False), (args.lost_seam, True)):
        if filename:
            variant = parse([filename], specs)
            require(expected <= set(variant), "incomplete mutant read")
            keys = [key for key in expected if key[0] == "ext"]
            require(any(variant[key] != orig[key] for key in keys), "mutant remained invisible")
            require(all(variant[key][0] == orig[key][0] for key in keys) == keep,
                    "mutant made the wrong change to untwisted rows")
            print("mutant", "lost-seam" if keep else "drop-both", "rejected", sep="\t")
    if args.equivalent_seams:
        equivalent = parse([args.equivalent_seams], specs)
        require(equivalent == orig, "paired lower seam omissions should be equivalent")
        print("mutant", "paired-seam-equivalence", "matched", sep="\t")
    bounds = {}
    for case, (k, n, w) in specs.items():
        full, ext = [crt_sectors(orig, mode, case, k, w) for mode in MODES]
        require(sum(full) > sum(ext) > 0, "exterior rank or trace is out of range")
        if not n:
            if k == 1:
                require(full == exact_k1("full") and ext == exact_k1("ext") and all(ext),
                        "K=1 even-flow control failed")
            print(case, "full", *full, "ext", *ext, sep="\t")
            continue
        x, y = F(sum(ext), S**20), F(sum(full), S**24)
        te, tf = tail(20, k, n), tail(24, k, n)
        if max(te, tf) >= 1:
            print("unresolved", case, "tail at least one", sep="\t")
            continue
        lo, hi = x * (1 - tf) / y, min(F(1), x / ((1 - te) * y))
        require(0 < lo <= hi, "invalid directed ratio")
        a0, a1 = bessel_bounds(1)
        vals = (lo, hi, lo * coefficient(a0, n), hi * coefficient(a1, n))
        print("bounds", case, *(rounding(v, i % 2) for i, v in enumerate(vals)), sep="\t")
        bounds[case] = (lo, hi)
    if 608 in bounds:
        lo, hi = bounds[608]
        print("prediction-n6", "pass" if F(99, 100) < lo <= hi < 1 else "unresolved")
    if 208 in bounds and 608 in bounds:
        print("prediction-period-order", "pass" if bounds[608][0] > bounds[208][1] else "unresolved")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="cmd", required=True)
    make = subs.add_parser("input")
    make.add_argument("phase", choices=("pilot", "full"))
    read = subs.add_parser("compare")
    read.add_argument("phase", choices=("pilot", "full"))
    read.add_argument("--original", type=Path, required=True)
    read.add_argument("--independent", type=Path, nargs="+", required=True)
    read.add_argument("--drop-both", type=Path)
    read.add_argument("--lost-seam", type=Path)
    read.add_argument("--equivalent-seams", type=Path)
    args = parser.parse_args()
    if args.cmd == "input":
        input_rows(cases(args.phase))
    else:
        compare(args)


if __name__ == "__main__":
    main()

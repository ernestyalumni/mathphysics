"""Exact rational enclosures for the registered YM-R418 torus."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, prod
from pathlib import Path
import sys

LABELS = ("vacuum", "scalar1", "scalar2", "pair2", "scalar3", "pair3", "triple3")
KEYS = [(label, m) for label in LABELS for m in range(7)]
FIXTURES = ((F(1, 16), F(0)), (F(0), F(1, 4)), (F(1, 16), F(1, 8)),
            (F(1, 16), F(3, 16)), (F(1, 16), F(1, 4)), (F(1, 16), F(1, 2)))
CUTOFF = 8
TARGET = F(1, 45)


def multiply(left, right):
    """Monomials store degree in four-bit fields, with no carry at degrees used."""
    result = defaultdict(int)
    for key, coeff in left.items():
        for other, factor in right.items():
            result[key + other] += coeff * factor
    return {k: v for k, v in result.items() if v}


def coordinate(link, index):
    return 1 << (16 * link + 4 * index)


def cross_sum():
    result = defaultdict(int)
    for i, j in combinations(range(3), 2):
        for a, b in combinations((1, 2, 3), 2):
            p = coordinate(i, a) + coordinate(j, b)
            q = coordinate(i, b) + coordinate(j, a)
            for degree, coeff in multiply({p: 1, q: -1}, {p: 1, q: -1}).items():
                result[degree] += coeff
    return dict(result)


def state_polynomials():
    scalar = [coordinate(i, 0) for i in range(3)]
    dot = {coordinate(0, i) + coordinate(1, i): 1 for i in (1, 2, 3)}
    determinant = {}
    for indices in permutations((1, 2, 3)):
        inversions = sum(a > b for a, b in combinations(indices, 2))
        determinant[sum(coordinate(i, c) for i, c in enumerate(indices))] = (-1) ** inversions
    return (
        ({0: 1}, F(1)),
        ({scalar[0]: 1}, F(4)),
        ({sum(scalar[:2]): 1}, F(16)),
        (dot, F(16, 3)),
        ({sum(scalar): 1}, F(64)),
        ({m + scalar[2]: c for m, c in dot.items()}, F(64, 3)),
        (determinant, F(64, 6)),
    )


@cache
def moment_numerator(field, max_pairs):
    counts = tuple((field >> (4 * i)) & 15 for i in range(4))
    if any(c % 2 for c in counts):
        return 0
    pairs = sum(counts) // 2
    if pairs > max_pairs:
        raise ValueError("monomial exceeds registered degree bound")
    return (prod(prod(range(c - 1, 1, -2)) for c in counts)
            * prod(4 + 2 * i for i in range(pairs, max_pairs)))


def haar_polynomial(poly, max_pairs):
    denom = prod(4 + 2 * i for i in range(max_pairs)) ** 3
    total = 0
    for degree, coeff in poly.items():
        m0 = moment_numerator(degree & 65535, max_pairs)
        m1 = moment_numerator((degree >> 16) & 65535, max_pairs)
        m2 = moment_numerator((degree >> 32) & 65535, max_pairs)
        total += coeff * m0 * m1 * m2
    return F(total, denom)


def make_moments():
    c = cross_sum()
    states = [(multiply(p, p), factor) for p, factor in state_polynomials()]
    powers = {0: 1}
    output = {label: [] for label in LABELS}
    for degree in range(7):
        for name, (poly, factor) in zip(LABELS, states, strict=True):
            output[name].append(factor * haar_polynomial(multiply(powers, poly), degree + 1))
        if degree != 6:
            powers = multiply(powers, c)
    return output


def read_moments(path):
    with Path(path).open(newline="", encoding="ascii") as f:
        rows = list(csv.reader(f))
    if len(rows) != len(KEYS):
        raise ValueError("incomplete moment list")
    output = defaultdict(list)
    for key, row in zip(KEYS, rows, strict=True):
        label, degree, numerator, denominator = row
        if (label, int(degree)) != key:
            raise ValueError("incorrect label or moment order")
        val = F(int(numerator), int(denominator))
        if val < 0 or val > 3 ** int(degree) or (int(degree) == 0 and val != 1):
            raise ValueError("invalid normalized magnetic moment")
        output[label].append(val)
    return dict(output)


def magnetic_bounds(moments, coupling):
    terms = [v * (-2 * coupling) ** m / factorial(m) for m, v in enumerate(moments)]
    return max(F(0), sum(terms[:6])), min(F(1), sum(terms))


def bessel_series(k, x):
    """S_k(x) with x=t^2/4, retaining terms through power twelve."""
    term = total = F(1)
    for n in range(1, 13):
        term *= x / (n * (k + 1 + n))
        total += term
    first = term * x / (13 * (k + 14))
    ratio = x / (14 * (k + 15))
    return total, total + first / (1 - ratio)


def factorial_envelope(k, t):
    return (t / 2) ** k / factorial(k + 1)


def electric_bounds(k, t):
    if k == 0:
        return F(1), F(1)
    lower0, upper0 = bessel_series(0, t * t / 4)
    lowerk, upperk = bessel_series(k, t * t / 4)
    a = factorial_envelope(k, t)
    return a * lowerk / upper0, min(a, a * upperk / lower0)


def invariants(k, l, m):
    return sum(max(0, min(m, a + b) - abs(a - b) + 1)
               for a in range(k + 1) for b in range(l + 1))


def tail_squared(electric, t):
    partial = [F(0) for _ in range(8)]
    for k, l, m in product(range(CUTOFF + 1), repeat=3):
        if max(k, l, m) < 2:
            continue
        parity = (k & 1) + 2 * (l & 1) + 4 * (m & 1)
        partial[parity] += invariants(k, l, m) * prod(electric[j][1] ** 2 for j in (k, l, m))
    caps = [(k + 1) * factorial_envelope(k, t) ** 2 for k in range(CUTOFF + 2)]
    prefix = sum(caps[:-1])
    ratio = (t / 2) ** 2 / ((CUTOFF + 2) * (CUTOFF + 3))
    outside = caps[-1] / (1 - ratio)
    return tuple(partial), (prefix + outside) ** 3 - prefix ** 3


def retained_rows():
    rows = []
    labels_by_size = ((LABELS[0],), (LABELS[1],), (LABELS[2], LABELS[3]),
                      (LABELS[4], LABELS[5], LABELS[5], LABELS[5], LABELS[6]))
    for mask in range(8):
        for label in labels_by_size[mask.bit_count()]:
            rows.append((mask, label))
    return rows


def verify_inventory(basis, partial, outside, t):
    expected = [invariants(*(q >> axis & 1 for axis in range(3))) for q in range(8)]
    if [sum(mask == q for mask, _ in basis) for q in range(8)] != expected:
        raise ValueError("incomplete retained electric parity sectors")
    if len(partial) != 8 or any(x < 0 for x in partial) or outside < 0:
        raise ValueError("invalid upper trace certificate")
    if t > 0 and (any(x == 0 for x in partial) or outside == 0):
        raise ValueError("unaccounted high-spin tail or parity sector")


def exponential_at_target():
    lower = sum(TARGET ** m / factorial(m) for m in range(7))
    upper = lower + TARGET ** 7 / factorial(7) / (1 - TARGET / 8)
    return lower, upper


def enclose(moments, spatial, temporal):
    basis = retained_rows()
    electric = tuple(electric_bounds(j, temporal) for j in range(CUTOFF + 1))
    cut_tail, exterior = tail_squared(electric, temporal)
    verify_inventory(basis, cut_tail, exterior, temporal)
    high_trace = sum(cut_tail) + exterior
    eta = factorial_envelope(2, temporal)
    low_values, high_values = [], []
    mix = F(0)
    first_moments = {}
    for label, table in moments.items():
        first_moments[label] = magnetic_bounds(table, spatial)
    for mask, label in basis:
        count = mask.bit_count()
        lo_d, hi_d = (x ** count for x in electric[1])
        lower, upper = first_moments[label]
        _, square_upper = magnetic_bounds(moments[label], 2 * spatial)
        variance = square_upper - lower ** 2
        if variance < 0:
            raise ValueError("negative variance enclosure")
        low_values.append(lo_d * lower)
        high_values.append(hi_d * upper)
        mix += eta * hi_d * variance
    z2_upper = sum(mu ** 2 for mu in high_values) + 2 * mix + high_trace
    p_lower = sum(mu ** 4 for mu in low_values) / z2_upper ** 2
    b = max(high_values)
    vacuum_upper = min(F(1), b + mix / (b - eta)) if b > eta else F(1)
    # Delete one Ritz eigenvalue, namely the largest. Summing the rest of the
    # lower endpoints gives a safe bound even if some intervals overlap.
    s_lower = (sum(mu ** 2 for mu in low_values) - max(low_values) ** 2) / vacuum_upper ** 2
    p_upper = ((1 + min(s_lower ** 2, s_lower)) / (1 + s_lower) ** 2)
    if not 0 < p_lower <= p_upper <= 1:
        raise ValueError("inconsistent rational purity enclosure")
    if temporal == 0:
        # At zero temporal coupling D is the constant rank-one projector.
        if high_trace != 0 or mix != 0 or len([v for v in high_values if v > 0]) != 1:
            raise ValueError("electric rank-one control failed")
        p_lower = p_upper = F(1)
    if spatial == 0 and (mix != 0 or any(v != (F(1), F(1)) for v in first_moments.values())):
        raise ValueError("decoupled magnetic control failed")
    elo, ehi = exponential_at_target()
    verdict = "PASSES" if p_lower * elo >= 1 else "EXCLUDES" if p_upper * ehi < 1 else "OPEN"
    return verdict, p_lower, p_upper, mix, high_trace


def show_interval(lo, hi, digits=12):
    scale = 10 ** digits
    low = (lo * scale).numerator // (lo * scale).denominator
    high = -((-hi * scale).numerator // (-hi * scale).denominator)
    render = lambda n: f"{n // scale}.{n % scale:0{digits}d}"
    return "[" + render(low) + ", " + render(high) + "]"


def upper_decimal(x):
    return show_interval(F(0), x).split(", ")[1][:-1]


def report(moments):
    for i, (s, t) in enumerate(FIXTURES):
        verdict, lo, hi, mix, tail = enclose(moments, s, t)
        required = {0: "PASSES", 1: "EXCLUDES", 2: "PASSES", 5: "EXCLUDES"}
        if i in required and verdict != required[i]:
            raise ValueError(f"registered prediction failed at fixture {i}: {verdict}")
        print(f"s={s} t={t} P={show_interval(lo, hi)} {verdict} "
              f"mix<={upper_decimal(mix)} tail<={upper_decimal(tail)}")


def main():
    args = sys.argv[1:]
    if args == ["moments"]:
        result = make_moments()
        for label, degree in KEYS:
            v = result[label][degree]
            print(f"{label},{degree},{v.numerator},{v.denominator}")
        return
    if len(args) == 3 and args[0] == "check":
        if Path(args[1]).samefile(args[2]):
            raise ValueError("moment inputs must be distinct files")
        ours, independent = (read_moments(p) for p in args[1:])
        if ours != independent:
            raise ValueError("independent exact Haar moments differ")
        print("PASS 49 exact Haar moments independently reproduced")
        report(ours)
        return
    raise SystemExit("usage: certify.py moments | certify.py check MOMENTS.csv INDEPENDENT.csv")


if __name__ == "__main__":
    main()

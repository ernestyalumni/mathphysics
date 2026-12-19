#!/usr/bin/env python3
"""N28c matrix-inertia secondary analysis; depends on the frozen N28 reader."""
import argparse
from collections import Counter
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "YM-N28"))
import reduce as base  # noqa: E402

DIM = 4


def orbit_momenta(key, L):
    """Expand signs and permutations directly from the folded class key."""
    return {
        ordering
        for signed in itertools.product(*({k, (-k) % L} for k in key))
        for ordering in itertools.permutations(signed)
    }


def orbit_factor(label, key, mult, L):
    kind, cid = label
    if kind == "E":
        base.require(key == () and mult == 2, "unexpected E representation")
        return 1, 1
    orbit = orbit_momenta(key, L)
    base.require(len(orbit) * (3 if kind == "P" else 1) == mult,
                 "incorrect independent orbit size")
    real = all(k in (0, L//2) for k in key)
    rank = 1 if real else 2
    if kind == "G":
        representatives = {
            min(tuple(sorted(k)), tuple(sorted((-x) % L for x in k)))
            for k in orbit
        }
        count = len(representatives)
        return rank * count, count
    base.require(kind == "P", "unknown channel")
    return rank, 1


def interval_product(a, b):
    products = [x*y for x in (a.low, a.high) for y in (b.low, b.high)]
    return base.Interval(min(products), max(products))


def correlation_matrices(values, gb):
    """Exact rational symmetric interval for each of the five delays."""
    output = []
    for t in range(base.TIMES):
        mat = [[None for _ in range(DIM)] for _ in range(DIM)]
        for pair, (i, j) in enumerate(base.PAIRS):
            value = values[pair*base.TIMES+t]
            if gb is not None:
                subtraction = gb[i].square() if i == j else interval_product(gb[i], gb[j])
                value = value - subtraction
            mat[i][j] = mat[j][i] = value
        output.append(mat)
    return output


def loewner_bounds(matrix):
    width = len(matrix)
    midpoint = [[(v.low+v.high)/2 for v in row] for row in matrix]
    radii = [sum((v.high-v.low)/2 for v in row) for row in matrix]
    lower = [row[:] for row in midpoint]
    upper = [row[:] for row in midpoint]
    for i in range(width):
        lower[i][i] -= radii[i]
        upper[i][i] += radii[i]
    return lower, upper


def common_integer_matrices(*matrices):
    """Clear denominators by one common positive scale."""
    denominator = math.lcm(
        *(value.denominator for mat in matrices for row in mat for value in row)
    )
    return [
        [[int(value*denominator) for value in row] for row in mat]
        for mat in matrices
    ]


def integer_inertia(matrix):
    """Exact congruences, with a positive scaling after every pivot."""
    mat = [row[:] for row in matrix]
    positive = negative = zero = 0
    while mat:
        n = len(mat)
        pivots = [i for i in range(n) if mat[i][i] != 0]
        if pivots:
            i = pivots[0]
            pivot = mat[i][i]
            sign = 1 if pivot > 0 else -1
            if sign > 0:
                positive += 1
            else:
                negative += 1
            other = [j for j in range(n) if j != i]
            mat = [
                [abs(pivot)*mat[a][b] - sign*mat[a][i]*mat[i][b]
                 for b in other]
                for a in other
            ]
        else:
            pair = next(
                ((i, j) for i in range(n) for j in range(i+1, n) if mat[i][j]),
                None,
            )
            if pair is None:
                zero += n
                break
            i, j = pair
            pivot = mat[i][j]
            sign = 1 if pivot > 0 else -1
            positive += 1
            negative += 1
            other = [k for k in range(n) if k != i and k != j]
            mat = [
                [abs(pivot)*mat[a][b] -
                 sign*(mat[a][i]*mat[j][b] + mat[a][j]*mat[i][b])
                 for b in other]
                for a in other
            ]
        if mat:
            divisor = math.gcd(*(v for row in mat for v in row))
            if divisor > 1:
                mat = [[v//divisor for v in row] for row in mat]
    return positive, negative, zero


def rational_inertia(matrix):
    return integer_inertia(common_integer_matrices(matrix)[0])


class MatrixGrid:
    """Monotone exact H(x) inertia at integer grid points."""

    def __init__(self, lower_next, upper, delta, T, t):
        self.upper_inertia = rational_inertia(upper)
        left = [row[:] for row in lower_next]
        for i in range(len(left)):
            left[i][i] -= 4*delta
        self.left, self.right = common_integer_matrices(left, upper)
        self.exponent = T-2*t
        self.grid_a = base.GRID**self.exponent
        self.grid_prev = base.GRID**(self.exponent-1)
        self.cache = {}

    def positive(self, m):
        if m not in self.cache:
            prev = m**(self.exponent-1)
            numerator = m*self.grid_prev + base.GRID*prev
            denominator = self.grid_a + m*prev
            matrix = [
                [denominator*a - numerator*b for a, b in zip(left, right)]
                for left, right in zip(self.left, self.right)
            ]
            self.cache[m] = integer_inertia(matrix)[0]
        return self.cache[m]

    def gate(self):
        if self.upper_inertia[1]:
            return "UPPER_NOT_PSD"
        if self.positive(base.GRID):
            return "POSITIVE_AT_ONE"
        return None

    def invert(self, threshold):
        if self.positive(0) < threshold:
            return 0, None
        lo, hi = 0, base.GRID
        while hi-lo > 1:
            m = (lo+hi)//2
            if self.positive(m) >= threshold:
                lo = m
            else:
                hi = m
        return lo, {
            "positive_at_grid": self.positive(lo),
            "positive_at_next_grid": self.positive(hi),
            "required_positive": threshold,
        }


def matrix_candidates(bounds, delta, T, factor):
    ranks = 1 + (DIM-1)//factor
    best = [0]*ranks
    selected = [None]*ranks
    incompatible = []
    for t in range(base.TIMES-1):
        grid = MatrixGrid(bounds[t+1][0], bounds[t][1], delta, T, t)
        issue = grid.gate()
        if issue:
            incompatible.append({
                "t": t, "reason": issue,
                "upper_inertia": grid.upper_inertia,
                "positive_at_one": None if issue == "UPPER_NOT_PSD" else grid.positive(base.GRID),
            })
            continue
        for j in range(ranks):
            m, proof = grid.invert(1+factor*j)
            if m > best[j]:
                best[j] = m
                selected[j] = {"t": t, **proof}
    return best, selected, incompatible


def scalar_candidates(forms, delta, T):
    best = 0
    selected = None
    incompatible = []
    counts = Counter()
    for numer, vec in forms:
        for t in range(base.TIMES-1):
            m, ratio, status = base.ratio_test(vec, T, t, delta)
            counts[status] += 1
            if status == "INCOMPATIBLE":
                incompatible.append({
                    "vector": numer, "t": t, "ratio": base.exact_string(ratio),
                })
            if m > best:
                best = m
                selected = {
                    "vector": numer, "t": t, "ratio": base.exact_string(ratio),
                    "next_low": base.exact_string(vec[t+1].low),
                    "prev_high": base.exact_string(vec[t].high),
                }
    return best, selected, incompatible, dict(counts)


def one_test(reference, factors, all_values, directions, T, k, d_denom, gstar):
    """One fixed envelope and candidate seed. No adaptive nuisance reduction."""
    n = T//4
    denom = base.GRID**n
    width = len(base.PAIRS)*base.TIMES
    scalar_num = scalar_sq = sum_num = sum_sq_num = 0
    scalar_bad = []
    matrix_bad = []
    records = []
    contribution = Counter()
    extra_ranks = 0
    for ix, (label, (key, mult)) in enumerate(reference.items()):
        kind, cid = label
        factor, b = factors[label]
        vec_intervals = all_values[ix*width:(ix+1)*width]
        gb = all_values[-4:] if label == ("G", 0) else None
        delta = base.nuisance(kind, gstar, label == ("G", 0))
        forms = [(num, base.vector_correlators(vec_intervals, num, gb))
                 for num in directions[label]]
        single, choice, bad_scalar, counts = scalar_candidates(forms, delta, T)
        bounds = [loewner_bounds(mat) for mat in correlation_matrices(vec_intervals, gb)]
        matrix, selected, bad_matrix = matrix_candidates(bounds, delta, T, factor)
        merged = matrix[:]
        merged[0] = max(single, merged[0])
        base.require(all(a >= b for a, b in zip(merged, merged[1:])),
                     "ordered rank thresholds increased")
        scalar_num += mult*single**n
        scalar_sq += mult*single**(2*n)
        numer = [m**n for m in merged]
        sum_num += mult*sum(numer)
        sum_sq_num += mult*sum(y*y for y in numer)
        contribution[kind] += mult*sum(numer)
        extra_ranks += mult*sum(x > 0 for x in merged[1:])
        scalar_bad.extend({"channel": kind, "class": cid, **item} for item in bad_scalar)
        matrix_bad.extend({"channel": kind, "class": cid, **item} for item in bad_matrix)
        ranks = []
        for j, m in enumerate(merged):
            if j == 0 and single >= matrix[0]:
                mode = "SCALAR" if choice is not None else "NO_SIGNAL"
                picked = choice
            else:
                mode = "MATRIX" if selected[j] is not None else "NO_SIGNAL"
                picked = selected[j]
            ranks.append({
                "rank": j+1, "x_grid": m, "source": mode, "choice": picked,
                "matrix_x_grid": matrix[j], "matrix_choice": selected[j],
            })
        records.append({
            "channel": kind, "class": cid, "key": key, "multiplicity": mult,
            "factor": factor, "representatives": b, "scalar_x_grid": single,
            "scalar_choice": choice, "scalar_counts": counts, "ranks": ranks,
        })
    result = base.comparison(sum_num, sum_sq_num, n, d_denom, gstar)
    scalar_comparison = base.comparison(scalar_num, scalar_sq, n, d_denom, gstar)
    result["status"] = (
        "UNRESOLVED_INTERVAL_INCOMPATIBILITY" if k == 6 and (scalar_bad or matrix_bad)
        else "CONDITIONAL_EXCLUSION" if result["g_exceeds"] or result["ratio_exceeds"]
        else "NO_EXCLUSION"
    )
    result.update(
        k=k, d_denom=d_denom, scalar_comparison=scalar_comparison,
        scalar_incompatible=scalar_bad, matrix_incompatible=matrix_bad,
        extra_states=extra_ranks,
        sum_y_gain=base.exact_string(Fraction(sum_num-scalar_num, denom)),
        channel_weights={kind: base.exact_string(Fraction(contribution[kind], denom))
                         for kind in ("G", "P", "E")},
        classes=records,
    )
    return result


def reduce(point):
    L, T = point["L"], point["T"]
    entries = point["streams"]
    base.require(len(entries) >= 2, "at least two manifest streams required")
    base.require(len({e["seed"] for e in entries}) == len(entries), "duplicate seeds")
    base.require(len({e["sha256"].lower() for e in entries}) == len(entries), "duplicate seals")
    reference = None
    reports = []
    streams = []
    for entry in entries:
        classes, mean, var, retained, report = base.stream_statistics(point, entry)
        base.require(reference is None or reference == classes, "class schemas differ")
        reference = classes
        reports.append(report)
        if retained:
            streams.append((mean, var, retained))
    output = {"point": point["point"], "L": L, "T": T, "beta": point["beta"],
              "streams": reports}
    if len(streams) != len(entries):
        output.update(status="UNRESOLVED_STREAM_INTEGRITY", tests=[])
        return output
    factors = {
        label: orbit_factor(label, key, mult, L) for label, (key, mult) in reference.items()
    }
    weights = np.asarray([s[2] for s in streams], dtype=float)
    weights /= np.sum(weights)
    means = np.stack([s[0] for s in streams])
    variances = np.stack([s[1] for s in streams])
    pooled = np.sum(weights[:, None]*means, axis=0)
    within = np.sum(weights[:, None]**2*variances, axis=0)
    between = len(streams)/(len(streams)-1)*np.sum(
        weights[:, None]**2*(means-pooled)**2, axis=0
    )
    se = np.sqrt(np.maximum(within, between))
    width = len(base.PAIRS)*base.TIMES
    directions = {}
    output["directions"] = []
    for ix, label in enumerate(reference):
        gb = pooled[-4:] if label == ("G", 0) else None
        adaptive, report = base.gevp_direction(pooled[ix*width:(ix+1)*width], gb)
        directions[label] = list(base.UNITS) + ([] if adaptive is None else [adaptive])
        output["directions"].append({"channel": label[0], "class": label[1], **report})
    tests = []
    for k in base.ENVELOPES:
        all_values = base.padded_intervals(pooled, se, k)
        for d_denom, gstar in base.SEED_BOUNDS:
            tests.append(one_test(reference, factors, all_values, directions, T, k, d_denom, gstar))
    output.update(status="COMPLETED_CONDITIONAL_REDUCTION", tests=tests)
    return output


def exact_matrix(values):
    return [[base.Interval(v, v) for v in row] for row in values]


def diagonal_signals(x_values, Z, T):
    return [
        exact_matrix([
            [(x_values[i]**t+x_values[i]**(T-t))/Z if i == j else Fraction(0)
             for j in range(DIM)]
            for i in range(DIM)
        ])
        for t in range(base.TIMES)
    ]


def fixture_result(x_values, gstar, d_denom):
    T, n = 24, 6
    Z = 1 + sum(x**T for x in x_values)
    bounds = [loewner_bounds(m) for m in diagonal_signals(x_values, Z, T)]
    delta = base.nuisance("G", gstar, rest=True)
    best, choices, bad = matrix_candidates(bounds, delta, T, 1)
    base.require(not bad, "unexpected incompatibility in diagonal fixture")
    actual = sorted(x_values, reverse=True)
    base.require(all(Fraction(m, base.GRID) <= x for m, x in zip(best, actual)),
                 "fixture overcounted an excitation weight")
    result = base.comparison(sum(m**n for m in best), sum(m**(2*n) for m in best),
                             n, d_denom, gstar)
    result.update(x_grid=best, actual=[base.exact_string(x) for x in actual])
    return result


def repeated_overlap_fixture(x, factor, n_states, matrix_rank, gstar, divisor=1):
    """A rational real part of complex overlap sums of specified total rank."""
    T = 24
    Z = 1+n_states*x**T
    matrices = [
        exact_matrix([
            [(x**t+x**(T-t))/(Z*divisor) if i == j and i < matrix_rank else Fraction(0)
             for j in range(DIM)]
            for i in range(DIM)
        ])
        for t in range(base.TIMES)
    ]
    best, selected, bad = matrix_candidates(
        [loewner_bounds(m) for m in matrices], base.nuisance("P", gstar), T, factor
    )
    base.require(not bad and sum(m > 0 for m in best) == 1, "complex rank was miscounted")
    base.require(Fraction(best[0], base.GRID) <= x, "complex fixture overcertified weight")
    return best


def controls():
    original = base.controls()
    d, gstar = base.SEED_BOUNDS[0]
    legal = fixture_result([Fraction(2,5), Fraction(7,20), Fraction(3,10), Fraction(1,4)], gstar, d)
    base.require(not (legal["g_exceeds"] or legal["ratio_exceeds"]), "excluded legal seed")
    above = fixture_result([Fraction(2,5)]*3 + [Fraction(3,10)], gstar, d)
    base.require(above["g_exceeds"] or above["ratio_exceeds"], "lost multi-state above-seed fixture")
    base.require(Fraction(max(above["x_grid"]), base.GRID)**6 < gstar,
                 "above-seed fixture scalar already passed g-star")
    complex_rank = repeated_overlap_fixture(Fraction(2,5), 2, 2, 2, gstar)
    averaged_rank = repeated_overlap_fixture(Fraction(3,10), 4, 4, 4, gstar, divisor=2)

    orbit_check = {}
    for L in (12,14,16,18,20):
        counts = Counter()
        total = 0
        for key, mult in base.orbit_counts(L, 3).items():
            factor, representatives = orbit_factor(("G", 1), key, mult, L)
            if all(x in (0,L//2) for x in key):
                base.require(factor == 1, "self-conjugate orbit factor")
            counts[factor] += 1
            total += mult
        base.require(total == L**3, "signed orbit total")
        key = (1,2,3)
        base.require(orbit_factor(("G", 1), key, 48, L) == (8,4), "generic orbit quotient")
        orbit_check[L] = dict(counts)

    mat = [[2,3,0],[3,1,0],[0,0,0]]
    base.require(integer_inertia(mat) == (1,1,1), "diagonal Schur pivot")
    mat = [[0,3,0],[3,0,0],[0,0,0]]
    base.require(integer_inertia(mat) == (1,1,1), "off-diagonal Schur pivot")
    center = [[Fraction(2), Fraction(1,2)], [Fraction(1,2), Fraction(1)]]
    interval = [[base.Interval(value-Fraction(1,8), value+Fraction(1,8))
                 for value in row] for row in center]
    lower, upper = loewner_bounds(interval)
    for a,b,c in itertools.product((-1,1), repeat=3):
        edge = [[center[0][0]+Fraction(a,8), center[0][1]+Fraction(b,8)],
                [center[1][0]+Fraction(b,8), center[1][1]+Fraction(c,8)]]
        lowdiff = [[edge[i][j]-lower[i][j] for j in range(2)] for i in range(2)]
        highdiff = [[upper[i][j]-edge[i][j] for j in range(2)] for i in range(2)]
        base.require(rational_inertia(lowdiff)[1] == 0 and
                     rational_inertia(highdiff)[1] == 0, "row-radius endpoint enclosure")

    T = 24
    a,b = Fraction(1,4), Fraction(1,8)
    null = [(a**(T-t)*b**t+b**(T-t)*a**t)/(1+a**T+b**T)
            for t in range(base.TIMES)]
    matrices = [
        exact_matrix([[value if i == j == 0 else Fraction(0) for j in range(DIM)]
                      for i in range(DIM)])
        for value in null
    ]
    best, choices, bad = matrix_candidates([loewner_bounds(m) for m in matrices],
                                           base.nuisance("G",gstar,True), T, 1)
    base.require(not any(best) and not bad, "excited-only matrix null")
    return {
        "status": "PASS", "original_controls": original,
        "legal": legal, "above": above, "complex_rank_grid": complex_rank,
        "averaged_rank_grid": averaged_rank, "orbit_factors": orbit_check,
        "row_radius_endpoints": 8, "matrix_null": best,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    base.require(args.controls != bool(args.manifest), "choose controls or sealed manifest")
    result = controls() if args.controls else reduce(json.loads(args.manifest.read_text()))
    json.dump(result, sys.stdout, allow_nan=False, indent=2)
    print()


if __name__ == "__main__":
    main()

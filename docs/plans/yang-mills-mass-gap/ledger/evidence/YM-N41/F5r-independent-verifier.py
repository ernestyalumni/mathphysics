#!/usr/bin/env python3
"""Exact independent verification of the seven registered F5r candidates."""

import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
TESTS = (
    ("closed", F("0.03"), "U0"),
    ("open", F("0.04"), "U"),
    ("u", F("0.06"), "Z"),
    ("w0", F("0.025"), "U0"),
    ("w", F("0.22"), "U"),
    ("negative_w", F("0.10"), "U"),
    ("negative_u", F("0.05"), "Z"),
)
SEALS = {
    "forward": "c2e356a41bd1ded8ec1d2899930955b21a6f4f5bfb0e4e1c9c74f1597039e380",
    "inverse": "e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a",
    "mean": "c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489",
    "pairs": "175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8",
    "chart": "22fb865898ed7ff048330f9d6e633f2164d839ace9f491a9885dc09f9ebeaa53",
}
RAW_LOCAL = ((0, 0, 0), (1, 0, 0), (1, 0, 1), (1, 1, 0), (1, 1, 1))
RAW = list(itertools.product(RAW_LOCAL, repeat=3))
RAW_INDEX = {key: i for i, key in enumerate(RAW)}
LOCAL_INDEX = {key: i for i, key in enumerate(RAW_LOCAL)}
N = len(RAW)
GROUPS = list(itertools.product(range(2), repeat=3))
DEGREES = [math.prod(n + 1 for n in group) for group in GROUPS]
GROUP_OF = [GROUPS.index(tuple(rim[0] for rim in key)) for key in RAW]
Z4 = (0,) * 4
Z12 = (0,) * 12
ONE = {(0,) * 12: (1, 0)}
RAW_FIELDS = tuple(f"{f}{i}" for i in range(1, 4) for f in ("n", "p", "q"))
TOTAL_FIELDS = ("n1", "n2", "n3", "r1", "r2", "r3", "ell", "R", "A")
GAUSS_FIELDS = ("re_num", "re_den", "im_num", "im_den")
CHART_FIELDS = ("a1", "a2", "a3", "p", "q", "r", "omega")
DELTA = F(2, 10**20)
EPS = 6 * 8 * DELTA * 5**5 + 5**6 * ((1 + 285 * DELTA)**11 - 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def total_keys():
    keys = []
    for labels in GROUPS:
        for colors in itertools.product(*(range(0, 2*n + 1, 2) for n in labels)):
            r1, r2, r3 = colors
            for ell in range(abs(r1-r2), r1+r2+1, 2):
                for R in range(abs(ell-r3), ell+r3+1, 2):
                    for A in range(R+1):
                        keys.append((*labels, *colors, ell, R, A))
    return keys


TOTAL = total_keys()
CENTER = {
    R: [key for key in TOTAL if key[-2:] == (R, R//2)]
    for R in (0, 2, 4, 6)
}


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path, fields):
    with Path(path).open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream)
        require(tuple(next(reader)) == fields, "CSV header mismatch")
        for row in reader:
            require(len(row) == len(fields), "CSV row width")
            yield row


def rat(num, den):
    result = F(int(num), int(den))
    require(str(result.numerator) == num and str(result.denominator) == den,
            "noncanonical rational field")
    return result


def real(values):
    re = rat(*values[:2])
    im = rat(*values[2:])
    require(im == 0, "nonreal coefficient")
    return re


def read_map(path, inverse):
    fields = (*RAW_FIELDS, "tn1", "tn2", "tn3", *TOTAL_FIELDS[3:], "num", "den")
    mapping = defaultdict(dict)
    prior = None
    count = 0
    for row in rows(path, fields):
        label = tuple(map(int, row[:18]))
        require(prior is None or label > prior, "map lex order")
        prior = label
        raw = tuple(label[i:i+3] for i in (0, 3, 6))
        total = label[9:]
        require(raw in RAW_INDEX and total in TOTAL, "map key outside basis")
        idx = RAW_INDEX[raw]
        value = rat(*row[18:])
        require(value != 0, "sparse map includes zero")
        if inverse:
            mapping[total][idx] = value
        else:
            mapping[idx][total] = value
        count += 1
    require(count == 691, "map support count")
    require(set(mapping) == (set(TOTAL) if inverse else set(range(N))), "map coverage")
    return mapping


def check_inverse(outer, inner):
    for key, coeffs in outer.items():
        composed = defaultdict(F)
        for intermediate, factor in coeffs.items():
            for destination, coefficient in inner[intermediate].items():
                composed[destination] += factor * coefficient
        require({i: v for i, v in composed.items() if v} == {key: F(1)},
                "exact map composition")


def zero_matrix():
    return [[F(0) for _ in RAW] for _ in RAW]


def read_moments(mean_path, pair_path, inverse):
    mean = [F(0)] * N
    found = []
    for row in rows(mean_path, (*TOTAL_FIELDS, *GAUSS_FIELDS)):
        key = tuple(map(int, row[:9]))
        found.append(key)
        require(key in CENTER[0], "mean key not singlet")
        coefficient = real(row[9:])
        for i, factor in inverse[key].items():
            mean[i] += coefficient * factor
    require(found == CENTER[0], "mean coverage/order")
    pair_fields = ("moment", *("l_" + x for x in TOTAL_FIELDS),
                   *("r_" + x for x in TOTAL_FIELDS), *GAUSS_FIELDS)
    pair = {moment: zero_matrix() for moment in MOMENTS[1:]}
    expected = [(moment, left, right) for moment in MOMENTS[1:]
                for R, centers in CENTER.items() for left in centers for right in centers]
    found = []
    for row in rows(pair_path, pair_fields):
        moment = row[0]
        left = tuple(map(int, row[1:10]))
        right = tuple(map(int, row[10:19]))
        found.append((moment, left, right))
        R = left[-2]
        require(R in CENTER and left in CENTER[R] and right in CENTER[R],
                "pair key not same-color center")
        value = real(row[19:])
        if not value:
            continue
        for A in range(R+1):
            sign = (-1) if (A-R//2) % 2 else 1
            coeff = value * F(sign * math.comb(R, R//2), math.comb(R, A))
            left_expansion = inverse[(*left[:-1], A)]
            right_expansion = inverse[(*right[:-1], R-A)]
            for i, x in left_expansion.items():
                for j, y in right_expansion.items():
                    pair[moment][i][j] += coeff * x * y
    require(found == expected and len(found) == 3655, "pair coverage/order")
    support = {}
    for moment, matrix in pair.items():
        require(all(matrix[i][j] == matrix[j][i] for i in range(N) for j in range(i)),
                f"{moment} raw matrix symmetry")
        support[moment] = sum(bool(x) for row in matrix for x in row)
    require(support == {"Z": 3227, "U": 3733, "V": 3813, "U0": 2025, "V0": 3347},
            "raw support mismatch")
    return mean, pair, support


# Sparse Cartesian polynomials with exact Gaussian coefficients (re, im).
# Four or twelve exponents, in quaternion coordinate order q0,q1,q2,q3.
def accumulate(out, key, re, im):
    if re or im:
        prev_re, prev_im = out.get(key, (0, 0))
        value = (prev_re + re, prev_im + im)
        if value == (0, 0):
            out.pop(key, None)
        else:
            out[key] = value


def gm(z, w):
    return z[0]*w[0] - z[1]*w[1], z[0]*w[1] + z[1]*w[0]


def multiply(left, right):
    result = {}
    for a, z in left.items():
        for b, w in right.items():
            accumulate(result, tuple(x+y for x, y in zip(a, b)), *gm(z, w))
    return result


def linear_combination(terms):
    out = {}
    for scale, poly in terms:
        for key, (re, im) in poly.items():
            accumulate(out, key, scale*re, scale*im)
    return out


def conjugate(poly):
    return {key: (re, -im) for key, (re, im) in poly.items()}


def sphere_reduce(poly):
    """Monic reduction q0^2=1-q1^2-q2^2-q3^2 independently on each rim."""
    out = poly
    if not poly:
        return out
    dimension = len(next(iter(poly)))
    for axis in range(0, dimension, 4):
        while any(key[axis] >= 2 for key in out):
            next_out = {}
            for key, (re, im) in out.items():
                if key[axis] < 2:
                    accumulate(next_out, key, re, im)
                    continue
                powers = list(key)
                powers[axis] -= 2
                accumulate(next_out, tuple(powers), re, im)
                for v in range(axis+1, axis+4):
                    powers[v] += 2
                    accumulate(next_out, tuple(powers), -re, -im)
                    powers[v] -= 2
            out = next_out
    return out


def coordinate(index, dimension):
    key = [0] * dimension
    key[index] = 1
    return {tuple(key): (1, 0)}


a, b, c, d = (coordinate(i, 4) for i in range(4))
LOCAL = [
    {Z4: (1, 0)},
    {next(iter(a)): (1, 0), next(iter(b)): (0, 1)},
    {next(iter(c)): (1, 0), next(iter(d)): (0, 1)},
    {next(iter(c)): (-1, 0), next(iter(d)): (0, 1)},
    {next(iter(a)): (1, 0), next(iter(b)): (0, -1)},
]
LOCAL_PAIR = [[sphere_reduce(multiply(left, right)) for right in LOCAL] for left in LOCAL]
RAW_LOCAL_IDS = [tuple(LOCAL_INDEX[rim] for rim in key) for key in RAW]


def tensor_accumulate(out, polynomials, coefficient=1):
    p, q, r = polynomials
    for ap, z in p.items():
        for aq, w in q.items():
            zw = gm(z, w)
            for ar, v in r.items():
                re, im = gm(zw, v)
                accumulate(out, ap+aq+ar, coefficient*re, coefficient*im)


def raw_function(i):
    result = {}
    tensor_accumulate(result, [LOCAL[k] for k in RAW_LOCAL_IDS[i]])
    return result


def raw_quadratic(matrix):
    # Clear one common positive denominator. Integer accumulation prevents
    # repeated giant-Fraction gcds inside the Cartesian expansion.
    denominator = math.lcm(*(x.denominator for row in matrix for x in row))
    out = {}
    for i, row in enumerate(matrix):
        for j in range(i, N):
            value = row[j] if i == j else row[j] + matrix[j][i]
            if not value:
                continue
            coefficient = value.numerator * (denominator // value.denominator)
            factors = [LOCAL_PAIR[k][l] for k, l in zip(RAW_LOCAL_IDS[i], RAW_LOCAL_IDS[j])]
            tensor_accumulate(out, factors, coefficient)
    return {key: (F(re, denominator), F(im, denominator))
            for key, (re, im) in out.items()}


def raw_linear(mean):
    matrix = zero_matrix()
    matrix[0] = mean[:]
    return raw_quadratic(matrix)


def j_action():
    partners = []
    signs = []
    for key in RAW:
        partners.append(RAW_INDEX[tuple((n, n-p, n-q) for n, p, q in key)])
        signs.append((-1) if sum(p-q for n, p, q in key) % 2 else 1)
    return partners, signs


def evaluate(poly, point):
    re = F(0)
    im = F(0)
    for powers, (x, y) in poly.items():
        monomial = math.prod(z**p for z, p in zip(point, powers))
        re += x * monomial
        im += y * monomial
    return re, im


def check_group_identities(partners, signs):
    functions = [raw_function(i) for i in range(N)]
    for i, poly in enumerate(functions):
        j = partners[i]
        require(partners[j] == i and signs[i] == signs[j], "J not symmetric involution")
        require(conjugate(poly) == linear_combination([(signs[i], functions[j])]),
                "Cartesian conjugation identity")
    for group, dimension in enumerate(DEGREES):
        norm = linear_combination((1, multiply(conjugate(poly), poly))
                                  for i, poly in enumerate(functions) if GROUP_OF[i] == group)
        require(sphere_reduce(norm) == {Z12: (dimension, 0)},
                "group identity not exact")
    identity = (F(1), F(0), F(0), F(0))
    axial = (F(0), F(1), F(0), F(0))
    rational = tuple(F(n, 5) for n in (1, 2, 2, 4))
    for point in (identity*3, rational+identity+axial, rational*3):
        values = [evaluate(poly, point) for poly in functions]
        for i, (re, im) in enumerate(values):
            x, y = values[partners[i]]
            require((re, -im) == (signs[i]*x, signs[i]*y), "point conjugation")
        for group, dimension in enumerate(DEGREES):
            require(sum(re*re + im*im for i, (re, im) in enumerate(values)
                        if GROUP_OF[i] == group) == dimension, "point group identity")


def chart_power_keys():
    keys = []
    for key in itertools.product(range(3), range(3), range(3),
                                 range(3), range(3), range(3), range(2)):
        a1, a2, a3, p, q, r, w = key
        if max(a1+p+q+w, a2+p+r+w, a3+q+r+w) <= 2:
            keys.append(key)
    return keys


def chart_variables():
    cs = [coordinate(i, 12) for i in range(12)]
    result = [cs[i] for i in (0, 4, 8)]
    for first, second in ((0, 4), (0, 8), (4, 8)):
        result.append(linear_combination(
            (1, multiply(cs[first+k], cs[second+k])) for k in (1, 2, 3)))
    terms = []
    for perm in itertools.permutations((1, 2, 3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        terms.append(((-1)**inversions, multiply(
            multiply(cs[perm[0]], cs[4+perm[1]]), cs[8+perm[2]])))
    result.append(linear_combination(terms))
    return result


def read_chart(path):
    variables = chart_variables()
    allowed = set(chart_power_keys())
    require(len(allowed) == 99, "chart basis count")
    coeffs = {moment: [] for moment in MOMENTS}
    keys = []
    prior_key = None
    fields = ("column", *CHART_FIELDS, "moment", "numerator", "denominator")
    for count, row in enumerate(rows(path, fields)):
        column = int(row[0])
        key = tuple(map(int, row[1:8]))
        moment = row[8]
        require(column == count//6 and moment == MOMENTS[count%6], "chart order")
        if count % 6 == 0:
            require(key in allowed and key not in keys, "chart basis key")
            keys.append(key)
            prior_key = key
            poly = ONE
            for variable, power in zip(variables, key):
                for _ in range(power):
                    poly = multiply(poly, variable)
            poly = sphere_reduce(poly)
        require(key == prior_key, "inconsistent chart key")
        coeff = rat(row[9], row[10])
        coeffs[moment].append((coeff, poly))
    require(set(keys) == allowed and all(len(v) == 99 for v in coeffs.values()),
            "chart coverage")
    return {moment: linear_combination(terms) for moment, terms in coeffs.items()}


def signed_inputs(target, bound, moment, mean, pair, chart):
    w_test = target in ("w", "w0", "negative_w")
    shifted = mean[:]
    if w_test:
        shifted[0] += EPS
        scale = -(1-bound)
        second = [(1, moment), (1, "Z"), (-1, "V0" if moment == "U0" else "V")]
        constant = -3*EPS
        chart_mean = linear_combination([(1, chart["M"]), (EPS, ONE)])
    else:
        shifted[0] -= EPS
        scale = 1+bound
        second = [(-1, moment)]
        constant = -EPS
        chart_mean = linear_combination([(1, chart["M"]), (-EPS, ONE)])
    matrix = [[scale*x*y for y in shifted] for x in shifted]
    for factor, name in second:
        for i in range(N):
            for j in range(N):
                matrix[i][j] += factor*pair[name][i][j]
    matrix[0][0] += constant
    direct_chart = sphere_reduce(linear_combination([
        (scale, multiply(chart_mean, chart_mean)),
        *((factor, chart[name]) for factor, name in second),
        (constant, ONE),
    ]))
    return matrix, direct_chart


def gram(matrix, partners, signs):
    Q = [[(signs[i]*matrix[partners[i]][j] +
           signs[j]*matrix[partners[j]][i])/2 for j in range(N)] for i in range(N)]
    require(all(Q[i][j] == Q[j][i] for i in range(N) for j in range(i)),
            "Gram symmetry")
    return Q


def hermitian_polynomial(Q, partners, signs):
    # X* Q X = X^T J^T Q X. Expand this actual polynomial directly.
    return raw_quadratic([[signs[i]*x for x in Q[partners[i]]] for i in range(N)])


def components(matrix):
    remaining = set(range(N))
    while remaining:
        seed = min(remaining)
        block = [seed]
        remaining.remove(seed)
        for i in block:
            neighbors = sorted(j for j in remaining if matrix[i][j])
            remaining.difference_update(neighbors)
            block.extend(neighbors)
        yield sorted(block)


def exact_ldl(matrix):
    """Rational Schur-complement diagonal pivots in original basis.

    Splitting graph components is just an exact simultaneous row/column
    permutation. No transformed color metric or fraction-free pivot rule.
    """
    sizes = []
    pivots = 0
    for block in components(matrix):
        sizes.append(len(block))
        a = [[matrix[i][j] for j in block] for i in block]
        for k in range(len(a)):
            pivot = a[k][k]
            require(pivot > 0, "candidate nonpositive rational LDL pivot")
            pivots += 1
            for i in range(k+1, len(a)):
                if not a[i][k]:
                    continue
                multiplier = a[i][k] / pivot
                for j in range(i, len(a)):
                    a[j][i] -= a[j][k]*multiplier
                    a[i][j] = a[j][i]
    require(pivots == N, "incomplete LDL")
    return sorted(sizes)


def check_synthetic_ldl():
    # Nontrivial rational 3x3 principal block, all other coordinates identity.
    matrix = zero_matrix()
    for i in range(N):
        matrix[i][i] = F(1)
    matrix[0][0] = F(2)
    matrix[1][1] = F(3, 2)
    matrix[0][1] = matrix[1][0] = F(1)
    matrix[1][5] = matrix[5][1] = F(1, 2)
    require(exact_ldl(matrix) == [1]*122 + [3], "positive synthetic LDL control")
    matrix[5][5] = F(1, 8)
    try:
        exact_ldl(matrix)
    except ValueError as exc:
        require(str(exc) == "candidate nonpositive rational LDL pivot",
                "wrong synthetic LDL failure")
    else:
        raise ValueError("negative synthetic LDL control accepted")


def check_candidate(candidate, expected_bound, target, Q, partners, signs, truth):
    require(candidate["target"] == target, "candidate target")
    require(isinstance(candidate["bound"], str) and F(candidate["bound"]) == expected_bound,
            "wrong candidate bound")
    decision = candidate["decision"]
    shifts = candidate["shifts"]
    if decision == "UNRESOLVED":
        require(shifts is None, "unresolved candidate has shifts")
        return {"target": target, "decision": decision, "pivots": 0}
    require(decision == "CERTIFIED", "unknown candidate decision")
    require(isinstance(shifts, list) and len(shifts) == 8
            and all(isinstance(x, str) for x in shifts), "invalid shifts")
    lambdas = list(map(F, shifts))
    require(sum(d*x for d, x in zip(DEGREES, lambdas)) == 0,
            "weighted shift identity")
    corrected = [row[:] for row in Q]
    for i in range(N):
        corrected[i][i] += lambdas[GROUP_OF[i]]
    require(hermitian_polynomial(corrected, partners, signs) == truth,
            "corrected Gram polynomial mismatch")
    sizes = exact_ldl(corrected)
    require(not target.startswith("negative_"), "negative control certified")
    return {"target": target, "decision": decision, "pivots": N,
            "component_sizes": sizes}


def run(args):
    require(N == len(TOTAL) == 125 and [len(v) for v in CENTER.values()] == [15, 21, 8, 1],
            "representation dimension")
    for label, expected in SEALS.items():
        require(digest(getattr(args, label)) == expected, f"{label} seal mismatch")
    forward = read_map(args.forward, False)
    inverse = read_map(args.inverse, True)
    check_inverse(forward, inverse)
    check_inverse(inverse, forward)
    partners, signs = j_action()
    check_group_identities(partners, signs)
    check_synthetic_ldl()
    print("PASS maps, original-basis conjugation, group metrics, and synthetic LDL controls",
          flush=True)
    mean, pair, support = read_moments(args.mean, args.pairs, inverse)
    chart = read_chart(args.chart)
    require(raw_linear(mean) == chart["M"], "M chart mismatch")
    for moment, matrix in pair.items():
        require(raw_quadratic(matrix) == chart[moment], f"{moment} chart mismatch")
    print("PASS six complete reconstructed Cartesian polynomials", flush=True)
    with Path(args.candidates).open(encoding="utf-8") as stream:
        tests = json.load(stream)["tests"]
    require(isinstance(tests, list) and len(tests) == 7, "candidate test count")
    by_target = {test["target"]: test for test in tests}
    require(set(by_target) == {x[0] for x in TESTS}, "candidate target coverage")
    checks = []
    for target, bound, moment in TESTS:
        B, truth = signed_inputs(target, bound, moment, mean, pair, chart)
        require(raw_quadratic(B) == truth, f"{target} directed bilinear polynomial")
        Q = gram(B, partners, signs)
        require(hermitian_polynomial(Q, partners, signs) == truth,
                f"{target} Hermitian polynomial")
        record = check_candidate(by_target[target], bound, target, Q, partners, signs, truth)
        checks.append(record)
        print(f"PASS {target}: {record['decision']}, directed polynomial and candidate controls",
              flush=True)
    return {"inputs": SEALS, "candidates_sha256": digest(args.candidates),
            "raw_support": support, "map_compositions": 250,
            "group_metrics": 8, "conjugates": 125, "synthetic_ldl_controls": 2,
            "moment_polynomials": 6,
            "directed_bilinear_and_Hermitian_polynomials": 14, "tests": checks}


def main():
    parser = argparse.ArgumentParser(__doc__)
    for name in (*SEALS, "candidates", "report"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    with args.report.open("x", encoding="utf-8") as stream:
        json.dump(run(args), stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()

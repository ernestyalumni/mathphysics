"""Exact unnormalized symmetric-power SU(2) product recoupling.

No square roots of representation dimensions are needed. Basis monomials
are symmetrized averages, with Gram diagonal 1/binom(n,i). This permits
exact rational Clebsch-Gordan embeddings and duals suitable for modular
tensor contractions.
"""
from fractions import Fraction as F
from functools import cache
from math import comb
from itertools import product
import csv
import sys

from common_frame_cap1 import gaussian_add, gaussian_mul, Q0, Q1, I, QI, QJ, Q, P
from common_frame_three_rim_cap1 import central_monomial


@cache
def basis_norm(n, i):
    return F(1, comb(n, i))


def channels(n, m):
    return range(abs(n-m), n+m+1, 2)


@cache
def embedding(n, m, r):
    """Columns of the intertwiner V_r -> V_n tensor V_m.

    Highest vector is (X0 Y1-X1 Y0)^k X0^(n-k) Y0^(m-k),
    k=(n+m-r)/2. Lowering by X1*dX0+Y1*dY0
    constructs all columns in the unnormalized monomial basis.
    """
    if r not in channels(n, m):
        raise ValueError("inadmissible coupled spin")
    k = (n+m-r)//2
    vector = {(i, k-i): F((-1)**i*comb(k, i)) for i in range(k+1)}
    columns = [vector]
    for a in range(r):
        next_vector = {}
        for (i, j), coeff in vector.items():
            if i < n:
                key = i+1, j
                next_vector[key] = next_vector.get(key, F(0))+coeff*(n-i)
            if j < m:
                key = i, j+1
                next_vector[key] = next_vector.get(key, F(0))+coeff*(m-j)
        vector = {key: coeff/(r-a) for key, coeff in next_vector.items()
                  if coeff}
        columns.append(vector)
    return tuple(columns)


def weighted_inner(a, b, n, m):
    return sum(value*b.get((i, j), F(0))*basis_norm(n, i)*basis_norm(m, j)
               for (i, j), value in a.items())


@cache
def norm_scale(n, m, r):
    highest = embedding(n, m, r)[0]
    result = weighted_inner(highest, highest, n, m)
    if result <= 0:
        raise ValueError("invalid highest-vector norm")
    return result


def dual_entry(n, m, r, b, j, l):
    """Entry of (C^T G C)^-1 C^T G in the unnormalized basis."""
    c = embedding(n, m, r)[b].get((j, l), F(0))
    return (c*basis_norm(n, j)*basis_norm(m, l)
            / (norm_scale(n, m, r)*basis_norm(r, b)))


@cache
def product_terms(n, i, j, m, k, l):
    """D^n_ij D^m_kl = sum_(r,a,b) coefficient D^r_ab."""
    terms = []
    for r in channels(n, m):
        offset = (n+m-r)//2
        a = i+k-offset
        b = j+l-offset
        if not (0 <= a <= r and 0 <= b <= r):
            continue
        left = embedding(n, m, r)[a].get((i, k), F(0))
        if left == 0:
            continue
        coeff = left*dual_entry(n, m, r, b, j, l)
        if coeff:
            terms.append((r, a, b, coeff))
    return tuple(terms)


def inverse_entry(n, i, j):
    """D^n(U^-1)_ij as a signed rational multiple of one D^n(U) entry."""
    return n-j, n-i, F((-1)**(i+j)*comb(n, i), comb(n, j))


def central_pair(n, i, j, m, k, l, coefficients):
    return sum(coefficients(r)*f for r, a, b, f in
               product_terms(n, i, j, m, k, l) if a == b)


@cache
def gaussian_pow(base, exponent):
    result = Q1
    for _ in range(exponent):
        result = gaussian_mul(result, base)
    return result


def gaussian_scale(value, scale):
    return value[0]*scale, value[1]*scale


@cache
def symmetric_matrix(q, n):
    """Matrix of U in Sym^n(C^2) on e0^(n-j)e1^j."""
    a, b, c, d = q
    u00, u01, u10, u11 = (a, b), (c, d), (-c, d), (a, -b)
    result = []
    for i in range(n+1):
        row = []
        for j in range(n+1):
            term_sum = Q0
            for k in range(n-j+1):
                l = i-k
                if not 0 <= l <= j:
                    continue
                term = gaussian_mul(gaussian_pow(u00, n-j-k),
                                    gaussian_pow(u10, k))
                term = gaussian_mul(term, gaussian_pow(u01, j-l))
                term = gaussian_mul(term, gaussian_pow(u11, l))
                term = gaussian_scale(term, comb(n-j, k)*comb(j, l))
                term_sum = gaussian_add(term_sum, term)
            row.append(term_sum)
        result.append(tuple(row))
    return tuple(result)


def q_inverse(q):
    return q[0], -q[1], -q[2], -q[3]


def formal_coefficient(regime, n):
    if n == 0:
        return F(1)
    return F(0) if regime == "haar" else F(1, (n+1)**2)


def multiply_fundamental_powers(powers):
    """Recouple arbitrary monomial of up to eight fundamental entries."""
    result = {(0, 0, 0): F(1)}
    for entry, exponent in enumerate(powers):
        i, j = divmod(entry, 2)
        for _ in range(exponent):
            next_result = {}
            for (n, a, b), f in result.items():
                for r, c, d, coeff in product_terms(n, a, b, 1, i, j):
                    key = r, c, d
                    next_result[key] = next_result.get(key, F(0))+f*coeff
            result = {key: coeff for key, coeff in next_result.items() if coeff}
    return result


def check_embeddings(n, m):
    columns = []
    for r in channels(n, m):
        scale = norm_scale(n, m, r)
        for a, column in enumerate(embedding(n, m, r)):
            if any(i+j != (n+m-r)//2+a for i, j in column):
                return False
            if weighted_inner(column, column, n, m) != scale*basis_norm(r, a):
                return False
            columns.append(column)
    if len(columns) != (n+1)*(m+1):
        return False
    # Different total weights are automatically orthogonal. The dot
    # product check includes distinct r columns with coincident weights.
    return all(weighted_inner(a, b, n, m) == 0
               for i, a in enumerate(columns) for b in columns[:i])


def evaluate_product_terms(n, i, j, m, k, l, q):
    expected = gaussian_mul(symmetric_matrix(q, n)[i][j],
                            symmetric_matrix(q, m)[k][l])
    found = Q0
    for r, a, b, coeff in product_terms(n, i, j, m, k, l):
        term = gaussian_scale(symmetric_matrix(q, r)[a][b], coeff)
        found = gaussian_add(found, term)
    return expected == found


def check_inverse(n, q):
    original = symmetric_matrix(q, n)
    inv = symmetric_matrix(q_inverse(q), n)
    for i, j in product(range(n+1), repeat=2):
        a, b, f = inverse_entry(n, i, j)
        if inv[i][j] != gaussian_scale(original[a][b], f):
            return False
    return True


def run(fp):
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("regime", "n", "i", "j", "m", "k", "l",
                     "numerator", "denominator"))
    checks = []
    for n, m in product(range(4), repeat=2):
        checks.append(check_embeddings(n, m))
        for i, j, k, l in product(range(n+1), range(n+1),
                                  range(m+1), range(m+1)):
            for q in (I, QI, QJ, Q, P):
                checks.append(evaluate_product_terms(n, i, j, m, k, l, q))
    # These larger channel pairs cover the shared degrees of caps two
    # and three without requiring their complete moment tables.
    for n, m in ((4, 4), (8, 8), (12, 12), (12, 4)):
        checks.append(check_embeddings(n, m))
        for i, j, k, l in ((0, 0, 0, 0), (n, n, m, m),
                            (n//2, n//2, m//2, m//2),
                            (n, 0, 0, m), (0, n, m, 0)):
            checks.append(evaluate_product_terms(n, i, j, m, k, l, Q))
    for n in range(13):
        for q in (QI, Q, P):
            checks.append(check_inverse(n, q))
    for total in range(9):
        for a in range(total+1):
            for b in range(total-a+1):
                for c in range(total-a-b+1):
                    d = total-a-b-c
                    powers = a, b, c, d
                    expanded = multiply_fundamental_powers(powers)
                    for regime in ("haar", "formal-haar"):
                        found = sum(f*formal_coefficient(regime, n)
                                    for (n, i, j), f in expanded.items()
                                    if i == j)
                        checks.append(found == central_monomial(powers, regime, "time"))

    for regime in ("haar", "formal-haar"):
        for n in range(4):
            for i, j in product(range(n+1), repeat=2):
                for m in range(4):
                    for k, l in product(range(m+1), repeat=2):
                        value = central_pair(n, i, j, m, k, l,
                                             lambda r: formal_coefficient(regime, r))
                        writer.writerow((regime, n, i, j, m, k, l,
                                         value.numerator, value.denominator))
        fp.flush()
    print(f"registered internal controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: su2_rational_recoupling.py PAIR_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        passed = run(fp)
    sys.exit(0 if passed else 1)

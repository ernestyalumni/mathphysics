"""D0a exact cap-one common-frame spin-tensor moment pilot.

Only the empty, 12, and 12-13 subsets are active. In particular,
the nonshared radial frames factorize before the remaining moment
calculation. Central frame integrals use total-spin Casimir
projectors on tensor powers of the fundamental representation.
"""
import csv
from fractions import Fraction as F
from functools import cache
import sys


K = 1
REGIMES = ("haar", "formal-haar", "formal-formal")
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
Q0 = (F(0), F(0))
Q1 = (F(1), F(0))
ZERO_MONOMIAL = (0,) * 12


def gaussian_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def gaussian_mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def constant(real, imag=0):
    coeff = (F(real), F(imag))
    return {ZERO_MONOMIAL: coeff} if coeff != Q0 else {}


def variable(index):
    powers = list(ZERO_MONOMIAL)
    powers[index] = 1
    return {tuple(powers): Q1}


def insert(poly, powers, coeff):
    value = gaussian_add(poly.get(powers, Q0), coeff)
    if value == Q0:
        poly.pop(powers, None)
    else:
        poly[powers] = value


def p_add(a, b):
    out = a.copy()
    for powers, coeff in b.items():
        insert(out, powers, coeff)
    return out


def p_scale(a, scale):
    if not scale:
        return {}
    return {powers: (coeff[0]*scale, coeff[1]*scale)
            for powers, coeff in a.items()}


def p_mul(a, b):
    out = {}
    for m, c in a.items():
        for n, d in b.items():
            powers = tuple(i+j for i, j in zip(m, n))
            insert(out, powers, gaussian_mul(c, d))
    return out


def p_product(factors):
    result = constant(1)
    for f in factors:
        result = p_mul(result, f)
    return result


def matrix_variables(start):
    return tuple(tuple(variable(start+2*i+j) for j in range(2))
                 for i in range(2))


def matrix_quaternion(q):
    a, b, c, d = q
    return ((constant(a, b), constant(c, d)),
            (constant(-c, d), constant(a, -b)))


def matrix_mul(a, b):
    return tuple(tuple(p_add(p_mul(a[i][0], b[0][j]),
                             p_mul(a[i][1], b[1][j]))
                       for j in range(2)) for i in range(2))


def unit_inverse(a):
    # The adjugate is the inverse on determinant-one spin matrices.
    return ((a[1][1], p_scale(a[0][1], -1)),
            (p_scale(a[1][0], -1), a[0][0]))


def trace(a):
    return p_add(a[0][0], a[1][1])


G = matrix_variables(0)
GP = matrix_variables(4)
R = matrix_variables(8)


def central_coefficient(regime, law, n):
    if n == 0:
        return F(1)
    if law == "rotation" or regime == "haar":
        return F(0)
    if law == "time":
        return F(1, (n+1)**2)
    if law == "space":
        return F(0) if regime == "formal-haar" else F(1, 2*n+1)
    raise ValueError(law)


def dense_identity(d):
    return [[F(i == j) for j in range(d)] for i in range(d)]


def dense_mul(a, b):
    d = len(a)
    out = [[F(0) for _ in range(d)] for _ in range(d)]
    for i in range(d):
        for k in range(d):
            if a[i][k] == 0:
                continue
            for j in range(d):
                if b[k][j] != 0:
                    out[i][j] += a[i][k] * b[k][j]
    return out


@cache
def projectors(p):
    """Project onto every isotypic spin n/2 in (C^2)^{tensor p}."""
    if p > 4:
        raise ValueError("unexpected central frame degree in cap-one pilot")
    d = 1 << p
    c = [[F(0) for _ in range(d)] for _ in range(d)]
    for col in range(d):
        c[col][col] += p*(4-p)
        for i in range(p):
            for j in range(i+1, p):
                swapped = col
                if ((col >> i) ^ (col >> j)) & 1:
                    swapped ^= (1 << i) | (1 << j)
                c[swapped][col] += 4
    spins = tuple(range(p, -1, -2))
    out = {}
    for n in spins:
        projector = dense_identity(d)
        eigenvalue = n*(n+2)
        for m in spins:
            if m == n:
                continue
            other = m*(m+2)
            factor = [[(c[i][j] - (other if i == j else 0))
                       / (eigenvalue-other)
                       for j in range(d)] for i in range(d)]
            projector = dense_mul(projector, factor)
        out[n] = projector
    return out


@cache
def central_monomial(powers, regime, law):
    degree = sum(powers)
    if degree == 0:
        return F(1)
    row = 0
    col = 0
    slot = 0
    for entry, power in enumerate(powers):
        i, j = divmod(entry, 2)
        for _ in range(power):
            row |= i << slot
            col |= j << slot
            slot += 1
    return sum(central_coefficient(regime, law, n)*p[row][col]
               for n, p in projectors(degree).items())


def integrate(poly, regime):
    total = Q0
    for powers, coeff in poly.items():
        moment = (central_monomial(powers[:4], regime, "time")
                  * central_monomial(powers[4:8], regime, "time")
                  * central_monomial(powers[8:], regime, "rotation"))
        total = gaussian_add(total, (coeff[0]*moment, coeff[1]*moment))
    if total[1] != 0:
        raise ValueError(f"nonreal integrated moment {total}")
    return total[0]


def mean_rim(q, h, beta1):
    x = matrix_quaternion(q)
    a = matrix_mul(unit_inverse(G), x)
    return p_add(constant(1), p_scale(trace(a), h*beta1))


def two_replica_rim(q, h, beta1, beta2, same, rotated):
    x = matrix_quaternion(q)
    a = matrix_mul(unit_inverse(G), x)
    end_g = G if same else GP
    b = matrix_mul(unit_inverse(end_g), x)
    if rotated:
        b = matrix_mul(matrix_mul(unit_inverse(R), b), R)
    ca, cb = trace(a), trace(b)
    linear = p_scale(p_add(ca, cb), h*beta1)
    symmetric_product = p_scale(p_mul(ca, cb), h*h*beta2)
    # Tr[P0(A tensor B)] = chi1(A B^{-1})/2.
    if rotated:
        pairing = trace(matrix_mul(a, unit_inverse(b)))
    elif same:
        pairing = constant(2)
    else:
        pairing = trace(matrix_mul(unit_inverse(G), GP))
    remainder = p_scale(pairing, h*h*(1-beta2)/2)
    return p_add(p_add(constant(1), linear),
                 p_add(symmetric_product, remainder))


def moment_row(qs, regime):
    alpha1 = central_coefficient(regime, "time", 1)
    beta1 = central_coefficient(regime, "space", 1)
    beta2 = central_coefficient(regime, "space", 2)
    h = 2*alpha1**3
    mean = p_product(mean_rim(q, h, beta1) for q in qs)
    result = {"M": integrate(mean, regime),
              "Z": integrate(p_mul(mean, mean), regime)}
    for key, same, rotated in (("U", False, False),
                               ("V", True, False),
                               ("U0", False, True),
                               ("V0", True, True)):
        polynomial = p_product(two_replica_rim(q, h, beta1, beta2,
                                                same, rotated)
                               for q in qs)
        result[key] = integrate(polynomial, regime)
    return result


def quaternion(a, b, c, d, den=1):
    return tuple(F(n, den) for n in (a, b, c, d))


I = quaternion(1, 0, 0, 0)
MINUS_I = quaternion(-1, 0, 0, 0)
QI = quaternion(0, 1, 0, 0)
QJ = quaternion(0, 0, 1, 0)
MINUS_QJ = quaternion(0, 0, -1, 0)
Q = quaternion(1, 2, 2, 4, 5)
P = quaternion(2, 1, -4, 2, 5)


def conjugate_i(q):
    return q[0], q[1], -q[2], -q[3]


FIXTURES = (
    ("empty", "flat", ()),
    ("12", "flat", (I,)),
    ("12", "center-flip", (MINUS_I,)),
    ("12", "collinear", (QI,)),
    ("12", "rational", (Q,)),
    ("12", "rational-conj", (conjugate_i(Q),)),
    ("12-13", "flat", (I, I)),
    ("12-13", "center-flip", (MINUS_I, I)),
    ("12-13", "mixed-center", (I, MINUS_I)),
    ("12-13", "collinear", (QI, QI)),
    ("12-13", "crossed", (QI, QJ)),
    ("12-13", "crossed-conj", (QI, MINUS_QJ)),
    ("12-13", "crossed-swap", (QJ, QI)),
    ("12-13", "rational", (Q, P)),
    ("12-13", "rational-conj", (conjugate_i(Q), conjugate_i(P))),
    ("12-13", "rational-swap", (P, Q)),
)


def verify_controls(results):
    checks = []
    for regime in REGIMES:
        for subset, fixture, qs in FIXTURES:
            row = results[regime, subset, fixture]
            if regime == "haar" or subset == "empty":
                checks.append(all(row[k] == 1 for k in MOMENTS))
            if regime != "formal-formal":
                checks.append(row["M"] == row["Z"] == 1)
                if subset == "12":
                    a = central_coefficient(regime, "time", 1)
                    b = central_coefficient(regime, "time", 2)
                    chi1 = 2*qs[0][0]
                    chi2 = 4*qs[0][0]**2-1
                    checks.extend((row["U"] == 1+4*a**8,
                                   row["V"] == 1+4*a**6,
                                   row["U0"] == 1+a**8*chi1**2,
                                   row["V0"] == 1+a**6*(1+b*chi2)))
            for suffix in ("-conj", "-swap"):
                if fixture.endswith(suffix):
                    source = fixture[:-len(suffix)]
                    checks.append(row == results[regime, subset, source])
        checks.append(results[regime, "12-13", "center-flip"]
                      == results[regime, "12-13", "mixed-center"])

    regime = "formal-haar"
    a = central_coefficient(regime, "time", 1)
    b = central_coefficient(regime, "time", 2)
    flat = results[regime, "12-13", "flat"]["U0"]
    checks.append(flat == 1+8*a**8+4*a**12+12*a**12*b*b)
    checks.append(flat > 1+8*a**8+4*a**12)  # mutation deletes J=2
    diff = (results[regime, "12-13", "collinear"]["U0"]
            - results[regime, "12-13", "crossed"]["U0"])
    checks.append(diff == 4*a**12+F(4, 3)*a**12*b*b)
    return checks


def run(fp):
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow(("K", "regime", "subset", "fixture", "moment",
                     "numerator", "denominator"))
    results = {}
    for regime in REGIMES:
        for subset, fixture, qs in FIXTURES:
            row = moment_row(qs, regime)
            results[regime, subset, fixture] = row
            for key in MOMENTS:
                value = row[key]
                writer.writerow((K, regime, subset, fixture, key,
                                 value.numerator, value.denominator))
        fp.flush()
    checks = verify_controls(results)
    print(f"registered controls {sum(checks)}/{len(checks)}")
    return all(checks)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: common_frame_cap1.py OUTPUT_CSV")
    with open(sys.argv[1], "x", newline="") as fp:
        passed = run(fp)
    sys.exit(0 if passed else 1)

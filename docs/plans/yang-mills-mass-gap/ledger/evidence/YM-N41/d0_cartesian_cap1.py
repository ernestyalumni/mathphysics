#!/usr/bin/env python3
"""Independent exact Cartesian reader of N41 D0: cap one, up to two rims.

Source: common-frame-moment-registration.md at 1ef9173a8.
No spin projectors, symmetric powers, numerical quadrature, or Bessel inputs.
"""

import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod
from pathlib import Path


# Twelve Cartesian variables: common frame, independent replica frame,
# and ONE Haar rotation, in that order. Same-frame moments reuse group 0.
NVAR = 12
ZERO = (0,) * NVAR
ONE = {ZERO: F(1)}


def constant(value):
    return {ZERO: F(value)} if value else {}


def variable(index):
    powers = [0] * NVAR
    powers[index] = 1
    return {tuple(powers): F(1)}


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for powers, value in polynomial.items():
            result[powers] = result.get(powers, F(0)) + value
    return {powers: value for powers, value in result.items() if value}


def scale(polynomial, factor):
    if not factor:
        return {}
    return {powers: value * factor for powers, value in polynomial.items()}


def multiply(first, second):
    result = {}
    for first_powers, first_value in first.items():
        for second_powers, second_value in second.items():
            powers = tuple(a + b for a, b in zip(first_powers, second_powers))
            result[powers] = result.get(powers, F(0)) + first_value * second_value
    return {powers: value for powers, value in result.items() if value}


def product(polynomials):
    result = ONE
    for polynomial in polynomials:
        result = multiply(result, polynomial)
    return result


def quaternion(group):
    return tuple(variable(4 * group + index) for index in range(4))


def inverse(q):
    # All frame quaternions are unit quaternions on their integration domain.
    return (q[0], *(scale(component, -1) for component in q[1:]))


def quaternion_multiply(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (
        add(multiply(a, e), scale(multiply(b, f), -1),
            scale(multiply(c, g), -1), scale(multiply(d, h), -1)),
        add(multiply(a, f), multiply(b, e), multiply(c, h),
            scale(multiply(d, g), -1)),
        add(multiply(a, g), scale(multiply(b, h), -1),
            multiply(c, e), multiply(d, f)),
        add(multiply(a, h), multiply(b, g), scale(multiply(c, f), -1),
            multiply(d, e)),
    )


def central_coefficient(law, spin):
    if isinstance(law, tuple):
        return law[spin]
    if not spin:
        return F(1)
    if law == "haar":
        return F(0)
    if law == "temporal":
        return F(1, (spin + 1) ** 2)
    if law == "magnetic":
        return F(1, 2 * spin + 1)
    raise ValueError(f"Unknown central law {law}")


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@lru_cache(maxsize=None)
def scalar_moment(law, degree):
    # Fundamental fusion multiplicity, as in registration section 2.
    numerator = sum(
        (binomial(degree, (degree - spin) // 2)
         - binomial(degree, (degree - spin) // 2 - 1))
        * (spin + 1) * central_coefficient(law, spin)
        for spin in range(degree % 2, degree + 1, 2)
    )
    return F(numerator, 2 ** degree)


@lru_cache(maxsize=None)
def central_moment(law, powers):
    scalar, *vector = powers
    if any(degree % 2 for degree in vector):
        return F(0)
    half_degree = sum(vector) // 2
    direction = F(prod(prod(range(1, degree, 2)) for degree in vector),
                  prod(3 + 2 * j for j in range(half_degree)))
    radial = sum((-1) ** j * comb(half_degree, j)
                 * scalar_moment(law, scalar + 2 * j)
                 for j in range(half_degree + 1))
    return direction * radial


def integrate(polynomial, laws, groups=(0, 1, 2)):
    """Integrate indicated groups, retaining all other Cartesian powers."""
    result = {}
    for powers, coefficient in polynomial.items():
        remaining = list(powers)
        for group in groups:
            start = 4 * group
            coefficient *= central_moment(laws[group], powers[start:start + 4])
            remaining[start:start + 4] = (0, 0, 0, 0)
        if coefficient:
            key = tuple(remaining)
            result[key] = result.get(key, F(0)) + coefficient
    return {powers: value for powers, value in result.items() if value}


def expect(polynomial, laws):
    return integrate(polynomial, laws).get(ZERO, F(0))


def exponents(*indices):
    powers = [0] * 4
    for index in indices:
        powers[index] += 1
    return tuple(powers)


def rim_vector(x, group, rotate=False):
    """Compute h=g^{-1}x; in a rotated replica use r^{-1}hr."""
    h = quaternion_multiply(inverse(quaternion(group)), tuple(map(constant, x)))
    if rotate:
        r = quaternion(2)
        h = quaternion_multiply(quaternion_multiply(inverse(r), h), r)
    return h


def mean_factor(h, rim_coefficient, magnetic):
    # p_1(U)=1+4 alpha_1^2 U_0. Averaging the nonshared n_i,
    # which occurs only in the active rim 1i, gives alpha_1 times
    # this linear term. Thus H_g factor = 1+4 alpha_1^3 <h,Y>.
    return add(ONE, *(scale(h[i], rim_coefficient * central_moment(magnetic, exponents(i)))
                      for i in range(4)))


def shared_output_factor(h, h_replica, rim_coefficient, magnetic):
    # The SAME output Y occurs in the two factors, hence its bivariate
    # moments. An independent Y is instead used in Z via mean_factor.
    first = mean_factor(h, rim_coefficient, magnetic)
    second = mean_factor(h_replica, rim_coefficient, magnetic)
    quadratic = []
    for i in range(4):
        for j in range(4):
            moment = central_moment(magnetic, exponents(i, j))
            if moment:
                quadratic.append(scale(multiply(h[i], h_replica[j]),
                                       rim_coefficient ** 2 * moment))
    return add(first, second, scale(ONE, -1), *quadratic)


@lru_cache(maxsize=None)
def moment_row(active_x, temporal, magnetic):
    laws = (temporal, temporal, "haar")
    coefficient = 4 * central_coefficient(temporal, 1) ** 3
    if not active_x or not coefficient:
        return (F(1),) * len(MOMENTS)
    h = [rim_vector(x, 0) for x in active_x]
    mean = product(mean_factor(q, coefficient, magnetic) for q in h)
    result = {"M": expect(mean, laws), "Z": expect(multiply(mean, mean), laws)}
    for moment, group, rotate in (("U", 1, False), ("V", 0, False),
                                   ("U0", 1, True), ("V0", 0, True)):
        second = [rim_vector(x, group, rotate) for x in active_x]
        factors = (shared_output_factor(q, q_second, coefficient, magnetic)
                   for q, q_second in zip(h, second))
        result[moment] = expect(product(factors), laws)
    return tuple(result[moment] for moment in MOMENTS)


def separate_rotation_mutation(active_x, temporal, magnetic):
    """Deliberately use an independent Haar rotation on each output rim."""
    laws = (temporal, temporal, "haar")
    coefficient = 4 * central_coefficient(temporal, 1) ** 3
    factors = []
    for x in active_x:
        factor = shared_output_factor(rim_vector(x, 0), rim_vector(x, 1, True),
                                      coefficient, magnetic)
        factors.append(integrate(factor, laws, groups=(2,)))
    return expect(product(factors), laws)


MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
REGIMES = (("haar", "haar", "haar"),
           ("formal-haar", "temporal", "haar"),
           ("formal-formal", "temporal", "magnetic"))
IDENTITY = (F(1), F(0), F(0), F(0))
NEGATIVE = (F(-1), F(0), F(0), F(0))
I = (F(0), F(1), F(0), F(0))
J = (F(0), F(0), F(1), F(0))
Q = tuple(F(value, 5) for value in (1, 2, 2, 4))
P = tuple(F(value, 5) for value in (2, 1, -4, 2))


def conjugate_i(q):
    return (q[0], q[1], -q[2], -q[3])


# Immutable cap-one subset table fixed by the PI before either source runs.
# Inactive chords are set to identity and their p factors are omitted.
FIXTURES = (
    ("empty", "flat", ()),
    ("12", "flat", (IDENTITY,)),
    ("12", "center-flip", (NEGATIVE,)),
    ("12", "collinear", (I,)),
    ("12", "rational", (Q,)),
    ("12", "rational-conj", (conjugate_i(Q),)),
    ("12-13", "flat", (IDENTITY, IDENTITY)),
    ("12-13", "center-flip", (NEGATIVE, IDENTITY)),
    ("12-13", "mixed-center", (IDENTITY, NEGATIVE)),
    ("12-13", "collinear", (I, I)),
    ("12-13", "crossed", (I, J)),
    ("12-13", "crossed-conj", (I, conjugate_i(J))),
    ("12-13", "crossed-swap", (J, I)),
    ("12-13", "rational", (Q, P)),
    ("12-13", "rational-conj", (conjugate_i(Q), conjugate_i(P))),
    ("12-13", "rational-swap", (P, Q)),
)


def csv_rows():
    for regime, temporal, magnetic in REGIMES:
        for subset, fixture, active in FIXTURES:
            assert all(sum(value ** 2 for value in q) == 1 for q in active)
            values = moment_row(active, temporal, magnetic)
            for moment, value in zip(MOMENTS, values):
                yield (1, regime, subset, fixture, moment, value.numerator, value.denominator)


def run_controls(rows):
    table = {(regime, subset, fixture, moment): F(numerator, denominator)
             for _, regime, subset, fixture, moment, numerator, denominator in rows}
    assert len(table) == len(rows) == 288, "missing or duplicate output key"
    alpha1, alpha2 = F(1, 4), F(1, 9)
    for regime, _, _ in REGIMES:
        for subset, fixture, active in FIXTURES:
            def get(moment):
                return table[(regime, subset, fixture, moment)]

            if subset == "empty" or regime == "haar":
                assert all(get(moment) == 1 for moment in MOMENTS), (subset, regime, fixture)
            if regime in ("haar", "formal-haar"):
                assert get("M") == get("Z") == 1, (subset, regime, fixture)
            if subset == "12" and regime == "formal-haar":
                scalar = active[0][0]
                assert get("U") == 1 + 4 * alpha1 ** 8
                assert get("V") == 1 + 4 * alpha1 ** 6
                assert get("U0") == 1 + alpha1 ** 8 * (2 * scalar) ** 2
                assert get("V0") == 1 + alpha1 ** 6 * (1 + alpha2 * (4 * scalar ** 2 - 1))
            if fixture.endswith("-conj") or fixture.endswith("-swap"):
                assert all(get(moment) == table[(regime, subset, fixture[:-5], moment)]
                           for moment in MOMENTS), (subset, regime, fixture)
    flat_u0 = table[("formal-haar", "12-13", "flat", "U0")]
    missing_j2 = 1 + 8 * alpha1 ** 8 + 4 * alpha1 ** 12
    assert flat_u0 == missing_j2 + 12 * alpha1 ** 12 * alpha2 ** 2
    assert flat_u0 != missing_j2, "deleted J=2 mutation survived"
    collinear_u0 = table[("formal-haar", "12-13", "collinear", "U0")]
    crossed_u0 = table[("formal-haar", "12-13", "crossed", "U0")]
    assert collinear_u0 - crossed_u0 == (4 * alpha1 ** 12
                                         + F(4, 3) * alpha1 ** 12 * alpha2 ** 2)
    mutated_collinear = separate_rotation_mutation((I, I), "temporal", "haar")
    mutated_crossed = separate_rotation_mutation((I, J), "temporal", "haar")
    # Independent output rotations remove the vector-vector terms separately,
    # but the common g still correlates the two scalar parts. Their surviving
    # contrast is alpha_1^12 (1-alpha_2)^2, not the registered theta contrast.
    mutated_difference = mutated_collinear - mutated_crossed
    assert mutated_crossed == 1
    assert mutated_difference == alpha1 ** 12 * (1 - alpha2) ** 2
    assert mutated_difference != collinear_u0 - crossed_u0
    return ("all exact empty/Haar/one-rim/shared-theta and fixture symmetry controls pass; "
            "both J=2 deletion and separate output rotation mutations detected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new CSV path, exact rational fields")
    arguments = parser.parse_args()
    rows = list(csv_rows())
    with arguments.output.open("x", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("K", "regime", "subset", "fixture", "moment", "numerator", "denominator"))
        writer.writerows(rows)
    report = run_controls(rows)
    print(f"{len(rows)} exact moments; {report}")


if __name__ == "__main__":
    main()

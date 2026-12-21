"""Independent Cartesian one-rim fixture for N41 D1 section 5.2.

K=2 builds the original character polynomial in (g,Y,n2), integrates the
nonshared frame, and performs the moment contractions with exact rational
Cartesian monomial integrals. K=5 is only the registered analytic Haar
magnetic control, not a direct polynomial contraction.
"""
from __future__ import annotations

import argparse
import csv
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

Exponent = tuple[int, ...]
Polynomial = dict[Exponent, Fraction]
Quaternion = tuple[Polynomial, Polynomial, Polynomial, Polynomial]
FixedQuaternion = tuple[Fraction, Fraction, Fraction, Fraction]
Q = Fraction
MOMENTS = ("M", "Z", "U", "V", "U0", "V0")
FIXTURES = (
    ("flat", (Q(1), Q(0), Q(0), Q(0))),
    ("collinear", (Q(0), Q(1), Q(0), Q(0))),
    ("rational", (Q(1, 5), Q(2, 5), Q(2, 5), Q(4, 5))),
)


def accumulate(poly: Polynomial, exponent: Exponent, coefficient: Fraction) -> None:
    value = poly.get(exponent, Q(0)) + coefficient
    if value:
        poly[exponent] = value
    else:
        poly.pop(exponent, None)


def combine(*terms: tuple[Fraction | int, Polynomial]) -> Polynomial:
    answer: Polynomial = {}
    for scale, poly in terms:
        if scale:
            for exponent, value in poly.items():
                accumulate(answer, exponent, scale * value)
    return answer


def product(left: Polynomial, right: Polynomial) -> Polynomial:
    answer: Polynomial = {}
    for exp_a, a in left.items():
        for exp_b, b in right.items():
            exponent = tuple(x + y for x, y in zip(exp_a, exp_b, strict=True))
            accumulate(answer, exponent, a * b)
    return answer


def constant(value: Fraction | int, width: int) -> Polynomial:
    return {(0,) * width: Q(value)} if value else {}


def coordinate(index: int, width: int) -> Polynomial:
    return {tuple(int(i == index) for i in range(width)): Q(1)}


def fixed_quaternion(x: FixedQuaternion, width: int) -> Quaternion:
    return tuple(constant(value, width) for value in x)


def variable_quaternion(offset: int, width: int) -> Quaternion:
    return tuple(coordinate(offset + i, width) for i in range(4))


def conjugate(q: Quaternion) -> Quaternion:
    return q[0], combine((-1, q[1])), combine((-1, q[2])), combine((-1, q[3]))


def quaternion_product(a: Quaternion, b: Quaternion) -> Quaternion:
    """Hamilton product, compatible with the registered fundamental U(q)."""
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    scalar = combine((1, product(a0, b0)), (-1, product(a1, b1)),
                     (-1, product(a2, b2)), (-1, product(a3, b3)))
    i = combine((1, product(a0, b1)), (1, product(a1, b0)),
                (1, product(a2, b3)), (-1, product(a3, b2)))
    j = combine((1, product(a0, b2)), (-1, product(a1, b3)),
                (1, product(a2, b0)), (1, product(a3, b1)))
    k = combine((1, product(a0, b3)), (1, product(a1, b2)),
                (-1, product(a2, b1)), (1, product(a3, b0)))
    return scalar, i, j, k


def alpha(regime: str, n: int) -> Fraction:
    if regime == "haar":
        return Q(int(n == 0))
    return Q(1, (n+1)**2)


def beta(regime: str, n: int) -> Fraction:
    if regime == "formal-formal":
        return Q(1, 2*n+1)
    return Q(int(n == 0))


def character_polynomials(scalar: Polynomial, cutoff: int, width: int) -> list[Polynomial]:
    result = [constant(1, width)]
    if cutoff >= 1:
        result.append(combine((2, scalar)))
    for n in range(2, cutoff+1):
        result.append(combine((2, product(scalar, result[n-1])),
                              (-1, result[n-2])))
    return result


def weighted_character_sum(scalar: Polynomial, cutoff: int, width: int,
                           regime: str, alpha_power: int) -> Polynomial:
    characters = character_polynomials(scalar, cutoff, width)
    return combine(*[((n+1)*alpha(regime, n)**alpha_power, characters[n])
                     for n in range(cutoff+1)])


def scalar_moments(coefficients: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    """Triangular inversion of E chi_n=(n+1)c_n, in Cartesian a=q0."""
    degree = len(coefficients)-1
    characters = [[1]]
    if degree >= 1:
        characters.append([0, 2])
    for n in range(2, degree+1):
        coefficients_n = [0]*(n+1)
        for k, value in enumerate(characters[-1]):
            coefficients_n[k+1] += 2*value
        for k, value in enumerate(characters[-2]):
            coefficients_n[k] -= value
        characters.append(coefficients_n)
    moments: list[Fraction] = []
    for n, poly in enumerate(characters):
        lower = sum((value*moment for value, moment in
                     zip(poly[:-1], moments, strict=True)), Q(0))
        moments.append(((n+1)*coefficients[n]-lower)/poly[-1])
    return tuple(moments)


def odd_double_factorial(n: int) -> int:
    return math.prod(range(1, n+1, 2))


def direction_factor(vector: tuple[int, ...]) -> Fraction:
    if any(exponent % 2 for exponent in vector):
        return Q(0)
    return Q(math.prod(odd_double_factorial(exponent-1) for exponent in vector),
             odd_double_factorial(sum(vector)+1))


@lru_cache(maxsize=None)
def cartesian_moment(powers: tuple[int, ...], moments: tuple[Fraction, ...]) -> Fraction:
    angle = direction_factor(powers[1:])
    if not angle:
        return Q(0)
    half_degree = sum(powers[1:])//2
    radial = sum(((-1)**j*math.comb(half_degree, j)*moments[powers[0]+2*j]
                  for j in range(half_degree+1)), Q(0))
    return angle*radial


def integrate_group(poly: Polynomial, offset: int,
                    moments: tuple[Fraction, ...]) -> Polynomial:
    """Integrate one central quaternion and remove its four exponents."""
    answer: Polynomial = {}
    for exponent, coefficient in poly.items():
        moment = cartesian_moment(exponent[offset:offset+4], moments)
        if moment:
            accumulate(answer, exponent[:offset]+exponent[offset+4:], coefficient*moment)
    return answer


def project_direction(poly: Polynomial, offset: int) -> Polynomial:
    """Haar conjugation of this quaternion: keep a and average vector direction."""
    answer: Polynomial = {}
    for exponent, coefficient in poly.items():
        powers = exponent[offset:offset+4]
        angle = direction_factor(powers[1:])
        if not angle:
            continue
        half_degree = sum(powers[1:])//2
        for j in range(half_degree+1):
            updated = (exponent[:offset] + (powers[0]+2*j, 0, 0, 0)
                       + exponent[offset+4:])
            scale = angle*(-1)**j*math.comb(half_degree, j)
            accumulate(answer, updated, coefficient*scale)
    return answer


def exact_scalar(poly: Polynomial) -> Fraction:
    assert set(poly) <= {()}
    return poly.get((), Q(0))


def square(poly: Polynomial) -> Polynomial:
    return product(poly, poly)


def original_scalar(x: FixedQuaternion) -> Polynomial:
    """Scalar of x Y^{-1} g^{-1} n2^{-1}, with layout (g,Y,n2)."""
    width = 12
    xq = fixed_quaternion(x, width)
    g = conjugate(variable_quaternion(0, width))
    y = conjugate(variable_quaternion(4, width))
    n2 = conjugate(variable_quaternion(8, width))
    return quaternion_product(quaternion_product(quaternion_product(xq, y), g), n2)[0]


def reduced_scalar(x: FixedQuaternion) -> Polynomial:
    """Scalar of x Y^{-1} g^{-1}, with layout (g,Y)."""
    width = 8
    xq = fixed_quaternion(x, width)
    g = conjugate(variable_quaternion(0, width))
    y = conjugate(variable_quaternion(4, width))
    return quaternion_product(quaternion_product(xq, y), g)[0]


def reduce_unit_sphere(poly: Polynomial, offset: int) -> Polynomial:
    """Reduce q0^2 to 1 - q1^2 - q2^2 - q3^2 at a specified quaternion."""
    answer: Polynomial = {}
    for exponent, coefficient in poly.items():
        pairs, remainder = divmod(exponent[offset], 2)
        base = exponent[:offset] + (remainder,) + exponent[offset+1:]
        terms: Polynomial = {base: coefficient}
        for _ in range(pairs):
            next_terms: Polynomial = {}
            for power, value in terms.items():
                accumulate(next_terms, power, value)
                for axis in range(offset+1, offset+4):
                    incremented = power[:axis] + (power[axis]+2,) + power[axis+1:]
                    accumulate(next_terms, incremented, -value)
            terms = next_terms
        for power, value in terms.items():
            accumulate(answer, power, value)
    return answer


def sphere_normal_form(poly: Polynomial) -> Polynomial:
    return reduce_unit_sphere(reduce_unit_sphere(poly, 0), 4)


def direct_one_rim(regime: str, x: FixedQuaternion) -> tuple[tuple[Fraction, ...], int, int]:
    cutoff = 2
    temporal = scalar_moments(tuple(alpha(regime, n) for n in range(2*cutoff+1)))
    magnetic = scalar_moments(tuple(beta(regime, n) for n in range(2*cutoff+1)))
    original = weighted_character_sum(original_scalar(x), cutoff, 12, regime, 2)
    H = integrate_group(original, 8, temporal)
    # This is a check of the direct nonshared-frame integral, not its implementation.
    reduced = weighted_character_sum(reduced_scalar(x), cutoff, 8, regime, 3)
    assert sphere_normal_form(H) == sphere_normal_form(reduced)

    mean_g = integrate_group(H, 4, magnetic)
    mean_y = integrate_group(H, 0, temporal)
    M = exact_scalar(integrate_group(mean_g, 0, temporal))
    assert M == exact_scalar(integrate_group(mean_y, 0, magnetic))
    Z = exact_scalar(integrate_group(square(mean_g), 0, temporal))
    U = exact_scalar(integrate_group(square(mean_y), 0, magnetic))
    V = exact_scalar(integrate_group(integrate_group(square(H), 0, temporal), 0, magnetic))
    projected_mean_y = project_direction(mean_y, 0)
    projected_H = project_direction(H, 4)
    U0 = exact_scalar(integrate_group(square(projected_mean_y), 0, magnetic))
    V0 = exact_scalar(integrate_group(
        integrate_group(square(projected_H), 0, temporal), 0, magnetic))
    return (M, Z, U, V, U0, V0), len(original), len(H)


def character_values(a: Fraction, cutoff: int) -> list[Fraction]:
    values = [Q(1)]
    if cutoff >= 1:
        values.append(2*a)
    for n in range(2, cutoff+1):
        values.append(2*a*values[-1]-values[-2])
    return values


def analytic_haar(k: int, regime: str, x: FixedQuaternion,
                  omit_top: bool = False) -> tuple[Fraction, ...]:
    """Declared analytic control with Haar magnetic law, including r=2k."""
    chi = character_values(x[0], 2*k)
    U = sum(((n+1)**2 * alpha(regime, n)**8 for n in range(k+1)), Q(0))
    V = sum(((n+1)**2 * alpha(regime, n)**6 for n in range(k+1)), Q(0))
    U0 = sum((alpha(regime, n)**8 * chi[n]**2 for n in range(k+1)), Q(0))
    V0 = Q(0)
    for n in range(k+1):
        channel_end = 2*n-2 if omit_top and n == k else 2*n
        inner = sum((alpha(regime, r)*chi[r] for r in range(0, channel_end+1, 2)), Q(0))
        V0 += alpha(regime, n)**6 * inner
    return Q(1), Q(1), U, V, U0, V0


def verify_scalar_and_direction() -> None:
    haar = scalar_moments(tuple(Q(int(n == 0)) for n in range(5)))
    assert haar == (Q(1), Q(0), Q(1, 4), Q(0), Q(1, 8))
    assert cartesian_moment((0, 2, 0, 0), haar) == Q(1, 4)
    assert cartesian_moment((0, 2, 2, 0), haar) == Q(1, 24)
    assert cartesian_moment((0, 4, 0, 0), haar) == Q(1, 8)
    assert project_direction({(0, 2, 0, 0): Q(1)}, 0) == {
        (0, 0, 0, 0): Q(1, 3), (2, 0, 0, 0): Q(-1, 3)}
    print("Haar scalar and Cartesian direction moment controls PASS")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify_scalar_and_direction()
    count = 0
    max_original = max_H = 0
    with args.output.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("K", "regime", "subset", "fixture", "moment", "numerator", "denominator"))
        for k, regimes in ((2, ("haar", "formal-haar", "formal-formal")),
                           (5, ("haar", "formal-haar"))):
            for regime in regimes:
                for fixture, x in FIXTURES:
                    assert sum(v*v for v in x) == 1
                    if k == 2:
                        values, original_size, H_size = direct_one_rim(regime, x)
                        max_original = max(max_original, original_size)
                        max_H = max(max_H, H_size)
                        if regime != "formal-formal":
                            assert values == analytic_haar(k, regime, x)
                        if fixture == "rational":
                            rotated = x[0], x[1], -x[2], -x[3]
                            rotated_values, _, _ = direct_one_rim(regime, rotated)
                            assert rotated_values == values
                    else:
                        values = analytic_haar(k, regime, x)
                    if regime == "haar":
                        assert values == (Q(1),)*6
                    if regime == "formal-haar" and fixture == "flat":
                        mutated = analytic_haar(k, regime, x, omit_top=True)
                        missing = alpha(regime, k)**6 * alpha(regime, 2*k) * (2*k+1)
                        assert values[-1]-mutated[-1] == missing > 0
                        print(f"K={k} deleting upper channel r={2*k} changes V0 by {missing}")
                    for moment, value in zip(MOMENTS, values, strict=True):
                        writer.writerow((k, regime, 12, fixture, moment,
                                         value.numerator, value.denominator))
                        count += 1
    assert count == 90
    print(f"K2 Cartesian H projection, Haar formulas, conjugation PASS; max polynomial terms {max_original}, reduced H {max_H}")
    print("RESULT 54 direct K2 and 36 analytic K5 exact fractions")


if __name__ == "__main__":
    main()

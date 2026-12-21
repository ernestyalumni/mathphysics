"""Independent exact E0 forward pair moments in the monomial spin basis.

Expand binary output choices directly in Cartesian quaternion coordinates.
Integrate monomials with scalar character moments and S^2 direction moments.
No recoupling coefficient, Casimir projector, or primary helper is imported.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
from fractions import Fraction
from pathlib import Path

Exponent = tuple[int, int, int, int]
Gaussian = tuple[int, int]
Polynomial = dict[Exponent, Gaussian]
REGIMES = ("haar", "formal-haar")
MAX_SPIN = 3
MAX_DEGREE = 2 * MAX_SPIN
CONSTANT = (0, 0, 0, 0)
ONE: Polynomial = {CONSTANT: (1, 0)}


def accumulate(poly: Polynomial, exponent: Exponent, value: Gaussian) -> None:
    real, imag = poly.get(exponent, (0, 0))
    updated = real + value[0], imag + value[1]
    if updated == (0, 0):
        poly.pop(exponent, None)
    else:
        poly[exponent] = updated


def product(left: Polynomial, right: Polynomial) -> Polynomial:
    """Bilinear ordinary complex polynomial multiplication."""
    result: Polynomial = {}
    for exp_a, (ar, ai) in left.items():
        for exp_b, (br, bi) in right.items():
            exponent = tuple(a + b for a, b in zip(exp_a, exp_b, strict=True))
            accumulate(result, exponent, (ar * br - ai * bi, ar * bi + ai * br))
    return result


def coordinate(axis: int) -> Exponent:
    return tuple(int(index == axis) for index in range(4))


def fundamental() -> list[list[Polynomial]]:
    q0, q1, q2, q3 = [coordinate(axis) for axis in range(4)]
    return [
        [{q0: (1, 0), q1: (0, 1)}, {q2: (1, 0), q3: (0, 1)}],
        [{q2: (-1, 0), q3: (0, 1)}, {q0: (1, 0), q1: (0, -1)}],
    ]


def spin_entry(matrix: list[list[Polynomial]], n: int, i: int, j: int) -> Polynomial:
    """Coefficient of e0^(n-i)e1^i in U acting on e0^(n-j)e1^j.

    Enumerate output binary words of weight i for one fixed input word of
    weight j. Their monomial products coincide in the symmetric algebra and
    must be summed. This is the unnormalized monomial basis (symmetric
    averages), not the orbit-sum basis with binomial norm.
    """
    input_bits = (0,) * (n - j) + (1,) * j
    answer: Polynomial = {}
    for ones in itertools.combinations(range(n), i):
        term = ONE
        for slot, source_bit in enumerate(input_bits):
            output_bit = int(slot in ones)
            term = product(term, matrix[output_bit][source_bit])
        for exponent, coefficient in term.items():
            accumulate(answer, exponent, coefficient)
    return answer


def central_coefficient(regime: str, spin: int) -> Fraction:
    if regime == "haar":
        return Fraction(int(spin == 0))
    if regime == "formal-haar":
        return Fraction(1, (spin + 1) ** 2)
    raise ValueError("unknown central functional")


def scalar_character_moments(regime: str) -> list[Fraction]:
    """Triangular inversion of the scalar Chebyshev character constraints.

    chi_0=1, chi_1=2a, chi_r=2a*chi_(r-1)-chi_(r-2).
    E chi_r=(r+1)c_r. Their leading coefficients determine successively the
    moments of the scalar quaternion coordinate a, without spin-product CG.
    """
    characters = [[1], [0, 2]]
    for degree in range(2, MAX_DEGREE + 1):
        coefficients = [0] * (degree + 1)
        for k, value in enumerate(characters[-1]):
            coefficients[k + 1] += 2 * value
        for k, value in enumerate(characters[-2]):
            coefficients[k] -= value
        characters.append(coefficients)

    moments: list[Fraction] = []
    for degree, coefficients in enumerate(characters):
        target = (degree + 1) * central_coefficient(regime, degree)
        lower = sum((value * moment for value, moment in
                     zip(coefficients[:-1], moments, strict=True)), Fraction(0))
        moments.append((target - lower) / coefficients[-1])
    return moments


def odd_double_factorial(value: int) -> int:
    """Includes (-1)!! = 1."""
    return math.prod(range(1, value + 1, 2))


def cartesian_moment(exponent: Exponent, scalar: list[Fraction]) -> Fraction:
    """Uniform conditional S^2 direction times a scalar radial polynomial."""
    scalar_power, x, y, z = exponent
    if x % 2 or y % 2 or z % 2:
        return Fraction(0)
    half_degree = (x + y + z) // 2
    angular = Fraction(
        odd_double_factorial(x - 1) * odd_double_factorial(y - 1) *
        odd_double_factorial(z - 1),
        odd_double_factorial(2 * half_degree + 1),
    )
    radial = sum(
        ((-1) ** t * math.comb(half_degree, t) * scalar[scalar_power + 2*t]
         for t in range(half_degree + 1)),
        Fraction(0),
    )
    return angular * radial


def integral(poly: Polynomial, scalar: list[Fraction]) -> tuple[Fraction, Fraction]:
    real, imag = Fraction(0), Fraction(0)
    for exponent, (coefficient_re, coefficient_im) in poly.items():
        moment = cartesian_moment(exponent, scalar)
        real += coefficient_re * moment
        imag += coefficient_im * moment
    return real, imag


def verify_scalar_controls() -> None:
    haar = scalar_character_moments("haar")
    assert haar == [Fraction(1), Fraction(0), Fraction(1, 4), Fraction(0),
                    Fraction(1, 8), Fraction(0), Fraction(5, 64)]
    formal = scalar_character_moments("formal-haar")
    assert formal[:3] == [Fraction(1), Fraction(1, 4), Fraction(1, 3)]
    for law in (haar, formal):
        unit_sum = sum((cartesian_moment(coordinate_power, law) for
                        coordinate_power in ((2, 0, 0, 0), (0, 2, 0, 0),
                                             (0, 0, 2, 0), (0, 0, 0, 2))),
                       Fraction(0))
        assert unit_sum == 1
    print("SCALAR Haar moments through degree 6, formal moments through degree 2, sphere normalization PASS")


def verify_spin_controls(matrix: list[list[Polynomial]]) -> None:
    lower_entry = spin_entry(matrix, 2, 1, 0)
    expected: Polynomial = {}
    for exponent, value in product(matrix[0][0], matrix[1][0]).items():
        accumulate(expected, exponent, (2*value[0], 2*value[1]))
    assert lower_entry == expected
    print("BASIS monomial D^2_10 = 2 U00 U10 PASS")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify_scalar_controls()
    matrix = fundamental()
    verify_spin_controls(matrix)
    entries = {
        (n, i, j): spin_entry(matrix, n, i, j)
        for n in range(MAX_SPIN+1)
        for i in range(n+1)
        for j in range(n+1)
    }
    count = 0
    zeros = 0
    with args.output.open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("regime", "n", "i", "j", "m", "k", "l",
                         "numerator", "denominator"))
        for regime in REGIMES:
            scalar = scalar_character_moments(regime)
            traces: dict[tuple[int, int], Fraction] = {}
            for n in range(MAX_SPIN+1):
                for i in range(n+1):
                    for j in range(n+1):
                        for m in range(MAX_SPIN+1):
                            for k in range(m+1):
                                for l in range(m+1):
                                    polynomial = product(entries[n, i, j], entries[m, k, l])
                                    real, imag = integral(polynomial, scalar)
                                    key = regime, n, i, j, m, k, l
                                    assert imag == 0, (key, real, imag)
                                    if i + k != j + l:
                                        assert real == 0, (key, real)
                                    if n == 0:
                                        assert real == central_coefficient(regime, m) * int(k == l)
                                    if m == 0:
                                        assert real == central_coefficient(regime, n) * int(i == j)
                                    if regime == "haar" and n != m:
                                        assert real == 0, (key, real)
                                    if regime == "haar" and n == 1 and m == 1:
                                        singlet = {(0, 1): 1, (1, 0): -1}
                                        target = Fraction(singlet.get((i, k), 0) *
                                                          singlet.get((j, l), 0), 2)
                                        assert real == target, (key, real, target)
                                    if i == j and k == l:
                                        pair = n, m
                                        traces[pair] = traces.get(pair, Fraction(0)) + real
                                    writer.writerow((*key, real.numerator, real.denominator))
                                    count += 1
                                    zeros += int(real == 0)
            for (n, m), actual in traces.items():
                expected = sum(((r+1)*central_coefficient(regime, r)
                                for r in range(abs(n-m), n+m+1, 2)), Fraction(0))
                assert actual == expected, (regime, n, m, actual, expected)
            assert len(traces) == 16
            print(f"{regime} all 16 trace identities, magnetic conservation and single-spin entries PASS")
    assert count == 1800
    print(f"RESULT {count} exact real entries, {zeros} zeros; Haar singlet control PASS")


if __name__ == "__main__":
    main()

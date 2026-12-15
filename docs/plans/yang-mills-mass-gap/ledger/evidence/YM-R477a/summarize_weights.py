"""Report Maxwell weighted interval gates from the frozen integer reducer."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial
from pathlib import Path


def arctan_series(x, terms):
    return sum(((-1) ** n * x ** (2 * n + 1) / (2 * n + 1)
                for n in range(terms)), Fraction())


def machins_pi():
    first = Fraction(1, 5)
    second = Fraction(1, 239)
    return (16 * arctan_series(first, 42) - 4 * arctan_series(second, 43),
            16 * arctan_series(first, 43) - 4 * arctan_series(second, 42))


def exponential(x, degree):
    return sum(((-x / 8) ** n / factorial(n)
                for n in range(degree + 1)), Fraction()) ** 8


def gamma_tail_polynomial(x):
    return sum((x ** n / factorial(n) for n in range(8)), Fraction())


def format_ratio(value):
    with localcontext() as context:
        context.prec = 32
        return format(Decimal(value.numerator) / Decimal(value.denominator), ".15g")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path)
    args = parser.parse_args()
    pi_low, pi_high = machins_pi()
    near, far = Fraction(4), Fraction(8)
    near_poly, far_poly = gamma_tail_polynomial(near), gamma_tail_polynomial(far)
    cont_lower = 6 * (near_poly * exponential(near, 19)
                      - far_poly * exponential(far, 20)) / pi_high ** 4
    cont_upper = 6 * (near_poly * exponential(near, 20)
                      - far_poly * exponential(far, 19)) / pi_low ** 4
    print("CONTINUUM", format_ratio(cont_lower), format_ratio(cont_upper))
    seen = []
    for line in args.weights.read_text().splitlines():
        tags = line.split()
        if not tags or tags[0] != "SUMMARY":
            continue
        radius, lower, upper, max_adjacent = map(int, tags[1:])
        seen.append(radius)
        factor = Fraction(2, 3 * (1 << 64))
        lo = factor * lower / (2 * pi_high * radius) ** 6
        hi = factor * upper / (2 * pi_low * radius) ** 6
        relative = Fraction(max_adjacent, lower)
        print("FINITE", radius, format_ratio(lo), format_ratio(hi),
              format_ratio(relative), format_ratio(7 * relative))
        if radius == 64:
            if lo < Fraction(99, 100) * cont_upper or hi > Fraction(101, 100) * cont_lower:
                raise ValueError("registered continuum comparison failed at R64")
            if relative >= Fraction(3, 100):
                raise ValueError("registered adjacent-bin gate failed at R64")
    if seen != [8, 16, 32, 64]:
        raise ValueError("unexpected radius sequence")


if __name__ == "__main__":
    main()

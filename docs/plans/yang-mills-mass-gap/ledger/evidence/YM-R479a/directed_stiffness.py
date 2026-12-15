"""Directed central SU(2) Wilson response from positive radial series."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import factorial


DEGREE = 640
RADIAL_DEGREE = 96
COUPLINGS = ("1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8")
MOMENTS = [Decimal((1 << index) * factorial(index + 1))
           for index in range(DEGREE + 2)]
ZERO = Decimal(0)
ONE = Decimal(1)


def decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def radial_coefficients(beta):
    taylor = [ONE]
    for j in range(1, RADIAL_DEGREE + 1):
        taylor.append(taylor[-1] * beta / (2 * j))

    radial = []
    base = ONE
    for n in range(DEGREE + 2):
        moment = base
        plain = ZERO
        multiplied = ZERO
        for k, term in enumerate(taylor):
            following = moment * (4 * k + 6) / (n + k + 3)
            plain += term * moment
            multiplied += term * following
            moment = following
        radial.append((plain, multiplied))
        base = base * (4 * n + 6) / (n + 3)

    mass, first, parallel, transverse, sum_transverse = [], [], [], [], []
    base = ONE
    for n in range(DEGREE + 1):
        plain, multiplied = radial[n]
        next_plain = radial[n + 1][0]
        mass.append(base * plain)
        first.append(base * next_plain / (2 * (n + 2)))
        parallel.append(base * multiplied / (2 * (n + 2)))
        transverse.append(base * multiplied * (2 * n + 3) / (6 * (n + 2)))
        sum_transverse.append(base * next_plain / (2 * (n + 2)))
        base = base * beta / (4 * (n + 1) * (n + 2))
    return mass, first, parallel, transverse, sum_transverse


def times(left, right):
    result = [ZERO] * (DEGREE + 1)
    for i, value in enumerate(left):
        for j in range(DEGREE - i + 1):
            result[i + j] += value * right[j]
    return result


def total(polynomial, offset, degree_tail, radial_factor):
    last = polynomial[-1] * MOMENTS[DEGREE + offset]
    partial = sum((value * MOMENTS[index + offset]
                   for index, value in enumerate(polynomial[:-1])), ZERO) + last
    return (partial + degree_tail * last) * radial_factor


def integral_endpoints(beta_fraction, upper):
    with localcontext() as context:
        context.prec = 76
        context.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        beta = decimal(beta_fraction)
        mass, first, parallel, transverse, sum_transverse = radial_coefficients(beta)
        first_squared = times(first, first)
        d_sum = [a + b for a, b in zip(parallel, transverse)]
        d_squared = times(transverse, d_sum)
        mass_squared = times(mass, mass)
        answer = {}
        for dimension in (2, 4):
            if upper:
                rho = 2 * beta_fraction * dimension ** 2 * Fraction(
                    DEGREE + 3, (DEGREE + 1) ** 2)
                degree_tail = decimal(rho / (1 - rho))
                x = 2 * beta_fraction
                delta = x ** (RADIAL_DEGREE + 1) / (
                    factorial(RADIAL_DEGREE + 1) * (1 - x / (RADIAL_DEGREE + 2)))
                radial_factor = decimal((1 + delta) ** dimension)
            else:
                degree_tail = ZERO
                radial_factor = ONE

            if dimension == 2:
                polynomials = {"Z": (mass_squared, 0), "C+": (first_squared, 1),
                               "C-": (d_squared, 0)}
            else:
                first_with_mass = times(first_squared, mass)
                polynomials = {
                    "Z": (times(mass_squared, mass_squared), 0),
                    "C+": (times(first_squared, mass_squared), 1),
                    "C-": (times(d_squared, mass_squared), 0),
                    "A": (times(first_with_mass, sum_transverse), 1),
                    "B": (times(first_with_mass, transverse), 1),
                }
            answer[dimension] = {key: total(poly, offset, degree_tail, radial_factor)
                                 for key, (poly, offset) in polynomials.items()}
        return answer


def exact_ratio(dimension, channel, beta, lower, upper):
    if channel == "C":
        gain = Fraction(lower["C+"]) - 2 * Fraction(upper["C-"])
        loss = Fraction(upper["C+"]) - 2 * Fraction(lower["C-"])
        if gain <= 0:
            raise ValueError("central C interval does not prove strict positivity")
        coefficient = beta ** 2 / 4
    else:
        gain = Fraction(lower[channel])
        loss = Fraction(upper[channel])
        coefficient = beta ** 3 * (dimension - (channel == "B")) / 4
    return (coefficient * gain / Fraction(upper["Z"]),
            coefficient * loss / Fraction(lower["Z"]))


def directed_string(value, rounding):
    with localcontext() as context:
        context.prec = 64
        context.rounding = rounding
        return str(decimal(value))


def main():
    rows = []
    for spelling in COUPLINGS:
        beta = Fraction(spelling)
        lower = integral_endpoints(beta, False)
        upper = integral_endpoints(beta, True)
        for dimension, channels in ((2, "C"), (4, "ABC")):
            local = {}
            for channel in channels:
                lo, hi = exact_ratio(dimension, channel, beta,
                                     lower[dimension], upper[dimension])
                if not 0 < lo <= hi < beta or hi - lo >= Fraction(1, 10 ** 20):
                    raise ValueError(f"failed directed bounds: {dimension} {spelling} {channel}")
                if spelling == "1/64":
                    leading = (beta ** 4 / 16 if dimension == 2 else
                               beta ** 3 * (4 - "ABC".index(channel)) / 8)
                    if lo < Fraction(4, 5) * leading or hi > Fraction(6, 5) * leading:
                        raise ValueError("small coupling prediction failed")
                if spelling == "8" and lo <= beta / 2:
                    raise ValueError("large coupling prediction failed")
                local[channel] = (lo, hi)
                rows.append((dimension, spelling, channel, lo, hi))
            if spelling == "1/64" and dimension == 4:
                if not (local["A"][0] > local["B"][1] and local["B"][0] > local["C"][1]):
                    raise ValueError("small coupling channel ordering failed")
    for dimension, spelling, channel, lo, hi in sorted(
            rows, key=lambda row: (row[0], COUPLINGS.index(row[1]), row[2])):
        print("BOUND", dimension, spelling, channel,
              directed_string(lo, ROUND_FLOOR), directed_string(hi, ROUND_CEILING))


if __name__ == "__main__":
    main()

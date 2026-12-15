"""Directed central Wilson fourth derivatives from positive pair features."""

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import ceil, factorial


BETAS = ("1/64", "1/16", "1/4", "1/2", "1", "2", "4", "8")
K = 96
ONE = Decimal(1)
ZERO = Decimal(0)
F = Fraction


def dec(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


def make_terms(radial, pieces, scale=F(1)):
    result = {}
    for coefficient, x_powers, y_powers in pieces:
        key = tuple(sorted(((*radial, *x_powers), (*radial, *y_powers))))
        result[key] = result.get(key, F(0)) + coefficient * scale
    return result


def source_terms():
    unit = (F(1), (0, 0), (0, 0))
    xy = (F(1), (1, 0), (1, 0))
    s2 = [
        (F(1, 3), (2, 0), (0, 1)),
        (F(1, 3), (0, 1), (2, 0)),
        (F(2, 9), (0, 1), (0, 1)),
    ]
    ts2 = [
        (F(1, 3), (1, 1), (3, 0)),
        (F(1, 3), (3, 0), (1, 1)),
    ]
    s4 = [
        (F(1, 5), (0, 2), (4, 0)),
        (F(2, 3), (2, 1), (2, 1)),
        (F(4, 15), (0, 2), (2, 1)),
        (F(1, 5), (4, 0), (0, 2)),
        (F(4, 15), (2, 1), (0, 2)),
        (F(8, 75), (0, 2), (0, 2)),
    ]

    def scaled(constant, pieces):
        return [(constant * c, x, y) for c, x, y in pieces]

    return {
        "X": make_terms((1, 0), [xy]),
        "Y2": make_terms((0, 1), scaled(2, [unit]) + s2, F(1, 9)),
        "X2": make_terms((2, 0), [(F(1), (2, 0), (2, 0)),
                                  (F(1, 3), (0, 1), (0, 1))]),
        "XY2": make_terms((1, 1), scaled(2, [xy]) + ts2, F(1, 9)),
        "Y4": make_terms((0, 2), scaled(8, [unit]) + scaled(4, s2) + scaled(3, s4),
                         F(1, 75)),
    }


TERMS = source_terms()
FEATURES = sorted({feature for terms in TERMS.values()
                   for pair in terms for feature in pair} | {(0, 0, 0, 0)})


def radial_moments(beta, degree):
    taylor = [ONE]
    for k in range(1, K + 1):
        taylor.append(taylor[-1] * beta / (2 * k))
    radial = []
    leading = ONE
    for n in range(degree + 2):
        moments = [leading]
        for k in range(K + 2):
            moments.append(moments[-1] * (4 * k + 6) / (n + k + 3))
        radial.append([sum((taylor[k] * moments[k + extra] for k in range(K + 1)), ZERO)
                       for extra in range(3)])
        leading = leading * (4 * n + 6) / (n + 3)
    return radial


def angular_moments(degree):
    table = []
    leading = ONE
    for d in range(3):
        row = [leading]
        for n in range(degree + 2):
            row.append(row[-1] * (2 * n + 1) / (2 * (n + d + 2)))
        table.append(row)
        leading = leading * (2 * d + 3) / (2 * (d + 2))
    return table


def make_series(beta, degree):
    radial = radial_moments(beta, degree)
    angular = angular_moments(degree)
    f_series = {}
    for r_power, radius_defect, x_power, angle_defect in FEATURES:
        parity = x_power % 2
        if parity != r_power % 2:
            raise ValueError("feature parity mismatch")
        offset_r = (r_power + parity) // 2
        offset_x = (x_power + parity) // 2
        coefficients = []
        leading = ONE
        for n in range(degree + 1):
            coefficients.append(leading * radial[n + offset_r][radius_defect]
                                * angular[angle_defect][n + offset_x])
            leading = leading * beta / ((2 * n + parity + 1) * (2 * n + parity + 2))
        f_series[(r_power, radius_defect, x_power, angle_defect)] = coefficients
    return f_series


def times(left, right):
    result = [ZERO] * len(left)
    for i, value in enumerate(left):
        for j in range(len(left) - i):
            result[i + j] += value * right[j]
    return result


def integrated_moments(dimension, beta_fraction, upper):
    degree = 144 + ceil(8 * beta_fraction * dimension ** 2)
    with localcontext() as context:
        context.prec = 76
        context.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        beta = dec(beta_fraction)
        features = make_series(beta, degree)
        moments = [Decimal((1 << n) * factorial(n + 1)) for n in range(degree + 2)]
        unit = (0, 0, 0, 0)
        mass = features[unit]
        left_cache = {}
        middle = times(mass, mass) if dimension == 4 else None
        if upper:
            rho = 4 * beta_fraction * dimension ** 2 * F(degree + 3, (degree + 1) ** 2)
            degree_tail = dec(rho / (1 - rho))
            x = 2 * beta_fraction
            delta = x ** (K + 1) / (factorial(K + 1) * (1 - x / (K + 2)))
            radial_factor = dec((1 + delta) ** dimension)
        else:
            degree_tail = ZERO
            radial_factor = ONE

        def integrated(left, right):
            if left[2] % 2 != right[2] % 2:
                raise ValueError("odd product parity")
            parity = left[2] % 2
            if left not in left_cache:
                left_cache[left] = (features[left] if middle is None else
                                    times(middle, features[left]))
            coefficients = times(left_cache[left], features[right])
            last = coefficients[-1] * moments[degree + parity]
            partial = sum((value * moments[n + parity]
                           for n, value in enumerate(coefficients)), ZERO)
            endpoint = (partial + degree_tail * last) * radial_factor
            return endpoint if parity == 0 else beta * endpoint

        return {key: sum((dec(coefficient) * integrated(*pair)
                         for pair, coefficient in terms.items()), ZERO)
                for key, terms in {"Z": {(unit, unit): F(1)}, **TERMS}.items()}


def product(left, right):
    return left[0] * right[0], left[1] * right[1]


def fourth_interval(dimension, beta):
    lower = integrated_moments(dimension, beta, False)
    upper = integrated_moments(dimension, beta, True)
    normalized = {key: (F(lower[key]) / F(upper["Z"]),
                        F(upper[key]) / F(lower["Z"]))
                  for key in TERMS}
    x, y2 = normalized["X"], normalized["Y2"]
    terms = [
        (-beta, x),
        (4 * beta ** 2, y2),
        (-3 * beta ** 2, normalized["X2"]),
        (3 * beta ** 2, product(x, x)),
        (6 * beta ** 3, normalized["XY2"]),
        (-6 * beta ** 3, product(x, y2)),
        (-beta ** 4, normalized["Y4"]),
        (3 * beta ** 4, product(y2, y2)),
    ]
    lo = F(0)
    hi = F(0)
    for coefficient, (left, right) in terms:
        a = coefficient * left
        b = coefficient * right
        lo += min(a, b)
        hi += max(a, b)
    return lo, hi


def digits(value, rounding):
    with localcontext() as context:
        context.prec = 66
        context.rounding = rounding
        return dec(value)


def main():
    import sys

    wide = False
    for dimension in (2, 4):
        for spelling in BETAS:
            beta = F(spelling)
            lo, hi = fourth_interval(dimension, beta)
            print("FOURTH", dimension, spelling, digits(lo, ROUND_FLOOR),
                  digits(hi, ROUND_CEILING), flush=True)
            if hi - lo >= F(1, 10 ** 18):
                print("WIDTH_FAIL", dimension, spelling, file=sys.stderr)
                wide = True
            if hi >= 0:
                print("SIGN_PREDICTION_FAIL", dimension, spelling, file=sys.stderr)
            if spelling == "1/64":
                leading = -4 * beta ** 4 if dimension == 2 else -beta ** 3
                if lo < F(6, 5) * leading or hi > F(4, 5) * leading:
                    print("LEADING_PREDICTION_FAIL", dimension, spelling, file=sys.stderr)
    if wide:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

"""Directed scalar dyadic arithmetic for the SU(2) disk controls."""

from fractions import Fraction as Q
from math import isqrt


def ceil_div(numerator, denominator):
    return -((-numerator)//denominator)


class Dyadic:
    def __init__(self, bits):
        self.bits = bits
        self.unit = 2**bits
        self.one = (self.unit, self.unit)
        self.zero = (0, 0)

    def exact(self, lower, upper=None):
        lower = Q(lower)
        upper = Q(lower if upper is None else upper)
        if lower > upper:
            raise ArithmeticError("reversed interval")
        return (
            lower.numerator*self.unit//lower.denominator,
            ceil_div(upper.numerator*self.unit, upper.denominator),
        )

    def add(self, a, b):
        return a[0]+b[0], a[1]+b[1]

    def subtract(self, a, b):
        return a[0]-b[1], a[1]-b[0]

    def scale(self, a, numerator, denominator=1):
        if numerator < 0 or denominator <= 0:
            raise ValueError("scale requires nonnegative numerator and positive denominator")
        return a[0]*numerator//denominator, ceil_div(a[1]*numerator, denominator)

    def divide(self, a, b):
        if b[0] <= 0:
            raise ArithmeticError("denominator lower endpoint must be positive")
        quotients = [Q(x, y) for x in a for y in b]
        return self.exact(min(quotients), max(quotients))

    def multiply(self, a, b):
        products = [x*y for x in a for y in b]
        return min(products)//self.unit, ceil_div(max(products), self.unit)

    def positive_power(self, a, exponent):
        if a[0] < 0 or exponent < 0:
            raise ValueError("positive powers need nonnegative arguments")
        if exponent == 0:
            return self.one
        divisor = self.unit**(exponent-1)
        return a[0]**exponent//divisor, ceil_div(a[1]**exponent, divisor)

    def sqrt(self, a):
        if a[0] < 0:
            raise ArithmeticError("square root requires nonnegative argument")
        low, high = isqrt(a[0]*self.unit), isqrt(a[1]*self.unit)
        return low, high + int(high**2 < a[1]*self.unit)

    def sum(self, intervals):
        low = high = 0
        for a, b in intervals:
            low += a
            high += b
        return low, high


def arctan_inverse(denominator):
    terms = 140
    total = sum(Q((-1)**k, (2*k+1)*denominator**(2*k+1)) for k in range(terms))
    next_term = Q((-1)**terms, (2*terms+1)*denominator**(2*terms+1))
    return min(total, total+next_term), max(total, total+next_term)


def pi_interval(grid):
    a, b = arctan_inverse(5), arctan_inverse(239)
    return grid.exact(16*a[0]-4*b[1], 16*a[1]-4*b[0])


def near_one_log(grid, x):
    """Enclose log x by the atanh series with |(x-1)/(x+1)| at most 1/3."""
    argument = grid.divide(grid.subtract(x, grid.one), grid.add(x, grid.one))
    if 3*max(map(abs, argument)) > grid.unit:
        raise ArithmeticError("logarithm interval is outside the verified radius")
    argument_square = grid.multiply(argument, argument)
    argument_square = (max(0, argument_square[0]), argument_square[1])
    terms = 160
    value, power = grid.zero, argument
    for k in range(terms):
        value = grid.add(value, grid.scale(power, 2, 2*k+1))
        power = grid.multiply(power, argument_square)
    rest = Q(2, (2*terms+1)*3**(2*terms+1))/(1-Q(1, 9))
    _, height = grid.exact(rest)
    return value[0]-height, value[1]+height


def expected_coefficients(n):
    return Q((n-1)*(n-5), 8*n), Q((n-1)*(n*n-9*n+11), 16*n*n)


def leading(grid, pi, beta, n):
    # Taking the single-step root before powering protects the interval scale.
    factor = grid.sqrt(grid.divide(grid.exact(2), grid.scale(pi, beta**3)))
    denominator = grid.sqrt(grid.exact(n**3))
    return grid.divide(grid.positive_power(factor, n-1), denominator)

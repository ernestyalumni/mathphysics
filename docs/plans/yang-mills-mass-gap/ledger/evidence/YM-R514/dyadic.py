"""Directed dyadic scalar and nonnegative matrix arithmetic for YM-R514."""

from fractions import Fraction
from math import isqrt


def ceiling_divide(numerator, denominator):
    return -((-numerator) // denominator)


def integer_root(value, degree):
    """Floor of the real root, with the final integer comparison checked."""
    if value < 2 or degree == 1:
        return value
    guess = 1 << ceiling_divide(value.bit_length(), degree)
    while True:
        updated = ((degree - 1) * guess + value // guess**(degree - 1)) // degree
        if updated >= guess:
            if not guess**degree <= value < (guess + 1)**degree:
                raise ArithmeticError("root enclosure failed")
            return guess
        guess = updated


class Grid:
    def __init__(self, bits):
        self.bits = bits
        self.unit = 2**bits
        self.zero = (0, 0)
        self.one = (self.unit, self.unit)

    def enclosure(self, lower, upper=None):
        lower = Fraction(lower)
        upper = Fraction(lower if upper is None else upper)
        if lower > upper:
            raise ValueError("reversed scalar interval")
        return (
            (lower.numerator * self.unit) // lower.denominator,
            ceiling_divide(upper.numerator * self.unit, upper.denominator),
        )

    def add(self, a, b):
        return a[0]+b[0], a[1]+b[1]

    def subtract(self, a, b):
        return a[0]-b[1], a[1]-b[0]

    def above_zero(self, a):
        if a[1] < 0:
            raise ArithmeticError("nonnegative quantity has negative upper endpoint")
        return max(a[0], 0), a[1]

    def multiply(self, a, b):
        values = [a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]]
        return min(values)//self.unit, ceiling_divide(max(values), self.unit)

    def quotient(self, a, b):
        if b[0] <= 0:
            raise ArithmeticError("denominator is not bounded away from zero")
        return self.enclosure(
            min(Fraction(num, den) for num in a for den in b),
            max(Fraction(num, den) for num in a for den in b),
        )

    def square(self, a):
        low, high = a
        minimum = 0 if low <= 0 <= high else min(low*low, high*high)
        return minimum//self.unit, ceiling_divide(max(low*low, high*high), self.unit)

    def power(self, a, exponent):
        low, high = self.above_zero(a)
        if exponent == 0:
            return self.one
        divisor = self.unit**(exponent-1)
        return low**exponent//divisor, ceiling_divide(high**exponent, divisor)

    def root(self, a, degree):
        low, high = self.above_zero(a)
        low, high = low * self.unit**(degree-1), high * self.unit**(degree-1)
        if degree == 2:
            left, right = isqrt(low), isqrt(high)
        else:
            left, right = integer_root(low, degree), integer_root(high, degree)
        return left, right + int(right**degree < high)

    def trace(self, matrix):
        lower, upper = matrix
        return (
            sum(row[i] for i, row in enumerate(lower)),
            sum(row[i] for i, row in enumerate(upper)),
        )

    def max_row_sum(self, matrix):
        return tuple(max(map(sum, endpoint)) for endpoint in matrix)

    def matrix(self, intervals):
        return (
            [[entry[0] for entry in row] for row in intervals],
            [[entry[1] for entry in row] for row in intervals],
        )

    def project(self, matrix, cap):
        return tuple(
            [[value if i < cap and j < cap else 0 for j, value in enumerate(row)]
             for i, row in enumerate(endpoint)]
            for endpoint in matrix
        )

    def transpose(self, matrix):
        return tuple(list(map(list, zip(*endpoint))) for endpoint in matrix)

    def scale_matrix(self, matrix, positive_integer):
        lower, upper = matrix
        return (
            [[value//positive_integer for value in row] for row in lower],
            [[ceiling_divide(value, positive_integer) for value in row] for row in upper],
        )

    def diagonal_weight(self, matrix, weights, both_sides):
        lower, upper = matrix
        return self.matrix([
            [
                self.multiply(
                    self.multiply((lower[i][j], upper[i][j]), weights[i]), weights[j]
                ) if both_sides else self.multiply((lower[i][j], upper[i][j]), weights[i])
                for j in range(len(lower[i]))
            ] for i in range(len(lower))
        ])

    def product(self, first, second):
        if len(first[0][0]) != len(second[0]):
            raise ValueError("incompatible matrix factors")
        result = []
        for ix, (left, right) in enumerate(zip(first, second)):
            columns = list(zip(*right))
            values = []
            for row in left:
                support = [(i, v) for i, v in enumerate(row) if v]
                raw = [sum(value*column[i] for i, value in support) for column in columns]
                if ix == 0:
                    values.append([value//self.unit for value in raw])
                else:
                    values.append([ceiling_divide(value, self.unit) for value in raw])
            result.append(values)
        return tuple(result)

    def inner_product(self, a, b):
        lower, upper = [
            sum(x*y for ar, br in zip(first, second) for x, y in zip(ar, br))
            for first, second in zip(a, b)
        ]
        return lower//self.unit, ceiling_divide(upper, self.unit)

    def direct_difference_frobenius_squared(self, a, b):
        lo_a, hi_a = a
        lo_b, hi_b = b
        low_total = high_total = 0
        for ra, qa, rb, qb in zip(lo_a, hi_a, lo_b, hi_b):
            for x, y, z, w in zip(ra, qa, rb, qb):
                low, high = x-w, y-z
                low_total += 0 if low <= 0 <= high else min(low*low, high*high)
                high_total += max(low*low, high*high)
        return low_total//self.unit, ceiling_divide(high_total, self.unit)


class Powers:
    def __init__(self, grid, matrix, binary):
        self.grid = grid
        self.matrix = matrix
        self.cache = {1: matrix}
        self.binary = binary

    def __call__(self, exponent):
        if exponent < 1:
            raise ValueError("only positive powers occur")
        if exponent not in self.cache:
            if self.binary:
                left = exponent//2
                right = exponent-left
            else:
                left, right = 1, exponent-1
            self.cache[exponent] = self.grid.product(self(left), self(right))
        return self.cache[exponent]

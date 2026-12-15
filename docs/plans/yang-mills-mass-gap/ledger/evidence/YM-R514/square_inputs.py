"""Independent dyadic input enclosures from two open-square constructions."""

from fractions import Fraction as Q
from math import comb, factorial


def positive_exponential(x, cutoff):
    term = Q(1)
    value = term
    for k in range(1, cutoff+1):
        term *= x/k
        value += term
    next_term = term * x/(cutoff+1)
    ratio = x/(cutoff+2)
    if ratio >= 1:
        raise ArithmeticError("exponential tail ratio too large")
    return value, value + next_term/(1-ratio)


def bessel_series(index, t, cutoff=104):
    """I_index(t) enclosed by a positive series and a geometric tail."""
    term = (t/2)**index/factorial(index)
    value = term
    tsq = (t/2)**2
    for k in range(1, cutoff+1):
        term *= tsq/(k*(index+k))
        value += term
    next_term = term * tsq/((cutoff+1)*(index+cutoff+1))
    ratio = tsq/((cutoff+2)*(index+cutoff+2))
    if ratio >= 1:
        raise ArithmeticError("Bessel tail ratio too large")
    return value, value + next_term/(1-ratio)


def electric_series(grid, t, end):
    entries = [bessel_series(index, t) for index in range(1, end+1)]
    denominator_lo, denominator_hi = entries[0]
    rho = [grid.one] + [
        grid.enclosure(lo/denominator_hi, hi/denominator_lo) for lo, hi in entries[1:]
    ]
    return [grid.power(value, 2) for value in rho]


def electric_backward(grid, t, end):
    """Square I_i/I_1 via the positive ratio recurrence, starting from k=110."""
    low, high = Q(0), t/(2*111)
    ratios = {}
    for k in range(109, 0, -1):
        low, high = t/(2*(k+1)+t*high), t/(2*(k+1)+t*low)
        if k < end:
            ratios[k] = grid.enclosure(low, high)
    ratio = grid.one
    electric_square_root = [grid.one]
    for k in range(1, end):
        ratio = grid.multiply(ratio, ratios[k])
        electric_square_root.append(grid.square(ratio))
    return electric_square_root


def magnetic_series(grid, s, cap):
    """Matrix of exp[s(1+x)] via the class integral and Bessel differences."""
    exp_low, exp_high = positive_exponential(s, 104)
    table = [bessel_series(index, s) for index in range(2*cap+1)]
    return grid.matrix([
        [
            grid.enclosure(
                exp_low * max(Q(0), table[abs(i-j)][0] - table[i+j][1]),
                exp_high * (table[abs(i-j)][1] - table[i+j][0]),
            )
            for j in range(1, cap+1)
        ] for i in range(1, cap+1)
    ])


def row_by_multiplication(s, degree, size, start):
    row = [Q(0)] * size
    row[start] = Q(1)
    summed = row[:]
    coefficient = Q(1)
    for k in range(1, degree+1):
        row = [
            value + (row[j-1]/2 if j else 0) + (row[j+1]/2 if j+1 < size else 0)
            for j, value in enumerate(row)
        ]
        coefficient *= s/k
        summed = [previous + coefficient*value for previous, value in zip(summed, row)]
    return summed


def magnetic_polynomial_direct(grid, s, degree, cap):
    size = cap + degree
    columns = [row_by_multiplication(s, degree, size, i) for i in range(cap)]
    return grid.matrix([[grid.enclosure(value) for value in row] for row in zip(*columns)])


def binomial(top, bottom):
    return comb(top, bottom) if 0 <= bottom <= top else 0


def halfline_polynomial(s, degree, rows, columns):
    """Powers of 1+x from a reflected lazy walk on the positive line."""
    powers = [(s/2)**k/factorial(k) for k in range(degree+1)]
    return [
        [
            sum(coeff * (binomial(2*k, k+i-j) - binomial(2*k, k+i+j))
                for k, coeff in enumerate(powers))
            for j in range(1, columns+1)
        ] for i in range(1, rows+1)
    ]


def magnetic_polynomial_reflected(grid, s, degree, cap):
    return grid.matrix([
        [grid.enclosure(value) for value in row]
        for row in halfline_polynomial(s, degree, cap+degree, cap)
    ])


def magnetic_reflected(grid, s, cap):
    degree = 100
    next_term = (2*s)**(degree+1)/factorial(degree+1)
    tail = next_term/(1-2*s/(degree+2))
    table = halfline_polynomial(s, degree, cap, cap)
    return grid.matrix([[grid.enclosure(value, value+tail) for value in row] for row in table])

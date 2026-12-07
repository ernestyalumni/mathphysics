"""Exact finite checks for the selected stress-trace infrared moment."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial


def transpose(matrix):
    return list(map(list, zip(*matrix)))


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, column))
             for column in transpose(right)] for row in left]


def congruence(transform, tensor):
    return multiply(multiply(transform, tensor), transpose(transform))


def rank(rows):
    rows = [list(map(Q, row)) for row in rows]
    pivot = 0
    for col in range(len(rows[0])):
        candidates = (i for i in range(pivot, len(rows)) if rows[i][col])
        index = next(candidates, None)
        if index is None:
            continue
        rows[pivot], rows[index] = rows[index], rows[pivot]
        scale = rows[pivot][col]
        rows[pivot] = [x / scale for x in rows[pivot]]
        for i in range(pivot + 1, len(rows)):
            factor = rows[i][col]
            rows[i] = [x - factor * y for x, y in zip(rows[i], rows[pivot])]
        pivot += 1
    return pivot


def null_orbit():
    # Ordered null basis k, l, e1, e2. The coefficient matrix is contravariant.
    gram = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]
    rotation = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    shift = [[1, Q(1, 2), 1, 0], [0, 1, 0, 0],
             [0, 1, 1, 0], [0, 0, 0, 1]]
    pairs = list(combinations_with_replacement(range(4), 2))
    for transform in [rotation, shift]:
        assert congruence(transpose(transform), gram) == gram
        assert [row[0] for row in transform] == [1, 0, 0, 0]
    columns, traces = [], []
    for i, j in pairs:
        tensor = [[0] * 4 for _ in range(4)]
        tensor[i][j] = tensor[j][i] = 1
        equations = tensor[1][:]  # k contracted into its first index
        for transform in [rotation, shift]:
            acted = congruence(transform, tensor)
            equations.extend(acted[a][b] - tensor[a][b] for a, b in pairs)
        columns.append(equations)
        traces.append(sum(gram[a][b] * tensor[a][b] for a in range(4) for b in range(4)))
    rows = transpose(columns)
    assert rank(rows) == rank(rows + [traces]) == 9
    assert not any(columns[0]) and traces[0] == 0
    print('null orbit: 10 symmetric coefficients, constraint rank 9, kernel k tensor k, trace 0')


def timelike_orbit():
    rest = [[-Q(i == j and i > 0, 3) for j in range(4)] for i in range(4)]
    for t in [Q(1, 5), Q(1, 2), Q(4, 5)]:
        gamma = (1 + t*t) / (1 - t*t)
        velocity_factor = 2*t / (1 - t*t)
        boost = [[gamma, velocity_factor, 0, 0], [velocity_factor, gamma, 0, 0],
                 [0, 0, 1, 0], [0, 0, 0, 1]]
        tensor = congruence(boost, rest)
        assert gamma**2 - velocity_factor**2 == 1
        assert tensor[0][0] == -velocity_factor**2 / 3
        assert tensor[0][0] - sum(tensor[i][i] for i in range(1, 4)) == 1
        assert all(gamma*tensor[0][i] == velocity_factor*tensor[1][i] for i in range(4))
    print('timelike orbit: three exact boosts retain conservation, metric trace 1 and a00=-|p|^2/(3s)')


def constants():
    # y=x/sqrt(1+x^2) changes the radial integral to int_0^1 (y^2-y^4)dy.
    radial = Q(1, 3) - Q(1, 5)
    shell_coefficient = 2 * radial  # units of pi/s^2
    assert shell_coefficient == Q(4, 15)
    assert (120 * shell_coefficient, 720 * shell_coefficient) == (32, 192)
    # Sharp radial lower constant in the energy variable: 2*pi*5! = 240*pi.
    full_coefficient = 9 * shell_coefficient / (2 * factorial(5))
    assert full_coefficient == Q(1, 100)
    print('complete positive-time inverse moment coefficient=1/100 times r^6 C00(r)')
    annulus_lower = 2 * (2**3 - 1) * Q(1, 3)  # units of pi/sqrt(5)
    assert 9 * shell_coefficient / annulus_lower == Q(18, 35)
    # Two 4D radial Laplacians on r^-4, Wick factor 1/8, trace factors 1/4.
    free_scalar = Q(1, 32) * (4*2) * (6*4)
    assert (free_scalar, 8 * free_scalar) == (6, 48)
    # y=sqrt(1-x) in int_0^1 x^n sqrt(1-x)dx.
    beta = [sum(2 * (-1)**k * comb(n, k) * Q(1, 2*k+3)
                for k in range(n+1)) for n in (1, 2)]
    assert beta == [Q(4, 15), Q(16, 105)]
    assert beta[0] / 12 == Q(1, 45)
    assert factorial(7) * beta[1] / 2 == 384
    print('generalized free control: infrared coefficient pi/45, ultraviolet coefficient 384 pi A')
    print('radial integral=2/15; shell coefficient=4/15; time moments=32,192 (units of pi/s^2)')
    print('spectral bound coefficient=18 sqrt(5)/35; free scalar C,F coefficients=6,48 (units of pi^-4)')


if __name__ == '__main__':
    null_orbit()
    timelike_orbit()
    constants()

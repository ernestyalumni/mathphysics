"""Exact external Wilson harmonic jets and local determinant stencil."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import lcm

from geometry import hessian, subtract

ZERO = (Q(0),)*3


def add(first, second):
    return tuple(a+b for a, b in zip(first, second))


def negate(jet):
    return tuple(-x for x in jet)


def times(a, b):
    return tuple(sum(a[j]*b[k-j] for j in range(k+1)) for k in range(3))


def scale(jet, value):
    return tuple(x*value for x in jet)


def pulse_inverse(jet):
    return jet[0], -jet[1], jet[1]+jet[2]


def phase(r):
    return Q(1), Q(r), Q(r*(r-1), 2)


def inverse(a):
    dim = len(a)
    left = [[Q(v) for v in row] for row in a]
    right = [[Q(int(i == j)) for j in range(dim)] for i in range(dim)]
    for column in range(dim):
        pivot = next((i for i in range(column, dim) if left[i][column]), None)
        if pivot is None:
            raise ArithmeticError("singular exact harmonic matrix")
        if pivot != column:
            left[pivot], left[column] = left[column], left[pivot]
            right[pivot], right[column] = right[column], right[pivot]
        normalizer = left[column][column]
        left[column] = [x/normalizer for x in left[column]]
        right[column] = [x/normalizer for x in right[column]]
        for i in range(dim):
            if i == column or not left[i][column]:
                continue
            coeff = left[i][column]
            left[i] = [a-coeff*b for a, b in zip(left[i], left[column])]
            right[i] = [a-coeff*b for a, b in zip(right[i], right[column])]
    if any(left[i][j] != int(i == j) for i in range(dim) for j in range(dim)):
        raise ArithmeticError("exact inverse reduction did not reach the identity")
    return right


def apply(matrix, source):
    return [sum(coefficient*value for coefficient, value in zip(row, source)) for row in matrix]


def matrix_add(*matrices):
    return [[sum(values) for values in zip(*rows)] for rows in zip(*matrices)]


def matrix_negative(matrix):
    return [[-x for x in row] for row in matrix]


def matrix_product(left, right):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*right)] for row in left]


def write_entries(target, offset, i, j, jet):
    for k, value in enumerate(jet):
        target[k][offset, i, j] += value


def kernel_at(d, momentum):
    dim, faces, matrices = hessian(d)
    powers = [
        [[Q(0)]*dim for _ in range(dim)] for _ in range(3)
    ]
    for offset, block in matrices.items():
        p = momentum_value(momentum, offset)
        for k, value in enumerate(phase(offset[0])):
            if not value:
                continue
            for i in range(dim):
                for j in range(dim):
                    if block[i, j]:
                        powers[k][i][j] += p*value*int(block[i, j])
    return dim, faces, powers


def momentum_value(momentum, offset):
    return (-1)**(sum(r for m, r in zip(momentum, offset) if m == -1) % 2)


def harmonic(d):
    dim, faces, d_p = kernel_at(d, (1,)*d)
    inverse0 = inverse(d_p[0])
    rhs = [ZERO]*dim
    for face in faces:
        prescribed = ZERO
        for link in face:
            if link.prescribed == 1:
                prescribed = add(prescribed, scale(phase(link.offset[0]), link.sign))
        for link in face:
            if link.free >= 0:
                factor = scale(phase(-link.offset[0]), -link.sign)
                rhs[link.free] = add(rhs[link.free], times(factor, prescribed))
    h = []
    for k in range(3):
        argument = [v[k] for v in rhs]
        for j in range(1, k+1):
            argument = [x-y for x, y in zip(argument, apply(d_p[j], h[k-j]))]
        h.append(apply(inverse0, argument))
    values = list(zip(*h))
    controls = [ZERO]*dim
    classical = ZERO
    face_jets = []
    for face in faces:
        field = []
        for link in face:
            base = values[link.free] if link.free >= 0 else (Q(int(link.prescribed == 1)), Q(0), Q(0))
            field.append(times(phase(link.offset[0]), base))
        alpha = []
        theta = ZERO
        for link, value in zip(face, field):
            alpha.append(add(theta, negate(value)) if link.sign < 0 else theta)
            theta = add(theta, scale(value, link.sign))
        for link in face:
            if link.free >= 0:
                factor = scale(phase(-link.offset[0]), link.sign)
                controls[link.free] = add(controls[link.free], times(factor, theta))
        classical = add(classical, times(theta, pulse_inverse(theta)))
        face_jets.append((alpha, theta))
    if any(v != ZERO for v in controls):
        raise ArithmeticError("exact external harmonic stationarity fails")
    if classical != (Q(0), Q(0), -Q(1, 2**(4-d))):
        raise ArithmeticError("classical soft response fails its exact control")
    return dim, faces, face_jets, classical


def clean(target):
    return [{key: value for key, value in order.items() if value} for order in target]


def local_stencils(d):
    dim, faces, face_jets, classical = harmonic(d)
    z_series, first_series, adjoint_series, opposite_series = (
        [defaultdict(Q) for _ in range(3)] for _ in range(4)
    )
    for plaque, (alpha, theta) in zip(faces, face_jets):
        theta_norm = times(theta, pulse_inverse(theta))
        for j, left in enumerate(plaque):
            if left.free < 0:
                continue
            for k, right in enumerate(plaque):
                if right.free < 0:
                    continue
                sign = left.sign*right.sign
                ell = ZERO
                if j != k:
                    low, high = sorted((j, k))
                    base = add(scale(add(alpha[high], negate(alpha[low])), 2), negate(theta))
                    ell = base if j < k else negate(base)
                ell_norm = times(ell, pulse_inverse(ell))
                offset = subtract(right.offset, left.offset)
                inverse_offset = tuple(-r for r in offset)
                diagonal_or_ell = theta_norm if j == k else ell_norm
                z = scale(add(scale(theta_norm, Q(1, 2)), diagonal_or_ell), -sign)
                write_entries(z_series, offset, left.free, right.free, z)

                signed_ell = scale(ell, sign)
                first = times(signed_ell, phase(-left.offset[0]))
                write_entries(first_series, offset, left.free, right.free, first)
                write_entries(adjoint_series, inverse_offset,
                              right.free, left.free, pulse_inverse(first))
                opposite = times(pulse_inverse(signed_ell), phase(right.offset[0]))
                write_entries(opposite_series, offset, left.free, right.free, opposite)
    z, first, adjoint, opposite = [clean(x) for x in (
        z_series, first_series, adjoint_series, opposite_series
    )]
    if any(any(adjoint[k].get(key, Q(0))+opposite[k].get(key, Q(0))
               for key in adjoint[k].keys() | opposite[k].keys()) for k in range(3)):
        raise ArithmeticError("formal adjoint and negative shifted pulse differ")
    return dim, z, first, adjoint, classical


def evaluate_stencil(stencil, dim, momentum):
    out = [[Q(0)]*dim for _ in range(dim)]
    for (offset, i, j), value in stencil.items():
        out[i][j] += momentum_value(momentum, offset)*value
    return out


def trace_product(left, right):
    dim = len(left)
    return sum(left[i][j]*right[j][i] for i in range(dim) for j in range(dim))


def disk_control():
    dim, z, m, adjoint, classical = local_stencils(2)
    total = [Q(0)]*3
    for momentum in product((1, -1), repeat=2):
        _, _, d_p = kernel_at(2, momentum)
        g0 = inverse(d_p[0])
        g1 = matrix_negative(matrix_product(matrix_product(g0, d_p[1]), g0))
        g2 = matrix_negative(matrix_product(g0, matrix_add(
            matrix_product(d_p[1], g1), matrix_product(d_p[2], g0)
        )))
        g = (g0, g1, g2)
        m_p = [evaluate_stencil(part, dim, momentum) for part in m]
        adjoint_p = [evaluate_stencil(part, dim, momentum) for part in adjoint]
        z_p = [evaluate_stencil(part, dim, momentum) for part in z]
        a = [matrix_add(*(matrix_product(g[j], m_p[k-j]) for j in range(k+1))) for k in range(3)]
        b = [matrix_product(g0, adjoint_p[k]) for k in range(3)]
        for k in range(3):
            total[k] += trace_product(g0, z_p[k])-sum(
                trace_product(a[j], b[k-j]) for j in range(k+1)
            )
    total = tuple(v/4 for v in total)
    if total != (Q(0), Q(0), Q(13, 32)):
        raise ArithmeticError("known d2 determinant jet does not match")
    return classical, total


def integral_coefficients(series):
    denominator = lcm(*(value.denominator for stencil in series for value in stencil.values()))
    out = []
    for stencil in series:
        by_shift = defaultdict(list)
        for (offset, row, column), value in stencil.items():
            by_shift[offset].append((row, column, int(value*denominator)))
        out.append(dict(by_shift))
    return denominator, out


def norm(stencil, dim):
    rows = [Q(0)]*dim
    cols = [Q(0)]*dim
    for (_, i, j), value in stencil.items():
        rows[i] += abs(value)
        cols[j] += abs(value)
    return max(*rows, *cols)

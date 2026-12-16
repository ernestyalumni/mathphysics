"""Integer flat curl stencils for the R534 Laurent certificate."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Link:
    free: int
    prescribed: int
    offset: tuple
    sign: int


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def zero(d):
    return (0,)*d


def geometry(d):
    """Use the R490 enumeration: parity integer first, then direction."""
    types = {}
    dim = 0
    for parity in range(1 << d):
        for direction in range(d):
            if parity == (1 << direction):
                types[parity, direction] = -1, direction
            elif parity & ((1 << (direction+1))-1):
                types[parity, direction] = dim, -1
                dim += 1
            else:
                types[parity, direction] = -1, -1
    if dim != (d-1)*((1 << d)-1):
        raise ArithmeticError("wrong flat constrained fiber rank")
    faces = []
    for parity in range(1 << d):
        origin = [(parity >> j) & 1 for j in range(d)]
        for mu in range(d):
            for nu in range(mu+1, d):
                cursor = origin[:]
                plaque = []
                for direction, sign in ((mu, 1), (nu, 1), (mu, -1), (nu, -1)):
                    base = cursor[:]
                    if sign < 0:
                        base[direction] -= 1
                    cursor[direction] += sign
                    parity_base = sum((value % 2) << j for j, value in enumerate(base))
                    free, prescribed = types[parity_base, direction]
                    plaque.append(Link(free, prescribed, tuple(value//2 for value in base), sign))
                if cursor != origin:
                    raise ArithmeticError("fine plaquette path fails to close")
                faces.append(tuple(plaque))
    return dim, tuple(faces)


def hessian(d):
    dim, faces = geometry(d)
    matrices = defaultdict(lambda: np.zeros((dim, dim), dtype=np.int64))
    for face in faces:
        active = [link for link in face if link.free >= 0]
        for left in active:
            for right in active:
                matrices[subtract(right.offset, left.offset)][left.free, right.free] += left.sign*right.sign
    return dim, faces, {key: matrix for key, matrix in matrices.items() if np.any(matrix)}


def ledger_rows(matrices):
    for offset, block in sorted(matrices.items()):
        for i, j in zip(*np.nonzero(block)):
            yield [*offset, int(i), int(j), int(block[i, j])]


def row_matrices(rows, dim):
    matrices = defaultdict(lambda: np.zeros((dim, dim), dtype=np.int64))
    for *r, i, j, value in rows:
        if len(r) != 4 or not (0 <= i < dim and 0 <= j < dim):
            raise ValueError("bad Laurent receipt coordinate")
        block = matrices[tuple(r)]
        combined = int(block[i, j]) + value
        if abs(combined) >= 2**62:
            raise ArithmeticError("receipt cannot be accumulated in int64 safely")
        block[i, j] = combined
    return dict(matrices)

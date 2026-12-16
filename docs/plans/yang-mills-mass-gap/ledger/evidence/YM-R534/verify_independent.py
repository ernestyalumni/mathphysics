"""Independent arbitrary-integer reconstruction of the R534 residual.

This reader intentionally does not import the candidate geometry or NumPy.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json
import sys


def independent_flat_matrix():
    d = 4
    points = [tuple((index >> j) & 1 for j in range(d)) for index in range(1 << d)]
    origin = (0,)*d
    forest = set()
    prescribed = set()
    for child in points:
        if child == origin:
            continue
        direction = next(i for i, value in enumerate(child) if value)
        parent = tuple(value-int(j == direction) for j, value in enumerate(child))
        forest.add((parent, direction))
    for direction in range(d):
        prescribed.add((tuple(int(direction == i) for i in range(d)), direction))
    free_edges = [
        (point, direction) for point in points for direction in range(d)
        if (point, direction) not in forest and (point, direction) not in prescribed
    ]
    free = {edge: index for index, edge in enumerate(free_edges)}
    d_rows = defaultdict(int)
    for point in points:
        for mu, nu in ((mu, nu) for mu in range(d) for nu in range(mu+1, d)):
            a = tuple(value+int(i == mu) for i, value in enumerate(point))
            b = tuple(value+int(i == nu) for i, value in enumerate(point))
            face = ((point, mu, 1), (a, nu, 1), (b, mu, -1), (point, nu, -1))
            stencil = []
            for base, direction, sign in face:
                local = tuple(value & 1 for value in base), direction
                if local in free:
                    stencil.append((tuple(value//2 for value in base), free[local], sign))
            for left, right in product(stencil, repeat=2):
                r_left, i, s_left = left
                r_right, j, s_right = right
                r = tuple(b-a for a, b in zip(r_left, r_right))
                d_rows[r, i, j] += s_left*s_right
    return len(free_edges), {key: value for key, value in d_rows.items() if value}


def unpack(rows, dim):
    out = defaultdict(int)
    for r0, r1, r2, r3, i, j, coefficient in rows:
        if not (0 <= i < dim and 0 <= j < dim):
            raise ValueError("bad matrix index")
        out[(r0, r1, r2, r3), i, j] += coefficient
    return {key: value for key, value in out.items() if value}


def residual(d_coeff, p_coeff, dim, scale):
    p_by_row = [defaultdict(dict) for _ in range(dim)]
    for (shift, j, k), coefficient in p_coeff.items():
        p_by_row[j][shift][k] = coefficient

    coefficients = {}
    for (a, i, j), factor in d_coeff.items():
        for b, row in p_by_row[j].items():
            coordinate = tuple(x+y for x, y in zip(a, b))
            if coordinate not in coefficients:
                coefficients[coordinate] = [0]*(dim*dim)
            target = coefficients[coordinate]
            for k, coefficient in row.items():
                target[i*dim+k] -= factor*coefficient

    key = (0, 0, 0, 0)
    if key not in coefficients:
        coefficients[key] = [0]*(dim*dim)
    target = coefficients[key]
    for i in range(dim):
        target[i*dim+i] += scale
    return coefficients


def report(path):
    with Path(path).open(encoding="utf-8") as stream:
        receipt = json.load(stream)
    dim, bits = receipt["dim"], receipt["bits"]
    exact_dim, exact_d = independent_flat_matrix()
    if (dim, bits) != (exact_dim, 44):
        raise ValueError("receipt dimension or grid disagrees")
    if unpack(receipt["D"], dim) != exact_d:
        raise ArithmeticError("independent forest/curl D differs")
    e = residual(exact_d, unpack(receipt["P"], dim), dim, 2**bits)
    rows = [[0]*dim for _ in range(3)]
    columns = [[0]*dim for _ in range(3)]
    for (r0, _, _, _), matrix in e.items():
        for index, entry in enumerate(matrix):
            if not entry:
                continue
            i, j = divmod(index, dim)
            for order, factor in enumerate((1, r0, (r0*r0-r0)//2)):
                contribution = abs(entry*factor)
                rows[order][i] += contribution
                columns[order][j] += contribution
    numerators = [max(*row, *column) for row, column in zip(rows, columns)]
    return {
        "receipt": Path(path).name, "dim": dim, "bits": bits,
        "numerators": numerators, "rational": [str(Q(value, 2**bits)) for value in numerators],
        "stop_go": "GO" if numerators[0] < 2**bits else "STOP",
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: verify_independent.py RECEIPT [RECEIPT ...]")
    for arg in sys.argv[1:]:
        print(json.dumps(report(arg), sort_keys=True), flush=True)

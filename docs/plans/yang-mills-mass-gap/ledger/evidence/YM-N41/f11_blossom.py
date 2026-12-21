"""Exact leaf controls from root controls and final simplex geometry."""
import ctypes as C
from fractions import Fraction
from functools import lru_cache
from math import lcm

from f11_native_flint import MatrixPtr, fmpz_mat
from f11_independent_certificate import DEGREE, barycentric_indices, mapped_controls, require


def root_coordinates(root, point):
    """Invert the cumulative coordinate flips in one F11 product factor."""
    d = len(point)
    require(len(root) == d+1, "root dimension mismatch")
    normalized = []
    axes = set()
    for start, end in zip(root, root[1:]):
        changed = [a for a in range(d) if end[a] != start[a]]
        require(len(changed) == 1 and changed[0] not in axes, "unsupported root layout")
        axis = changed[0]
        axes.add(axis)
        normalized.append(Fraction(point[axis]-start[axis], end[axis]-start[axis]))
    weights = tuple(a-b for a, b in zip([1]+normalized, normalized+[0]))
    require(all(v >= 0 for v in weights) and sum(weights) == 1, "vertex outside root")
    require(all(sum(w*r[a] for w, r in zip(weights, root)) == point[a]
                for a in range(d)), "barycentric inversion failed")
    return weights


@lru_cache(maxsize=12)
def direct_weights(bary):
    """Row beta is the coefficient vector of prod_i (A_i dot z)^beta_i."""
    scale = lcm(*(a.denominator for row in bary for a in row))
    vertices = [[int(a*scale) for a in row] for row in bary]
    d = len(vertices)-1
    layout = barycentric_indices(d)
    zero = (0,)*(d+1)

    @lru_cache(None)
    def expand(beta):
        if beta == zero:
            return {zero: 1}
        i = next(i for i, n in enumerate(beta) if n)
        parent = list(beta)
        parent[i] -= 1
        result = {}
        for powers, previous in expand(tuple(parent)).items():
            for j, weight in enumerate(vertices[i]):
                if weight:
                    key = powers[:j]+(powers[j]+1,)+powers[j+1:]
                    result[key] = result.get(key, 0) + previous*weight
        return result

    rows = []
    divisor = scale**DEGREE
    for beta in layout:
        terms = expand(beta)
        require(sum(terms.values()) == divisor, "unnormalized blossom row")
        rows.append([terms.get(alpha, 0) for alpha in layout])
    expand.cache_clear()
    return fmpz_mat(rows), divisor


def empty_matrix(rows, cols):
    matrix = fmpz_mat.__new__(fmpz_mat)
    matrix._empty(rows, cols)
    return matrix


class Blossom:
    def __init__(self, library):
        self.native = C.CDLL(str(library.resolve(strict=True)))
        self.native.f11_blossom_axis.argtypes = [MatrixPtr, MatrixPtr, MatrixPtr, C.c_int]
        self.native.f11_blossom_axis.restype = C.c_int
        self.native.f11_blossom_min.argtypes = [MatrixPtr, MatrixPtr]
        self.native.f11_blossom_min.restype = C.c_int

    def restrict(self, root, cell, controls, scale):
        for axis, (base, child) in enumerate(zip(root, cell)):
            if base == child:
                continue
            bary = tuple(root_coordinates(base, vertex) for vertex in child)
            weights, multiplier = direct_weights(bary)
            out = empty_matrix(controls.nrows(), controls.ncols())
            status = self.native.f11_blossom_axis(C.byref(out._matrix), C.byref(controls._matrix),
                                                   C.byref(weights._matrix), axis)
            require(status == 0, "invalid blossom tensor layout")
            controls, scale = out, scale*multiplier
        return controls, scale

    def minimum(self, controls, scale):
        out = empty_matrix(1, 1)
        status = self.native.f11_blossom_min(C.byref(out._matrix), C.byref(controls._matrix))
        require(status == 0 and scale > 0, "invalid control tensor or scale")
        return Fraction(out[0, 0], scale)

    def checker(self, root, tensor, coefficient_scale):
        saved = None

        def check(cell):
            nonlocal saved
            if saved is None:
                controls, factor = mapped_controls(root, tensor)
                saved = controls, coefficient_scale*factor
            leaf, scale = self.restrict(root, cell, *saved)
            value = self.minimum(leaf, scale)
            require(value >= 0, "claimed P leaf has negative exact Bernstein control")
            return value

        return check

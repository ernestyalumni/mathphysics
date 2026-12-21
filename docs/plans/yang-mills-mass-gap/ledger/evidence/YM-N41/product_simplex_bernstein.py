#!/usr/bin/env python3
"""Exact product-simplex Bernstein conversion and edge bisection."""

import csv
import hashlib
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, lcm, prod

DIMS = (1, 2, 3)
OFFSETS = (0, 1, 3, 6)
ROOT_BOUNDS = ((0, 1), (-1, 1), (0, 1), (-1, 1), (-1, 1), (-1, 1))


@lru_cache(maxsize=None)
def compositions(total, length):
    if length == 1:
        return ((total,),)
    return tuple((first, *rest)
                 for first in range(total + 1)
                 for rest in compositions(total - first, length - 1))


def ordered_vertices(bounds, order):
    """Cumulative-coordinate simplex, in original chart coordinates."""
    current = [lower for lower, upper in bounds]
    vertices = [tuple(current)]
    for axis in order:
        current[axis] = bounds[axis][1]
        vertices.append(tuple(current))
    return tuple(vertices)


def root_vertices():
    """All 12 product simplices, including shared boundary points."""
    choices = []
    for group, dim in enumerate(DIMS):
        bounds = ROOT_BOUNDS[OFFSETS[group]:OFFSETS[group+1]]
        choices.append(tuple(ordered_vertices(bounds, p)
                             for p in permutations(range(dim))))
    return product(*choices)


def multiply_linear(polynomial, coefficients):
    result = {}
    for powers, value in polynomial.items():
        for axis, coefficient in enumerate(coefficients):
            if coefficient:
                raised = list(powers)
                raised[axis] += 1
                key = tuple(raised)
                result[key] = result.get(key, 0) + value * coefficient
    return {key: value for key, value in result.items() if value}


def homogeneous_transform(vertices, degree, powers):
    """Degree-m Bernstein coefficients times m!, in one simplex.

    Homogenize the original Cartesian monomial with sum(lambda)=1.
    Multiplication by prod(k_i!) converts its homogeneous coefficient
    into a common m!-scaled Bernstein coefficient.
    """
    length = len(vertices)
    dim = length - 1
    assert len(powers) == dim and sum(powers) <= degree
    assert all(len(vertex) == dim for vertex in vertices)
    polynomial = {(0,) * length: 1}
    for axis, exponent in enumerate(powers):
        linear = tuple(vertex[axis] for vertex in vertices)
        for _ in range(exponent):
            polynomial = multiply_linear(polynomial, linear)
    for _ in range(degree - sum(powers)):
        polynomial = multiply_linear(polynomial, (1,) * length)
    return tuple((key, value * prod(factorial(k) for k in key))
                 for key, value in polynomial.items())


@lru_cache(maxsize=None)
def index_layout(degree):
    layouts = tuple(compositions(degree, d+1) for d in DIMS)
    positions = tuple({index: i for i, index in enumerate(layout)} for layout in layouts)
    widths = tuple(map(len, layouts))
    strides = tuple(prod(widths[group+1:]) for group in range(3))
    return layouts, positions, widths, strides


@dataclass(frozen=True)
class Controls:
    degree: int
    values: tuple
    scale: int

    def __post_init__(self):
        assert self.degree >= 0 and self.scale > 0
        assert len(self.values) == prod(index_layout(self.degree)[2])

    @property
    def nonnegative(self):
        return min(self.values) >= 0


def convert(polynomial, vertices, degree):
    """Cartesian rational power polynomial -> exact scaled controls.

    Input keys are six exponents, with *separate total group degree*
    at most m in each group. Root vertices must be exact integers.
    Work one group at a time rather than materializing a six-axis box.
    """
    assert degree >= 0 and len(vertices) == 3
    assert all(isinstance(c, int) for group in vertices for v in group for c in v)
    scale = lcm(*(Fraction(value).denominator for value in polynomial.values()))
    data = {}
    for exponents, value in polynomial.items():
        assert len(exponents) == 6 and min(exponents) >= 0
        groups = tuple(exponents[OFFSETS[g]:OFFSETS[g+1]] for g in range(3))
        assert all(sum(group) <= degree for group in groups)
        integer = Fraction(value) * scale
        assert integer.denominator == 1
        if integer:
            data[groups] = int(integer)
    for g in range(3):
        transforms = {}
        updated = {}
        for groups, value in data.items():
            powers = groups[g]
            if powers not in transforms:
                transforms[powers] = homogeneous_transform(vertices[g], degree, powers)
            for indices, factor in transforms[powers]:
                key = (*groups[:g], indices, *groups[g+1:])
                updated[key] = updated.get(key, 0) + value * factor
        data = {key: value for key, value in updated.items() if value}
    _, positions, widths, strides = index_layout(degree)
    controls = [0] * prod(widths)
    for key, value in data.items():
        index = sum(positions[g][key[g]] * strides[g] for g in range(3))
        controls[index] = value
    return Controls(degree, tuple(controls), scale * factorial(degree)**3)


@lru_cache(maxsize=None)
def edge_lines(degree, group, i, j):
    """List all local coefficient lines, ascending in barycentric k_j."""
    layouts, positions, _, _ = index_layout(degree)
    assert 0 <= i < j < DIMS[group]+1
    result = []
    for key in layouts[group]:
        if key[j] != 0:
            continue
        n = key[i]
        line = []
        for k in range(n+1):
            moved = list(key)
            moved[i], moved[j] = n-k, k
            line.append(positions[group][tuple(moved)])
        result.append(tuple(line))
    assert sum(map(len, result)) == len(layouts[group])
    return tuple(result)


def bisect(controls, group, i, j):
    """Children with vertex j or i replaced by the midpoint, respectively."""
    degree = controls.degree
    _, _, widths, strides = index_layout(degree)
    stride = strides[group]
    local_width = widths[group]
    size = len(controls.values)
    left, right = [0]*size, [0]*size
    for base in range(0, size, local_width*stride):
        for offset in range(stride):
            for line in edge_lines(degree, group, i, j):
                n = len(line)-1
                indices = [base + offset + index*stride for index in line]
                c = [controls.values[index] for index in indices]
                for k, index in enumerate(indices):
                    left[index] = sum(comb(k, t)*c[t] for t in range(k+1)) << (degree-k)
                    right[index] = sum(comb(n-k, t)*c[k+t] for t in range(n-k+1)) << (degree-n+k)
    scale = controls.scale * (1 << degree)
    return Controls(degree, tuple(left), scale), Controls(degree, tuple(right), scale)


def move_vertices(vertices, group, i, j, child):
    midpoint = tuple((Fraction(a)+Fraction(b))/2
                     for a,b in zip(vertices[group][i], vertices[group][j]))
    replaced = list(vertices[group])
    replaced[j if child == 0 else i] = midpoint
    return (*vertices[:group], tuple(replaced), *vertices[group+1:])


def chart_point(vertices, barycentric):
    return tuple(sum((Fraction(value)*weight
                      for value, weight in zip(column, barycentric[g])), Fraction(0))
                 for g in range(3) for column in zip(*vertices[g]))


def evaluate_power(polynomial, point):
    return sum((Fraction(value)*prod(x**e for x,e in zip(point,powers))
                for powers,value in polynomial.items()), Fraction(0))


def evaluate_controls(controls, barycentric):
    degree = controls.degree
    layouts, _, _, _ = index_layout(degree)
    basis = []
    for group, indices in enumerate(layouts):
        lam = barycentric[group]
        assert len(lam) == DIMS[group]+1 and sum(lam) == 1 and min(lam) >= 0
        basis.append(tuple(Fraction(factorial(degree), prod(factorial(k) for k in idx))
                           * prod(x**k for x,k in zip(lam,idx)) for idx in indices))
    weight = product(*basis)
    return sum((value*prod(w) for value,w in zip(controls.values,weight)), Fraction(0))/controls.scale


def normalized_digest(controls):
    digest = hashlib.sha256()
    for value in controls.values:
        digest.update((str(Fraction(value,controls.scale))+"\n").encode("ascii"))
    return digest.hexdigest()


def selftest(hash_output):
    m = 4
    poly = {
        (0,0,0,0,0,0): Fraction(5,7),
        (1,1,2,0,0,1): Fraction(-3,5),
        (4,0,0,2,1,1): Fraction(2,11),
        (0,2,2,0,3,1): Fraction(13,17),
        (2,0,3,0,0,0): -2,
        (1,0,0,1,1,2): 3,
    }
    probes = (
        ((Fraction(2,3),Fraction(1,3)),
         (Fraction(1,7),Fraction(2,7),Fraction(4,7)),
         (Fraction(1,11),Fraction(2,11),Fraction(3,11),Fraction(5,11))),
        ((Fraction(0),Fraction(1)),
         (Fraction(1),Fraction(0),Fraction(0)),
         (Fraction(0),Fraction(1),Fraction(0),Fraction(0))),
    )
    roots = tuple(root_vertices())
    assert len(roots) == 12 and len(set(roots)) == 12
    checks = 0
    root_rows, child_rows = [], []
    for root,vertices in enumerate(roots):
        controls = convert(poly,vertices,m)
        root_rows.append(("root",root,-1,-1,-1,-1,m,len(controls.values),normalized_digest(controls)))
        for probe in probes:
            assert evaluate_controls(controls,probe) == evaluate_power(poly,chart_point(vertices,probe))
            checks += 1
        for group,dim in enumerate(DIMS):
            for i in range(dim+1):
                for j in range(i+1,dim+1):
                    children = bisect(controls,group,i,j)
                    for child,child_controls in enumerate(children):
                        if root == 7:
                            child_rows.append(("child",root,group,i,j,child,m,len(child_controls.values),normalized_digest(child_controls)))
                        child_vertices = move_vertices(vertices,group,i,j,child)
                        assert evaluate_controls(child_controls,probes[0]) == evaluate_power(poly,chart_point(child_vertices,probes[0]))
                        checks += 1
    for degree, size in ((4,2625),(8,66825),(12,538265)):
        assert prod(index_layout(degree)[2]) == size
    const = convert({(0,)*6:Fraction(7,13)},roots[0],8)
    assert const.nonnegative and len(const.values)==66825
    assert set(const.values)=={Fraction(7,13)*const.scale}
    # Exact edge orientation control. On the first group x=s, a child
    # replacing vertex j has upper endpoint the old midpoint.
    line = convert({(1,0,0,0,0,0):1},roots[0],4)
    left,right = bisect(line,0,0,1)
    probe = (((Fraction(0),Fraction(1))),*probes[1][1:])
    assert evaluate_controls(left,probe)==Fraction(1,2)
    assert evaluate_controls(right,probe)==1
    rows = root_rows + child_rows + [("constant",0,-1,-1,-1,-1,8,len(const.values),normalized_digest(const))]
    assert len(rows)==33
    if hash_output:
        with open(hash_output,"x",newline="") as output:
            writer=csv.writer(output,lineterminator="\n")
            writer.writerow(("case","root","group","i","j","child","degree","count","sha256"))
            writer.writerows(rows)
    print(f"PASS: {checks} exact chart/edge evaluations, constant m=8, all three capacity dimensions and orientation control")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=["selftest"])
    parser.add_argument("--hash-output")
    args = parser.parse_args()
    selftest(args.hash_output)


#!/usr/bin/env python3
"""Exact polynomial SU(2) vertex tables and two-open-cube tensor cases.

All invariant-space and recoupling computations use rational numbers.
The physical Bessel weight option is a separate positive-series FP64 input.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod
import json
from pathlib import Path


def mult(labels):
    """Full invariant dimension, pairing two incident labels at a time."""
    a, b, c, d = labels
    return len(set(range(abs(a-b), a+b+1, 2))
               & set(range(abs(c-d), c+d+1, 2)))


def states_at_weight(labels, total):
    return [state for state in product(*(range(n+1) for n in labels))
            if sum(state) == total]


def raising(vector):
    """The total x d/dy applied to a polynomial tensor."""
    result = defaultdict(Fraction)
    for state, coefficient in vector.items():
        for axis, k in enumerate(state):
            if k:
                target = list(state)
                target[axis] -= 1
                result[tuple(target)] += coefficient*k
    return {state: value for state, value in result.items() if value}


def rref(matrix, columns):
    """Rational row reduction; return pivot columns in order."""
    rows = len(matrix)
    pivots = []
    row = 0
    for col in range(columns):
        pivot = next((i for i in range(row, rows) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        scale = matrix[row][col]
        matrix[row] = [value/scale for value in matrix[row]]
        for i in range(rows):
            if i != row and matrix[i][col]:
                scale = matrix[i][col]
                matrix[i] = [a-scale*b for a, b in zip(matrix[i], matrix[row])]
        pivots.append(col)
        row += 1
        if row == rows:
            break
    return pivots


@lru_cache(maxsize=None)
def invariant_basis(labels):
    """A rational basis of the weight-zero raising kernel."""
    total = sum(labels)
    if total % 2:
        return ()
    if mult(labels) == 0:
        return ()
    source = states_at_weight(labels, total//2)
    targets = states_at_weight(labels, total//2-1)
    target_index = {state: i for i, state in enumerate(targets)}
    matrix = [[Fraction(0) for _ in source] for _ in targets]
    for col, state in enumerate(source):
        for target, coeff in raising({state: Fraction(1)}).items():
            matrix[target_index[target]][col] = coeff
    pivots = rref(matrix, len(source))
    basis = []
    for free in range(len(source)):
        if free in pivots:
            continue
        vector = {source[free]: Fraction(1)}
        for row, pivot in enumerate(pivots):
            value = -matrix[row][free]
            if value:
                vector[source[pivot]] = value
        assert not raising(vector)
        basis.append(vector)
    assert len(basis) == mult(labels), (labels, len(basis), mult(labels))
    return tuple(basis)


@lru_cache(maxsize=None)
def monomial_norm(labels, state):
    return Fraction(1, prod(comb(n, k) for n, k in zip(labels, state)))


def inner(labels, left, right):
    return sum((value*right.get(state, 0)*monomial_norm(labels, state)
                for state, value in left.items()), Fraction(0))


def gram(labels, basis):
    return [[inner(labels, v, w) for w in basis] for v in basis]


def inverse(matrix):
    size = len(matrix)
    augmented = [list(row) + [Fraction(i == j) for j in range(size)]
                 for i, row in enumerate(matrix)]
    pivots = rref(augmented, size)
    assert pivots == list(range(size))
    return [row[size:] for row in augmented]


def edge_map(n, k, fundamental, output_n):
    """Unnormalized multiplication or invariant derivative."""
    if output_n == n+1:
        return k+fundamental, 1
    assert output_n == n-1 and n >= 1
    if fundamental == 0:  # tensor with x: d/dy
        return k-1, k
    return k, -(n-k)       # tensor with y: -d/dx


def marked_image(labels, outputs, vector):
    result = defaultdict(Fraction)
    for state, coefficient in vector.items():
        for a, b, sign in ((0, 1, 1), (1, 0, -1)):
            k0, c0 = edge_map(labels[0], state[0], a, outputs[0])
            k1, c1 = edge_map(labels[1], state[1], b, outputs[1])
            if c0 and c1:
                target = (k0, k1, state[2], state[3])
                assert all(0 <= k <= n for k, n in zip(target, outputs))
                result[target] += sign * c0 * c1 * coefficient
    result = {state: value for state, value in result.items() if value}
    assert not raising(result), (labels, outputs, result)
    return result


@lru_cache(maxsize=None)
def marked_hs_canonical(marked, unmarked):
    labels = (marked[0][0], marked[1][0], *unmarked)
    outputs = (marked[0][1], marked[1][1], *unmarked)
    if mult(labels) == 0 or mult(outputs) == 0:
        return Fraction(0)
    basis = invariant_basis(labels)
    images = tuple(marked_image(labels, outputs, v) for v in basis)
    original_gram = gram(labels, basis)
    image_gram = gram(outputs, images)
    original_inverse = inverse(original_gram)
    hs = sum(original_inverse[i][j]*image_gram[j][i]
             for i in range(len(basis)) for j in range(len(basis)))
    normalization = prod(n*(n+1) for n, q in marked if q == n-1)
    hs /= normalization
    assert hs >= 0
    return hs


def marked_hs(pairs):
    marked = tuple(sorted(pair for pair in pairs if pair[0] != pair[1]))
    unmarked = tuple(sorted(n for n, q in pairs if n == q))
    assert len(marked) == len(unmarked) == 2
    return marked_hs_canonical(marked, unmarked)


def vertex_weight(pairs):
    marked_edges = sum(n != q for n, q in pairs)
    if not marked_edges:
        return Fraction(mult(tuple(n for n, _ in pairs)))
    assert marked_edges == 2
    return marked_hs(pairs)


def graph(nx):
    vertices = [(x, i) for x in range(nx+1) for i in range(4)]
    edges = {("x", x, i): ((x, i), (x+1, i))
             for x in range(nx) for i in range(4)}
    edges.update({("s", x, i): ((x, i), (x, (i+1)%4))
                  for x in range(nx+1) for i in range(4)})
    return vertices, edges


def faces(nx):
    result = {f"plane{x}": {("s", x, i) for i in range(4)}
              for x in range(nx+1)}
    for x in range(nx):
        for i in range(4):
            result[f"side{x}-{i}"] = {
                ("x", x, i), ("x", x, (i+1)%4),
                ("s", x, i), ("s", x+1, i)}
    return result


def rank_polynomial(nx):
    """Cycle-space exact enumeration for the fundamental-only cutoff."""
    vertices, edges = graph(nx)
    adjacency = {vertex: [] for vertex in vertices}
    for edge, (a, b) in edges.items():
        adjacency[a].append((edge, b))
        adjacency[b].append((edge, a))
    root = vertices[0]
    parent = {root: None}
    order = [root]
    tree = set()
    for vertex in order:
        for edge, neighbor in adjacency[vertex]:
            if neighbor not in parent:
                parent[neighbor] = (vertex, edge)
                tree.add(edge)
                order.append(neighbor)
    assert len(order) == len(vertices)
    chords = sorted(set(edges)-tree)
    result = Counter()
    support_count = 0
    for flags in product((0, 1), repeat=len(chords)):
        bits = {edge for edge, flag in zip(chords, flags) if flag}
        degree = Counter()
        for edge in bits:
            degree.update(edges[edge])
        for v in reversed(order[1:]):
            if degree[v] % 2:
                other, edge = parent[v]
                bits.add(edge)
                degree.update((v, other))
        assert all(degree[v] % 2 == 0 for v in vertices)
        weight = 2**sum(degree[v] == 4 for v in vertices)
        result[len(bits)] += weight
        support_count += 1
    return dict(sorted(result.items())), support_count


def electric_weights(case):
    count = case["cap"]+2
    fixture = case["weight"]
    if fixture == "unit":
        return [Fraction(1)]*count
    if fixture == "half":
        return [Fraction(1, 2**n) for n in range(count)]
    t = float(fixture)

    def bessel(n):
        term = (t/2)**n/factorial(n)
        value = term
        for m in range(1, 200):
            term *= t*t/(4*m*(n+m))
            value += term
            if term <= 1e-17*value:
                return value
        raise RuntimeError("positive Bessel series did not converge")

    divisor = bessel(1)
    return [1.0] + [bessel(n+1)/divisor for n in range(1, count)]


def edge_states(edge, marked, cap, lag):
    if edge is None:
        return [(0, 0)]
    if edge not in marked:
        return [(n, n) for n in range(cap+1)]
    out_cap = cap if lag else cap+1
    return [(n, q) for n in range(cap+1) for q in (n-1, n+1)
            if 0 <= q <= out_cap]


def format_value(value, prime):
    if prime:
        value = Fraction(value)
        assert value.denominator % prime
        return str((value.numerator % prime) *
                   pow(value.denominator, -1, prime) % prime)
    return format(float(value), ".17g")


def build_case(case):
    nx = case["nx"]
    cap = case["cap"]
    period, lag = case["period"], case.get("lag", 0)
    marked = faces(nx)[case["face"]] if case.get("face") else set()
    assert 0 <= lag < period
    assert marked or lag == 0
    _, edges = graph(nx)
    options = {edge: edge_states(edge, marked, cap, lag)
               for edge in edges}
    options[None] = [(0, 0)]
    if any(not states for states in options.values()):
        return None  # exactly zero: a marked edge has no admissible transition
    a = electric_weights(case)
    prime = case.get("prime", 0)
    if prime:
        assert isinstance(a[0], Fraction)

    def weight(edge, pair):
        n, q = pair
        if edge not in marked:
            return a[n]**period
        return Fraction(n+1, q+1) * a[n]**(period-lag) * a[q]**lag

    def fmt(values):
        return " ".join(format_value(value, prime) for value in values)

    payload = [f"MOD {prime} {nx}" if prime else f"REAL 0 {nx}"]
    for x in range(nx):
        slab = [("x", x, i) for i in range(4)]
        payload.append(fmt([len(options[e]) for e in slab])
                       if not prime else " ".join(str(len(options[e])) for e in slab))
        for edge in slab:
            payload.append(fmt([weight(edge, pair) for pair in options[edge]]))
    for x in range(nx+1):
        slice_edges = [("s", x, i) for i in range(4)]
        payload.append(" ".join(str(len(options[e])) for e in slice_edges))
        for i in range(4):
            left = ("x", x-1, i) if x else None
            right = ("x", x, i) if x < nx else None
            previous = ("s", x, (i+3)%4)
            onward = ("s", x, i)
            incident = (left, right, previous, onward)
            values = []
            for pairs in product(*(options[e] for e in incident)):
                value = vertex_weight(pairs)*weight(onward, pairs[-1])
                if marked and x == 0 and i == 0:
                    value *= Fraction(1, 4)
                values.append(value)
            payload.append(str(len(values))+" "+fmt(values))
    return "\n".join(payload)+"\n"


def controls(max_label):
    for n in range(max_label+1):
        for q in (n-1, n+1):
            if q < 0:
                continue
            norm = n*(n+1) if q == n-1 else 1
            sums = [Fraction(0)]*(q+1)
            for k in range(n+1):
                for fundamental in (0, 1):
                    target, coeff = edge_map(n, k, fundamental, q)
                    if coeff:
                        sums[target] += Fraction(coeff*coeff*comb(n, k),
                                                norm*comb(q, target))
            assert all(value == 1 for value in sums), (n, q, sums)
    count = 0
    for labels in product(range(max_label+1), repeat=4):
        assert len(invariant_basis(labels)) == mult(labels)
        count += 1
    print("invariant dimensions", count, "pass")
    count = 0
    for a,b,c,d in product(range(max_label+1), repeat=4):
        for out_a, out_b in product((a-1,a+1), (b-1,b+1)):
            if out_a < 0 or out_b < 0:
                continue
            pairs = ((a,out_a),(b,out_b),(c,c),(d,d))
            forward = marked_hs(pairs)
            backward = marked_hs(tuple((q,n) for n,q in pairs))
            assert forward*(a+1)*(b+1) == backward*(out_a+1)*(out_b+1), pairs
            count += 1
    print("local marked symmetry", count, "pass")
    assert marked_hs(((0,1),(0,1),(0,0),(0,0))) == 2
    assert marked_hs(((1,0),(1,0),(0,0),(0,0))) == Fraction(1,2)
    print("vacuum transition local HS 2 and reverse 1/2 pass")
    for nx in (1,2):
        polynomial, supports = rank_polynomial(nx)
        assert all(degree % 2 == 0 for degree in polynomial)
        if nx == 1:
            assert supports == sum(polynomial.values()) == 32
            assert polynomial[4] == 6
        else:
            assert supports == 512
            assert 512 < sum(polynomial.values()) <= 8192
            assert polynomial[4] == 11
        print("fundamental rank",nx, supports, polynomial,
              "total", sum(polynomial.values()))
    for face in faces(2):
        case = dict(nx=2,cap=0,period=1,lag=0,face=face,weight="unit",
                    prime=1000000007)
        assert build_case(case) is not None
        case["period"],case["lag"] = 2,1
        assert build_case(case) is None
    print("J0 lag1 no admissible transition in all 11 faces")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", type=int, metavar="MAX_LABEL")
    parser.add_argument("--cases", type=Path, help="JSON list of case dictionaries")
    parser.add_argument("--output", type=Path, help="private output directory")
    args = parser.parse_args()
    if args.controls is not None:
        controls(args.controls)
    if args.cases:
        if args.output is None:
            parser.error("--cases requires --output")
        cases = json.loads(args.cases.read_text())
        args.output.mkdir(parents=True, exist_ok=True)
        index = []
        for case in cases:
            name = case["name"]
            assert Path(name).name == name
            record = dict(case)
            payload = build_case(case)
            if payload is None:
                record["zero_by_empty_transition"] = True
            else:
                output = args.output/(name+".txt")
                output.write_text(payload)
                record["file"] = output.name
            index.append(record)
        (args.output/"index.json").write_text(json.dumps(index,indent=2)+"\n")
        print("generated",len(index),"cases")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Exact finite-field checks of the L=2 constrained alias graph."""
from fractions import Fraction
from itertools import combinations, product

PLANES = tuple(combinations(range(4), 2))
ALIASES = tuple(product(range(2), repeat=4))


def zeros(rows, cols):
    return [[0] * cols for _ in range(rows)]


def diagonal(entries):
    result = zeros(len(entries), len(entries))
    for i, entry in enumerate(entries):
        result[i][i] = entry
    return result


def eye(size):
    return diagonal([1] * size)


def transpose(matrix):
    return [list(row) for row in zip(*matrix)]


def add(left, right, p):
    return [
        [(a + b) % p for a, b in zip(row_left, row_right)]
        for row_left, row_right in zip(left, right)
    ]


def sub(left, right, p):
    return [
        [(a - b) % p for a, b in zip(row_left, row_right)]
        for row_left, row_right in zip(left, right)
    ]


def multiply(left, right, p):
    columns = transpose(right)
    return [
        [sum(a * b for a, b in zip(row, col)) % p for col in columns]
        for row in left
    ]


def scale(matrix, coefficient, p):
    return [[(coefficient * entry) % p for entry in row] for row in matrix]


def inverse(matrix, p):
    size = len(matrix)
    augmented = [row[:] + basis for row, basis in zip(matrix, eye(size))]
    for col in range(size):
        pivot = next(
            (row for row in range(col, size) if augmented[row][col] % p),
            None,
        )
        if pivot is None:
            raise ArithmeticError("singular matrix in finite-field reduction")
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        factor = pow(augmented[col][col], -1, p)
        augmented[col] = [(entry * factor) % p for entry in augmented[col]]
        for row in range(size):
            if row == col:
                continue
            factor = augmented[row][col]
            if factor:
                augmented[row] = [
                    (a - factor * b) % p
                    for a, b in zip(augmented[row], augmented[col])
                ]
    return [row[size:] for row in augmented]


def curl(roots, p):
    result = zeros(6, 4)
    for row, (mu, nu) in enumerate(PLANES):
        result[row][mu] = (1 - roots[nu]) % p
        result[row][nu] = (roots[mu] - 1) % p
    return result


def inverse_roots(roots, p):
    return [pow(root, -1, p) for root in roots]


def exact_projection(roots, p):
    if all(root == 1 for root in roots):
        return zeros(6, 6)
    adjoint_roots = inverse_roots(roots, p)
    laplacian = sum(
        (r - 1) * (s - 1) for r, s in zip(roots, adjoint_roots)
    ) % p
    numerator = multiply(curl(roots, p), transpose(curl(adjoint_roots, p)), p)
    return scale(numerator, pow(laplacian, -1, p), p)


def path_factors(roots, p):
    half = pow(2, -1, p)
    factors = [(1 + root) * half % p for root in roots]
    total = 1
    for factor in factors:
        total = total * factor % p
    return factors, total


def flux_map(roots, p, mutant=False):
    factors, total = path_factors(roots, p)
    entries = []
    for mu, nu in PLANES:
        value = total * factors[nu]
        if not mutant:
            value *= factors[mu]
        entries.append(value % p)
    return diagonal(entries)


def link_map(roots, p):
    factors, total = path_factors(roots, p)
    half = pow(2, -1, p)
    return diagonal([(half * total * factor) % p for factor in factors])


def alias_roots(theta, n, imaginary, p):
    return [
        ((imaginary if t else 1) * (-1 if a else 1)) % p
        for t, a in zip(theta, n)
    ]


def check_case(theta, p, imaginary):
    roots = [alias_roots(theta, n, imaginary, p) for n in ALIASES]
    projections = [exact_projection(r, p) for r in roots]
    maps = [flux_map(r, p) for r in roots]
    adjoint_maps = [
        transpose(flux_map(inverse_roots(r, p), p)) for r in roots
    ]
    coarse_roots = [(r * r) % p for r in roots[0]]
    coarse_curl = curl(coarse_roots, p)
    coarse_projection = exact_projection(coarse_roots, p)
    identity = eye(6)
    zero = zeros(6, 6)
    mutant_cochain_failures = 0

    for r, projection, mapping in zip(roots, projections, maps):
        expected = multiply(coarse_curl, link_map(r, p), p)
        actual = multiply(mapping, curl(r, p), p)
        assert actual == expected, ("cochain", theta, r)
        mutant_actual = multiply(flux_map(r, p, mutant=True), curl(r, p), p)
        mutant_cochain_failures += mutant_actual != expected
        projected_map = multiply(mapping, projection, p)
        assert multiply(coarse_projection, projected_map, p) == projected_map

    low_inverse = inverse(maps[0], p)
    low_adjoint_inverse = inverse(adjoint_maps[0], p)
    graph_maps = [None]
    graph_adjoints = [None]
    graph_gram = zeros(6, 6)
    for j in range(1, 16):
        graph_map = scale(multiply(low_inverse, maps[j], p), -1, p)
        graph_adjoint = scale(
            multiply(adjoint_maps[j], low_adjoint_inverse, p), -1, p
        )
        graph_maps.append(graph_map)
        graph_adjoints.append(graph_adjoint)
        low_graph = multiply(graph_map, projections[j], p)
        assert multiply(projections[0], low_graph, p) == low_graph
        graph_gram = add(
            graph_gram,
            multiply(low_graph, graph_adjoint, p),
            p,
        )
    graph_inverse = inverse(add(identity, graph_gram, p), p)

    coarse_gram = zeros(6, 6)
    for mapping, projection, adjoint in zip(maps, projections, adjoint_maps):
        coarse_gram = add(
            coarse_gram,
            multiply(multiply(mapping, projection, p), adjoint, p),
            p,
        )
    coarse_inverse = inverse(
        add(coarse_gram, sub(identity, coarse_projection, p), p), p
    )

    def graph_block(i, j):
        if i == 0 and j == 0:
            return multiply(graph_gram, graph_inverse, p)
        if i == 0:
            return multiply(
                multiply(graph_inverse, graph_maps[j], p), projections[j], p
            )
        left = multiply(projections[i], graph_adjoints[i], p)
        left = multiply(left, graph_inverse, p)
        if j == 0:
            return left
        correction = multiply(
            multiply(left, graph_maps[j], p), projections[j], p
        )
        return sub(projections[i] if i == j else zero, correction, p)

    def direct_block(i, j):
        left = multiply(projections[i], adjoint_maps[i], p)
        left = multiply(left, coarse_inverse, p)
        correction = multiply(
            multiply(left, maps[j], p), projections[j], p
        )
        return sub(projections[i] if i == j else zero, correction, p)

    total_trace = 0
    mutant_sign_failures = 0
    for j in range(16):
        coarse_column = zeros(6, 6)
        mutant_column = zeros(6, 6)
        for i in range(16):
            graph = graph_block(i, j)
            direct = direct_block(i, j)
            assert graph == direct, ("graph/direct", theta, i, j)
            if i == j:
                total_trace += sum(graph[t][t] for t in range(6))
            image = multiply(maps[i], graph, p)
            coarse_column = add(coarse_column, image, p)
            if (i == 0) != (j == 0):
                image = scale(image, -1, p)
            mutant_column = add(mutant_column, image, p)
        assert coarse_column == zero, ("coarse constraint", theta, j)
        mutant_sign_failures += mutant_column != zero
    assert total_trace % p == 45, ("trace", theta, total_trace % p)
    return mutant_cochain_failures, mutant_sign_failures


def whitney_means(length):
    center = Fraction(length - 1, 2)
    indicator_means = []
    hat_means = []
    for offset in (-1, 0, 1):
        node = center + offset * length
        overlap = Fraction(0)
        hat_sum = Fraction(0)
        for x in range(length):
            left = max(Fraction(x), node)
            right = min(Fraction(x + length), node + length)
            overlap += max(Fraction(0), right - left) / length
            hat_sum += max(Fraction(0), 1 - abs(Fraction(x) - node) / length)
        indicator_means.append(overlap / length)
        hat_means.append(hat_sum / length)
    expected = [Fraction(1, 8), Fraction(3, 4), Fraction(1, 8)]
    assert indicator_means == expected, ("Whitney indicator", length)
    assert hat_means == expected, ("Whitney hat", length)
    return indicator_means, hat_means


def main():
    for prime, imaginary in ((65537, 256), (257, 16)):
        assert imaginary * imaginary % prime == prime - 1
        mutant_cochains = 0
        mutant_signs = 0
        for theta in ALIASES:
            bad_cochain, bad_sign = check_case(theta, prime, imaginary)
            mutant_cochains += bad_cochain
            mutant_signs += bad_sign
        assert mutant_cochains > 0 and mutant_signs > 0
        print(
            f"p={prime}: 16 momentum patterns, 256 cochain checks, "
            f"147456 graph/direct entries, 256 constraint blocks, "
            f"16 trace checks; mutant failures {mutant_cochains}, {mutant_signs}",
            flush=True,
        )
    for length in (2, 4, 8, 16, 32, 64):
        indicator, hat = whitney_means(length)
        print(f"L={length}: indicator={indicator}, hat={hat}")
    print("All exact registered positive checks passed; both mutants detected.")


if __name__ == "__main__":
    main()

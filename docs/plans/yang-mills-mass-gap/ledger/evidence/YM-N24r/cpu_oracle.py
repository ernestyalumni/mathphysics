"""Independent CPU calibration oracle for the small O(3) HOTRG merges.

The initial site moments use Cartesian polynomial integration, and the
multiplets use the angular Casimir on a product basis. Neither calculation
requires Clebsch-Gordan coefficients or the CUDA Gram contraction.
"""

import itertools
import json
import math
import os

import numpy as np

DIRECT = os.environ.get("YM_N24_DIRECT") == "1"


def matmul(left, right):
    if DIRECT:
        return np.einsum("ij,jk->ik", left, right, optimize=False)
    return left @ right


def multiply(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            key = tuple(i + j for i, j in zip(a, b))
            result[key] = result.get(key, 0.0) + x * y
    return result


def odd_factorial(n):
    return math.prod(range(n, 0, -2))


def sphere_integral(poly):
    return math.fsum(
        coefficient
        * math.prod(odd_factorial(n - 1) for n in powers)
        / odd_factorial(sum(powers) + 1)
        for powers, coefficient in poly.items()
        if all(n % 2 == 0 for n in powers)
    )


def real_harmonics(ell):
    root3 = math.sqrt(3)
    root5 = math.sqrt(5)
    root15 = math.sqrt(15)
    polynomials = [
        {(0, 0, 0): 1.0},
        {(0, 1, 0): root3},
        {(0, 0, 1): root3},
        {(1, 0, 0): root3},
        {(1, 1, 0): root15},
        {(0, 1, 1): root15},
        {(0, 0, 2): root5, (2, 0, 0): -root5 / 2, (0, 2, 0): -root5 / 2},
        {(1, 0, 1): root15},
        {(2, 0, 0): root15 / 2, (0, 2, 0): -root15 / 2},
    ]
    return polynomials[: (ell + 1) ** 2]


def rotation(poly, first, second):
    """Infinitesimal Cartesian rotation x_first d_second - x_second d_first."""
    result = {}
    for powers, value in poly.items():
        for inc, dec, sign in [(first, second, 1), (second, first, -1)]:
            if powers[dec]:
                shifted = list(powers)
                shifted[dec] -= 1
                shifted[inc] += 1
                key = tuple(shifted)
                result[key] = result.get(key, 0.0) + sign * value * powers[dec]
    return result


def generator(polys, first, second):
    return np.array([
        [sphere_integral(multiply(a, rotation(b, first, second))) for b in polys]
        for a in polys
    ])


def initial_tensor(beta, ell, polys):
    nodes, weights = np.polynomial.legendre.leggauss(48)
    # Direct numerical integral of the Legendre multiplier, independent of
    # the spherical-Bessel series in the CUDA implementation.
    legendre = [np.ones_like(nodes), nodes, (3 * nodes**2 - 1) / 2]
    multipliers = [float(np.sum(weights * np.exp(beta * nodes) * p) / 2) for p in legendre[: ell + 1]]
    leg_weights = np.sqrt(np.repeat(multipliers, [2 * j + 1 for j in range(ell + 1)]))
    pairs = [multiply(a, b) for a in polys for b in polys]
    pair_weights = np.outer(leg_weights, leg_weights).ravel()
    d = len(polys)
    return np.array([
        [sphere_integral(multiply(a, b)) for b in pairs]
        for a in pairs
    ]).reshape((d,) * 4) * np.outer(pair_weights, pair_weights).reshape((d,) * 4)


def merge_vertical(tensor):
    dx, _, dy, _ = tensor.shape
    # Direct six-index merge, not the rearranged K1/K2 Gram algorithm.
    return np.einsum("abyi,cdiz->acbdyz", tensor, tensor, optimize=not DIRECT).reshape(dx**2, dx**2, dy, dy)


def row_transfer(tensor):
    dy = tensor.shape[2]
    return np.einsum("ijac,jibd->abcd", tensor, tensor, optimize=not DIRECT).reshape(dy**2, dy**2)


def relative_norm(error, reference):
    return float(np.linalg.norm(error) / max(np.linalg.norm(reference), np.finfo(float).tiny))


def coupled_spectrum(gram, spins, matrices):
    d = len(spins)
    identity = np.eye(d)
    joint_generators = [
        np.kron(g, identity) + np.kron(identity, g) for g in matrices
    ]
    casimir = -sum(matmul(g, g) for g in joint_generators)
    parity = (-1) ** (np.repeat(spins, d) + np.tile(spins, d))
    spectrum = []
    maximum_magnetic_error = 0.0
    expected = {}
    for a in range(max(spins) + 1):
        for b in range(max(spins) + 1):
            for j in range(abs(a - b), a + b + 1):
                key = (j, (-1) ** (a + b))
                expected[key] = expected.get(key, 0) + 1
    scale = np.linalg.norm(gram)
    # Casimir and parity identify the common coupled subspace. We do not
    # need a magnetic-coordinate convention to compare its spectrum.
    for sign in [-1, 1]:
        indices = np.flatnonzero(parity == sign)
        values, vectors = np.linalg.eigh(casimir[np.ix_(indices, indices)])
        for j in range(2 * max(spins) + 1):
            selection = np.abs(values - j * (j + 1)) < 1e-9
            copies = expected.get((j, sign), 0)
            size = 2 * j + 1
            assert int(np.sum(selection)) == copies * size
            if copies == 0:
                continue
            basis = vectors[:, selection]
            block = matmul(matmul(basis.T, gram[np.ix_(indices, indices)]), basis)
            groups = np.linalg.eigvalsh(block).reshape(copies, size)
            means = groups.mean(axis=1)
            magnetic_error = np.max(np.abs(groups - means[:, None])) / scale
            maximum_magnetic_error = max(maximum_magnetic_error, float(magnetic_error))
            for k, value in enumerate(means):
                spectrum.append((j, sign, k, float(value)))
    commutator = max(relative_norm(matmul(g, gram) - matmul(gram, g), gram) for g in joint_generators)
    wrong_generators = [np.kron(g, identity) - np.kron(identity, g) for g in matrices]
    wrong_commutator = max(relative_norm(matmul(g, gram) - matmul(gram, g), gram) for g in wrong_generators)
    return spectrum, commutator, wrong_commutator, maximum_magnetic_error


def optimal_weight(multiplets, cap):
    # Each entry is (full irrep dimension, Gram eigenvalue per magnetic state).
    # Dynamic programming does not depend on a magnetic basis within a multiplet.
    table = {0: 0.0}
    for j, parity, copy, value in multiplets:
        cost = 2 * j + 1
        weight = cost * max(0.0, value)
        updated = table.copy()
        for used, retained in table.items():
            if used + cost <= cap:
                proposed = retained + weight
                updated[used + cost] = max(proposed, updated.get(used + cost, 0.0))
        table = updated
    rank, value = max(table.items(), key=lambda row: (row[1], -row[0]))
    return rank, value


def case(beta, ell):
    polys = real_harmonics(ell)
    spins = np.repeat(np.arange(ell + 1), [2 * j + 1 for j in range(ell + 1)])
    d = len(polys)
    identity = np.eye(d)
    moment_gram = np.array([[sphere_integral(multiply(a, b)) for b in polys] for a in polys])
    assert relative_norm(moment_gram - identity, identity) < 1e-13
    matrices = [generator(polys, first, second) for first, second in [(0, 1), (1, 2), (2, 0)]]
    assert max(relative_norm(g + g.T, g) for g in matrices) < 1e-13
    tensor = initial_tensor(beta, ell, polys)
    merged = merge_vertical(tensor)
    flat = merged.reshape(d**2, -1)
    gram = matmul(flat, flat.T)
    exact_eigenvalues = np.linalg.eigvalsh(gram)
    multiplets, commutator, wrong_commutator, magnetic_error = coupled_spectrum(gram, spins, matrices)
    expanded = np.sort([value for j, sign, copy, value in multiplets for _ in range(2 * j + 1)])
    scale = np.linalg.norm(gram)
    agreement = float(np.max(np.abs(expanded - exact_eigenvalues)) / scale)
    assert max(commutator, magnetic_error, agreement) < 1e-10
    assert wrong_commutator > 1e-10, "one-leg rotation-sign control failed"
    full_weight = float(np.trace(gram))
    wrong_weight = sum(value for j, sign, copy, value in multiplets)
    omitted_magnetic_fraction = abs(wrong_weight - full_weight) / full_weight
    assert omitted_magnetic_fraction > 1e-10
    full_transfer = row_transfer(tensor)
    merged_transfer = row_transfer(merged)
    transfer_error = relative_norm(merged_transfer - matmul(full_transfer, full_transfer), matmul(full_transfer, full_transfer))
    alternate = merge_vertical(tensor.transpose(2, 3, 0, 1))
    alternate_error = relative_norm(alternate - merged, merged)
    assert max(transfer_error, alternate_error) < 1e-10
    half = float(np.trace(matmul(full_transfer, full_transfer)))
    whole = float(np.trace(matmul(merged_transfer, merged_transfer)))
    rank_rows = []
    trace_weight = sum((2 * j + 1) * max(0.0, value) for j, sign, copy, value in multiplets)
    for requested in [8, 16, 24]:
        cap = min(requested, d**2)
        rank, retained = optimal_weight(multiplets, cap)
        rank_rows.append({"cap": cap, "rank": rank, "retained_fraction": retained / trace_weight})
    return {
        "beta": beta,
        "ell": ell,
        "orthogonality": relative_norm(moment_gram - identity, identity),
        "gram_commutator": commutator,
        "one_leg_sign_mutation": wrong_commutator,
        "magnetic_eigenvalue_error": magnetic_error,
        "weighted_eigenvalue_error": agreement,
        "missing_multiplicity_mutation": omitted_magnetic_fraction,
        "two_slice_transfer_error": transfer_error,
        "alternate_axis_error": alternate_error,
        "Z_2x2": half,
        "Z_2x4": whole,
        "kappa": 2 * math.log(half) - math.log(whole),
        "rank_rows": rank_rows,
        "multiplets": sorted(multiplets),
    }


def main():
    for beta, ell in itertools.product([0.1, 0.3, 0.8, 1.2], [1, 2]):
        print(json.dumps(case(beta, ell), sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()

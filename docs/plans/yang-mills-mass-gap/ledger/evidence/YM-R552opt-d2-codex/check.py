"""Independent finite Gaussian corner-pair and cube fixtures."""
import argparse
import itertools
import math

import numpy as np
from scipy.fft import dstn
from scipy.linalg import cholesky, solve_triangular, svdvals
from scipy.sparse.linalg import LinearOperator, eigsh


def diagonal(d, n, mass_length):
    return float(2 * d + (mass_length / n) ** 2)


def dirichlet_spectrum(d, s, d0):
    mode = 4 * np.sin(np.pi * np.arange(1, s + 1) / (2 * (s + 1))) ** 2
    spectrum = np.full((s,) * d, d0 - 2 * d)
    for axis in range(d):
        shape = [1] * d
        shape[axis] = s
        spectrum += mode.reshape(shape)
    return spectrum


def stencil(x, d0):
    result = d0 * x
    for axis in range(x.ndim):
        lo = [slice(None)] * x.ndim
        hi = lo.copy()
        lo[axis] = slice(None, -1)
        hi[axis] = slice(1, None)
        result[tuple(lo)] -= x[tuple(hi)]
        result[tuple(hi)] -= x[tuple(lo)]
    return result


def reflected_pair(d, n, h, crossing, mass_length):
    """Iterate the reflected conditional-mean map on its feeding face sites."""
    s = n + h
    d0 = diagonal(d, n, mass_length)
    spectrum = dirichlet_spectrum(d, s, d0)
    active, target = [], []
    for axis in range(crossing):
        interface = [slice(n, s) if j < crossing else slice(None) for j in range(d)]
        outgoing = interface.copy()
        interface[axis] = n - 1
        outgoing[axis] = s - 1
        active.append(tuple(interface))
        target.append(tuple(outgoing))

    faces = [np.ones(np.empty((s,) * d)[face].shape) for face in active]
    rhs = np.zeros((s,) * d)
    epsilon = np.finfo(float).eps
    inverse_bound = (s + 1) ** 2 / 8
    if d0 > 2 * d:
        inverse_bound = min(inverse_bound, 1 / (d0 - 2 * d))

    for iteration in range(1, 401):
        rhs.fill(0)
        for boundary, values in zip(target, faces):
            rhs[boundary] += np.flip(values)
        y = dstn(dstn(rhs, type=1, norm="ortho") / spectrum, type=1, norm="ortho")
        residual = np.max(np.abs(stencil(y, d0) - rhs))
        roundoff = 64 * epsilon * ((d0 + 2 * d) * np.max(np.abs(y)) + np.max(rhs))
        error = inverse_bound * (residual + roundoff)
        output = [y[face].copy() for face in active]
        low = min(np.min((v - error) / z) for v, z in zip(output, faces))
        high = max(np.max((v + error) / z) for v, z in zip(output, faces))
        low = max(0., low - 16 * epsilon * abs(low))
        high += 16 * epsilon * abs(high)
        if high - low <= 1e-10:
            break
        scale = max(np.max(v) for v in output)
        faces = [v / scale for v in output]
        if min(np.min(face) for face in faces) <= 0:
            raise ArithmeticError("nonpositive face iterate")

    return float(low), float(high), iteration


def dense_correlation(d, n, h, crossing, mass_length):
    """Independent covariance whitening on the explicit union graph."""
    s = n + h
    shift = tuple(n if axis < crossing else 0 for axis in range(d))
    left = set(itertools.product(range(s), repeat=d))
    right = {tuple(x + t for x, t in zip(site, shift)) for site in left}
    sites = sorted(left | right)
    index = {site: i for i, site in enumerate(sites)}
    q = diagonal(d, n, mass_length) * np.eye(len(sites))
    for i, site in enumerate(sites):
        for axis in range(d):
            neighbor = list(site)
            neighbor[axis] += 1
            j = index.get(tuple(neighbor))
            if j is not None:
                q[i, j] = q[j, i] = -1
    covariance = np.linalg.solve(q, np.eye(len(sites)))
    a = [index[site] for site in sorted(left - right)]
    c = [index[site] for site in sorted(right - left)]
    la = cholesky(covariance[np.ix_(a, a)], lower=True)
    lc = cholesky(covariance[np.ix_(c, c)], lower=True)
    cross = solve_triangular(la, covariance[np.ix_(a, c)], lower=True)
    whitened = solve_triangular(lc, cross.T, lower=True).T
    return float(svdvals(whitened)[0])


def cube_gap(n, h, mass_length, blocks=4):
    """Symmetric first-chaos conditional variance operator."""
    d = 4
    d0 = diagonal(d, n, mass_length)
    s = n + h
    side = blocks * n + h
    shape = (side,) * d
    root = np.sqrt(dirichlet_spectrum(d, side, d0))
    block_spectrum = dirichlet_spectrum(d, s, d0)
    regions = [
        tuple(slice(n * i, n * i + s) for i in origin)
        for origin in itertools.product(range(blocks), repeat=d)
    ]
    block_rhs = np.empty((len(regions),) + (s,) * d)

    def apply(vector):
        x = dstn(root * dstn(vector.reshape(shape), type=1, norm="ortho"),
                 type=1, norm="ortho")
        for i, region in enumerate(regions):
            block_rhs[i] = x[region]
        transformed = dstn(block_rhs, type=1, axes=(1, 2, 3, 4), norm="ortho")
        transformed /= block_spectrum
        solved = dstn(transformed, type=1, axes=(1, 2, 3, 4), norm="ortho")
        combined = np.zeros(shape)
        for i, region in enumerate(regions):
            combined[region] += solved[i]
        return dstn(root * dstn(combined, type=1, norm="ortho"),
                    type=1, norm="ortho").ravel()

    size = math.prod(shape)
    operator = LinearOperator((size, size), matvec=apply, dtype=np.float64)
    initial = np.random.default_rng(552).normal(size=size)
    values, vectors = eigsh(operator, k=1, which="SA", v0=initial, tol=1e-10,
                           ncv=min(20, size), maxiter=300)
    value = float(values[0])
    residual = float(np.linalg.norm(apply(vectors[:, 0]) - value * vectors[:, 0]))
    return value, residual


def run_pair(n, h, crossing, ml, d=4, check_dense=False, exact=None):
    low, high, iterations = reflected_pair(d, n, h, crossing, ml)
    center = (low + high) / 2
    print(f"PAIR d={d} n={n} h={h} c={crossing} ml={ml} delta=[{low:.15g},{high:.15g}] "
          f"width={high-low:.3g} iterations={iterations}", flush=True)
    assert high - low <= 1e-7
    if check_dense:
        dense = dense_correlation(d, n, h, crossing, ml)
        print(f"  DENSE rho={dense:.15g} difference={center-dense:.3g}", flush=True)
        assert abs(center - dense) <= 1e-10
    if exact is not None:
        print(f"  EXACT rho={exact:.15g} difference={center-exact:.3g}", flush=True)
        assert abs(center - exact) <= 1e-10


def run_cube(n, h, ml, blocks=4, exact=None):
    gate, residual = cube_gap(n, h, ml, blocks)
    print(f"CUBE blocks={blocks} n={n} h={h} ml={ml} g={gate:.15g} residual={residual:.3g}",
          flush=True)
    assert residual < 1e-7
    if exact is not None:
        assert abs(gate - exact) < 1e-10


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("group", choices=["controls", "half", "wide", "extension", "cube2", "cube4"])
    group = parser.parse_args().group
    if group == "controls":
        run_pair(1, 1, 1, 0, d=1, check_dense=True, exact=1 / 3)
        run_pair(1, 1, 1, 1, d=1, check_dense=True, exact=1 / 8)
        for c, ml in itertools.product((3, 4), (0, 4)):
            run_pair(2, 1, c, ml, check_dense=True)
        run_cube(1, 1, 2, blocks=1, exact=1.)
    elif group == "half":
        for n, ml, c in itertools.product((4, 6, 8), (0, 4, 8, 16), (3, 4)):
            run_pair(n, n // 2, c, ml)
    elif group == "wide":
        for (n, h), c in itertools.product(((4, 3), (6, 4), (6, 5), (8, 6)), (3, 4)):
            run_pair(n, h, c, 4)
    elif group == "extension":
        for (n, ml), c in itertools.product(
            ((10, 16), (12, 16), (14, 16), (14, 0), (14, 32), (14, 64)), (3, 4)
        ):
            run_pair(n, n // 2, c, ml)
    elif group == "cube2":
        run_cube(2, 1, 4)
    elif group == "cube4":
        run_cube(4, 2, 8)


if __name__ == "__main__":
    main()

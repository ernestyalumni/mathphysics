"""Registered E3 face-space Arnoldi and componentwise error fallback."""
import numpy as np
from scipy.fft import dstn
from scipy.sparse.linalg import LinearOperator, eigs

from check import diagonal, dirichlet_spectrum, stencil


def magnitude_stencil(x, d0):
    """Apply entrywise absolute precision to nonnegative x."""
    result = d0 * x
    for axis in range(x.ndim):
        lo = [slice(None)] * x.ndim
        hi = lo.copy()
        lo[axis], hi[axis] = slice(None, -1), slice(1, None)
        result[tuple(lo)] += x[tuple(hi)]
        result[tuple(hi)] += x[tuple(lo)]
    return result


def run(crossing, ml):
    d, n, h = 4, 14, 7
    s = n + h
    d0 = diagonal(d, n, ml)
    spectrum = dirichlet_spectrum(d, s, d0)
    shape = (s,) * d
    active, target = [], []
    for axis in range(crossing):
        face = [slice(n, s) if j < crossing else slice(None) for j in range(d)]
        edge = face.copy()
        face[axis], edge[axis] = n-1, s-1
        active.append(tuple(face))
        target.append(tuple(edge))
    face_shape = np.zeros(shape)[active[0]].shape
    face_size = int(np.prod(face_shape))

    def field(values):
        rhs = np.zeros(shape)
        for k, region in enumerate(target):
            face = values[k*face_size:(k+1)*face_size].reshape(face_shape)
            rhs[region] += np.flip(face)
        return rhs

    def solve(rhs):
        return dstn(dstn(rhs, type=1, norm="ortho") / spectrum, type=1, norm="ortho")

    def restrict(y):
        return np.concatenate([y[region].ravel() for region in active])

    def action(x):
        return restrict(solve(field(x)))

    size = crossing * face_size
    operator = LinearOperator((size, size), dtype=np.float64, matvec=action)
    eigenvalues, eigenvectors = eigs(operator, k=1, which="LM", v0=np.ones(size),
                                     tol=1e-11, maxiter=400)
    rho = eigenvalues[0]
    vector = eigenvectors[:, 0]
    assert abs(rho.imag) < 1e-12 and np.max(np.abs(vector.imag)) < 1e-12
    vector = vector.real
    vector *= np.sign(vector.sum()) / np.max(np.abs(vector))
    assert np.min(vector) > 0
    rhs = field(vector)
    y = solve(rhs)
    epsilon = np.finfo(float).eps
    envelope = np.abs(stencil(y, d0) - rhs)
    envelope += 64*epsilon * (magnitude_stencil(np.abs(y), d0) + np.abs(rhs))
    error_solution = solve(envelope)
    final_residual = np.max(np.abs(stencil(error_solution, d0) - envelope))
    margin = 64*epsilon * ((d0+2*d)*np.max(np.abs(error_solution)) + np.max(envelope))
    error = np.abs(error_solution) + (final_residual + margin)/(d0-2*d)
    lower = float(np.min((restrict(y)-restrict(error))/vector))
    upper = float(np.max((restrict(y)+restrict(error))/vector))
    lower = max(0., lower - 16*epsilon*abs(lower))
    upper += 16*epsilon*abs(upper)
    residual = float(np.linalg.norm(restrict(y) - rho.real*vector))
    passed = upper-lower <= 1e-7 and residual < 1e-9
    print(f"PAIR d=4 n=14 h=7 c={crossing} ml={ml} delta=[{lower:.15g},{upper:.15g}] "
          f"width={upper-lower:.3g} arnoldi={rho.real:.15g} residual={residual:.3g} "
          f"status={'PASS' if passed else 'FAIL'}", flush=True)
    return passed


if __name__ == "__main__":
    results = [run(c, ml) for ml in (32,64) for c in (3,4)]
    assert all(results)

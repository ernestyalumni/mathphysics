"""Second singular value of the normalized pair kernel by a product rule on S^3 itself.

No reduction to sectors, and the two fields are placed by a random rotation of R^4. Author: claude-mac-b.
Reads "r u v" lines, prints "r u v rho". Rule: Gauss (weight sin^2) x Gauss-Legendre x equal angles, exact to total degree 2n-1.
"""
import sys
import numpy as np
from scipy.sparse.linalg import svds
beta, n = 11949 / 5000, 14
k = np.arange(1, n + 1) * np.pi / (n + 1)
c, wc = np.cos(k), np.sin(k) ** 2 * 2 / (n + 1)
z, wz = np.polynomial.legendre.leggauss(n)
f = 2 * np.pi * np.arange(2 * n) / (2 * n)
C, Z, P = (a.ravel() for a in np.meshgrid(c, z, f, indexing="ij"))
w = (wc[:, None, None] * wz[None, :, None] / 2 * np.ones(2 * n)[None, None, :] / (2 * n)).ravel()
s, t = np.sqrt(1 - C * C), np.sqrt(1 - Z * Z)
X = np.stack([C, s * Z, s * t * np.cos(P), s * t * np.sin(P)], 1)
assert abs(w.sum() - 1) < 1e-12 and abs((X.T * w) @ X - np.eye(4) / 4).max() < 1e-12
K = np.exp(beta * X @ X.T)
rng = np.random.default_rng(20261223)
for line in sys.stdin:
    r, u, v = map(float, line.split())
    R = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    b, d = r * R[0], u * R[0] + v * R[1]
    J = np.exp((X @ b)[:, None] + (X @ d)[None, :]) * K
    A = J * np.sqrt(w / (J @ w))[:, None] * np.sqrt(w / (w @ J))[None, :]
    print(r, u, v, "%.12f" % np.sort(svds(A, k=3, return_singular_vectors=False, tol=1e-12))[-2], flush=True)

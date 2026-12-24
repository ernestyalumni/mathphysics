**(i) Correct**, with “between” interpreted in the Loewner order. The Hessian is a covariance, and its eigenvalues are at most \(1/4\). Moreover, \(\|\wedge^2S\|=s_1s_2=\rho\), since \(s_1=1\). Affine interpolation of the *real logarithms* gives an analytic family on the strip. Along a line, the secant gap of \(F\) is at most \(t(1-t)|\Delta d|^2/8\); after both multipliers and the exterior square, the resulting loss is exactly
\[
t(1-t)(|\Delta b|^2+|\Delta d|^2)/8,
\]
which is absorbed by the quadratic correction. This proves convexity only—not the proposed global bound or its equality case.

**(ii) Correct, conditional on (i).** Write a cube point using barycentric corner weights. For each coordinate, the difference between the weighted mean corner square and the square at the point is a variance, hence at most \(h^2/4\). Summing over three coordinates and dividing by \(8\) gives \(3h^2/32\); \(\log U_c\) is bounded by its maximum.

**(iii) Correct.** Put \(\bar y=\sum q_i y_i\in[0,1]\). Since \(y\mapsto e^{My}\) is convex, it lies below its chord on \([0,1]\):
\[
e^{M\bar y}\le (1-\bar y)+e^M\bar y
=1+(e^M-1)\bar y .
\]
No sign condition on real \(M\) is needed.

```python
import sys
import numpy as np
from scipy import special
from scipy.sparse.linalg import svds

beta = 11949 / 5000
na, nt = 30, 40                       # Gauss--Legendre in alpha, Fourier in theta
z, w = np.polynomial.legendre.leggauss(na)
alpha = (z + 1) * np.pi / 4           # map to [0,pi/2]
wa = w * np.pi / 4
theta0 = 2 * np.pi * np.arange(nt) / nt
N = na * nt

# Hopf coordinates: x=(cos(alpha)e^(i theta), sin(alpha)e^(i phi)).
c = np.repeat(np.cos(alpha), nt)
s = np.repeat(np.sin(alpha), nt)
theta = np.tile(theta0, na)
co, si = np.cos(theta), np.sin(theta)
# Normalized sector measure is sin(alpha)cos(alpha)/pi d-alpha d-theta.
qa = 2 * wa * np.sin(alpha) * np.cos(alpha) / nt
sq = np.sqrt(np.repeat(qa, nt))

# In Fourier sector m of phi, the reduced zonal kernel is
# exp(beta*c_i*c_j*cos(theta_i-theta_j)) I_|m|(beta*s_i*s_j).
D = np.cos(theta[:, None] - theta[None, :])
P = beta * np.outer(c, c)
Q = beta * np.outer(s, s)
E = np.exp(P * D)
K = (E * special.iv(0, Q), E * special.iv(1, Q))
del D, P, Q, E
v0 = np.ones(N) / np.sqrt(N)

def F(z):
    # F(z)=log(2 I_1(z)/z), evaluated stably at both ends.
    ans = np.empty_like(z)
    small = z < 1e-3
    zs = z[small]
    ans[small] = zs**2 / 8 - zs**4 / 384
    zb = z[~small]
    ans[~small] = zb + np.log(2 * special.ive(1, zb) / zb)
    return ans

for line in sys.stdin:
    if not line.strip():
        continue
    r, u, v = map(float, line.split())
    if r == 0 and u == 0 and v == 0:
        rho = special.iv(2, beta) / special.iv(1, beta)
    else:
        dx = c * (u * co + v * si)       # d.x
        bx = r * c * co                  # b.x
        zd = np.sqrt(np.maximum(0, u*u + v*v + beta*beta + 2*beta*dx))
        zb = np.sqrt(np.maximum(0, r*r + beta*beta + 2*beta*bx))
        left = np.exp((bx - F(zd)) / 2) * sq
        right = np.exp((dx - F(zb)) / 2) * sq
        candidates = []
        for m in (0, 1):
            # sqrt(quadrature weight) on both sides gives a unitary Nystrom matrix.
            A = left[:, None] * K[m] * right[None, :]
            values = svds(A, k=2 if m == 0 else 1, which="LM",
                          return_singular_vectors=False, solver="arpack",
                          v0=v0, ncv=28, tol=5e-13, maxiter=1000)
            candidates.append(np.sort(values)[-2] if m == 0 else values[0])
        # Sector zero supplies the second singular value (its first is one).
        # I_m(z)<=I_(m-1)(z) implies positive-kernel norm domination, so all
        # sectors m>=2 are dominated by sector one.
        rho = max(candidates)
    print(f"{r:.12g} {u:.12g} {v:.12g} {float(rho):.12f}")
```

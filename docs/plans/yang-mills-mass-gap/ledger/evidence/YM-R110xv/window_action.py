"""Usage: python3 window_action.py n sweeps [thin|wall].  Least lattice action of one center vortex inside a window (n/2) x (n/2) x (small torus n x n).
SU(2) as unit quaternions.  Periodic lattice (m+2, m+2, n, n), m = n/2.  Class a: the twist -1 on the stack of (3,4)-plaquettes at the last
corner; flat field: i s3 / i s1 on the links that close the directions 3 / 4.  Outside the window all links are fixed to the flat field, with
the sign -1 on the direction-2 links of the line x1 = m, x2 = m/2, which ends at a stack of (1,2)-plaquettes with the weight sign -1.  So the
holonomy around the window is -1.  The links inside the window are relaxed (over-relaxed cooling) to a minimum of sum (1 - eps a0).
Start "thin": all free links flat (a stationary point: nothing moves).  Start "wall": the direction-2 links at x2 = m/2 are
exp(i pi g(x1) v(y).s), g from 0 at x1 = 0 to 1 at x1 = m, with the unit vector v ~ (cos a, sin a sin b, cos b), a = pi x3/n, b = pi x4/n,
which has the boundary conditions of the flat field in the directions 3 and 4."""
import sys, time
import numpy as np
n, sweeps = int(sys.argv[1]), int(sys.argv[2]); start = sys.argv[3] if len(sys.argv) > 3 else "wall"; m = n//2; N = (m+2, m+2, n, n)
def mul(a, b):
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+b0*a1+a2*b3-a3*b2, a0*b2+b0*a2+a3*b1-a1*b3, a0*b3+b0*a3+a1*b2-a2*b1])
def inv(a): return np.stack([a[0], -a[1], -a[2], -a[3]])
def sh(a, mu, s): return np.roll(a, -s, axis=mu+1)          # value at x + s e_mu (axis 0 is the quaternion index)
U = [np.zeros((4,)+N) for _ in range(4)]
for mu in range(4): U[mu][0] = 1
U[2][:, :, :, n-1, :] = 0; U[2][3, :, :, n-1, :] = 1        # i s3
U[3][:, :, :, :, n-1] = 0; U[3][1, :, :, :, n-1] = 1        # i s1
U[1][:, m, m//2] *= -1
if start == "wall":
    a, b = np.meshgrid(np.pi*np.arange(n)/n, np.pi*np.arange(n)/n, indexing="ij")
    v = np.stack([np.cos(a), np.sin(a)*np.sin(b), np.cos(b)]); v /= np.sqrt((v**2).sum(0))
    for x1 in range(1, m):
        U[1][0, x1, m//2] = np.cos(np.pi*x1/m); U[1][1:, x1, m//2] = np.sin(np.pi*x1/m)*v
eps = {}
for mu in range(4):
    for nu in range(mu+1, 4): eps[(mu, nu)] = np.ones(N)
eps[(2, 3)][:, :, n-1, n-1] = -1
eps[(0, 1)][m, m//2, :, :] = -1
x = np.indices(N); par = x.sum(0) % 2
i1, i2 = (x[0] > 0) & (x[0] < m), (x[1] > 0) & (x[1] < m)
free = [(x[0] < m) & i2, (x[1] < m) & i1, i1 & i2, i1 & i2]
def plaq(mu, nu): return mul(mul(U[mu], sh(U[nu], mu, 1)), mul(inv(sh(U[mu], nu, 1)), inv(U[nu])))
def action():
    s = 0; big = 0
    for (mu, nu), e in eps.items():
        d = 1-e*plaq(mu, nu)[0]; s += d.sum(); big = max(big, d.max())
    return s, big
def staple(mu):                                              # sum over plaquettes of eps * (rest), so that a0(U_mu * V) enters the action
    V = np.zeros_like(U[mu])
    for nu in range(4):
        if nu == mu: continue
        e = eps[(min(mu, nu), max(mu, nu))]
        up = mul(mul(sh(U[nu], mu, 1), inv(sh(U[mu], nu, 1))), inv(U[nu]))
        dn = mul(mul(inv(sh(U[nu], mu, 1)), inv(U[mu])), U[nu])
        V += e*up + sh(e*dn, nu, -1)
    return V
s0 = action(); print("n = %d, window %d x %d, free links %d" % (n, m, m, sum(f.sum() for f in free))); print("start (" + start + "): S = %.4f, largest 1 - eps a0 = %.4f" % s0)
t0 = time.time(); w = 1.75
for k in range(1, sweeps+1):
    ww = w if k <= 0.85*sweeps else 1.0
    for p in (0, 1):
        for mu in range(4):
            V = inv(staple(mu)); V /= np.sqrt((V**2).sum(0))
            W = (1-ww)*U[mu]+ww*V; W /= np.sqrt((W**2).sum(0))
            sel = free[mu] & (par == p); U[mu] = np.where(sel, W, U[mu])
    if k in (sweeps//4, sweeps//2, 3*sweeps//4, sweeps-10, sweeps): print("sweep %4d: S = %.5f, largest = %.5f, n^4 * largest = %.1f" % ((k,)+action()+(n**4*action()[1],)))
print("seconds: %.0f" % (time.time()-t0))

# Check the quadratic form of nonab.py against finite differences of sum_p w_p at U_l = c_l exp(i eps_l . sigma).
import numpy as np
from mf import plaq, nl
from nonab import qmul, qconj, rot, cross, normalize
rng = np.random.default_rng(3)
c = normalize(rng.normal(size=(nl, 4)))
def expq(e):
    t = np.linalg.norm(e)
    if t < 1e-14: return np.array([1.0, 0, 0, 0])
    return np.concatenate([[np.cos(t)], np.sin(t) * e / t])
def W(eps):
    u = [qmul(c[l], expq(eps[3*l:3*l+3])) for l in range(nl)]
    tot = 0.0
    for p in plaq:
        (l1, _), (l2, _), (l3, _), (l4, _) = p
        tot += qmul(qmul(u[l1], u[l2]), qmul(qconj(u[l3]), qconj(u[l4])))[0]
    return tot
# analytic: sum_p K_p (energy = -W, so Hessian of -W)
Q = np.zeros((3*nl, 3*nl))
for p in plaq:
    (l1, _), (l2, _), (l3, _), (l4, _) = p
    g1 = c[l1]; g2 = qmul(g1, c[l2]); g3 = qmul(g2, qconj(c[l3])); h = qmul(g3, qconj(c[l4]))
    ct = h[0]; s = np.linalg.norm(h[1:]); n = h[1:]/s
    T = [rot(g1), rot(g2), -rot(g2), -rot(g3)]; ls = [l1, l2, l3, l4]
    Kup = ct*np.eye(3) - s*cross(n)
    for i in range(4):
        Q[3*ls[i]:3*ls[i]+3, 3*ls[i]:3*ls[i]+3] += ct*np.eye(3)
        for j in range(i+1, 4):
            B = T[i].T @ Kup @ T[j]
            Q[3*ls[i]:3*ls[i]+3, 3*ls[j]:3*ls[j]+3] += B
            Q[3*ls[j]:3*ls[j]+3, 3*ls[i]:3*ls[i]+3] += B.T
# numeric Hessian of -W for a few random pairs of coordinates
d = 1e-4; worst = 0.0
idx = rng.integers(0, 3*nl, size=(60, 2))
for a, b in idx:
    e = np.zeros(3*nl)
    def f(sa, sb):
        e2 = e.copy(); e2[a] += sa*d; e2[b] += sb*d; return -W(e2)
    num = (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1)) / (4*d*d)
    worst = max(worst, abs(num - Q[a, b]))
    if abs(num - Q[a, b]) > 1e-4: print("mismatch", a, b, num, Q[a, b])
print("largest difference between numeric and analytic Hessian entries:", worst)

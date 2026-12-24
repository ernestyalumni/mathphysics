# Exploratory surrogate (not evidence): quadratic form around pins V_l = 3 c_l with general unit quaternions c_l.
# Q = v + a * sum_p K_p, K_p from w_p to second order in fluctuations U_l = c_l exp(i eps_l . sigma).
import numpy as np, sys
from mf import ids, plaq, nl, P
def qmul(a, b):
    return np.array([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                     a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
def qconj(a): return np.array([a[0], -a[1], -a[2], -a[3]])
def rot(q):
    w, x, y, z = q
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
def cross(n): return np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
def surrogate(c, v=3.0, a=0.18, want_vec=False):
    Q = np.zeros((3*nl, 3*nl)); D = np.full(nl, v)
    for p in plaq:
        (l1, _), (l2, _), (l3, _), (l4, _) = p
        g1 = c[l1]; g2 = qmul(g1, c[l2]); g3 = qmul(g2, qconj(c[l3])); h = qmul(g3, qconj(c[l4]))
        ct = h[0]; s = np.linalg.norm(h[1:]); n = h[1:]/s if s > 1e-12 else np.array([0., 0., 1.])
        T = [rot(g1), rot(g2), -rot(g2), -rot(g3)]
        ls = [l1, l2, l3, l4]
        Kup = ct*np.eye(3) - s*cross(n)
        for i in range(4):
            D[ls[i]] += a*ct
            Q[3*ls[i]:3*ls[i]+3, 3*ls[i]:3*ls[i]+3] += a*ct*np.eye(3)
            for j in range(i+1, 4):
                B = a * T[i].T @ Kup @ T[j]
                Q[3*ls[i]:3*ls[i]+3, 3*ls[j]:3*ls[j]+3] += B
                Q[3*ls[j]:3*ls[j]+3, 3*ls[i]:3*ls[i]+3] += B.T
    Q += v*np.eye(3*nl)
    if D.min() <= 0: return (1e9, None) if want_vec else 1e9
    d = np.repeat(np.sqrt(D), 3)
    M = Q/np.outer(d, d)
    if want_vec:
        w, U = np.linalg.eigh(M); return w[0], w[:8]
    return np.linalg.eigvalsh(M)[0]
def normalize(c): return c/np.linalg.norm(c, axis=1, keepdims=True)
def optimize(c0, a, iters, rng, step=0.3):
    c = normalize(c0.copy()); cur = surrogate(c, a=a)
    for it in range(iters):
        l = rng.integers(nl)
        t = c.copy(); t[l] = t[l] + step*rng.normal(size=4); t = normalize(t)
        val = surrogate(t, a=a)
        if val < cur: c, cur = t, val
        if it % 500 == 499: step = max(0.02, step*0.8)
    return c, cur
if __name__ == "__main__":
    a = float(sys.argv[1]); nstart = int(sys.argv[2]); iters = int(sys.argv[3])
    rng = np.random.default_rng(5)
    # check against the Z2 pattern C4
    E = [(0, 2), (0, 3), (1, 2), (1, 3)]
    s = np.ones(nl)
    for (x, mu), l in ids.items():
        e = sum((x >> aa) & 1 for (aa, b) in E if b == mu); s[l] = -1.0 if e % 2 else 1.0
    c4 = np.zeros((nl, 4)); c4[:, 0] = s
    print("C4 check: R_s = %.4f (enumeration gave .5532 at a = .18)" % surrogate(c4, a=0.18))
    print("C4 at a = %.3f: R_s = %.4f" % (a, surrogate(c4, a=a)))
    results = []
    for k in range(nstart):
        c0 = c4 + 0.3*rng.normal(size=(nl, 4)) if k == 0 else rng.normal(size=(nl, 4))
        c, val = optimize(c0, a, iters, rng)
        w0, low = surrogate(c, a=a, want_vec=True)
        print("start %d: R_s = %.4f   lowest eigenvalues %s" % (k, val, np.round(low, 3)))
        results.append((val, c))
    results.sort(key=lambda r: r[0])
    np.save('nonab_best.npy', np.array([r[1] for r in results[:6]]))
    print("best:", [round(r[0], 4) for r in results[:6]])

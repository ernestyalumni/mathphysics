"""Complex zeros used in Lemma 7 of YM-R110x (test, not part of the proof).

M(p) = d0 + R(-p)^T R(p), R(p) = sum_k A_k exp(i p.o_k), M(0) = 1 (a 6 x 6 matrix, analytic in p).
H(p) = d(-p)^T M(p) d(p) with the lattice curl d(p); adj H = F(p) v(p) v(-p)^T, v_mu(p) = exp(i p_mu) - 1.
Checks, for the forms of gauss.py:
 1. F defined by different entries of adj H agrees (F is one function);
 2. |F(p) - (p.p)^2| <= C |p|^5 for complex p;
 3. for real p_perp of size r and complex p_1 = z: F has exactly 4 zeros with |z| <= .3 (argument
    principle), and they lie within C r^(3/2) of +- i r.
"""
import itertools
import numpy as np

exec(open(__file__.replace("zeros.py", "gauss.py")).read().split('print("continuum')[0])


def curl(p):
    v = np.exp(1j * p) - 1
    d = np.zeros((6, 4), complex)
    for i, (a, b) in enumerate(pairs):
        d[i, b] += v[a]
        d[i, a] -= v[b]
    return d, v


def Mc(form, p):
    if form is None:
        return np.eye(6)
    offs, A, d0 = form
    R = sum(np.exp(1j * (p @ o)) * a for o, a in zip(offs, A))
    Rt = sum(np.exp(-1j * (p @ o)) * a for o, a in zip(offs, A))
    return d0 * np.eye(6) + Rt.T @ R


def adj(H):
    out = np.empty((4, 4), complex)
    for i in range(4):
        for j in range(4):
            m = np.delete(np.delete(H, j, 0), i, 1)
            out[i, j] = (-1) ** (i + j) * np.linalg.det(m)
    return out


def Fc(form, p, entry=None):
    d, v = curl(p)
    dm, w = curl(-p)
    a = adj(dm.T @ Mc(form, p) @ d)
    if entry is None:
        i, j = np.argmax(np.abs(v)), np.argmax(np.abs(w))
    else:
        i, j = entry
    return a[i, j] / (v[i] * w[j])


forms = [("Wilson", None)] + [(f"random {s}, d0={d}", make(s, d, r, n)) for s, d, r, n in
                              ((1, .5, 1, 3), (2, .2, 1, 4), (3, .1, 2, 4), (4, .05, 2, 6))]
rng = np.random.default_rng(5)
for name, form in forms:
    spread = 0
    for _ in range(50):
        p = rng.uniform(-3, 3, 4) + 1j * rng.uniform(-.2, .2, 4)
        x = [Fc(form, p, e) for e in itertools.product(range(4), repeat=2)]
        spread = max(spread, np.ptp(np.real(x)) / abs(x[0]), np.ptp(np.imag(x)) / abs(x[0]))
    worst = []
    for size in (.1, .03, .01, .003):
        w = 0
        for _ in range(300):
            p = rng.normal(size=4) + 1j * rng.normal(size=4)
            p *= size / np.linalg.norm(p)
            w = max(w, abs(Fc(form, p) - (p @ p) ** 2) / size ** 5)
        worst.append(w)
    print(f"{name:18s} entries of adj agree to {spread:.0e};  max |F-(p.p)^2|/|p|^5 at |p|=.1,.03,.01,.003:",
          " ".join(f"{x:.2f}" for x in worst))
    for r in (.03, .01, .003, .001):
        q = np.array([.5, -.3, .8]); q *= r / np.linalg.norm(q)
        f = lambda z: Fc(form, np.array([z, *q], complex))
        # argument principle on circles
        def count(center, rad, m=4000):
            t = np.exp(2j * np.pi * np.arange(m + 1) / m)
            y = np.array([f(center + rad * u) for u in t])
            return int(round(np.angle(y[1:] / y[:-1]).sum() / (2 * np.pi)))
        big = .3 if form is None or form[2] >= .2 else .1
        tot = count(0, big)
        k = 1.0
        while count(1j * r, k * r ** 1.5) < 2 and k < 40:
            k *= 1.3
        up, dn = count(1j * r, k * r ** 1.5), count(-1j * r, k * r ** 1.5)
        print(f"    |p_perp| = {r:<6g} zeros with |z| <= {big}: {tot};  within {k:.1f} r^1.5 of +i r: {up}, of -i r: {dn}")

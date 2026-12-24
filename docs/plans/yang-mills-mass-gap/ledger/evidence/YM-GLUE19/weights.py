# YM-GLUE19: weights on the links of the box. A_b = sum c_l P_l over the box, c symmetric under the symmetries of the box. With W(l,l') = sum over translates of c_l c_l',
#   W0 = sum c^2 per link, C1 = sum c per link, W1 = common value of W for all pairs in a common plaquette (opposite and corner pairs must agree), W <= W1 for all other pairs:
#   W1 H^2 >= sum_b A_b^2 - (W0 - W1) H, so gap(H) >= (C1 kappa - W0 + W1)/W1, kappa = smallest gap of A_b over all pins. Threshold for kappa: (W0 - W1)/C1. Uniform weights: 1/n.
# Here: ratio (gap of A_b in the Gaussian limit, aligned pins)/(threshold), at most 1 for a valid criterion; maximized over c.
import numpy as np, itertools, sys
from scipy.optimize import minimize
D = 4
class W:
    def __init__(s, n):
        ad = lambda x, m, k=1: tuple(x[j]+k*(j == m) for j in range(D)); s.n = n; s.L = [(x, m) for x in itertools.product(range(n), repeat=D) for m in range(D) if x[m] < n-1]; s.ix = {l: i for i, l in enumerate(s.L)}
        cl = lambda x, m: (min(x[m], n-2-x[m]),)+tuple(sorted(min(x[j], n-1-x[j]) for j in range(D) if j != m)); C = sorted({cl(*l) for l in s.L}); s.C = C; s.k = np.array([C.index(cl(*l)) for l in s.L]); K = np.zeros((len(s.L),)*2); seen = set()
        for x, m in s.L:
            for k in range(D):
                if k == m: continue
                for y in (x, ad(x, k, -1)):
                    a, b = sorted((m, k)); p = (y, a, b)
                    if p in seen: continue
                    seen.add(p); v = [(s.ix[l], t) for l, t in (((y, a), 1), ((ad(y, a), b), 1), ((ad(y, b), a), -1), ((y, b), -1)) if l in s.ix]
                    for i, t in v:
                        for j, u in v: K[i, j] += t*u
        s.K = K/6; s.zero = (n-2)**4; s.opp = [(s.ix[(x, m)], s.ix[(ad(x, 1 if m == 0 else 0), m)]) for x, m in s.L if m == 0 and x[1] < n-1]; s.cor = [(s.ix[(x, 0)], s.ix[(x, 1)]) for x in itertools.product(range(n), repeat=D) if x[0] < n-1 and x[1] < n-1]; s.dir0 = [i for i, l in enumerate(s.L) if l[1] == 0]
        d = {}
        for i in s.dir0:  # all pairs (0-direction link, other link) by displacement
            for j, (y, m) in enumerate(s.L):
                if j != i: d.setdefault((tuple(a-b for a, b in zip(y, s.L[i][0])), m), []).append((i, j))
        near = set()
        for k in range(1, D):
            e = lambda *v: tuple(sum(t*(j == q) for q, t in v) for j in range(D)); near |= {(e((k, 1)), 0), (e((k, -1)), 0), (e(), k), (e((0, 1)), k), (e((k, -1)), k), (e((0, 1), (k, -1)), k)}
        s.far = [np.array(v) for q, v in d.items() if q not in near]; s.near = [np.array(v) for q, v in d.items() if q in near]
    def stats(s, w):
        c = np.abs(w)[s.k]; W0 = (c[s.dir0]**2).sum(); C1 = c[s.dir0].sum(); o = sum(c[i]*c[j] for i, j in s.opp); r = sum(c[i]*c[j] for i, j in s.cor); f = max(((c[v[:, 0]]*c[v[:, 1]]).sum() for v in s.far), default=0); q = np.sqrt(c); e = np.linalg.eigvalsh(q[:, None]*s.K*q[None, :]); return W0, C1, o, r, f, e[s.zero] if (c > 0).all() else 0.
    def score(s, w):
        W0, C1, o, r, f, g = s.stats(w); W1 = min(o, r); return g*C1/(W0-W1)-50*((o-r)/W1)**2-50*max(0, f/W1-1)**2
if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1].split(",")]:
        B = W(n); u = np.ones(len(B.C)); W0, C1, o, r, f, g = B.stats(u); chk = {round(float((u[B.k][v[:, 0]]*u[B.k][v[:, 1]]).sum()), 6) for v in B.near}; print(f"n {n}: {len(B.C)} classes {B.C}; uniform: W0 {W0:.0f} C1 {C1:.0f} W1 {o:.0f} {r:.0f} {chk} far {f:.0f}, threshold {(W0-o)/C1:.4f}, Gaussian gap {g:.4f}, ratio {g*C1/(W0-o):.3f}", flush=True); best = None
        for t in range(int(sys.argv[2])):
            x = minimize(lambda w: -B.score(w), u*np.exp(.3*np.random.default_rng(t).normal(size=len(u))), method="Nelder-Mead", options=dict(maxiter=4000, maxfev=4000, xatol=1e-6, fatol=1e-9)); best = x if best is None or x.fun < best.fun else best
        w = np.abs(best.x)/np.abs(best.x).max(); W0, C1, o, r, f, g = B.stats(w); print(f"   best weights "+" ".join(f"{c}:{v:.4f}" for c, v in zip(B.C, w))+f"; W1 {o:.4f} {r:.4f} far {f:.4f}, threshold {(W0-min(o, r))/C1:.4f}, Gaussian gap {g:.4f}, ratio {g*C1/(W0-min(o, r)):.3f}", flush=True); np.savetxt(f"weights-n{n}.txt", w)

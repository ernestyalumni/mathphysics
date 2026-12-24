# YM-GLUE19: pins with alternating signs in the box of 2^4 sites (field "C4", proposed by claude-mac-a in YM-GLUE19r), and all other sign fields of the same kind.
# V_l = r s_l, s_(x,mu) = (-1)^(sum of x_nu over nu < mu with (nu,mu) in E). The planes in E carry flux -1.
# Usage: signs.py <folder of boxgap> <r> <planes, e.g. 02,03,12,13> <betas> <runs> [<units of time>]
# The vector comes from one run (lag 2), the values from the other runs; the error from the spread over their chains. Every value is an upper bound on the gap for these pins.
import numpy as np, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from geo import Box; import ladder as la, gap as gp; la.BIN = os.path.join(sys.argv[1], "boxgap")
B = Box((2, 2, 2, 2), False); r = float(sys.argv[2]); E = [(int(p[0]), int(p[1])) for p in sys.argv[3].split(",")] if sys.argv[3] != "-" else []; runs = int(sys.argv[5]); T = int(sys.argv[6]) if len(sys.argv) > 6 else 200000
s = np.array([(-1)**sum(x[a] for a, b in E if b == m) for x, m in B.L]); ix = {l: i for i, l in enumerate(B.L)}; ad = lambda x, m: tuple(x[j]+(j == m) for j in range(4)); fl = {}
for x, m in B.L:
    for k in range(m+1, 4):
        if x[k] == 0: fl.setdefault((m, k), []).append(int(s[ix[(x, m)]]*s[ix[(ad(x, m), k)]]*s[ix[(ad(x, k), m)]]*s[ix[(x, k)]]))
print("flux by plane", {k: sum(v)/len(v) for k, v in sorted(fl.items())}, "plaquettes", sum(len(v) for v in fl.values()), "|V| =", r, "of at most", B.m.max(), flush=True); V = np.outer(r*s, [1., 0, 0, 0]); nl = B.nl; L = (1, 2, 3, 4, 6)
for b in [float(x) for x in sys.argv[4].split(",")]:
    t0 = time.time(); X = la.sample(B, b, V, T, 1000, 300); _, v = gp.gap(X, lags=(2,), fit=2, full=True); res = {t: [] for t in L}
    for k in range(runs):
        X = la.sample(B, b, V, T, 2000+k, 300); y = X.astype(np.float64)@v; y -= y.mean()
        for c in range(4):
            for t in L: res[t].append((np.mean(y[c][:T-t]*y[c][t:]), np.mean(y[c]**2)))
    out = []
    for t in L:
        a = np.array(res[t]); f = lambda q: nl*(1-np.maximum(q, 1e-9)**(1/(nl*t))); lam = a[:, 0].sum()/a[:, 1].sum(); n = len(a); jk = [f((a[:, 0].sum()-a[i, 0])/(a[:, 1].sum()-a[i, 1])) for i in range(n)]; out.append((t, f(lam), np.sqrt((n-1)/n*np.sum((np.array(jk)-np.mean(jk))**2))))
    best = min(g+3*e for _, g, e in out); print(f"beta {b} "+"  ".join(f"{t}: {g:.4f}({1e4*e:.0f})" for t, g, e in out)+f"  best value + 3 errors {best:.4f} "+("refuted" if best < .5 else "not refuted")+f"  [{time.time()-t0:.0f} s]", flush=True)

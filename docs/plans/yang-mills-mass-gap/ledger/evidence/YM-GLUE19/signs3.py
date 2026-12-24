# YM-GLUE19: pins with alternating signs in the box of 3^4 sites. V_l = m_l s_l, m_l = largest length allowed at the link, s as in signs.py; threshold 1/3.
# Links are dressed with the Landau gauge at the one interior site, as in bench.py. Usage: signs3.py <folder of boxgap> <planes;planes;...> <betas> <runs> [<units of time>] [seed]
import numpy as np, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from geo import Box; import ladder as la, gap as gp; from bench import dress
la.BIN = os.path.join(sys.argv[1], "boxgap")  # after the import of bench, which sets it too
B = Box((3, 3, 3, 3), False); runs = int(sys.argv[4]); T = int(sys.argv[5]) if len(sys.argv) > 5 else 30000; L = (1, 2, 3, 4, 6); nl = B.nl; print("links", nl, "allowed lengths", {int(k): int((B.m == k).sum()) for k in sorted(set(B.m))}, flush=True)
for planes in sys.argv[2].split(";"):
    E = [(int(p[0]), int(p[1])) for p in planes.split(",")] if planes != "-" else []; s = np.array([(-1)**sum(x[a] for a, b in E if b == m) for x, m in B.L]); V = np.outer(B.m*s, [1., 0, 0, 0])
    for b in [float(x) for x in sys.argv[3].split(",")]:
        t0 = time.time(); X = dress(la.sample(B, b, V, T, 1000, 300), B); _, v = gp.gap(X, lags=(2,), fit=2, full=True); res = {t: [] for t in L}
        for k in range(runs):
            X = dress(la.sample(B, b, V, T, 2000+k, 300), B); y = X.astype(np.float64)@v; y -= y.mean()
            for c in range(4):
                for t in L: res[t].append((np.mean(y[c][:T-t]*y[c][t:]), np.mean(y[c]**2)))
        out = []
        for t in L:
            a = np.array(res[t]); f = lambda q: nl*(1-np.maximum(q, 1e-9)**(1/(nl*t))); lam = a[:, 0].sum()/a[:, 1].sum(); n = len(a); jk = [f((a[:, 0].sum()-a[i, 0])/(a[:, 1].sum()-a[i, 1])) for i in range(n)]; out.append((t, f(lam), np.sqrt((n-1)/n*np.sum((np.array(jk)-np.mean(jk))**2))))
        best = min(g+3*e for _, g, e in out); print(f"planes {planes} beta {b} "+"  ".join(f"{t}: {g:.4f}({1e4*e:.0f})" for t, g, e in out)+f"  best value + 3 errors {best:.4f} "+("refuted" if best < 1/3 else "not refuted")+f"  [{time.time()-t0:.0f} s]", flush=True)

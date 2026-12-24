# YM-GLUE19, run F: box of side three in four dimensions, all 216 links free, threshold 1/3. Trial functions of the search: the 208 links that do not touch the interior site; the final value uses all links, dressed at that site.
# Usage: side3.py <beta> <starts> <steps> <seed>
import numpy as np, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from geo import Box; import ladder as la; from bench import dress; from gap import gap
la.BIN = os.path.join(HERE, "boxgap"); b = float(sys.argv[1]); B = Box((3,)*4, False); m = B.m; rng = np.random.default_rng(int(sys.argv[4])); haar = lambda k: (lambda q: q/np.linalg.norm(q, axis=1, keepdims=True))(rng.normal(size=(k, 4)))
c = (1, 1, 1, 1); use = [i for i, (x, k) in enumerate(B.L) if x != c and tuple(x[j]+(j == k) for j in range(4)) != c]; steps = int(sys.argv[3]); out = []; t0 = time.time()
for i in range(int(sys.argv[2])):
    V = haar(B.nl)*m[:, None]*(1 if i else .6); X = la.sample(B, b, V, 10000, 11+i, 200); g0 = gap(dress(X, B), lags=(2,), fit=2)[2][0]; best = (9, V)
    for s in range(steps):
        R, g = la.ray(B, la.sample(B, b, V, 12000, 9000*i+s+int(sys.argv[4]), field=True), V, b, use); best = min(best, (R, V.copy()), key=lambda x: x[0]); V = la.proj(V-.6*(1-s/steps+.05)*g/np.sqrt((g**2).sum(1).max()+1e-30), m)
    g = gap(dress(la.sample(B, b, best[1], 20000, 501+i, 200), B), lags=(1, 2, 3), fit=2); out.append((g[2][0], best[1])); print(f"side 3 beta {b} threshold 0.333 start {i}: random pins {g0:.3f}, after the search "+" ".join(f"{t}:{x:.4f}({1e4*e:.0f})" for t, (x, e) in g.items())+f"  [{time.time()-t0:.0f} s]", flush=True)
np.savetxt(f"{HERE}/pins-3333-g0-beta{b}.txt", min(out, key=lambda x: x[0])[1], fmt="%.5f")

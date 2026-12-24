# YM-GLUE19: the search of side3.py for the box of side three, started from sign pins (signs3.py), with a small random part added, and continued from the pins of side3.py.
# Usage: side3b.py <folder of boxgap> <beta> <steps> <seed> <planes | -> ("-": start from the stored pins)
import numpy as np, sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from geo import Box; import ladder as la; from bench import dress; from gap import gap
la.BIN = os.path.join(sys.argv[1], "boxgap"); b = float(sys.argv[2]); steps = int(sys.argv[3]); seed = int(sys.argv[4]); B = Box((3,)*4, False); m = B.m; rng = np.random.default_rng(seed); q = rng.normal(size=(B.nl, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True)
c = (1, 1, 1, 1); use = [i for i, (x, k) in enumerate(B.L) if x != c and tuple(x[j]+(j == k) for j in range(4)) != c]; t0 = time.time()
if sys.argv[5] == "-": V = np.loadtxt(f"{HERE}/pins/pins-3333-g0-beta{b}.txt")
else: E = [(int(p[0]), int(p[1])) for p in sys.argv[5].split(",")]; s = np.array([(-1)**sum(x[a] for a, k in E if k == mu) for x, mu in B.L]); V = la.proj(np.outer(m*s, [1., 0, 0, 0])+.15*q*m[:, None], m)
best = (9, V); tr = []
for s in range(steps):
    R, g = la.ray(B, la.sample(B, b, V, 12000, 100*seed+s, field=True), V, b, use); tr.append(R); best = min(best, (R, V.copy()), key=lambda x: x[0]); V = la.proj(V-.6*(1-s/steps+.05)*g/np.sqrt((g**2).sum(1).max()+1e-30), m)
r = [gap(dress(la.sample(B, b, best[1], 30000, 501+seed+k, 200), B), lags=(1, 2, 3, 4, 6), fit=2) for k in range(2)]
print(f"side 3 beta {b} start {sys.argv[5]} seed {seed}: quotient over the search {tr[0]:.3f} {tr[len(tr)//2]:.3f} {min(tr):.3f}; two runs at the best pins: "+" | ".join(" ".join(f"{t}:{x:.4f}({1e4*e:.0f})" for t, (x, e) in g.items()) for g in r)+f"  [{time.time()-t0:.0f} s]", flush=True)
np.savetxt(f"{sys.argv[1]}/pins-3333-b-beta{b}-{seed}.txt", best[1], fmt="%.5f")

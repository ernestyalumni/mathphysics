# YM-GLUE19, runs C and G at beta = 11949/5000.
#  layer <n> <fields> <steps>: cube of n^3 sites in the layer of YM-GLUE18 (threshold 1/n). V_l = W_l + O_l, W_l from thermal configurations, |O_l| <= m_l; five types of lateral pins and a search from the worst of them.
#  four <n> <fields>: box of n^4 sites with thermal pins. Functions must be invariant under gauge transformations at interior sites: links are dressed with the Landau gauge there, the sites on the faces fixed.
import numpy as np, sys, os, subprocess, tempfile, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from geo import Box; import ladder as la; from gap import gap
BETA = 11949/5000; HERE = os.path.dirname(os.path.abspath(__file__)); la.BIN = os.path.join(HERE, "boxgap")
def fields(dim, n, hist, seed, L=8):
    """thermal fields, reordered to the links of geo.Box"""
    with tempfile.TemporaryDirectory() as t:
        subprocess.run(["nice", "-n", "19", la.BIN, "fields", str(dim), "bench", str(L), str(n), str(hist), str(seed), t+"/f"], check=True); F = np.fromfile(t+"/f", dtype="<f8").reshape(hist, -1, 8 if dim == 3 else 4)
    B = Box((1,)*(4-dim)+(n,)*dim, False); o = {}; k = 0
    for i in range(n**dim):
        c = tuple(i//n**j % n for j in range(dim))
        for m in range(dim):
            if c[m] < n-1: o[((0,)*(4-dim)+c, m+4-dim)] = k; k += 1
    return B, F[:, [o[l] for l in B.L]]
def fmt(g): return " ".join(f"{t}:{x:.3f}({1e3*e:.0f})" for t, (x, e) in g.items())
def dress(X, B, sweeps=25):
    n = B.sides[0]; ix = {l: i for i, l in enumerate(B.L)}; U = X.reshape(-1, B.nl, 4).copy(); I = [x for x in itertools.product(range(n), repeat=4) if all(0 < c < n-1 for c in x)]; e = lambda x, m, s: tuple(x[j]+s*(j == m) for j in range(4))
    for s in range(sweeps if len(I) > 1 else 1):
        for x in I:
            out = [ix[(x, m)] for m in range(4)]; inn = [ix[(e(x, m, -1), m)] for m in range(4)]; w = la.cj(U[:, out]).sum(1)+U[:, inn].sum(1); w /= np.linalg.norm(w, axis=1, keepdims=True)
            for l in out: U[:, l] = la.qm(w, U[:, l])
            for l in inn: U[:, l] = la.qm(U[:, l], la.cj(w))
    return U.reshape(X.shape)
if __name__ == "__main__" and sys.argv[1] == "layer":
    n, hist, steps = (int(x) for x in sys.argv[2:5]); B, F = fields(3, n, hist, 21); m = B.m-2; rng = np.random.default_rng(3); q = rng.normal(size=(B.nl, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True); T = 20000 if n < 5 else 12000
    for h in range(hist):
        t0 = time.time(); W, O = F[h, :, :4], F[h, :, 4:]; wn = np.linalg.norm(W, axis=1, keepdims=True); w = W/wn; mm = m[:, None]; can = np.where(mm >= 2, -np.minimum(wn, mm)*w, -mm*w); r = {}
        for k, V in dict(thermal=O, along=mm*w, against=-mm*w, cancel=can, random=mm*q).items(): r[k] = (gap(la.sample(B, BETA, W+V, T, 100*h+7, 200), lags=(1, 2, 3), fit=2), W+V)
        k = min(r, key=lambda a: r[a][0][2][0]); V = r[k][1]; best = (9, V); clip = lambda V: W+la.proj(V-W, m)
        for s in range(steps):
            R, g = la.ray(B, la.sample(B, BETA, V, 12000, 5000*h+s, field=True), V, BETA); best = min(best, (R, V.copy()), key=lambda x: x[0]); V = clip(V-.6*(1-s/steps+.05)*g/np.sqrt((g**2).sum(1).max()+1e-30))
        g = gap(la.sample(B, BETA, best[1], 2*T, 77+h, 200), lags=(1, 2, 3), fit=2) if steps else None
        print(f"layer n {n} threshold {1/n:.3f} field {h} mean |W| {wn.mean():.2f}: "+"  ".join(f"{a} {b[0][2][0]:.3f}({1e3*b[0][2][1]:.0f})" for a, b in r.items())+(f"  search {fmt(g)}" if g else "")+f"  [{time.time()-t0:.0f} s]", flush=True)
if __name__ == "__main__" and sys.argv[1] == "four":
    n, hist = int(sys.argv[2]), int(sys.argv[3]); B, F = fields(4, n, hist, 22)
    for h in range(hist):
        t0 = time.time(); X = la.sample(B, BETA, F[h], {2: 30000, 3: 15000, 4: 8000}[n], 50+h, 300); X = dress(X, B) if n > 2 else X; print(f"four dimensions n {n} threshold {1/n:.3f} thermal pins {h}: {fmt(gap(X, lags=(1, 2, 4, 6), fit=4))}  [{time.time()-t0:.0f} s]", flush=True)

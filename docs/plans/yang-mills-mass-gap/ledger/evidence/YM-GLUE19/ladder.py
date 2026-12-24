# YM-GLUE19, runs E and F: search for the pins with the smallest gap in any box of geo.py. Same method as search.py, on the free links only.
# Usage: ladder.py <folder of boxgap> <sides, e.g. 2221> <gauge 0|1> <betas> <starts> <steps> <units of time per step> <seed> [<file with start pins>]
import numpy as np, sys, os, subprocess, tempfile, time
from scipy.special import ive
if __name__ == "__main__": sys.path.insert(0, sys.argv[1])
from gap import gap; from geo import Box, threshold
BIN = os.path.join(os.path.abspath(sys.argv[1]) if __name__ == "__main__" else ".", "boxgap")
qm = lambda a, b: np.stack([a[..., 0]*b[..., 0]-a[..., 1]*b[..., 1]-a[..., 2]*b[..., 2]-a[..., 3]*b[..., 3], a[..., 0]*b[..., 1]+a[..., 1]*b[..., 0]+a[..., 2]*b[..., 3]-a[..., 3]*b[..., 2], a[..., 0]*b[..., 2]-a[..., 1]*b[..., 3]+a[..., 2]*b[..., 0]+a[..., 3]*b[..., 1], a[..., 0]*b[..., 3]+a[..., 1]*b[..., 2]-a[..., 2]*b[..., 1]+a[..., 3]*b[..., 0]], -1)
cj = lambda a: a*np.array([1, -1, -1, -1], a.dtype)
kg = np.linspace(1e-3, 60, 60001); a1 = ive(2, kg)/ive(1, kg); P = a1/kg; Qf = 1-4*a1/kg-a1**2; dP = np.gradient(P, kg); dQ = np.gradient(Qf, kg)
def sample(B, beta, V, T, seed, burn=60, field=False):
    with tempfile.TemporaryDirectory() as t:
        F = np.zeros((B.nl, 4)); F[B.act] = V; F.astype("<f8").tofile(t+"/v"); open(t+"/g", "w").write(B.geometry()); subprocess.run(["nice", "-n", "19", BIN, "samplek" if field else "sampleg", t+"/g", str(beta), t+"/v", str(T), str(burn), str(seed), t+"/o"], check=True); return np.fromfile(t+"/o", dtype="<f4").reshape(4, T, -1)
def ray(B, X, V, beta, use=None):
    """use: free links whose components are trial functions (None: all); needed where interior gauge transformations act"""
    na = len(B.act); M = X.shape[0]*X.shape[1]; Z = X.reshape(M, 2, na, 4); Ua = Z[:, 0]; K = Z[:, 1]  # links and their fields, from mode samplek
    kn = np.linalg.norm(K, axis=2)+1e-12; c = K/kn[..., None]; k = beta*kn; p, q, dp, dq = (np.interp(k, kg, f) for f in (P, Qf, dP, dQ)); Ul = Ua.reshape(M, -1); Uc = Ul-Ul.mean(0); C0 = Uc.T@Uc/M; A = np.zeros_like(C0)
    for l in range(na): A[4*l:4*l+4, 4*l:4*l+4] = p[:, l].mean()*np.eye(4)+(c[:, l]*q[:, l, None]).T@c[:, l]/M
    J = np.arange(4*na) if use is None else (4*np.asarray(use)[:, None]+np.arange(4)).ravel(); G = np.ix_(J, J); w, Q = np.linalg.eigh(C0[G]+1e-9*np.eye(len(J))); T = Q/np.sqrt(w); ev, W = np.linalg.eigh(T.T@A[G]@T); R = ev[0]; v = np.zeros(4*na); v[J] = T@W[:, 0]; vl = v.reshape(na, 4); cv = np.einsum('mla,la->ml', c, vl); v2 = (vl**2).sum(1); nn = (p*v2+q*cv**2).sum(1); f = Uc@v; D = (f*f).mean()
    g = beta*((nn-nn.mean())@Uc/M-R*((f*f-D)@Uc/M)).reshape(na, 4); e = (beta*(dp*v2+dq*cv**2))[..., None]*c+(2*q*cv/kn)[..., None]*(vl[None]-cv[..., None]*c); return R, (g+e.mean(0))/D
def proj(V, m): r = np.linalg.norm(V, axis=1, keepdims=True); return np.where(r > m[:, None], V*m[:, None]/np.maximum(r, 1e-12), V)
if __name__ == "__main__":
    sides = tuple(int(c) for c in sys.argv[2]); B = Box(sides, sys.argv[3] == "1"); m = B.m[B.act]; na = len(B.act); thr = {(2,2,1,1): 5/6, (2,2,2,1): 2/3, (2,2,2,2): 1/2, (3,3,3,3): 1/3}[tuple(sorted(sides, reverse=True))]; nst, steps, T, seed = (int(x) for x in sys.argv[5:9]); rng = np.random.default_rng(seed)
    haar = lambda k: (lambda q: q/np.linalg.norm(q, axis=1, keepdims=True))(rng.normal(size=(k, 4))); prev = np.loadtxt(sys.argv[9]) if len(sys.argv) > 9 else None
    for b in [float(x) for x in sys.argv[4].split(",")]:
        t0 = time.time(); res = []; starts = ([("previous", prev), ("previous+", prev+.5*haar(na))] if prev is not None else [])+[("aligned", np.outer(m, [1, 0, 0, 0])+.3*haar(na)), ("zero", .3*haar(na))]+[(f"random{i}", haar(na)*m[:, None]*rng.uniform(.3, 1)) for i in range(nst)]
        for i, (name, V) in enumerate(starts[:max(nst, 1)]):
            V = proj(V, m); best = (9, V)
            for s in range(steps):
                R, g = ray(B, sample(B, b, V, T, seed*7919+1000*i+s, field=True), V, b); best = min(best, (R, V.copy()), key=lambda x: x[0]); V = proj(V-.6*(1-s/steps+.05)*g/np.sqrt((g**2).sum(1).max()+1e-30), m)
            g = gap(sample(B, b, best[1], 8*T, seed*31+i, 200), lags=(1, 2, 3), fit=2); res.append((g[2][0], g, name, best[1]))
        r = min(res, key=lambda x: x[0]); prev = r[3]; np.savetxt(f"{sys.argv[1]}/pins-{sys.argv[2]}-g{sys.argv[3]}-beta{b}.txt", r[3], fmt="%.5f")
        print(f"box {sys.argv[2]} gauge {sys.argv[3]} free {na} threshold {thr:.4f} beta {b}: smallest "+" ".join(f"{t}:{x:.4f}({1e4*e:.0f})" for t, (x, e) in r[1].items())+f" from {r[2]}; all starts "+" ".join(f"{x[0]:.3f}" for x in res)+f"; |V|/limit mean {np.mean(np.linalg.norm(r[3], axis=1)/m):.2f}  [{time.time()-t0:.0f} s]", flush=True)

# YM-GLUE19, run B: search for pins with a small gap. Projected gradient descent on the fields V_l (|V_l| <= m_l) for the Rayleigh quotient of linear functions,
#   R = sum_l E Var_l f / Var f,  f = sum_l <v_l, U_l>,   with v optimal at every step. Gradient from the same samples: d/dV_l E g = beta Cov(g, U_l) + E dg/dV_l.
# The values reported at the end are the lagged upper bounds of gap.py, from new samples.
import numpy as np, sys, subprocess, tempfile, time
from scipy.special import ive
sys.path.insert(0, sys.argv[1]); from gap import *
qm = lambda a, b: np.stack([a[..., 0]*b[..., 0]-a[..., 1]*b[..., 1]-a[..., 2]*b[..., 2]-a[..., 3]*b[..., 3], a[..., 0]*b[..., 1]+a[..., 1]*b[..., 0]+a[..., 2]*b[..., 3]-a[..., 3]*b[..., 2], a[..., 0]*b[..., 2]-a[..., 1]*b[..., 3]+a[..., 2]*b[..., 0]+a[..., 3]*b[..., 1], a[..., 0]*b[..., 3]+a[..., 1]*b[..., 2]-a[..., 2]*b[..., 1]+a[..., 3]*b[..., 0]], -1)
cj = lambda a: a*np.array([1, -1, -1, -1], a.dtype)
def staples(D, n):
    L = links(D, n); ix = {l: i for i, l in enumerate(L)}; ad = lambda x, m, s=1: tuple(x[j]+s*(j == m) for j in range(D)); S = []
    for x, m in L:
        r = []
        for k in range(D):
            if k == m: continue
            if x[k] < n-1: r.append((ix[(x, k)], ix[(ad(x, k), m)], ix[(ad(x, m), k)], True))
            if x[k] > 0: y = ad(x, k, -1); r.append((ix[(y, k)], ix[(y, m)], ix[(ad(y, m), k)], False))
        S.append(r)
    return S
kg = np.linspace(1e-3, 60, 60001); a1 = ive(2, kg)/ive(1, kg); P = a1/kg; Qf = 1-4*a1/kg-a1**2; dP = np.gradient(P, kg); dQ = np.gradient(Qf, kg)
def ray(X, V, S, beta, grad=True):
    U = X.reshape(-1, X.shape[2]//4, 4).astype(np.float64); M, nl, _ = U.shape; K = np.broadcast_to(V, U.shape).copy()
    for l, r in enumerate(S):
        for a, b, c, up in r: K[:, l] += qm(qm(U[:, a], U[:, b]), cj(U[:, c])) if up else qm(qm(cj(U[:, a]), U[:, b]), U[:, c])
    kn = np.linalg.norm(K, axis=2)+1e-12; c = K/kn[..., None]; k = beta*kn; p = np.interp(k, kg, P); q = np.interp(k, kg, Qf)
    Ul = U.reshape(M, -1); Uc = Ul-Ul.mean(0); C0 = Uc.T@Uc/M; A = np.zeros_like(C0)
    for l in range(nl): A[4*l:4*l+4, 4*l:4*l+4] = p[:, l].mean()*np.eye(4)+(c[:, l]*q[:, l, None]).T@c[:, l]/M
    w, Q = np.linalg.eigh(C0+1e-9*np.eye(len(C0))); T = Q/np.sqrt(w); ev, W = np.linalg.eigh(T.T@A@T); R, v = ev[0], T@W[:, 0]
    if not grad: return R, v
    vl = v.reshape(nl, 4); cv = np.einsum('mla,la->ml', c, vl); v2 = (vl**2).sum(1); nn = (p*v2+q*cv**2); f = Uc@v; D = (f*f).mean(); dp = np.interp(k, kg, dP); dq = np.interp(k, kg, dQ)
    g = beta*((nn.sum(1)-nn.sum(1).mean())@Uc/M-R*((f*f-D)@Uc/M)).reshape(nl, 4)
    e = (beta*(dp*v2+dq*cv**2))[..., None]*c+(2*q*cv/kn)[..., None]*(vl[None]-cv[..., None]*c); return R, (g+e.mean(0))/D
def proj(V, m):
    r = np.linalg.norm(V, axis=1, keepdims=True); return np.where(r > m[:, None], V*m[:, None]/np.maximum(r, 1e-12), V)
def descend(D, n, beta, V, S, m, steps, T, seed, W=None):
    best = (9, None); eta = .6
    for s in range(steps):
        F = V if W is None else V+W; R, g = ray(sample(D, n, beta, F, T=T, burn=60, seed=seed+s), F, S, beta)
        if R < best[0]: best = (R, V.copy())
        V = proj(V-eta*(1-s/steps+.1)*g/np.sqrt((g**2).sum(1).max()), m)
    return best
if __name__ == "__main__":
    D, n = 4, 2; L = links(D, n); S = staples(D, n); m = outer(D, n).astype(float); nl = len(L); rng = np.random.default_rng(int(sys.argv[6]) if len(sys.argv) > 6 else 5); haar = lambda k: (lambda q: q/np.linalg.norm(q, axis=1, keepdims=True))(rng.normal(size=(k, 4)))
    sg = np.array([(-1)**sum(c[:mu]) for c, mu in L], float); one = np.zeros((nl, 4)); one[:, 0] = 1
    for b in [float(x) for x in sys.argv[3].split(",")]:
        t0 = time.time(); st = {"random1": sum(haar(nl) for _ in range(3)), "random2": 1.5*haar(nl), "frustrated": 3*one*sg[:, None]+.3*haar(nl), "aligned": 3*one+.3*haar(nl), "zero": .2*haar(nl), "random3": 3*haar(nl)}; res = []
        if len(sys.argv) > 5: st = {"warm": np.loadtxt(sys.argv[5]), "warm2": np.loadtxt(sys.argv[5])+.7*haar(nl), "random4": 3*haar(nl), "random5": 3*haar(nl), "random6": 3*haar(nl)}
        for i, (k, V) in enumerate(st.items()):
            R, Vb = descend(D, n, b, proj(V, m), S, m, int(sys.argv[4]), 5000, 1000*i+7); g = gap(sample(D, n, b, Vb, T=40000, seed=991+i), lags=(1, 2, 3), fit=2); res.append((g[2][0], g, k, Vb))
            print(f"beta {b} start {k}: Dirichlet quotient {R:.3f}; lagged bounds "+" ".join(f"{t}:{x:.3f}({1000*e:.0f})" for t, (x, e) in g.items())+f"; |V| mean {np.linalg.norm(Vb, axis=1).mean():.2f}, at the limit {np.mean(np.linalg.norm(Vb, axis=1) > 2.99):.2f}", flush=True)
        r = min(res, key=lambda x: x[0]); np.savetxt(f"{sys.argv[2]}/pins-D{D}n{n}-beta{b}.txt", r[3], fmt="%.5f", header=f"D {D} n {n} beta {b}: fields V_l of the pins with the smallest value found, {r[2]}, {r[0]:.4f}"); print(f"beta {b}: smallest {r[0]:.3f} from {r[2]}   [{time.time()-t0:.0f} s]", flush=True)

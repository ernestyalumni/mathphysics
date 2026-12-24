# YM-GLUE19. Upper bound on the gap of the box heat bath from lagged covariances of the 4 nl link components (generalized eigenvalue problem).
# The vector is chosen on two chains and evaluated on the other two, so every value is a true Rayleigh quotient: upper bound up to statistical error.
import numpy as np, subprocess, os, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.path.join(HERE, "boxgap")
def links(D, n):
    L = []
    for i in range(n**D):
        c = [i//n**j % n for j in range(D)]
        L += [(tuple(c), m) for m in range(D) if c[m] < n-1]
    return L
def outer(D, n): return np.array([sum((c[k] == 0) + (c[k] == n-1) for k in range(D) if k != m) for c, m in links(D, n)])
def sample(D, n, beta, V, T=20000, burn=200, seed=1):
    with tempfile.TemporaryDirectory() as t:
        np.asarray(V, dtype="<f8").tofile(t+"/v"); subprocess.run(["nice", "-n", "19", BIN, "sample", str(D), str(n), str(beta), t+"/v", str(T), str(burn), str(seed), t+"/o"], check=True)
        return np.fromfile(t+"/o", dtype="<f4").reshape(4, T, -1)
def slope(D, n, beta, V, T=20, hist=256, seed=1):
    with tempfile.TemporaryDirectory() as t:
        np.asarray(V, dtype="<f8").tofile(t+"/v"); return [float(x) for x in subprocess.run(["nice", "-n", "19", BIN, "slope", str(D), str(n), str(beta), t+"/v", str(T), str(hist), str(seed)], check=True, capture_output=True, text=True).stdout.split()]
def cov(X, t):
    X = X-X.mean(axis=(0, 1)); A = sum(x[:len(x)-t].T.astype(np.float64)@x[t:].astype(np.float64) for x in X)/(X.shape[0]*(X.shape[1]-t)); return (A+A.T)/2
def gap(X, lags=(1, 2, 4), fit=2, full=False):
    """gap per unit of time at each lag; vector from lag `fit` on one half, value on the other; error from the two halves and blocks"""
    nl = X.shape[2]//4; res = {t: [] for t in lags}; vec = None
    for a, b in (((0, 1), (2, 3)), ((2, 3), (0, 1))):
        C0 = cov(X[list(a)], 0); Ct = cov(X[list(a)], fit); w, Q = np.linalg.eigh(C0+1e-9*np.trace(C0)/len(C0)*np.eye(len(C0))); S = Q/np.sqrt(w); m = S.T@Ct@S; ev, W = np.linalg.eigh((m+m.T)/2); v = S@W[:, -1]
        if vec is None: vec = v
        for c in b:
            y = X[c].astype(np.float64)@v; y = y-(X[list(b)].astype(np.float64)@v).mean()
            for t in lags: res[t].append((np.mean(y[:len(y)-t]*y[t:]), np.mean(y*y)))
    out = {}
    for t in lags:
        r = np.array(res[t]); lam = r[:, 0].sum()/r[:, 1].sum(); l4 = np.maximum(r[:, 0]/r[:, 1], 1e-9); f = lambda x: nl*(1-np.maximum(x, 1e-9)**(1/(nl*t))); out[t] = (float(f(lam)), float(np.std(f(l4), ddof=1)/2))
    return (out, vec) if full else out

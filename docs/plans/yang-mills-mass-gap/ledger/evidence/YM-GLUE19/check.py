import numpy as np, sys, math
from scipy.special import iv
sys.path.insert(0, sys.argv[1]); from gap import *
print("one plaquette, no field: exact 2-sqrt(1+3c^2)")
for b in (1.0, 2.3898, 5.0):
    c = iv(2, b)/iv(1, b); X = sample(2, 2, b, np.zeros((4, 4)), T=100000, seed=3); g = gap(X, lags=(1, 2, 4, 8), fit=4); s = slope(2, 2, b, np.zeros((4, 4)), T=16, hist=4000)
    print(f"  beta {b}: exact {2-math.sqrt(1+3*c*c):.4f}; upper bounds by lag "+" ".join(f"{t}:{v:.4f}({e:.4f})" for t, (v, e) in g.items())+f"; common noise {s[0]:.4f}({s[1]:.4f})")
def gauss(D, n, w=0.0):
    L = links(D, n); ix = {l: i for i, l in enumerate(L)}; add = lambda x, m: tuple(x[j]+(j == m) for j in range(D)); A = np.zeros((len(L),)*2)
    for i in range(n**D):
        x = tuple(i//n**j % n for j in range(D))
        for m in range(D):
            for k in range(m+1, D):
                if x[m] < n-1 and x[k] < n-1:
                    v = np.zeros(len(L)); v[ix[(x, m)]] += 1; v[ix[(add(x, m), k)]] += 1; v[ix[(add(x, k), m)]] -= 1; v[ix[(x, k)]] -= 1; A += np.outer(v, v)
    A += np.diag(outer(D, n)+w); d = np.diag(A); return np.linalg.eigvalsh(A/np.sqrt(np.outer(d, d)))[0]
print("aligned field, weak coupling: exact lowest eigenvalue of the Gaussian model")
for D, n, w in ((4, 2, 0), (3, 2, 2), (3, 4, 2)):
    V = np.zeros((len(links(D, n)), 4)); V[:, 0] = outer(D, n)+w; X = sample(D, n, 60.0, V, T=30000, seed=5); g = gap(X, lags=(1, 2, 4), fit=2); s = slope(D, n, 60.0, V, T=20, hist=400)
    print(f"  D {D} n {n} held field {w}: exact {gauss(D, n, w):.4f}; upper bounds "+" ".join(f"{t}:{v:.4f}({e:.4f})" for t, (v, e) in g.items())+f"; common noise {s[0]:.4f}({s[1]:.4f})")
print("Gaussian model, aligned pins, four dimensions, n and n*gap:", " ".join(f"{n}:{gauss(4, n):.4f},{n*gauss(4, n):.3f}" for n in (2, 3, 4)))
print("Gaussian model, layer with held field 2, n and n*gap:", " ".join(f"{n}:{gauss(3, n, 2):.4f},{n*gauss(3, n, 2):.3f}" for n in (2, 3, 4, 5, 6)))

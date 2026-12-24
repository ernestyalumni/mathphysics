# YM-GLUE19: gap of the box heat bath in the Gaussian (weak-coupling) limit with aligned pins, on linear functions: smallest eigenvalue of curl^T curl / 6 with the pins at zero, gauge modes of interior sites removed.
# No valid threshold can be below this number, because the massless theory has no gap. Compare with 1/n. D = 4 and the plain torus; also the layer (D = 3, diagonal 4 + 2 from the held staples).
import numpy as np, itertools, sys
def box(n, D=4, held=0):
    ad = lambda x, m, s=1: tuple(x[j]+s*(j == m) for j in range(D)); L = [(x, m) for x in itertools.product(range(n), repeat=D) for m in range(D) if x[m] < n-1]; ix = {l: i for i, l in enumerate(L)}; K = np.zeros((len(L),)*2); seen = set()
    for x, m in L:
        for k in range(D):
            if k == m: continue
            for y in (x, ad(x, k, -1)):
                a, b = sorted((m, k)); p = (y, a, b)
                if p in seen: continue
                seen.add(p); c = [((y, a), 1), ((ad(y, a), b), 1), ((ad(y, b), a), -1), ((y, b), -1)]; v = [(ix[l], s) for l, s in c if l in ix]
                for i, s in v:
                    for j, t in v: K[i, j] += s*t
    K += held*np.eye(len(L)); w = np.linalg.eigvalsh(K/(2*(D-1)+held)); z = (w < 1e-9).sum(); return len(L), z, w[z], w
for n in (2, 3, 4, 5, 6): nl, z, g, w = box(n); print(f"four dimensions, n {n}: links {nl}, gauge modes of interior sites {z} (expected {(n-2)**4}), smallest other eigenvalue {g:.4f}, threshold 1/n {1/n:.4f}, n^2 g {n*n*g:.2f}", flush=True)
for n in (2, 3, 4, 6, 8, 10, 14): nl, z, g, w = box(n, 3); g2 = box(n, 3, 2)[2]; print(f"layer, n {n}: links {nl}, with the held staples {g2:.4f}, threshold {1/n:.4f}", flush=True)

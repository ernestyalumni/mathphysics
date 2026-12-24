# Exploratory: enumerate all Z2 flux patterns (2^17 sign patterns modulo gauge) with a uniform-coupling surrogate.
import numpy as np, sys
from mf import ids, plaq, nl, P, surrogate
a = float(sys.argv[1]); v = 3.0
# spanning tree of the 16 sites: link (x,mu) is a tree link if mu is the lowest set bit direction ... use BFS from 0
tree = set(); seen = {0}; frontier = [0]
while frontier:
    x = frontier.pop(0)
    for mu in range(4):
        y = x ^ (1 << mu)
        if y not in seen:
            seen.add(y); frontier.append(y); tree.add(ids[(min(x, y), mu)])
free = [l for l in range(nl) if l not in tree]
assert len(free) == 17
C = np.zeros((P, nl))
for ip, p in enumerate(plaq):
    for l, sg in p: C[ip, l] = sg
pl = np.array([[l for l, _ in p] for p in plaq])  # P x 4
best = {}
chunk = 4096
outer = np.einsum('pi,pj->pij', C, C)  # P x 32 x 32
for start in range(0, 1 << 17, chunk):
    idx = np.arange(start, min(start + chunk, 1 << 17))
    s = np.ones((len(idx), nl))
    for b, l in enumerate(free):
        s[:, l] = 1.0 - 2.0 * ((idx >> b) & 1)
    f = np.prod(s[:, pl], axis=2)                 # n x P
    M = np.einsum('np,pij->nij', f, outer)        # n x 32 x 32
    Q = v * np.eye(nl)[None] + a * M
    d = np.sqrt(np.maximum(np.einsum('nii->ni', Q), 1e-9))
    w = np.linalg.eigvalsh(Q / (d[:, :, None] * d[:, None, :]))
    for k in range(len(idx)):
        key = tuple(np.round(w[k], 5))
        if key not in best: best[key] = (w[k, 0], int(idx[k]), int((f[k] < 0).sum()), 1)
        else:
            b0 = best[key]; best[key] = (b0[0], b0[1], b0[2], b0[3] + 1)
res = sorted(best.values())
print(f"a = {a}, v = {v}: {len(res)} spectral classes among 2^17 patterns")
out = []
for r, i, nf, cnt in res[:40]:
    s = np.ones(nl)
    for b, l in enumerate(free): s[l] = 1.0 - 2.0 * ((i >> b) & 1)
    out.append((r, i, nf, cnt, s))
    print(f"  R_s = {r:.4f}  index {i:6d}  frustrated plaquettes {nf:2d}  multiplicity {cnt}")
np.save('best_patterns.npy', np.array([o[4] for o in out]))

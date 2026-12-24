# YM-GLUE19: how much can the frozen links of Proposition 2 lower the gap with typical pins? Hypercube; l = the 0-direction link at the origin corner of the box.
# The 18 neighbors of l control its field V_l completely; they enter six other fields (links at the two ends of l) with one factor of a product of three links, the other two factors being typical.
# Test A: V_l replaced by the worst of 0 and 40 random values of length 3. Test B: V_l and the six other fields all replaced by the worst of 60 random choices of length 3 (more than the frozen links can do).
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ladder as la, typ_fields as tf; from gap import gap
la.BIN = os.path.join(tf.HERE, "boxgap"); rng = np.random.default_rng(5); haar = lambda *s: (lambda q: q/np.linalg.norm(q, axis=-1, keepdims=True))(rng.normal(size=s+(4,)))
for b in [float(x) for x in sys.argv[1].split(",")]:
    B, F = tf.fields(2, b, 4, 77, 8); ix = {l: i for i, l in enumerate(B.L)}; l0 = ix[((0,)*4, 0)]; near = [ix[(tuple(int(j == 0)*s for j in range(4)), m)] for s in (0, 1) for m in (1, 2, 3)]; g = lambda V, T, s: gap(la.sample(B, b, V, T, s, 200), lags=(2, 4), fit=2)
    for h in range(4):
        V0 = F[h]; r = {}
        for k, S, tries in (("A", [l0], 41), ("B", [l0]+near, 60)):
            c = []
            for t in range(tries): V = V0.copy(); V[S] = 0 if t == 0 else 3*haar(len(S)); c.append((g(V, 6000, 100+t)[2][0], t, V))
            V = min(c, key=lambda x: x[0])[2]; r[k] = g(V, 60000, 999)
        a = g(V0, 60000, 999); print(f"beta {b} thermal pins {h}: gap {a[2][0]:.3f} (lag 4 {a[4][0]:.3f}); worst field on l {r['A'][2][0]:.3f} ({r['A'][4][0]:.3f}); worst fields on l and six neighbors {r['B'][2][0]:.3f} ({r['B'][4][0]:.3f})", flush=True)

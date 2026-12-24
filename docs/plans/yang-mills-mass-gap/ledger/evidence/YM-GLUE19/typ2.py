# YM-GLUE19, run H, repeated with more data and longer lags. Usage: typ2.py <n> <betas> <pins> <units of time per chain> <seed> [L]
import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import bench, ladder as la, typ_fields as tf; from gap import gap
la.BIN = os.path.join(bench.HERE, "boxgap"); n, K, T, seed = int(sys.argv[1]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); L = int(sys.argv[6]) if len(sys.argv) > 6 else 8
for b in [float(x) for x in sys.argv[2].split(",")]:
    t0 = time.time(); B, F = tf.fields(n, b, K, 31+seed, L); R = {}
    for h in range(K):
        X = la.sample(B, b, F[h], T, 70+h+10*seed, 300); g = gap(bench.dress(X, B) if n > 2 else X, lags=(1, 2, 4, 8), fit=4)
        for t in g: R.setdefault(t, []).append(g[t])
    print(f"n {n} threshold {1/n:.3f} beta {b} ({K} pins, 4 x {T} units): "+"  ".join(f"lag {t}: "+" ".join(f"{x:.3f}({1e3*e:.0f})" for x, e in v)+f" mean {np.mean([x for x, e in v]):.3f}" for t, v in R.items())+f"  [{time.time()-t0:.0f} s]", flush=True)

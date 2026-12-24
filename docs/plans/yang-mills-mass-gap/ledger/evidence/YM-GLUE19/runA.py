import numpy as np, sys, subprocess, tempfile
sys.path.insert(0, sys.argv[1]); from gap import *
D, n = 4, 2; L = links(D, n); m = outer(D, n); rng = np.random.default_rng(1); nl = len(L)
haar = lambda k: (lambda q: q/np.linalg.norm(q, axis=1, keepdims=True))(rng.normal(size=(k, 4)))
sgn = np.array([(-1)**sum(c[:mu]) for c, mu in L], float)
def thermal(beta, k):
    with tempfile.TemporaryDirectory() as t:
        subprocess.run(["nice", "-n", "19", BIN, "fields", "4", str(beta), "6", str(n), str(k), "11", t+"/f"], check=True); return np.fromfile(t+"/f", dtype="<f8").reshape(k, nl, 4)
for b in (.4, .6, .8, 1.0, 1.2, 1.4, 1.6, 2.0, 2.3898):
    one = np.zeros((nl, 4)); one[:, 0] = 1; row = []
    for name, Vs in (("zero", [0*one]), ("aligned", [3*one]), ("thermal", thermal(b, 4)), ("random", [sum(haar(nl) for _ in range(3)) for _ in range(4)]), ("frustrated", [3*one*sgn[:, None]])):
        g = [gap(sample(D, n, b, V, T=30000, seed=17+i), lags=(1, 2, 3), fit=2)[2] for i, V in enumerate(Vs)]; j = int(np.argmin([x[0] for x in g])); row.append(f"{name} {g[j][0]:.3f}({1000*g[j][1]:.0f})")
    print(f"beta {b}: smallest value at lag 2: "+"  ".join(row), flush=True)

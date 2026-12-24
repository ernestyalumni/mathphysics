import numpy as np, subprocess, tempfile, os
from geo import Box
HERE = os.path.dirname(os.path.abspath(__file__))
def fields(n, beta, hist, seed, L):
    """fields V_l of the pins of a box of n^4 sites, cut from thermal configurations of a torus of side L, in the order of geo.Box"""
    with tempfile.TemporaryDirectory() as t:
        subprocess.run(["nice", "-n", "19", os.path.join(HERE, "boxgap"), "fields", "4", str(beta), str(L), str(n), str(hist), str(seed), t+"/f"], check=True); F = np.fromfile(t+"/f", dtype="<f8").reshape(hist, -1, 4)
    B = Box((n,)*4, False); o = {}; k = 0
    for i in range(n**4):
        c = tuple(i//n**j % n for j in range(4))
        for m in range(4):
            if c[m] < n-1: o[(c, m)] = k; k += 1
    return B, F[:, [o[l] for l in B.L]]

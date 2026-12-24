"""YM-R107p: limits of kappa_G and kappa_1 for l -> infinity at fixed shape, and the use of the budget 1/19.
usage: python3 limits.py kappa1.txt"""
import re, sys
import numpy as np
d = {}
for line in open(sys.argv[1]):
    m = re.match(r"n (\d+) L2 (\d+) l (\d+) (\d+) alpha ([\d.]+) kappa_G ([\d.]+) kappa_1 (-?[\d.]+)", line)
    n, L2, l, _, al, kg, k1 = m.groups()
    if al == "1" and int(n) % int(l) == 0 and int(L2) == 2 * int(n): d.setdefault(int(n) // int(l), {})[int(l)] = (float(kg), float(k1))
for s in (2, 3, 4):
    t = d[s]
    print(f"shape ({s}l,{2*s}l;l,l)")
    for j, name in ((0, "kappa_G"), (1, "kappa_1")):
        est = []
        for lmin in (6, 8):
            ls = np.array([l for l in sorted(t) if l >= lmin], float); y = np.array([t[int(l)][j] for l in ls])
            for basis in ("poly", "log"):
                cols = [np.ones_like(ls), ls ** -2, ls ** -4] + ([np.log(ls) / ls ** 2] if basis == "log" else [])
                c, *_ = np.linalg.lstsq(np.stack(cols, 1), y, rcond=None); est.append(c[0])
        print(f"  {name}: l = 16 {t[16][j]:.6f}, limit from four fits {min(est):.6f} to {max(est):.6f}")
    b = [(l, t[l][1] / (1 / 19 - t[l][0])) for l in sorted(t) if t[l][0] < 1 / 19]
    print("  coupling beta at which kappa_G + kappa_1/beta = 1/19:", "  ".join(f"l={l}: {x:.3f}" for l, x in b) if b else "kappa_G is above 1/19")

"""YM-R110xu, predictions P1 to P3: the free theory on the grid of the small torus.

Double precision, exact sums over the grid.  Usage: python3 free.py > free.txt
A grid point is g = (k2, m3, m4), k2 < 6pl, m3, m4 < 2l, not both even.
W3 = sum of 2 - 2 cos over the momenta pi k2/(3pl), pi m3/l, pi m4/l;  U = 1 + W/2 + sqrt(W + W^2/4);  X = U^(3l).
"""
import math
import numpy as np


def grid(p, l):
    """log U for all grid points, as a flat array."""
    a = 2 - 2 * np.cos(np.pi * np.arange(6 * p * l) / (3 * p * l))
    m = np.arange(2 * l)
    b = 2 - 2 * np.cos(np.pi * m / l)
    odd = (m[:, None] % 2 == 1) | (m[None, :] % 2 == 1)
    bb = (b[:, None] + b[None, :])[odd]
    W = (a[:, None] + bb[None, :]).ravel()
    return np.log1p(W / 2 + np.sqrt(W + W * W / 4))


def free_cost(u, x):
    """sum over g of 2 log((U^x + 1)/(U^x - 1)), the cost of doubling the time x."""
    e = np.exp(-x * u)
    return float(np.sum(2 * (np.log1p(e) - np.log1p(-e))))


def excess(u, x):
    """trace without the largest eigenvalue, two oscillators for every g."""
    return float(np.expm1(np.sum(-2 * np.log1p(-np.exp(-x * u)))))


ok = True


def check(name, cond):
    global ok
    ok = ok and bool(cond)
    return "ok" if cond else "FAILS"


grids = {(p, l): grid(p, l) for p in (1, 2, 3) for l in (16, 64)}

print("P1: S_free * exp(3 pi q), l = 64")
hand = {(1, 1): 41.7, (1, 2): 28.2, (2, 1): 83.0, (2, 2): 56.5}
for (p, q), h in hand.items():
    v = free_cost(grids[p, 64], 3 * q * 64) * math.exp(3 * math.pi * q)
    print(f"  p={p} q={q}: {v:9.4f}   by hand {h:6.1f}  quotient {v / h:.4f}   "
          f"in [3, 100p]: {check('P1', 3 <= v <= 100 * p)}   within 2%: {check('P1h', abs(v / h - 1) <= .02)}")

print("P2: sum of 4/(X - 1)")
for (p, l), u in grids.items():
    v = float(np.sum(4 / np.expm1(3 * l * u)))
    print(f"  p={p} l={l:3d}: {v:.6f}   /(2p * .00376) = {v / (2 * p * .00376):.4f} {check('P2', v <= 2 * p * .00376)}"
          f"   /p = {v / p:.6f}")

print("P3: bounds of step 7 from the true traces of the free theory, l = 64")
for p in (1, 2):
    u = grids[p, 64]
    true = 64 * float(u.min())
    for q in (1, 2, 4):
        s1, s2 = excess(u, 3 * q * 64), excess(u, 6 * q * 64)
        up, low = math.log(s1 / s2) / (3 * q), -math.log(s2) / (6 * q)
        c1, c2 = free_cost(u, 3 * q * 64), free_cost(u, 6 * q * 64)
        up2, low2 = math.log(.54 * c1 / (c2 / 2)) / (3 * q), -math.log(.54 * c2) / (6 * q)
        A = 4 + math.log(p)
        good = math.pi - A / (6 * q) <= low2 <= low <= true <= up <= up2 <= math.pi + A / (3 * q)
        print(f"  p={p} q={q}: ml={true:.6f}  traces [{low:.5f}, {up:.5f}]  costs [{low2:.5f}, {up2:.5f}]"
              f"  statement [{math.pi - A / (6 * q):.5f}, {math.pi + A / (3 * q):.5f}]  {check('P3', good)}")

print("lattice effect on the lowest level, l = 16 and 64 (pi = %.6f):" % math.pi,
      ["%.6f" % (l * float(grids[1, l].min())) for l in (16, 64)])
print("ALL PREDICTIONS HOLD" if ok else "A PREDICTION FAILS")

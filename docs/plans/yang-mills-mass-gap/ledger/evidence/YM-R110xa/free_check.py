"""YM-R110xa: numerical check of the normalization of `alternating_core` with r = 0.

Registered in registration.md before the first run.  Evaluates the left side of the Lean
statement from its definition, and the closed form used in AltFree.lean.
"""
import numpy as np

def run(l):
    h = np.pi / (3 * l)
    k = np.arange(6 * l)
    sign = np.where(k % 2 == 0, 1.0, -1.0)
    k2 = np.arange(6 * l)
    m = np.arange(2 * l)
    A = 2 - 2 * np.cos(np.pi * k2 / (3 * l))
    Bm = 2 - 2 * np.cos(np.pi * m / l)
    W = A[:, None, None] + Bm[None, :, None] + Bm[None, None, :]
    mask = ~((m[:, None] % 2 == 0) & (m[None, :] % 2 == 0))
    mask = np.broadcast_to(mask[None, :, :], W.shape)
    Wg = W[mask]
    t = 2 - 2 * np.cos(k * h)
    direct = 0.0
    for start in range(0, Wg.size, 20000):
        w = t[None, :] + Wg[start:start + 20000, None]
        direct += float((sign[None, :] * 2 * np.log(w)).sum())
    a = -0.5 * direct
    U = 1 + Wg / 2 + np.sqrt(Wg + Wg ** 2 / 4)
    X = U ** (3 * l)
    b = float((2 * np.log1p(2 / (X - 1))).sum())
    return a, b, Wg.size

print("l   points   (a) from the definition   (b) closed form   (a)-(b)")
for l in (2, 3, 4, 6, 8, 12, 16):
    a, b, n = run(l)
    print(f"{l:<3d} {n:<8d} {a:.9f}             {b:.9f}       {a - b:+.2e}")

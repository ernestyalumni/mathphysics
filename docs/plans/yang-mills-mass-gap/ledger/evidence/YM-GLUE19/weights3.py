# YM-GLUE19, remark on weights. With one weight per symmetry class the corner pairs always have the larger count: at n = 3, W(corner) - W(opposite) = 4(c0-c1)^2 + 4(c1-c2)^2 + (c2-c3)^2, so equality forces uniform weights.
# The surplus delta = W(corner) - W(opposite) is paid with two-link boxes: sum over ordered opposite pairs of P_l P_l' >= -6 rho H, rho = largest maximal correlation of two opposite links over all pins. Threshold for the gap of A_b:
#   (W0 - W_corner + 6 rho delta)/C1.   Gaussian limit: rho = 1/6.  Printed: Gaussian gap with aligned pins over this threshold (at most 1 for a valid criterion), maximized over the weights.
import numpy as np, sys
from scipy.optimize import minimize
from weights import W
def ratio(B, w, rho): W0, C1, o, r, f, g = B.stats(w); t = W0-r+6*rho*(r-o); return -1. if f > r or t <= 0 or o > r else g*C1/t
for n, starts, ev in ((3, 6, 1500), (4, 1, 250)):
    B = W(n); k = len(B.C); u = np.ones(k); print(f"n {n}: classes {k}, uniform weights ratio {ratio(B, u, 1/6):.3f} (threshold {1/n:.4f})", flush=True)
    for rho in (1/6, 1/3):
        best = max((minimize(lambda w: -ratio(B, np.abs(np.r_[1, w]), rho), u[1:]*np.exp(.3*np.random.default_rng(t).normal(size=k-1)*(t > 0))*1.3, method="Nelder-Mead", options=dict(maxfev=ev, xatol=1e-4, fatol=1e-6)) for t in range(starts)), key=lambda x: -x.fun); w = np.abs(np.r_[1, best.x]); W0, C1, o, r, f, g = B.stats(w)
        print(f"   rho {rho:.3f}: weights "+" ".join(f"{''.join(map(str, c))}:{v/w.max():.3f}" for c, v in zip(B.C, w))+f"; ratio {ratio(B, w, rho):.3f}; threshold {(W0-r+6*rho*(r-o))/C1/w.max():.4f}, gap {g/w.max():.4f}, largest far count/corner count {f/r:.2f}", flush=True)

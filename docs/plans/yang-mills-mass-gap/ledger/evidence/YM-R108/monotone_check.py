#!/usr/bin/env python3
"""Is |C(h)|/C(1) decreasing in theta on a grid, for the four-cycle of cycle_diamagnetic.py?"""
import mpmath as mp
from cycle_diamagnetic import ZN
bad = []
for beta in (0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 40):
    Z1, N1 = ZN(beta, 0, 200); C1 = N1 / Z1
    prev = mp.mpf(1)
    for i in range(1, 101):
        Z, N = ZN(beta, mp.pi * i / 100, 200)
        r = abs(N / Z) / C1
        if r > prev * (1 + mp.mpf(10) ** (-25)):
            bad.append((beta, i / 100, mp.nstr(r, 8), mp.nstr(prev, 8)))
        prev = r
print("non-monotone steps:", len(bad), bad[:8])

"""Compare a cycle run of layer_falsifier with the exact formulas of cycle_exact.py.

Run: uv run --with mpmath python3 compare_cycle.py <run file> <N> <beta> <theta/pi>
"""
import sys

import mpmath as mp

from cycle_exact import two_point

path, n, beta, frac = sys.argv[1], int(sys.argv[2]), mp.mpf(sys.argv[3]), mp.mpf(sys.argv[4])
worst = 0.0
for line in open(path):
    if line.startswith("C_axis"):
        _, m, mean, err = line.split()
        m, mean, err = int(m), float(mean), float(err)
        if m <= n - 1:
            exact = float(two_point(n, m, beta, mp.pi * frac))
            z = (mean - exact) / err
            worst = max(worst, abs(z))
            print(f"  m={m}  run {mean:.5f}({err:.5f})  exact {exact:.5f}  z={z:+.2f}")
print(f"  largest |z| = {worst:.2f}: " + ("within four standard errors" if worst <= 4 else "FAILS the control"))

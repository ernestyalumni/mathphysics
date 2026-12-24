"""YM-R107p, check 3: fit w(beta) = w_1 + b/beta + c/beta^2 to the direct simulations and compare w_1 with the diagrams.
Column 'bulk' is V times the infinite-volume value .9082956, which the data should NOT follow on these boxes.
usage: python3 fit.py mc.txt first_correction-w.txt"""
import re, sys
import numpy as np
exact, boxes = {}, {}
key = None
for line in open(sys.argv[2]):
    m = re.match(r"L \[([\d, ]+)\]", line)
    if m: key = m.group(1)
    m = re.search(r"w1 ([\d.]+)$", line.strip())
    if m and key: exact[key] = float(m.group(1))
for line in open(sys.argv[1]):
    m = re.match(r"L \[([\d, ]+)\] beta ([\d.]+) .* w ([\d.]+) \(([\d.]+)\)", line)
    if m: boxes.setdefault(m.group(1), []).append(tuple(map(float, m.groups()[1:])))
for b, rows in boxes.items():
    x = np.array(rows); V = np.prod([int(i) for i in b.split(",")])
    A = np.stack([np.ones(len(x)), 1 / x[:, 0], 1 / x[:, 0] ** 2], 1) / x[:, 2:3]
    cov = np.linalg.inv(A.T @ A); p = cov @ A.T @ (x[:, 1] / x[:, 2])
    chi = float(((A @ p - x[:, 1] / x[:, 2]) ** 2).sum()); dof = len(x) - 3
    # w_1 fixed to the exact value: two free parameters
    A2 = A[:, 1:]; y2 = (x[:, 1] - exact[b]) / x[:, 2]
    q = np.linalg.lstsq(A2, y2, rcond=None)[0]; chi2 = float(((A2 @ q - y2) ** 2).sum())
    y3 = (x[:, 1] - 0.9082956 * V) / x[:, 2]
    q3 = np.linalg.lstsq(A2, y3, rcond=None)[0]; chi3 = float(((A2 @ q3 - y3) ** 2).sum())
    print(f"box {b:10s} fit w_1 = {p[0]:8.3f} +- {cov[0,0]**.5:.3f}  diagrams {exact[b]:8.4f} ({(p[0]-exact[b])/cov[0,0]**.5:+.1f} s.e.)  bulk {0.9082956*V:8.4f} ({(p[0]-0.9082956*V)/cov[0,0]**.5:+.1f} s.e.)"
          f"   chi^2/dof: free {chi:.1f}/{dof}, exact {chi2:.1f}/{dof+1}, bulk {chi3:.1f}/{dof+1}")

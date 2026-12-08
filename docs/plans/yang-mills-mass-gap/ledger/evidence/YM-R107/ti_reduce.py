#!/usr/bin/env python3
"""Reduce the thermodynamic integration: kappa_full(beta) = int_0^beta (2 E_A - E_B) d beta'
with E = <sum_p z_p a0(U_p)> = d log Z / d beta, box A = (n, 2n; l, l), box B = (2n, 2n; l, l).
Composite Simpson on each uniform segment of the beta grid. Usage: ti_reduce.py out_file dimsA dimsB kappa_G"""
import sys, re, math, collections
out, dA, dB, kG = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
rows = collections.defaultdict(dict)
for line in open(out):
    m = re.search(r"dims=\[([\d, ]+)\].*beta=([\d.]+) sweeps=(\d+) E=([-\d.]+) err=([\d.]+) tau_int=([\d.]+).*betaS_per_site=([-\d.]+)", line)
    if not m: continue
    dims = m.group(1).replace(" ", "")
    rows[float(m.group(2))][dims] = (float(m.group(4)), float(m.group(5)), float(m.group(7)))
betas = sorted(b for b in rows if dA in rows[b] and dB in rows[b])
I = [2 * rows[b][dA][0] - rows[b][dB][0] for b in betas]
V = [4 * rows[b][dA][1] ** 2 + rows[b][dB][1] ** 2 for b in betas]
# composite Simpson per uniform segment
def simpson_weights(n, h):
    w = [0.0] * (n + 1)
    for i in range(0, n, 2):
        w[i] += h / 3; w[i + 1] += 4 * h / 3; w[i + 2] += h / 3
    return w
segs, start = [], 0
for i in range(2, len(betas)):
    h0, h1 = betas[i - 1] - betas[i - 2], betas[i] - betas[i - 1]
    if abs(h1 - h0) > 1e-9:
        segs.append((start, i - 1)); start = i - 1
segs.append((start, len(betas) - 1))
W = [0.0] * len(betas)
print("segments:", [(betas[a], betas[b], round(betas[a + 1] - betas[a], 6)) for a, b in segs])
cum = {}
tot_w = [0.0] * len(betas)
for a, b in segs:
    n = b - a; h = betas[a + 1] - betas[a]
    assert n % 2 == 0, "segment needs an even number of intervals"
    # cumulative values at even nodes
    for k in range(2, n + 1, 2):
        w = simpson_weights(k, h)
        ww = tot_w[:]
        for j in range(k + 1): ww[a + j] += w[j]
        val = sum(ww[j] * I[j] for j in range(len(betas))); err = math.sqrt(sum(ww[j] ** 2 * V[j] for j in range(len(betas))))
        cum[betas[a + k]] = (val, err)
    w = simpson_weights(n, h)
    for j in range(n + 1): tot_w[a + j] += w[j]
print("target: log 2 + kappa_G = %.5f  (kappa_G = %.5f)" % (math.log(2) + kG, kG))
print("%6s %10s %8s %12s %12s %10s" % ("beta", "kappa_full", "err", "minus_log2", "I(beta)", "bS/site A"))
for b in sorted(cum):
    if b in (0.5, 1, 1.5, 2, 2.5, 3, 4) or b >= 5 and abs(b - round(b)) < 1e-9:
        i = betas.index(b)
        print("%6.2f %10.4f %8.4f %12.4f %12.4f %10.4f" % (b, cum[b][0], cum[b][1], cum[b][0] - math.log(2), I[i], rows[b][dA][2]))
bl = sorted(cum)[-1]
# two-point extrapolation kappa(beta) = k_inf + c/beta using beta_last and beta_last/2
if bl / 2 in cum:
    k1, k2 = cum[bl][0], cum[bl / 2][0]
    kinf = 2 * k1 - k2
    print("extrapolation k_inf = 2 k(%g) - k(%g) = %.4f ; c1 = %.3f" % (bl, bl / 2, kinf, (k2 - k1) * bl))

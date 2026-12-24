#!/usr/bin/env python3
"""YM-R110y, section 4. Two checks.

(a) The Gaussian value kappa_G(3l; 6l, l, l) of YM-R110v, Lemma 5, recomputed from the mode sum stated there:
    momenta (2 pi k/(6l), pi m3/l, pi m4/l), m3 and m4 not both even, cosh(omega) = 1 + sum_j (1 - cos p_j),
    q = exp(-3 l omega), and 2 log((1+q)/(1-q)) per mode.
(b) The bound of section 4: for positive numbers lam (eigenvalues of T^(3l) in the two flux sectors),
    x_e = sum lam, y_e = sum lam^2, S = (x_0+x_1)^2/(y_0+y_1), r = (x_0-x_1)/(x_0+x_1):
    log(x_e^2/y_e) <= -log(1 - [2(1+r^2) - 4/S]/(1 + tau r)^2), tau = +1 for e = 0 and -1 for e = 1.
"""
import math, random

def kappa_g(l):
    tot, lowest = 0.0, None
    for k in range(6 * l):
        for m3 in range(2 * l):
            for m4 in range(2 * l):
                if m3 % 2 == 0 and m4 % 2 == 0: continue
                p = (2 * math.pi * k / (6 * l), math.pi * m3 / l, math.pi * m4 / l)
                om = math.acosh(1 + sum(1 - math.cos(x) for x in p)); q = math.exp(-3 * l * om)
                tot += 2 * math.log((1 + q) / (1 - q)); lowest = om if lowest is None else min(lowest, om)
    return tot, lowest

print("(a) Gaussian values")
vals = {}
for l in (2, 3, 4, 5, 6, 8):
    v, w = kappa_g(l); vals[l] = v
    print("    l = %d: kappa_G = %.6f, lowest l*omega = %.4f" % (l, v, l * w))
om = math.acosh(1 + (1 - math.cos(2 * math.pi / 12))); q = math.exp(-6 * om)
print("    one untwisted mode (2 pi/(6l), 0, 0) at l = 2 would add %.4f" % (2 * math.log((1 + q) / (1 - q))))

print("(b) the bound on random positive spectra")
random.seed(1); worst, n = 1e9, 0
for trial in range(20000):
    lam = []
    for e in range(2):
        v = sorted([random.random() for _ in range(random.randint(1, 4))], reverse=True)
        if random.random() < 0.7: v = [v[0] * random.uniform(0.9, 1.1)] + [a * random.random() * 0.3 for a in v[1:]]
        lam.append(v)
    x = [sum(v) for v in lam]; y = [sum(a * a for a in v) for v in lam]
    S = (x[0] + x[1]) ** 2 / (y[0] + y[1]); r = (x[0] - x[1]) / (x[0] + x[1])
    for e, tau in ((0, 1), (1, -1)):
        arg = 1 - (2 * (1 + r * r) - 4 / S) / (1 + tau * r) ** 2
        if arg > 0:
            worst = min(worst, -math.log(arg) - math.log(x[e] ** 2 / y[e])); n += 1
print("    cases where the bound applies: %d; smallest (bound - kappa): %.2e (rounding only if negative)" % (n, worst))
print("(c) the bound at k = kappa_G, S = 2 exp(k)")
for l in (2, 3, 4):
    for r in (0.0, 0.03):
        b = -math.log(1 - (2 * (1 + r * r) - 2 * math.exp(-vals[l])) / (1 - r) ** 2)
        print("    l = %d, |r_B| = %.2f: kappa^(e) <= %.5f   (1/19 = %.5f)" % (l, r, b, 1 / 19))

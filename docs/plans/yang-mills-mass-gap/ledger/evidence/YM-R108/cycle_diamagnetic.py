#!/usr/bin/env python3
"""Exact test of a diamagnetic inequality for the SU(2) principal chiral model on a 4-cycle
in an external gauge field with holonomy h (a0(h) = cos theta).

Model: spins s_1..s_4 in SU(2), weight prod_bonds exp(beta a0(s_i A_ij s_j^{-1})), product of the A around the cycle = h.
With f = exp(beta a0) = sum_j c_j chi_j, c_j = 2 d_j I_{d_j}(beta)/beta, d_j = 2j+1:
  Z(h) = sum_j c_j^4 chi_j(h) / d_j^3
  N(h) = sum_k b_k c_k^2 chi_k(h) / d_k^2,  b_k = (c_{k-1/2}^2/d_{k-1/2} + c_{k+1/2}^2/d_{k+1/2})/2
  C(h) = N(h)/Z(h) = < a0( s_1 P s_3^{-1} ) >  (transport P along either of the two paths; they agree by symmetry)
Question: is |C(h)| <= C(1) for all h and beta?  Also: is Z(h) <= Z(1) (yes, positive coefficients).
"""
import mpmath as mp
mp.mp.dps = 40

def coeffs(beta, dmax):
    return {d: 2 * d * mp.besseli(d, beta) / beta for d in range(1, dmax + 1)}   # indexed by dimension d = 2j+1

def chi(d, theta):
    if theta == 0:
        return mp.mpf(d)
    if abs(theta - mp.pi) < mp.mpf(10) ** (-30):
        return mp.mpf(d) * (-1) ** (d - 1)
    return mp.sin(d * theta) / mp.sin(theta)

def ZN(beta, theta, dmax=400):
    c = coeffs(beta, dmax + 1)
    Z = mp.fsum(c[d] ** 4 * chi(d, theta) / mp.mpf(d) ** 3 for d in range(1, dmax + 1))
    N = mp.mpf(0)
    for d in range(1, dmax + 1):
        lower = c[d - 1] ** 2 / (d - 1) if d > 1 else 0
        upper = c[d + 1] ** 2 / (d + 1)
        b = (lower + upper) / 2
        N += b * c[d] ** 2 * chi(d, theta) / mp.mpf(d) ** 2
    return Z, N

if __name__ == "__main__":
    print("%6s %8s %14s %14s %12s %10s" % ("beta", "theta/pi", "Z(h)/Z(1)", "C(h)", "C(1)", "|C(h)|<=C(1)"))
    worst = None
    for beta in (0.5, 1, 2, 4, 8, 16, 32, 64):
        Z1, N1 = ZN(beta, 0)
        C1 = N1 / Z1
        for frac in (0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0):
            th = mp.pi * frac
            Z, N = ZN(beta, th)
            C = N / Z
            ok = abs(C) <= C1
            if worst is None or abs(C) / C1 > worst[0]:
                worst = (abs(C) / C1, beta, frac)
            if frac in (0.25, 0.5, 0.9, 0.99, 1.0):
                print("%6g %8.2f %14s %14s %12s %10s" % (beta, frac, mp.nstr(Z / Z1, 6), mp.nstr(C, 8), mp.nstr(C1, 8), ok))
    print("largest |C(h)|/C(1) on the grid: %s at beta=%g theta/pi=%g" % (mp.nstr(worst[0], 8), worst[1], worst[2]))
    # fine scan for violations
    viol = []
    for beta in [0.25 * k for k in range(1, 161)]:
        Z1, N1 = ZN(beta, 0, 200); C1 = N1 / Z1
        for i in range(1, 101):
            th = mp.pi * i / 100
            Z, N = ZN(beta, th, 200)
            if Z <= 0: viol.append(("Z<=0", beta, i / 100)); continue
            if abs(N / Z) > C1 * (1 + mp.mpf(10) ** (-20)): viol.append((mp.nstr(abs(N / Z) / C1, 8), beta, i / 100))
    print("violations on the fine scan (beta in (0,40], theta in (0,pi]):", len(viol), viol[:10])

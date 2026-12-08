#!/usr/bin/env python3
"""Diamagnetic test for the SU(2) principal chiral model on an N-cycle with external holonomy h.

C_m(h) = < a0( V_1 P V_{m+1}^{-1} ) >_h with the transport P along the arc of m bonds that does not carry h:
  Z(h)   = sum_j c_j^N chi_j(h) / d_j^(N-1)
  N_m(h) = sum_k b_k^(m) c_k^(N-m) chi_k(h) / d_k^(N-m),
  b_k^(m) = ( c_{k-1/2}^m / d_{k-1/2}^(m-1) + c_{k+1/2}^m / d_{k+1/2}^(m-1) ) / 2.
The transport along the other arc (through h) is the same formula with m -> N - m.
Test: |C_m(h)| <= C_m(1) for all m, all h, all beta on a grid."""
import mpmath as mp
mp.mp.dps = 40

def coeffs(beta, dmax):
    return {d: 2 * d * mp.besseli(d, beta) / beta for d in range(1, dmax + 2)}

def chi(d, theta):
    s = mp.sin(theta)
    if abs(s) < mp.mpf(10) ** (-30):
        return mp.mpf(d) if mp.cos(theta) > 0 else mp.mpf(d) * (-1) ** (d - 1)
    return mp.sin(d * theta) / s

def C(N, m, beta, theta, dmax=160, c=None):
    c = c or coeffs(beta, dmax)
    Z = mp.fsum(c[d] ** N * chi(d, theta) / mp.mpf(d) ** (N - 1) for d in range(1, dmax + 1))
    num = mp.mpf(0)
    for d in range(1, dmax + 1):
        lower = c[d - 1] ** m / mp.mpf(d - 1) ** (m - 1) if d > 1 else 0
        upper = c[d + 1] ** m / mp.mpf(d + 1) ** (m - 1)
        num += (lower + upper) / 2 * c[d] ** (N - m) * chi(d, theta) / mp.mpf(d) ** (N - m)
    return num / Z, Z

if __name__ == "__main__":
    worst = (mp.mpf(0), None)
    viol = []
    for N in (3, 4, 5, 6, 8):
        for beta in (0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24):
            c = coeffs(beta, 160)
            for m in range(1, N):
                C1, _ = C(N, m, beta, mp.mpf(0), c=c)
                for i in range(1, 41):
                    th = mp.pi * i / 40
                    Ch, Z = C(N, m, beta, th, c=c)
                    r = abs(Ch) / C1
                    if r > worst[0]:
                        worst = (r, (N, m, beta, i / 40))
                    if Z <= 0 or r > 1 + mp.mpf(10) ** (-20):
                        viol.append((N, m, beta, i / 40, mp.nstr(r, 10), mp.nstr(Z, 5)))
    print("points tested:", 5 * 10 * 40, "x arcs; largest |C_m(h)|/C_m(1):", mp.nstr(worst[0], 10), "at (N, m, beta, theta/pi) =", worst[1])
    print("violations:", len(viol))
    for v in viol[:20]:
        print("  ", v)

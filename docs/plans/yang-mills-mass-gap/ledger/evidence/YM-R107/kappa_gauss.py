#!/usr/bin/env python3
"""Gaussian (beta -> infinity) purity cost of the flux-resolved partition functions on the twisted
quasi-two-dimensional box (L1, L2; l3, l4): twist in the (3,4) plane, twist-eating vacuum.

kappa_G(n; L2, l3, l4) = -2 * sum_{colors c} sum_{p in P_c(L2,l3,l4)} log tanh(n * omega(p) / 2),
cosh omega(p) = 1 + sum_{j=2,3,4} (1 - cos p_j),
P_c: p2 in (2 pi / L2) Z_{L2}; (p3, p4) periodic/antiperiodic according to the color:
  color 1: p3 periodic,      p4 antiperiodic
  color 2: p3 antiperiodic,  p4 periodic
  color 3: p3 antiperiodic,  p4 antiperiodic
(the factor 2 = d - 2 transverse polarizations: Z ~ det(Laplacian)^(-1) per color).
"""
import math, sys

def momenta(L, antiperiodic):
    return [2 * math.pi * (k + (0.5 if antiperiodic else 0.0)) / L for k in range(L)]

def omegas(L2, l3, l4):
    out = []
    for (a3, a4) in ((False, True), (True, False), (True, True)):
        for p2 in momenta(L2, False):
            for p3 in momenta(l3, a3):
                for p4 in momenta(l4, a4):
                    c = 1.0 + (1 - math.cos(p2)) + (1 - math.cos(p3)) + (1 - math.cos(p4))
                    out.append(math.acosh(c))
    return out

def kappa_gauss(n, L2, l3, l4):
    return -2.0 * sum(math.log(math.tanh(n * w / 2.0)) for w in omegas(L2, l3, l4))

def excited_sum(n, L2, l3, l4):
    # s = Z_Fock(n)/vacuum - 1 with Z_Fock(t) = prod_modes (1 - e^{-t w})^{-2} (two polarizations per momentum)
    logz = -2.0 * sum(math.log1p(-math.exp(-n * w)) for w in omegas(L2, l3, l4))
    return math.expm1(logz)

if __name__ == "__main__":
    print("lowest omega: l=1 %.6f  l=2 %.6f  l=3 %.6f  l=4 %.6f" % tuple(min(omegas(8, l, l)) for l in (1, 2, 3, 4)))
    print("%4s %4s %4s %12s %12s %10s" % ("l", "n", "L2", "kappa_G", "s(n)", "<1/19?"))
    for l in (1, 2, 3, 4):
        for n in range(1, 13):
            k = kappa_gauss(n, 2 * n, l, l)
            s = excited_sum(n, 2 * n, l, l)
            print("%4d %4d %4d %12.6f %12.6f %10s" % (l, n, 2 * n, k, s, "yes" if k <= 1 / 19 else ""))

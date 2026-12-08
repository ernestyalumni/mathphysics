#!/usr/bin/env python3
"""Independent check for the review of YM-R96: the mean absolute deviation of one coordinate Y = e.u of a point u on S^3
under the tilted law exp(h.u) du / Z(h), with h = t e + s e_perp.
Density of Y: f(y) ~ sqrt(1 - y^2) * exp(t y) * sinh(s sqrt(1-y^2)) / (s sqrt(1-y^2)) on [-1, 1].
Claims of the note:  (A) MAD <= mu0 = 4/(3 pi) for |h| <= 51/50;   (B) MAD <= mu0 - c t^2 with c = 3533e-6 for |h| <= 51/50;
(C) MAD <= 0.4898 for every h.  High-precision quadrature (mpmath, 30 digits), kink at y = mean handled by splitting."""
import mpmath as mp
mp.mp.dps = 30
mu0 = 4 / (3 * mp.pi)

def dens(y, t, s):
    a = mp.sqrt(1 - y * y)
    v = 1 if s * a < mp.mpf(10) ** (-12) else mp.sinh(s * a) / (s * a)
    return a * mp.exp(t * y) * v

def mad(t, s):
    Z = mp.quad(lambda y: dens(y, t, s), [-1, 0, 1])
    m = mp.quad(lambda y: y * dens(y, t, s), [-1, 0, 1]) / Z
    d = mp.quad(lambda y: abs(y - m) * dens(y, t, s), [-1, m, 1]) / Z
    return d, m

c = mp.mpf(3533) / 10 ** 6
worstA = (mp.mpf(-1), None); worstB = (mp.mpf(-1), None)
R = mp.mpf(51) / 50
for ir in range(0, 25):
    r = R * ir / 24
    for ia in range(0, 17):
        ang = mp.pi / 2 * ia / 16
        t, s = r * mp.cos(ang), r * mp.sin(ang)
        d, m = mad(t, s)
        a = d - mu0
        b = d - (mu0 - c * t * t)
        if a > worstA[0]: worstA = (a, (float(t), float(s)))
        if b > worstB[0]: worstB = (b, (float(t), float(s)))
print("mu0 =", mp.nstr(mu0, 15))
print("(A) max over grid of MAD - mu0            =", mp.nstr(worstA[0], 6), "at (t,s) =", worstA[1])
print("(B) max over grid of MAD - (mu0 - c t^2)  =", mp.nstr(worstB[0], 6), "at (t,s) =", worstB[1])
# small-tilt expansion along e: MAD = mu0 + k2 t^2 + ..., exact second-order coefficient
k2 = (2 / mp.pi) / 16 - mp.mpf(3) / 2 * mp.mpf(1) / 4 * mu0 + (2 * mu0 / 5) / 2
print("second-order coefficient along e (exact): ", mp.nstr(k2, 10), " -> needs k2 <= -c:", k2 <= -c)
for t in (mp.mpf("0.05"), mp.mpf("0.2"), mp.mpf("0.5"), R):
    d, m = mad(t, 0)
    print("  t=%s s=0: (MAD - mu0)/t^2 = %s" % (mp.nstr(t, 4), mp.nstr((d - mu0) / t ** 2, 8)))
for s in (mp.mpf("0.2"), mp.mpf("0.5"), R):
    d, m = mad(0, s)
    print("  t=0 s=%s: MAD - mu0 = %s" % (mp.nstr(s, 4), mp.nstr(d - mu0, 8)))
# (C) large tilts
big = max(mad(r * mp.cos(a), r * mp.sin(a))[0] for r in (1.5, 2, 3, 5, 8, 12, 20) for a in (0, mp.pi / 8, mp.pi / 4, 3 * mp.pi / 8, mp.pi / 2))
print("(C) max MAD over sampled |h| in [1.5, 20]: ", mp.nstr(big, 8), "(claimed bound 0.4898; Haar value", mp.nstr(mu0, 8), ")")
# obstruction: 14 E_{beta e} sign(Y) = 1
def esign(b):
    Z = mp.quad(lambda y: dens(y, b, 0), [-1, 0, 1])
    return (mp.quad(lambda y: dens(y, b, 0), [0, 1]) - mp.quad(lambda y: dens(y, b, 0), [-1, 0])) / Z
root = mp.findroot(lambda b: 14 * esign(b) - 1, mp.mpf("0.1686"))
print("root of 14 E sign(Y) = 1:", mp.nstr(root, 12), "(note: in (0.1685785270, 0.1685785271))")
print("3 pi / 56 =", mp.nstr(3 * mp.pi / 56, 12), "; root of 14 (beta mu0 - c beta^3/3) = 1:", mp.nstr(mp.findroot(lambda b: 14 * (b * mu0 - c * b ** 3 / 3) - 1, mp.mpf("0.1683")), 12))

#!/usr/bin/env python3
"""YM-R12: electric-flux sectors of the Z2 gauge theory on the boxes (1,2,2,2) and (2,2,2,2), from exact enumerators.

Z_k(n) = 2^-r sum_w A_w exp(-2 beta w) is the partition function of the box (n,2,2,2) with the temporal twist k in
F_2^3 (axis 0 is the short direction; k_j = 1 twists the plane (0,j)). By the symmetry of the box it depends on |k|.
t_e(n) = (1/8) sum_k (-1)^(k.e) Z_k(n) is the trace of T^n on the sector of electric flux e.
Checks: t_e >= 0; t_e(2) <= t_e(1)^2 (a trace of the square of a nonnegative operator); kappa = kappa0 + kappa_fl.
"""
import math, itertools
from decimal import Decimal, getcontext
getcontext().prec = 80   # the sector traces are differences of nearly equal numbers at small beta
from pathlib import Path
base = Path(__file__).resolve().parent
names = ['none', '01', '01-02', '01-02-03']
def read(box):
    out = []
    for nm in names:
        lines = (base / f'{box}-{nm}.txt').read_text().split('\n')
        rank = int(lines[0].split('rank')[1].split()[0])
        out.append((rank, [(int(a), int(b)) for a, b in (l.split('\t') for l in lines[1:] if l.strip())]))
    return out
E = {1: read('b1222'), 2: read('b2222')}
for n in E:
    for rank, a in E[n]:
        assert sum(c for _, c in a) == 2 ** rank, 'enumerator does not sum to 2^rank'
def Z(n, wt, beta):
    rank, a = E[n][wt]
    b = Decimal(repr(beta))
    return sum(c * (-2 * b * w).exp() for w, c in a) / Decimal(2) ** rank
ks = list(itertools.product((0, 1), repeat=3))
def sectors(n, beta):
    """t_e for |e| = 0, 1, 2, 3"""
    out = []
    for e in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)):
        out.append(sum((-1) ** sum(a * b for a, b in zip(k, e)) * Z(n, sum(k), beta) for k in ks) / 8)
    return out
mult = (1, 3, 3, 1)
def row(beta):
    z1 = [Z(1, w, beta) for w in range(4)]; z2 = [Z(2, w, beta) for w in range(4)]
    t1 = sectors(1, beta); t2 = sectors(2, beta)
    kappa = float(2 * z1[0].ln() - z2[0].ln())
    kappa0 = float(2 * t1[0].ln() - t2[0].ln())
    S1 = sum(m * z1[w] / z1[0] for w, m in zip(range(1, 4), mult[1:]))
    S2 = sum(m * z2[w] / z2[0] for w, m in zip(range(1, 4), mult[1:]))
    kfl = float(Decimal(8).ln() - 2 * (1 + S1).ln() + (1 + S2).ln())
    flux_weight = 1 - t1[0] / z1[0]
    ok_pos = all(t >= 0 for t in t1 + t2)
    ok_sq = all(b <= a * a for a, b in zip(t1, t2))
    assert abs(kappa - kappa0 - kfl) < 1e-12 * max(1, abs(kappa))
    assert abs((7 - S1) - 8 * flux_weight) < Decimal('1e-60')
    return kappa, kappa0, kfl, float(7 - S1), float(flux_weight), ok_pos, ok_sq, t1, t2
print('beta      kappa(1)     kappa0       kappa_fl     sum_k(1-z_k)  flux weight   t_e>=0  t_e(2)<=t_e(1)^2')
for beta in (1e-4, 1e-3, 1e-2, 0.0227838, 0.05, 0.1, 0.2, 0.3, 0.44, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0):
    k, k0, kf, d, fw, a, b, t1, t2 = row(beta)
    print(f'{beta:<9g} {k:<12.6e} {k0:<12.6e} {kf:<12.6e} {d:<13.6e} {fw:<13.6e} {a!s:7} {b!s}')
# the seed crossing kappa(1) = 1/80 by bisection
lo, hi = 1e-3, 0.1
for _ in range(200):
    mid = (lo + hi) / 2
    if row(mid)[0] < 1 / 80: lo = mid
    else: hi = mid
k, k0, kf, d, fw, *_ = row(lo)
y = math.exp(1 / 80) - 1; s_star = (1 - math.sqrt(1 - y * y)) / y
print(f'\nkappa(1) = 1/80 at beta = {lo:.7f}: kappa0 = {k0:.6e}, kappa_fl = {kf:.6e}, sum_k (1 - z_k) = {d:.6e} (allowed {8 * s_star / (1 + s_star):.6f}), flux weight = {fw:.6e} (allowed {s_star / (1 + s_star):.6f})')
print(f'weak coupling: kappa(1) at beta = 5 is {row(5.0)[0]:.6f}; 3 log 2 = {3 * math.log(2):.6f}')
t1 = row(0.0227842)[7]
print('sector weights t_e(1)/Z(1) at the crossing, |e| = 0, 1, 2, 3:', ' '.join(f'{float(t / sum(m * x for m, x in zip(mult, t1))):.3e}' for t in t1))

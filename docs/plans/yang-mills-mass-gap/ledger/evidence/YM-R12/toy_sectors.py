#!/usr/bin/env python3
"""YM-R12: the sector statements checked on a strictly positive, nonnegative-definite transfer matrix with an abelian
symmetry group: the two-dimensional Ising model on a ring of L sites, T(s,s') = exp(K s.s' + (K/2)(E(s) + E(s'))),
E(s) = sum_i s_i s_{i+1}. Gamma = translations Z_L times the global flip Z_2, of order 2L.

Z_g(n) = Tr(g T^n) is the partition function with the boundary condition glued by g. Checked for several K and n:
  (1) t_chi = (1/|Gamma|) sum_g conj(chi(g)) Z_g(n) is real, nonnegative, and sums to Z(n);
  (2) lambda_1^n / Z(n) <= w = (1/|Gamma|) sum_g Z_g(n)/Z(n), hence s_n >= 1/w - 1;
  (3) kappa(n) >= F(min(1/w - 1, 1)) with F(s) = log[(1+s)^2/(1+s^2)];
  (4) kappa(n) <= 2 log(1 + s_triv) - 2 log w with 1 + s_triv = t_trivial / lambda_1^n;
  (5) kappa(n) = kappa_Gamma(n) - 2 log w(n) + log w(2n) and kappa(n) <= kappa_Gamma(n) - 2 log w(n), where
      kappa_Gamma(n) = 2 log t_trivial(n) - log t_trivial(2n) >= 0.
"""
import math, cmath, itertools
L = 6
states = list(itertools.product((1, -1), repeat=L))
index = {s: i for i, s in enumerate(states)}
N = len(states)
def energy(s): return sum(s[i] * s[(i + 1) % L] for i in range(L))
def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]
def trace_perm(perm, m): return sum(m[perm[i]][i] for i in range(N))   # Tr(g M), (g f)(s) = f(g^-1 s)
group = [(a, f) for a in range(L) for f in (0, 1)]
def perm(a, f): return [index[tuple((-1) ** f * s[(i + a) % L] for i in range(L))] for s in states]
F = lambda s: math.log((1 + s) ** 2 / (1 + s * s))
worst = 0.0
for K in (0.2, 0.44, 0.7):
    T = [[math.exp(K * sum(x * y for x, y in zip(s, r)) + 0.5 * K * (energy(s) + energy(r))) for r in states] for s in states]
    v = [1.0] * N                                   # power iteration for lambda_1
    for _ in range(400):
        w = [sum(x * y for x, y in zip(row, v)) for row in T]
        lam = math.sqrt(sum(x * x for x in w) / sum(x * x for x in v)); v = [x / lam for x in w]
    powers = {1: T}
    for n in (2, 3, 4): powers[n] = matmul(powers[n - 1], T)
    powers[6] = matmul(powers[3], powers[3]); powers[8] = matmul(powers[4], powers[4])
    for n in (1, 2, 3, 4):
        Zg = {g: trace_perm(perm(*g), powers[n]) for g in group}
        Z = Zg[(0, 0)]; Z2 = sum(powers[2 * n][i][i] for i in range(N))
        t = {}
        for p in range(L):
            for eps in (1, -1):
                val = sum((cmath.exp(-2j * math.pi * p * a / L) * eps ** f) * Zg[(a, f)] for a, f in group) / len(group)
                assert abs(val.imag) < 1e-9 * Z and val.real > -1e-9 * Z
                t[(p, eps)] = val.real
        assert abs(sum(t.values()) - Z) < 1e-9 * Z
        wbar = sum(Zg.values()) / (len(group) * Z)
        a1 = lam ** n / Z; s = 1 / a1 - 1
        kappa = 2 * math.log(Z) - math.log(Z2)
        s_triv = t[(0, 1)] / lam ** n - 1
        upper = 2 * math.log(1 + s_triv) - 2 * math.log(wbar)
        # exact split: kappa = kappa_Gamma - 2 log w(n) + log w(2n), kappa_Gamma the cost of the invariant sector
        Zg2 = {g: trace_perm(perm(*g), powers[2 * n]) for g in group}
        w2 = sum(Zg2.values()) / (len(group) * Z2)
        kappa_inv = 2 * math.log(wbar * Z) - math.log(w2 * Z2)
        assert kappa_inv > -1e-9 and abs(kappa - (kappa_inv - 2 * math.log(wbar) + math.log(w2))) < 1e-9
        assert kappa <= kappa_inv - 2 * math.log(wbar) + 1e-9
        assert a1 <= wbar * (1 + 1e-9) and s >= (1 / wbar - 1) * (1 - 1e-9)
        assert kappa >= F(min(1 / wbar - 1, 1)) - 1e-9 and kappa <= upper + 1e-9 and s_triv > -1e-9
        worst = max(worst, abs(wbar - t[(0, 1)] / Z))
        print(f'K={K} n={n}: kappa={kappa:.6f}  F(1/w-1)={F(min(1 / wbar - 1, 1)):.6f}  upper={upper:.6f}  s_n={s:.6f}  1/w-1={1 / wbar - 1:.6f}  s_triv={s_triv:.3e}')
print('all checks passed; largest |w - t_trivial/Z| =', worst)

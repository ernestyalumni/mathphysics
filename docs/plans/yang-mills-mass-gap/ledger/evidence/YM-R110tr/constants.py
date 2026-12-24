"""YM-R110tr: the constants of YM-R110t, recomputed by a second program.

1. kappa_infinity(c) = sum over x = pi (m2/c, m3, m4), (m3, m4) not both even, of 2 log((1+e^(-c|x|))/(1-e^(-c|x|)));
   Q_c = -(12/5) log(2 exp(-kappa) - 1); the lower bound -log(Q_c)/c; 3 K Q_c with K = 4 c^2.
2. Propositions 2 and 3: the chain delta <= .502 p, s <= .54 p, 2.031, .46, .2251, and the three sums of Proposition 3.
3. Proposition 9: c_(n+1) = 2 c_n + .58 c_n^2 from c_0 = 1/100, the factor 40, the sum 15.
"""
import math


def kappa_inf(c):
    tot = 0.0
    R = 40.0 / (c * math.pi) + 1.0          # terms with c|x| > c pi + 40 are below 1e-17 of the leading one
    n34 = int(R) + 2
    n2 = int(c * R) + 2
    for m3 in range(-n34, n34 + 1):
        for m4 in range(-n34, n34 + 1):
            if m3 % 2 == 0 and m4 % 2 == 0:
                continue
            for m2 in range(-n2, n2 + 1):
                y = c * math.pi * math.sqrt((m2 / c) ** 2 + m3 * m3 + m4 * m4)
                if y < c * math.pi + 40:
                    e = math.exp(-y)
                    tot += 2 * math.log1p(e) - 2 * math.log1p(-e)
    return tot


print("  c      K   kappa_inf     Q_c         -log(Q_c)/c   3 K Q_c")
for c in (3, 5, 7, 15, 31, 101):
    k = kappa_inf(c)
    Q = -2.4 * math.log(2 * math.exp(-k) - 1) if k > 1e-12 else 4.8 * k
    K = 4 * c * c
    print(f"{c:3d} {K:6d}   {k:.4e}   {Q:.4e}   {-math.log(Q) / c:.4f}       {3 * K * Q:.1e}")

print()
p = 1 / 9
delta = (1 - math.sqrt(2 * math.exp(-p) - 1)) / 2
print(f"Lemma 2 of the text at p = 1/9: delta/p = {delta / p:.4f} (<= .502); s/p = delta/(1-delta)/p = {delta / (1 - delta) / p:.4f} (<= .54)")
k0 = 1 / 19
print(f"Proposition 2: 2 (1 + .54^2 kappa) at kappa = 1/19: {2 * (1 + .54 ** 2 * k0):.4f} (<= 2.031); "
      f".54 * 2.031 * 5/12 = {.54 * 2.031 * 5 / 12:.4f} (<= .46); .54 * 5/12 = {.54 * 5 / 12:.4f} (<= .2251)")
u = 0.1
sg = math.expm1(.54 * 2.031 * 5 / 12 * u) / u
sp = math.expm1(.54 * 5 / 12 * u) / u
Qmax = 12 / 95
a = 2 * sg * (1 + sg * u)          # (L1, L2) -> (infinity, L2) -> (2M, L2): sigma + sigma^2 each, sigma = sg u
b = 2 * sp * (1 + sp * u)          # the same in direction 2 on the circle 2M
cc = (sp / (1 - sp * u) + sg / (1 - sg * u)) / (1 - Qmax)   # (2M_j)^2 -> (4M_j)^2, summed over j with u_(j+1) <= Q u_j
print(f"Proposition 3 with u = 1/10: s^K <= {sg:.4f} u and {sp:.4f} u; three sums {a:.3f} + {b:.3f} + {cc:.3f} = {a + b + cc:.3f} (<= 3)")
k = 0.01
cs = [k]
for _ in range(3):
    cs.append(2 * cs[-1] + .58 * cs[-1] ** 2)
s = .502 / (1 - .502 / 9)
tot = sum(s * x / (1 - s * x) for x in cs) / k / (1 - 40 * k)
print(f"Proposition 9 with kappa = 1/100: costs {', '.join(f'{x:.5f}' for x in cs)}; .58 c_3^2/kappa^2 = {.58 * (cs[-1] / k) ** 2:.1f} (<= 40); "
      f"sum over the four steps and all scales = {tot:.1f} kappa (<= 15)")

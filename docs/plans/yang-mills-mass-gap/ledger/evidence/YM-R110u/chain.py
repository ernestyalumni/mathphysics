"""YM-R110u, Lemma 3: the sum of the numbers epsilon_r along the chain of Proposition 9 (a) of YM-R110t.

The chain starts at the cube (2M)^4 and doubles one side at a time.  At the scale with cost kappa the
four steps have s <= .54 c_n / (1 - .54 c_n), c_0 = kappa, c_{n+1} = 2 c_n + .58 c_n^2 (proof of
Proposition 9), and the next scale has kappa' = 40 kappa^2.  A step contributes
    epsilon = (sqrt(s) + s) (1 + sqrt(1 + s)).
Lemma 3 gives |omega_{(2M)^4}(F) - omega_infinity(F)| <= (exp(sum) - 1) N(F).
"""
import math


def chain_sum(kappa, scales=12):
    total = 0.0
    for _ in range(scales):
        c = kappa
        for _ in range(4):
            s = .54 * c
            s = s / (1 - s)
            total += (math.sqrt(s) + s) * (1 + math.sqrt(1 + s))
            c = 2 * c + .58 * c * c
        kappa = 40 * kappa * kappa
    return total


print(f"{'kappa_i':>10s} {'sum':>12s} {'sum/sqrt(kappa_i)':>18s} {'exp(sum)-1':>12s}")
for kappa in (1e-2, 4e-3, 1e-3, 6.4e-4, 1e-4, 1.6384e-5, 1e-6, 1e-8, 1e-12):
    t = chain_sum(kappa)
    print(f"{kappa:10.4g} {t:12.5g} {t / math.sqrt(kappa):18.3f} {math.expm1(t):12.5g}")

print()
print("the scales kappa_0 = .01, kappa_{i+1} = 40 kappa_i^2:")
kappa = .01
for i in range(7):
    t = chain_sum(kappa)
    print(f"  i = {i}: kappa_i = {kappa:10.4g}, exp(sum) - 1 = {math.expm1(t):10.4g}")
    kappa = 40 * kappa * kappa

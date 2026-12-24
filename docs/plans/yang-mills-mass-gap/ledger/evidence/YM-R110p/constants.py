"""YM-R110p: the constants of Propositions A and B of the note.  Arithmetic only (not registered as a test).

Phi(p) = 2 log(1 + ghat(p)^2), ghat the inverse of g(s) = log((1+s)^2/(1+s^2)) on [0, 1].
"""
import math


def ghat(p):
    q = math.expm1(p)
    return q / (1 + math.sqrt(1 - q * q))


def Phi(p):
    return 2 * math.log1p(ghat(p) ** 2)


print("Phi(p)/p^2 and ghat(p)/p:")
for p in (1e-6, 1e-3, 1 / 19, 1 / 9, .2, .5, math.log(2) - 1e-9):
    print(f"  p = {p:.6f}: Phi/p^2 = {Phi(p) / p ** 2:.4f}, ghat/p = {ghat(p) / p:.4f}")

print("\nProposition A (four dimensions): first round from kappa, later rounds from zeta")
print(f"{'kappa':>9} {'pi/kappa':>9} {'xi/kappa':>9} {'zeta/kappa':>10} {'a_1':>10} {'b_1':>10} {'d_1':>10} {'largest argument':>17} {'Lambda/kappa^2':>15}")
for kappa in (1 / 100, 1 / 150, 1 / 200, 1 / 400, 1e-3, 1e-4, 1e-6):
    k1 = 2 * kappa + Phi(kappa)
    k2 = 2 * k1 + Phi(k1)
    pi = kappa + Phi(kappa) / 2
    xi = k1 + Phi(k1) / 2
    zeta = k2 + Phi(k2) / 2
    d, lam, arg, first = zeta, 0.0, 0.0, None
    for n in range(1, 12):
        g = 2 * d + Phi(d)
        arg = max(arg, 2 * g + Phi(g))
        a, b, d = Phi(d), Phi(g), Phi(2 * g + Phi(g))
        if first is None:
            first = (a, b, d)
        lam += 8.0 ** (1 - n) * (a + b / 2 + d / 4)
    print(f"{kappa:9.2e} {pi / kappa:9.4f} {xi / kappa:9.4f} {zeta / kappa:10.4f} {first[0]:10.3e} {first[1]:10.3e} {first[2]:10.3e}"
          f" {arg:17.4f} {lam / kappa ** 2:15.2f}")
print("  Lambda = sum_{n>=1} 8^(1-n) (a_n + b_n/2 + d_n/4); the rule needs every argument below log 2 = .6931, and .58 p^2 needs 1/9")

print("\nProposition B (two dimensions), t_i = 2^(-ceil(i/2)):")
t = [None] + [2.0 ** -((i + 1) // 2) for i in range(1, 60)]
prod = [1.0] * 61
for i in range(59, 0, -1):
    prod[i] = prod[i + 1] / (1 - t[i])
print("  products prod_{j>=i} 1/(1-t_j), i = 1..6:", " ".join(f"{prod[i]:.4f}" for i in range(1, 7)))
A = sum(prod[i] / 2 ** i for i in range(1, 60))
B = sum(prod[i] * math.log(.536 / t[i]) / 2 ** i for i in range(1, 60))
print(f"  sup of mhat <= m_low + {prod[1]:.3f} (mhat_1 - m_low) + ({A:.3f} log r + {B:.3f})/h")
print("  the dilute condition (r/t_i) .58 kappahat_(i') <= .2 with r kappa = 1/6, kappa = 1/19:")
for i in range(1, 8):
    j = (i + 1) // 2
    r, kap = 19 / 6, 1 / 19
    Q = 2.4 * kap
    print(f"    i = {i}: {(r / t[i]) * .58 * Q ** (2 ** (i - j)) / 2.4:.4f}")

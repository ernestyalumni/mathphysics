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


# ---------------------------------------------------------------- Proposition B' (four dimensions)
LOG2 = math.log(2.0)


def lghat(lp):
    if lp < -30:
        return lp - LOG2
    q = math.expm1(math.exp(lp))
    return math.log(q / (1 + math.sqrt(1 - q * q)))


def lPhi(lp):
    g = lghat(lp)
    return LOG2 + 2 * g if g < -15 else math.log(2 * math.log1p(math.exp(2 * g)))


def ladd(*v):
    m = max(v)
    return m + math.log(sum(math.exp(x - m) for x in v))


def first_round(lk):
    """logs of kappa_1, kappa_2, kappa_3 and of the bounds for pi, xi, zeta, from log kappa (Lemma 3)."""
    l1 = ladd(LOG2 + lk, lPhi(lk))
    l2 = ladd(LOG2 + l1, lPhi(l1))
    l3 = ladd(LOG2 + l2, lPhi(l2))
    pi = ladd(lk, lPhi(lk) - LOG2)
    xi = ladd(l1, lPhi(l1) - LOG2)
    zeta = ladd(l2, lPhi(l2) - LOG2)
    return l1, l2, l3, pi, xi, zeta


def lomega(lk, k):
    """log(4 a_k + 2 b_k + d_k): the costs of the round that starts at the cube of side 2^(k+1) M (Lemma 2)."""
    d = first_round(lk)[5]
    a = b = None
    for _ in range(k):
        g = ladd(LOG2 + d, lPhi(d))
        a, b, d = lPhi(d), lPhi(g), lPhi(ladd(LOG2 + g, lPhi(g)))
    return ladd(math.log(4) + a, LOG2 + b, d)


def lGamma(lk):
    l1, l2, l3, pi, xi, zeta = first_round(lk)
    return ladd(math.log(4) + ladd(pi, lghat(l1)), LOG2 + ladd(xi, lghat(l2)), ladd(zeta, lghat(l3)))


def recursion4(kappa, r, hm1, steps=9):
    """h = 1.  Returns m_low and the list mhat_2, mhat_3, ...; stops when the lower bound is not positive."""
    lq = math.log(40 * kappa)
    lkap = lambda j: 2 ** j * lq - math.log(40)
    k = int(round(math.log2(r))) - 1
    mhat, out = hm1, []
    for i in range(1, steps):
        M = 2 ** i
        j = (i + 1) // 2
        t, ip = 2.0 ** -j, i - j
        lS = -M * mhat
        lom = lomega(lkap(i), k)
        if lS > -30:
            low = math.expm1(8 * math.log1p(math.exp(lS)) - math.exp(lom))
            llow = math.log(low) if low > 0 else None
        else:
            z = 8.0 - math.exp(min(lom - lS, 50.0))
            llow = lS + math.log(z) if z > 0 else None
        if llow is None:
            out.append(None)
            break
        a = int(round(math.log2(r / t)))
        terms = [lghat(lkap(ip))] + [-(n + 1) * math.log(8) - n * LOG2 + lGamma(lkap(ip + n)) for n in range(a)]
        lB = 3 * math.log(r / t) + ladd(*terms)
        lU = lB if lB < -30 else math.log(math.expm1(math.exp(lB)))
        mhat = (lU - llow) / ((1 - t) * M)
        out.append(mhat)
    return -lq, out


print("\nProposition B' (four dimensions): Gamma(kappa)/kappa and the bracket of step 2")
for kappa in (1e-2, 1e-3, 1e-5, 1e-8):
    lk = math.log(kappa)
    print(f"  kappa = {kappa:.0e}: Gamma/kappa = {math.exp(lGamma(lk) - lk):.3f}, (ghat + Gamma/8)/kappa = {math.exp(ladd(lghat(lk), lGamma(lk) - math.log(8)) - lk):.3f},"
          f" omega_hat/(11 zeta)^(r/2) for r = 4, 8, 16: "
          + ", ".join(f"{math.exp(lomega(lk, kk) - (2 ** kk) * (math.log(11) + first_round(lk)[5])):.3f}" for kk in (1, 2, 3)))
print("  the recursion with h = 1 (entries: mhat_i / m_low for i = 2..9; 'fails' = lower bound not positive):")
print(f"  {'kappa':>7} {'r':>3} {'m_low':>7} {'mhat_1/m_low':>12}   mhat_i/m_low")
for kappa in (1e-5, 1e-7):
    for r in (4, 8, 16, 32):
        for f in (1.05, 1.5, 2.5):
            mlow = -math.log(40 * kappa)
            ml, out = recursion4(kappa, r, f * mlow)
            row = " ".join("fails" if v is None else f"{v / ml:6.3f}" for v in out)
            closed = 1 + 12 * (f - 1) + 24.3 * math.log(r) / ml
            print(f"  {kappa:7.0e} {r:3d} {ml:7.3f} {f:12.2f}   {row}   (closed form {closed:.2f}, r/2 = {r // 2})")

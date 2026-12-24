"""YM-R110v, numerical test of Lemma 2 (almost flat implies near flat) for SU(2) with a center twist.
For configurations U in the comb-tree gauge with delta^2 = sum_p |1 - eps_p U_p|^2 and Lam = max side:
  (1) if Lam*delta <= 1/2 (one twist) the flat connection Gam built in the proof has max_l |U_l - Gam_l| <= 3 Lam delta;
  (2) after turning to the standard orientation this maximum is the distance D(U) of the note;
  (3) with both twists Lam*delta > 1/2 for every configuration tried (gradient descent on the action).
usage: python3 lemma2.py [seed]"""
import sys, itertools
import numpy as np
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def mul(a, b):
    a0, a1, a2, a3 = np.moveaxis(a, -1, 0); b0, b1, b2, b3 = np.moveaxis(b, -1, 0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2, a0*b2+a2*b0+a3*b1-a1*b3, a0*b3+a3*b0+a1*b2-a2*b1], -1)
def inv(a): return a * np.array([1., -1, -1, -1])
def unit(a): return a / np.linalg.norm(a, axis=-1, keepdims=True)
ONE, I, J = np.array([1., 0, 0, 0]), np.array([0., 1, 0, 0]), np.array([0., 0, 1, 0])
def signs(L, planes):
    e = {}
    for m, n in itertools.combinations(range(4), 2):
        s = np.ones(L)
        if (m, n) in planes:
            ix = [slice(None)] * 4; ix[m] = L[m] - 1; ix[n] = L[n] - 1; s[tuple(ix)] = -1
        e[m, n] = s
    return e
def plaq(U, m, n):
    return mul(mul(U[m], np.roll(U[n], -1, m)), mul(inv(np.roll(U[m], -1, n)), inv(U[n])))
def delta(U, e): return np.sqrt(sum(((ONE - e[k][..., None] * plaq(U, *k)) ** 2).sum() for k in e))
def tree_gauge(U, L):
    P = np.zeros(tuple(L) + (4,)); P[0, 0, 0, 0] = ONE
    for m in range(4):  # path: direction 0 first, then 1, 2, 3; higher coordinates are zero on the way
        for x in range(1, L[m]):
            a = [slice(None)] * m + [x] + [0] * (3 - m); b = [slice(None)] * m + [x - 1] + [0] * (3 - m)
            P[tuple(a)] = mul(P[tuple(b)], U[m][tuple(b)])
    return [mul(mul(P, U[m]), inv(np.roll(P, -1, m))) for m in range(4)]
def flat(L, G):
    out = []
    for m in range(4):
        u = np.broadcast_to(ONE, tuple(L) + (4,)).copy(); ix = [slice(None)] * 4; ix[m] = L[m] - 1; u[tuple(ix)] = G[m]; out.append(u)
    return out
def near(U, L):
    """the flat connection of the proof"""
    Om = [U[m][tuple(L[m] - 1 if d == m else 0 for d in range(4))] for m in range(4)]
    u = Om[2][1:] / np.linalg.norm(Om[2][1:]); w = Om[3][1:] - (Om[3][1:] @ u) * u; w /= np.linalg.norm(w)
    return [np.sign(Om[0][0]) * ONE, np.sign(Om[1][0]) * ONE, np.r_[0, u], np.r_[0, w]], Om
def dist(U, V): return max(np.sqrt(((a - b) ** 2).sum(-1)).max() for a, b in zip(U, V))
def standard(U, Om):
    """turn so that omega_3 is along e1 and omega_4 in the half plane (e1, e2 > 0)"""
    a = Om[2][1:] / np.linalg.norm(Om[2][1:]); b = Om[3][1:] - (Om[3][1:] @ a) * a; b /= np.linalg.norm(b); R = np.stack([a, b, np.cross(a, b)])
    return [np.concatenate([u[..., :1], u[..., 1:] @ R.T], -1) for u in U]
if __name__ == "__main__":
    worst1 = worst2 = 0
    for L in ([3, 4, 2, 2], [4, 4, 2, 2], [6, 6, 2, 2], [3, 6, 3, 3], [9, 4, 3, 3], [12, 3, 2, 2], [2, 2, 5, 5]):
        Lam = max(L); e = signs(L, {(2, 3)}); X = np.meshgrid(*[np.arange(n) for n in L], indexing="ij")
        for trial in range(200):
            q = rng.normal(size=4); q /= np.linalg.norm(q); s = rng.choice([-1, 1], 2)
            U = flat(L, [s[0] * ONE, s[1] * ONE, mul(mul(q, I), inv(q)), mul(mul(q, J), inv(q))])
            kind = trial % 4
            y = [rng.normal(size=tuple(L) + (3,)) * 0.0 for _ in range(4)]
            if kind == 0: y = [rng.normal(size=tuple(L) + (3,)) for _ in range(4)]
            elif kind == 1:  # one smooth wave
                k = [np.pi * rng.integers(0, 2) / n for n in L]; ph = sum(k[d] * X[d] for d in range(4)) + rng.uniform(0, 6.3)
                y = [np.cos(ph)[..., None] * rng.normal(size=3) for _ in range(4)]
            elif kind == 2:  # constant field
                y = [np.ones(tuple(L) + (3,)) * rng.normal(size=3) for _ in range(4)]
            else:  # one link
                m = rng.integers(4); y[m][tuple(rng.integers(n) for n in L)] = rng.normal(size=3)
            amp = 10 ** rng.uniform(-4, -0.3)
            for _ in range(60):
                W = [unit(mul(np.concatenate([np.ones(v.shape[:-1] + (1,)), amp * v], -1), u)) for v, u in zip(y, U)]
                dl = delta(W, e)
                if Lam * dl <= 0.5: break
                amp /= 1.5
            T = tree_gauge(W, L); assert abs(delta(T, e) - dl) < 1e-9 * (1 + dl) + 1e-12
            G, Om = near(T, L); d = dist(T, flat(L, G)); worst1 = max(worst1, d / (Lam * dl))
            St = standard(T, Om); Dst = min(dist(St, flat(L, [a * ONE, b * ONE, I, J])) for a in (1, -1) for b in (1, -1))
            worst2 = max(worst2, Dst / d)
    print(f"(1) largest max|U-Gam|/(Lam delta) = {worst1:.3f}, bound 3;  (2) D/max|U-Gam| = {worst2:.3f}, expected 1")
    low = []
    for L in ([2, 2, 2, 2], [4, 4, 2, 2], [3, 6, 3, 3]):
        e = signs(L, {(2, 3), (0, 1)}); best = 9e9
        for start in range(3):
            U = [unit(rng.normal(size=tuple(L) + (4,))) for _ in range(4)]
            for it in range(1500):  # cooling: every link is moved to the direction of its staples
                for m in range(4):
                    for par in (0, 1):
                        S = 0
                        for n in range(4):
                            if n == m: continue
                            k = (min(m, n), max(m, n)); s = e[k]
                            up = mul(mul(np.roll(U[n], -1, m), inv(np.roll(U[m], -1, n))), inv(U[n])) * s[..., None]
                            a = np.roll(U[n], 1, n); dn = mul(mul(inv(np.roll(a, -1, m)), inv(np.roll(U[m], 1, n))), a) * np.roll(s, 1, n)[..., None]
                            S = S + up + dn
                        mask = (sum(np.meshgrid(*[np.arange(x) for x in L], indexing="ij")) % 2 == par)[..., None]
                        U[m] = np.where(mask, unit(0.5 * U[m] + inv(S)), U[m])
            best = min(best, delta(U, e))
        low.append((L, max(L) * best, best ** 2 / 2))
    print("(3) both twists, after cooling:", "; ".join(f"{L}: Lam*delta = {a:.2f}, action {b:.2f}" for L, a, b in low), " (bound .5)")

# Exploratory surrogate (not evidence): naive mean field for central pins V_l = v_l s_l on the hypercube.
import numpy as np, itertools, sys
def Afun(k):
    k = np.maximum(np.asarray(k, dtype=float), 1e-9)
    h = 0.5 * k
    t1 = h.copy(); t2 = 0.5 * h * h
    i1 = t1.copy(); i2 = t2.copy()
    for j in range(1, 120):
        t1 = t1 * h * h / (j * (j + 1.0)); t2 = t2 * h * h / (j * (j + 2.0))
        i1 += t1; i2 += t2
    return i2 / i1
# links: same order as hyper_gap.rs
ids = {}; nl = 0
for mu in range(4):
    for x in range(16):
        if not (x >> mu) & 1:
            ids[(x, mu)] = nl; nl += 1
plaq = []
for mu in range(4):
    for nu in range(mu + 1, 4):
        for x in range(16):
            if not (x >> mu) & 1 and not (x >> nu) & 1:
                plaq.append(((ids[(x, mu)], 1), (ids[(x | 1 << mu, nu)], 1), (ids[(x | 1 << nu, mu)], -1), (ids[(x, nu)], -1)))
P = len(plaq)
def surrogate(beta, v, s):
    """v: magnitudes (32), s: signs (32). Returns (R_mf, vector, A)."""
    f = np.array([np.prod([s[l] for l, _ in p]) for p in plaq])
    A = np.full(nl, 0.5)
    for it in range(200):
        h = v.copy()
        for ip, p in enumerate(plaq):
            for i, (l, _) in enumerate(p):
                h[l] += f[ip] * np.prod([A[m] for j, (m, _) in enumerate(p) if j != i])
        An = Afun(beta * np.abs(h))
        if np.max(np.abs(An - A)) < 1e-10: A = An; break
        A = 0.5 * A + 0.5 * An
    kap = beta * np.abs(h)
    Q = np.diag(kap / A)
    for ip, p in enumerate(plaq):
        for i, (l, sl) in enumerate(p):
            for j, (m, sm) in enumerate(p):
                if i != j:
                    rest = np.prod([A[n] for k, (n, _) in enumerate(p) if k != i and k != j])
                    Q[l, m] += beta * f[ip] * sl * sm * rest
    d = np.sqrt(np.diag(Q))
    w, U = np.linalg.eigh(Q / np.outer(d, d))
    return w[0], U[:, 0] / d, A, f
if __name__ == "__main__":
    beta = float(sys.argv[1])
    # orientation classes: frustrate the planes in a set E of pairs
    pairs = [(mu, nu) for mu in range(4) for nu in range(mu + 1, 4)]
    seen = {}
    for mask in range(64):
        E = [pairs[i] for i in range(6) if mask >> i & 1]
        # canonical form under permutations of directions
        key = min(tuple(sorted(tuple(sorted((pm[a], pm[b]))) for a, b in E)) for pm in itertools.permutations(range(4)))
        if key in seen: continue
        seen[key] = mask
        # signs with flux -1 on planes in E: s_(x,mu) = prod over nu<mu... solve by brute force over gauge: use formula s = (-1)^(sum_{(mu,nu) in E, nu<mu} x_nu) for link (x,mu)
        s = np.ones(nl)
        for (x, mu), l in ids.items():
            e = sum((x >> nu) & 1 for (a, b) in E for nu in [a if b == mu else (None)] if nu is not None)
            s[l] = -1.0 if e % 2 else 1.0
        fl = np.array([np.prod([s[l] for l, _ in p]) for p in plaq])
        ok = all((fl[ip] == -1) == ((pairs[ip // 4]) in E) for ip in range(P))
        for vmag in (2.0, 2.5, 3.0):
            r, vec, A, f = surrogate(beta, np.full(nl, vmag), s)
            print(f"E={E} flux ok={ok} v={vmag}: R_mf={r:.4f}  A range {A.min():.3f}..{A.max():.3f}")

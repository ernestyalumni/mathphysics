"""YM-R110x, section 9: the boxes of the seed on R^4 as sectors of one theory on one cube.

G' = SU(2)^16 x| Z_2^4 acts on C^16 x C^2 (dimension 32): 16 copies c in Z_2^4, S_i flips c_i.
Checks, with explicit 32 x 32 matrices:
 1. every S_a with a != 0 has trace zero, and the generators act transitively on the copies;
 2. for random fields in the sectors (S_1,S_2,S_3,S_4) and (1,S_2,S_3,S_4) of the cube of side l the action
    16 sum_p price(g_p) of G' equals the Wilson action sum (1 - tr/2) of the SU(2) field on the torus (2l)^4,
    respectively of the two SU(2) fields on two tori (l; 2l, 2l, 2l);
 3. the same after a random gauge transformation with values in G' (not only in its identity component).
"""
import itertools
import numpy as np

np.seterr(all="ignore")        # matmul of numpy with Apple's Accelerate raises false floating point flags;
rng = np.random.default_rng(20261224)   # instead, every plaquette matrix is tested to be finite
C = list(itertools.product(range(2), repeat=4)); IDX = {c: i for i, c in enumerate(C)}

def shift(a):
    m = np.zeros((16, 16))
    for c in C: m[IDX[tuple((x + y) % 2 for x, y in zip(c, a))], IDX[c]] = 1
    return np.kron(m, np.eye(2)).astype(complex)

def su2(n):
    q = rng.normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
    a, b = q[:, 0] + 1j * q[:, 3], q[:, 2] + 1j * q[:, 1]
    return np.stack([np.stack([a, b], -1), np.stack([-b.conj(), a.conj()], -1)], -2)

S = {a: shift(a) for a in C}
print("largest |trace| of a nontrivial shift:", max(abs(np.trace(S[a])) for a in C if any(a)))
print("copies reached from copy 0:", len({int(np.argmax(np.abs(S[a][:, 0]))) // 2 for a in C}))

def block(u):                                   # 16 matrices of SU(2) -> 32 x 32
    m = np.zeros((32, 32), complex)
    for i in range(16): m[2*i:2*i+2, 2*i:2*i+2] = u[i]
    return m

def step(x, mu, l): return tuple((v + 1) % l if i == mu else v for i, v in enumerate(x))

def group_action(g, l):
    s, worst = 0.0, 0.0
    for x in itertools.product(range(l), repeat=4):
        for mu, nu in itertools.combinations(range(4), 2):
            p = g[x, mu] @ g[step(x, mu, l), nu] @ g[step(x, nu, l), mu].conj().T @ g[x, nu].conj().T
            assert np.isfinite(p).all() and np.abs(p @ p.conj().T - np.eye(32)).max() < 1e-12
            s += 1 - np.trace(p).real / 32
            off = p.copy()
            for i in range(16): off[2*i:2*i+2, 2*i:2*i+2] = 0
            worst = max(worst, np.abs(off).max())
    return s, worst

def cover_action(u, l, h):                      # h[mu] = 1: the holonomy in direction mu is S_mu
    side = [2 * l if k else l for k in h]
    comps = list(itertools.product(*[(0,) if k else (0, 1) for k in h]))
    total = 0.0
    for comp in comps:
        def W(X, mu):
            x = tuple(v % l for v in X)
            c = tuple(v // l if k else e for v, k, e in zip(X, h, comp))
            return u[x, mu][IDX[c]]
        up = lambda X, mu: tuple((v + 1) % side[i] if i == mu else v for i, v in enumerate(X))
        for X in itertools.product(*[range(n) for n in side]):
            for mu, nu in itertools.combinations(range(4), 2):
                p = W(X, mu) @ W(up(X, mu), nu) @ W(up(X, nu), mu).conj().T @ W(X, nu).conj().T
                total += 1 - np.trace(p).real / 2
    return total, len(comps), side

for l in (1, 2):
    for name, h in (("(S_1,S_2,S_3,S_4)", (1, 1, 1, 1)), ("(1,S_2,S_3,S_4)", (0, 1, 1, 1))):
        u = {(x, mu): su2(16) for x in itertools.product(range(l), repeat=4) for mu in range(4)}
        g = {}
        for (x, mu), v in u.items():
            e = tuple(int(i == mu) for i in range(4))
            g[x, mu] = block(v) @ (S[e] if h[mu] and x[mu] == l - 1 else np.eye(32))
        a, off = group_action(g, l)
        b, n, side = cover_action(u, l, h)
        k = {x: block(su2(16)) @ S[C[rng.integers(16)]] for x in itertools.product(range(l), repeat=4)}
        t = {(x, mu): k[x] @ m @ k[step(x, mu, l)].conj().T for (x, mu), m in g.items()}
        a2, off2 = group_action(t, l)
        print(f"l = {l}, holonomies {name}: {n} torus/tori with sides {side}: 16 x action of G' {16*a:.10f}, "
              f"Wilson action on the cover {b:.10f}, difference {16*a-b:.1e}, after a gauge transformation {16*a2-b:.1e}, "
              f"largest entry outside the blocks {max(off, off2):.1e}")

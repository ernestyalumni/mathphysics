"""Exact checks of the sector identity of YM-R110x on finite groups.

Part 1. The group of the note: 36 copies, shifts S1 (order 6) and T2 (T2^6 = q2),
        twist elements q1..q4 on C^4. Traces of all 576 component representatives,
        commutators, and the twists on the covering tori.
Part 2. A finite model by full enumeration: K = Q8 instead of SU(2), two copies,
        base torus 1 x 1, all pairs of group elements, explicit matrices.
Part 3. The same with K = {1,-1} on the base torus 2 x 1 (counts the flat fields).
"""
import itertools, math
import numpy as np

I2 = np.eye(2, dtype=complex)
qi = np.array([[1j, 0], [0, -1j]])
qj = np.array([[0, 1], [-1, 0]], dtype=complex)
qk = qi @ qj
Q8 = [s * m for s in (1, -1) for m in (I2, qi, qj, qk)]
dag = lambda a: np.conj(np.swapaxes(a, -1, -2))
kron = np.kron


def part1():
    n = 6
    N = n * n
    q = {1: kron(qi, I2), 2: kron(qj, I2), 3: kron(I2, qi), 4: kron(I2, qj)}
    one = np.eye(4, dtype=complex)
    idx = lambda a, b: (a % n) * n + (b % n)

    def block(fun):
        m = np.zeros((4 * N, 4 * N), dtype=complex)
        for a in range(n):
            for b in range(n):
                (a2, b2), v = fun(a, b)
                i, j = idx(a2, b2), idx(a, b)
                m[4 * i:4 * i + 4, 4 * j:4 * j + 4] = v
        return m

    S1 = block(lambda a, b: ((a + 1, b), one))
    S2 = block(lambda a, b: ((a, b + 1), one))
    T2 = block(lambda a, b: ((a, b + 1), q[2] if b == n - 1 else one))
    D = {m: block(lambda a, b, m=m: ((a, b), q[m])) for m in q}
    P = np.linalg.matrix_power

    def diag_signs(m):
        """Return the 36 signs if m is a diagonal sign matrix (in the identity component)."""
        out = []
        for c in range(N):
            b = m[4 * c:4 * c + 4, 4 * c:4 * c + 4]
            s = b[0, 0].real
            if abs(abs(s) - 1) > 1e-12 or np.abs(b - s * one).max() > 1e-12:
                return None
            out.append(int(round(s)))
        off = m - np.diag(np.repeat(out, 4)).astype(complex)
        return out if np.abs(off).max() < 1e-12 else None

    comm = lambda a, b: a @ b @ dag(a) @ dag(b)
    print("Part 1: 36 copies, matrices on C^36 x C^4 (the factor C^2 of SU(2) left out)")
    gens = {"S1": S1, "T2": T2, "q1": D[1], "q3": D[3], "q4": D[4]}
    for (a, x), (b, y) in itertools.combinations(gens.items(), 2):
        s = diag_signs(comm(x, y))
        assert s is not None, (a, b)
        print(f"  [{a},{b}] lies in {{1,-1}}^36, number of -1: {s.count(-1)}")
    assert np.abs(P(T2, 6) - D[2]).max() < 1e-12
    print("  T2^6 = q2 exactly; S1^6 = 1:", np.abs(P(S1, 6) - np.eye(4 * N)).max() < 1e-12)
    # traces of all component representatives, with arbitrary SU(2) elements the trace is
    # sum_c tr(u_c) tr(q block): zero as soon as every diagonal 4x4 block has trace zero
    worst = 0
    count = 0
    pw = {(a, d): P(S1, a) @ P(T2, d) for a in range(6) for d in range(12)}
    for (a, d), m in pw.items():
        for b, e, f in itertools.product(range(2), repeat=3):
            g = m @ P(D[1], b) @ P(D[3], e) @ P(D[4], f)
            t = max(abs(np.trace(g[4 * c:4 * c + 4, 4 * c:4 * c + 4])) for c in range(N))
            count += 1
            if (a, d, b, e, f) != (0, 0, 0, 0, 0):
                worst = max(worst, t)
    print(f"  {count} component representatives; largest |block trace| over the nontrivial ones: {worst:.1e}")

    def twist(g1, g2, n1, n2, copies):
        """Holonomies along the covering torus: P1 = g1^n1, P2 = g2^n2 restricted to a copy."""
        c = comm(P(g1, n1), P(g2, n2))
        s = diag_signs(c)
        return None if s is None else sorted(set(s))

    print("  twist of the plane (1,2) on the covering torus:")
    print("    D (6l,6l), holonomies (S1, T2)        :", twist(S1, T2, 6, 6, 1))
    print("    2 x B (3l,6l), holonomies (S1^2, T2)   :", twist(S1 @ S1, T2, 3, 6, 2))
    print("    2 x B (3l,6l), holonomies (S1^2 q1, T2):", twist(S1 @ S1 @ D[1], T2, 3, 6, 2))
    print("    direct product, D, (S1 q1, S2 q2)      :", twist(S1 @ D[1], S2 @ D[2], 6, 6, 1))
    print("    direct product, 2 x B, (S1^2 q1, S2 q2):", twist(S1 @ S1 @ D[1], S2 @ D[2], 3, 6, 2))
    print("  twist of the plane (3,4):", sorted(set(diag_signs(comm(D[3], D[4])))),
          " planes (i,j), i = 1,2, j = 3,4, holonomies along the long sides:",
          sorted({x for g, k in ((S1, 6), (S1 @ S1 @ D[1], 3), (T2, 6)) for h in (D[3], D[4])
                  for x in diag_signs(comm(P(g, k), h))}))


def cover_Z(K, trK, beta, orbit_shape, sign, ncopies):
    """K-theory on the 1 x m or m x 1 torus with m sites, twist sign on one plaquette.
    Normalized sum, weight exp(-(beta/ncopies)(1 - eps Re tr/dim)) per plaquette."""
    m1, m2 = orbit_shape
    m = m1 * m2
    KK = np.array(K)
    d = KK.shape[-1]
    tot = 0.0
    sites = [(a, b) for a in range(m1) for b in range(m2)]
    ind = {s: i for i, s in enumerate(sites)}
    n = len(K)
    for conf in itertools.product(range(n), repeat=2 * m):
        act = 0.0
        for (a, b), i in ind.items():
            x = KK[conf[2 * i]]
            y = KK[conf[2 * ind[((a + 1) % m1, b)] + 1]]
            z = KK[conf[2 * ind[(a, (b + 1) % m2)]]]
            w = KK[conf[2 * i + 1]]
            eps = sign if i == 0 else 1
            act += 1 - eps * np.trace(x @ y @ dag(z) @ dag(w)).real / d
        tot += math.exp(-beta / ncopies * act)
    return tot / n ** (2 * m)


def group(K, twisted):
    """Two copies, shift T with T^2 = q2 (twisted) or T^2 = 1; q1, q2 on C^2."""
    d = K[0].shape[0]
    one = np.eye(d)
    comps = {}
    els, lab = [], []
    q1, q2 = qi, qj
    for s in range(2):                       # power of the shift
        for a in range(2):                   # power of q1
            for b in range(2):               # power of q2
                base = np.linalg.matrix_power(q1, a) @ np.linalg.matrix_power(q2, b)
                for k0 in K:
                    for k1 in K:
                        g = np.zeros((4 * d, 4 * d), dtype=complex)
                        ks = (k0, k1)
                        for c in range(2):
                            t = (c + s) % 2
                            h = base
                            if s == 1 and c == 1 and twisted:
                                h = q2 @ base
                            g[2 * d * t:2 * d * t + 2 * d, 2 * d * c:2 * d * c + 2 * d] = kron(ks[c], h)
                        els.append(g)
                        lab.append((s, a, b))
    return np.array(els), lab


def qpart(lab, twisted):
    return lab


def part2(beta=3.7):
    print("Part 2: K = Q8, two copies, base torus 1 x 1, beta =", beta)
    for twisted in (True, False):
        G, lab = group(Q8, twisted)
        n = len(G)
        dim = G.shape[-1]
        key = {tuple(np.round(g, 6).ravel().view(float).tolist()) for g in G}
        assert len(key) == n
        names = sorted(set(lab))
        num = {nm: i for i, nm in enumerate(names)}
        L = np.array([num[x] for x in lab])
        table = np.zeros((8, 8))
        Gd = dag(G)
        closed = True
        for i in range(n):
            pl = G[i] @ G @ Gd[i] @ Gd
            price = 1 - np.trace(pl, axis1=1, axis2=2).real / dim
            np.add.at(table[L[i]], L, np.exp(-beta * price))
        table /= n * n
        # prediction
        K = Q8
        pred = np.zeros((8, 8))
        z2 = {(shape, sg): cover_Z(K, None, beta, shape, sg, 2) for shape in ((1, 2), (2, 1)) for sg in (1, -1)}
        z1 = {sg: cover_Z(K, None, beta, (1, 1), sg, 2) for sg in (1, -1)}
        rep = {}
        for g, x in zip(G, lab):
            rep.setdefault(x, g)       # k0 = k1 = 1 comes first
        def sgn(m):
            """signs of a matrix that is diagonal with entries +-1 on each copy"""
            d = m.shape[0] // 2
            return [int(round(np.trace(m[c * d:c * d + d, c * d:c * d + d]).real / d)) for c in range(2)]
        for x in names:
            for y in names:
                A, B = rep[x], rep[y]
                s1, s2 = x[0], y[0]
                com = lambda a, b: a @ b @ dag(a) @ dag(b)
                if s1 == 0 and s2 == 0:
                    v = 1.0
                    for sg in sgn(com(A, B)):
                        v *= z1[sg]
                else:
                    # sublattice of the cover: generators e1^2, e2 etc.
                    if s1 == 1 and s2 == 0:
                        w, shape = com(A @ A, B), (2, 1)
                    elif s1 == 0 and s2 == 1:
                        w, shape = com(A, B @ B), (1, 2)
                    else:
                        w, shape = None, None
                    if w is None:
                        # lattice generated by (1,1) and (0,2): sheared torus with two sites
                        w = com(A @ B, B @ B)
                        v = shear_Z(K, beta, sgn(w)[0], 2)
                    else:
                        assert sgn(w)[0] == sgn(w)[1]
                        v = z2[(shape, sgn(w)[0])]
                pred[num[x], num[y]] = v / 64
        print(f"  shift with square {'q2' if twisted else '1 '}: |G| = {n}, largest relative difference "
              f"between enumeration and prediction over all 64 sectors: {np.abs(table / pred - 1).max():.1e}")
        x, y = (0, 1, 0), (1, 0, 0)
        print(f"    sectors (q1, T) and (1, T): Z = {table[num[x], num[y]] * 64:.6f}, {table[num[(0,0,0)], num[y]] * 64:.6f};"
              f" cover 1 x 2 with and without twist: {z2[((1, 2), -1)]:.6f}, {z2[((1, 2), 1)]:.6f}")


def shear_Z(K, beta, sign, ncopies):
    """Torus with two sites 0,1 where both steps e1 and e2 exchange the sites."""
    KK = np.array(K); d = KK.shape[-1]; n = len(K)
    tot = 0.0
    for conf in itertools.product(range(n), repeat=4):   # x0,x1 (dir 1), y0,y1 (dir 2)
        x = [KK[conf[0]], KK[conf[1]]]; y = [KK[conf[2]], KK[conf[3]]]
        act = 0.0
        for i in range(2):
            j = 1 - i
            eps = sign if i == 0 else 1
            act += 1 - eps * np.trace(x[i] @ y[j] @ dag(x[j]) @ dag(y[i])).real / d
        tot += math.exp(-beta / ncopies * act)
    return tot / n ** 4


def part3(beta=2.3):
    print("Part 3: K = {1,-1}, two copies, base torus 2 x 1, beta =", beta)
    K = [np.array([[1.0 + 0j]]), np.array([[-1.0 + 0j]])]
    G, lab = group(K, True)
    n = len(G); dim = G.shape[-1]
    names = sorted(set(lab)); num = {x: i for i, x in enumerate(names)}
    L = np.array([num[x] for x in lab])
    # multiplication table of elements for speed
    code = {tuple(np.round(g, 6).ravel().view(float).tolist()): i for i, g in enumerate(G)}
    look = lambda m: code[tuple((np.round(m, 6) + 0.0).ravel().view(float).tolist())]
    mul = np.array([[look(a @ b) for b in G] for a in G])
    inv = np.array([look(dag(a)) for a in G])
    price = np.array([1 - np.trace(g).real / dim for g in G])
    e = look(np.eye(dim, dtype=complex))
    # links: x0, x1 in direction 1 (sites 0,1), y0, y1 in direction 2 (period 1)
    # plaquette at i: x_i y_j x_i^-1 y_i^-1 with j the other site
    r = np.arange(n)
    res = {}
    defect = 0.0
    for x0 in range(n):
        for x1 in range(n):
            # y0, y1 arrays
            Y0, Y1 = np.meshgrid(r, r, indexing="ij")
            p0 = mul[mul[mul[x0, Y1], inv[x0]], inv[Y0]]
            p1 = mul[mul[mul[x1, Y0], inv[x1]], inv[Y1]]
            w = np.exp(-beta * (price[p0] + price[p1]))
            flat = (L[p0] == L[e]) & (L[p1] == L[e])
            defect += w[~flat].sum()
            h1 = L[mul[x0, x1]]
            for h2 in range(8):
                res[(h1, h2)] = res.get((h1, h2), 0.0) + w[flat & (L[Y0] == h2)].sum()
    res = {k: v / n ** 4 for k, v in res.items()}
    Z = {}
    for h1, h2 in res:
        Z[(names[h1], names[h2])] = res[(h1, h2)] * 8 ** 4 / 8 ** 1   # |Gamma|^(4 links) / |Gamma|^(V-1)
    a = Z[((0, 0, 0), (1, 0, 0))]; b = Z[((0, 1, 0), (1, 0, 0))]
    # cover: 2 x 2 torus of K = Z2, with and without twist
    za, zb = cover_Z(K, None, beta, (2, 2), 1, 2), cover_Z(K, None, beta, (2, 2), -1, 2)
    print(f"  sectors (1,T), (q1,T): {a:.10f}, {b:.10f}; cover 2 x 2 without and with twist: {za:.10f}, {zb:.10f}")
    print(f"  weight of configurations with a defect plaquette: {defect / n ** 4:.6f} of {defect / n ** 4 + sum(res.values()):.6f}")


part1()
part2()
part3()

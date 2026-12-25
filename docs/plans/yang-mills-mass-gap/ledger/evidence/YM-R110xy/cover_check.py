"""Exact check of the group law of PairGroup.lean and of the twist of the covers, for C = Z_k x Z_k.
A label is (s, p1, p2, t3, t4); p1, p2 are 0/1 arrays on C.  Phi(1,x) Phi(1,y) = Phi(sign om(x,y), xy)."""
import itertools, random, sys
import numpy as np
def run(k, rng):
    C = [(a, b) for a in range(k) for b in range(k)]
    sh = lambda p, s: np.roll(p, s, axis=(0, 1))                       # (p shifted)(a) = p(a - s)
    class L:
        def __init__(z, s, p1, p2, t3, t4): z.s, z.p1, z.p2, z.t3, z.t4 = (s[0] % k, s[1] % k), p1 % 2, p2 % 2, t3 % 2, t4 % 2
    mul = lambda x, y: L((x.s[0]+y.s[0], x.s[1]+y.s[1]), x.p1+sh(y.p1, x.s), x.p2+sh(y.p2, x.s), x.t3+y.t3, x.t4+y.t4)
    eq = lambda x, y: x.s == y.s and (x.p1 == y.p1).all() and (x.p2 == y.p2).all() and (x.t3, x.t4) == (y.t3, y.t4)
    om = lambda x, y: (x.t4*y.t3 + x.p1*sh(y.p2, x.s)) % 2              # function of the copy
    # element = (label, sign function eps); (eps,x)(del,y) = (eps + shifted del + om, xy)
    M = lambda a, b: ((a[0] + sh(b[0], a[1].s) + om(a[1], b[1])) % 2, mul(a[1], b[1]))
    z = np.zeros((k, k), int); one = L((0, 0), z, z, 0, 0)
    rnd = lambda: L((rng.randrange(k), rng.randrange(k)), rng_arr(), rng_arr(), rng.randrange(2), rng.randrange(2))
    rng_arr = lambda: np.array([[rng.randrange(2) for _ in range(k)] for _ in range(k)])
    for _ in range(200):                                               # associativity with signs = the cocycle identity
        a, b, c = [(rng_arr(), rnd()) for _ in range(3)]
        l, r = M(M(a, b), c), M(a, M(b, c)); assert (l[0] == r[0]).all() and eq(l[1], r[1])
    def pw(g, n):
        r = (z, one)
        for _ in range(n): r = M(r, g)
        return r
    res = {}
    A1 = np.zeros((k, k), int); A1[0, :] = 1; A1[1, :] = 1             # two columns c1 = 0, 1
    A2 = np.zeros((k, k), int); A2[:, 0] = 1                           # the row c2 = 0
    q3, q4 = (z, L((0, 0), z, z, 1, 0)), (z, L((0, 0), z, z, 0, 1))
    def twist(g1, n1, g2, n2):
        h = [g1, g2, q3, q4]; n = [n1, n2, 1, 1]
        assert all(eq(M(h[i], h[j])[1], M(h[j], h[i])[1]) for i in range(4) for j in range(4)), "components do not commute"
        c = [pw(h[i], n[i]) for i in range(4)]; assert all(x[1].s == (0, 0) for x in c)
        return {(i+1, j+1): (M(c[i], c[j])[0] + M(c[j], c[i])[0]) % 2 for i in range(4) for j in range(i+1, 4)}
    S2, T = (z, L((2, 0), z, z, 0, 0)), (z, L((0, 1), z, z, 0, 0))
    S2R, TR = (z, L((2, 0), A1, z, 0, 0)), (z, L((0, 1), z, A2, 0, 0))
    want = lambda t, b: all((v == (1 if p == (3, 4) or (b and p == (1, 2)) else 0)).all() for p, v in t.items())
    res["(S^2, T, q3, q4): two covers in class a"] = want(twist(S2, k//2, T, k), False)
    res["(S^2 R1, T R2, q3, q4): two covers in class b"] = want(twist(S2R, k//2, TR, k), True)
    return res
rng = random.Random(1); ok = True
for k in (4, 6, 8, 10, 12, 14):
    for n, v in run(k, rng).items(): ok &= v; print("k = %2d  %s  %s" % (k, "holds" if v else "FAILS", n))
sys.exit(0 if ok else 1)

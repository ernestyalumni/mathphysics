def bloch(ctx):
    D = ctx.D
    L = ctx.L
    K = ctx.K
    w = ctx.w
    mul = ctx.mul
    NMAX = 5
    N = (1, 6, 4, 2)
    E = (0, 6, 6, 6)
    TS = ((0, 1), (0, 1), (2,), (3,))
    lcm96 = L // (24 * D)
    assert lcm96 * 24 * D == L

    # b[n][s] = L**n * B_{n,s}
    b = [[dict(w[s]) for s in range(4)]]
    SB = []   # SB[k][s] = D * S b[k][s]
    A = []    # A[k][s][t] = sum_i w_t[i] * SB[k][s][i]  (scaled)

    def dot(wt, vec):
        if len(wt) > len(vec):
            return sum(vec.get(i, 0) * c for i, c in wt.items())
        return sum(wt.get(i, 0) * c for i, c in vec.items())

    for n in range(1, NMAX + 1):
        k0 = n - 1
        row = [mul(b[k0][s]) for s in range(4)]
        SB.append(row)
        arow = []
        for s in range(4):
            d = {}
            for t in TS[s]:
                d[t] = dot(w[t], row[s])
            arow.append(d)
        A.append(arow)

        new = []
        for s in range(4):
            num = {i: 12 * v for i, v in SB[n - 1][s].items()}
            for j in range(1, n):
                k = n - 1 - j
                for t in TS[s]:
                    a = A[k][s][t]       # input vector index s
                    if a == 0:
                        continue
                    col = b[j][t]        # column indexed by t, not s
                    f = (12 // N[t]) * a
                    for i, val in col.items():
                        num[i] = num.get(i, 0) - val * f
            out = {}
            for i, x in num.items():
                if x == 0:
                    continue
                if K[i] <= 6:
                    continue         # B update never assigns faces or state 0
                den = K[i] - E[s]
                assert den > 0
                q, r = divmod(lcm96 * x, den)
                assert r == 0
                if q:
                    out[i] = q
            for i in out:
                assert K[i] > 6
            new.append(out)
        b.append(new)

    # explicit checks
    for n in range(1, NMAX + 1):
        for s in range(4):
            for i in b[n][s]:
                assert K[i] > 6 and i != 0
                assert i not in ctx.face

    res = []
    for n in range(NMAX + 1):
        for s in range(4):
            res.append({i: D * v for i, v in b[n][s].items() if v})
    return res


def vacuum(ctx):
    D = ctx.D
    L = ctx.L
    K = ctx.K
    w = ctx.w
    mul = ctx.mul
    NMAX = 5
    fac = L // (2 * D)          # = 12 * lcm(1..96)
    assert fac * 2 * D == L

    v = [{0: 1}]                # v[n] = L**n * v_n
    SV = []                     # SV[k] = D * S v[k]
    Ah = []                     # Ah[k] = SV[k][0]  (N_0 = 1)
    for n in range(1, NMAX + 1):
        sv = mul(v[n - 1])
        SV.append(sv)
        Ah.append(sv.get(0, 0))
        num = dict(sv)
        for j in range(1, n):
            a = Ah[n - 1 - j]
            if a == 0:
                continue
            for i, val in v[j].items():
                num[i] = num.get(i, 0) - val * a
        out = {}
        for i, x in num.items():
            if i == 0 or x == 0:
                continue            # project out only state 0; faces kept
            assert K[i] > 0
            q, r = divmod(fac * x, K[i])
            assert r == 0
            if q:
                out[i] = q
        assert 0 not in out
        v.append(out)

    res = []
    for n in range(NMAX + 1):
        vn = v[n]
        res.append({i: D * x for i, x in vn.items() if x})
        for s in (1, 2, 3):
            acc = {}
            for f in range(6):
                c = w[s].get(ctx.face[f], 0)
                if c == 0:
                    continue
                part = mul(vn, f)
                for i, x in part.items():
                    acc[i] = acc.get(i, 0) + c * x
            res.append({i: x for i, x in acc.items() if x})
    return res

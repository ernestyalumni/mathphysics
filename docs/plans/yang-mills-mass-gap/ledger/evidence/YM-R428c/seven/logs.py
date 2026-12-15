def logpair(ctx):
    D = ctx.D
    L = ctx.L
    K = ctx.K
    mul = ctx.mul
    face = ctx.face
    c = L // D
    DEN = 44928  # lcm(1152, 1404, 1872)
    D2 = D * D

    def axpy(acc, vec, k):
        if k == 0:
            return
        get = acc.get
        for i, x in vec.items():
            nv = get(i, 0) + k * x
            if nv:
                acc[i] = nv
            else:
                acc.pop(i, None)

    def kmul(v):
        out = {}
        for i, x in v.items():
            k = K[i]
            if k:
                out[i] = k * x
        return out

    def bsum(us):
        # sum over adjacent f<g of M_f M_g v, given us[g] = M_g v
        B = {}
        for f in range(6):
            for g in range(f + 1, 6):
                if f // 2 != g // 2:
                    axpy(B, mul(us[g], f), 1)
        return B

    def num_parts(v):
        # Returns (Num, sqf) with g2 v = Num / (DEN * D^2), sqf[f] = M_f^2 v
        u = [mul(v, f) for f in range(6)]
        sqf = [mul(u[f], f) for f in range(6)]
        sq = {}
        for f in range(6):
            axpy(sq, sqf[f], 1)
        B = bsum(u)
        w = [kmul(x) for x in u]
        Q = {}
        for g in range(6):
            for f in range(6):
                if f // 2 != g // 2:
                    axpy(Q, mul(w[g], f), 1)
        Kv = kmul(v)
        uk = [mul(Kv, f) for f in range(6)]
        BK = bsum(uk)
        KB = kmul(B)
        X = {}
        axpy(X, B, 1)
        axpy(X, Q, 1)
        axpy(X, BK, -1)
        axpy(X, KB, -1)
        Num = {}
        axpy(Num, sq, -39)
        axpy(Num, v, 39 * 6 * D2)
        axpy(Num, X, 32)
        axpy(Num, B, -24)
        return Num, sqf

    def recurrence(seed, h=None):
        Ys = [{i: D * x for i, x in seed.items() if x}]
        for n in range(1, 6):
            prev = Ys[n - 1]
            cur = {}
            k, r = divmod(c, 12 * n)
            if r:
                raise ValueError("inexact division")
            Mp = mul(prev)
            if h is None:
                axpy(cur, Mp, k)
            else:
                axpy(cur, mul(prev, h), 2 * k)
                axpy(cur, Mp, -k)
            if n >= 2:
                v = Ys[n - 2]
                Num, sqf = num_parts(v)
                if h is not None:
                    N2 = {}
                    axpy(N2, Num, -1)
                    axpy(N2, sqf[h], -78)
                    axpy(N2, v, 78 * D2)
                    Num = N2
                k2, r2 = divmod(2 * c * c, DEN * n)
                if r2:
                    raise ValueError("inexact division")
                axpy(cur, Num, k2)
            Ys.append(cur)
        return Ys

    # uncorrected
    unc_runs = [recurrence(ctx.w[s]) for s in range(4)]
    uncorrected = [None] * 24
    for n in range(6):
        for s in range(4):
            uncorrected[4 * n + s] = dict(unc_runs[s][n])

    # corrected
    need = {}
    for s in range(1, 4):
        for f in range(6):
            if ctx.w[s].get(face[f], 0):
                need[f] = True
    face_runs = {f: recurrence({face[f]: 1}, f ^ 1) for f in need}

    corrected = [None] * 24
    for n in range(6):
        corrected[4 * n] = dict(unc_runs[0][n])
        for s in range(1, 4):
            acc = {}
            for f in range(6):
                coef = ctx.w[s].get(face[f], 0)
                if coef:
                    axpy(acc, face_runs[f][n], coef)
            corrected[4 * n + s] = acc

    return uncorrected, corrected

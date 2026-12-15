import sys
from operator import mul

N = 48
NS = 64
NB = 192
NA = 384


def sid(x, y, z):
    return (x % 4) + 4 * (y % 4) + 16 * (z % 4)


tail = [0] * NA
head = [0] * NA
tg = [0] * NA
for s in range(NS):
    co = (s % 4, (s // 4) % 4, s // 16)
    for ax in range(3):
        bond = 3 * s + ax
        nb = list(co)
        nb[ax] = (nb[ax] + 1) % 4
        s2 = sid(*nb)
        tag = (1 << ax) if co[ax] == 3 else 0
        tail[2 * bond] = s
        head[2 * bond] = s2
        tail[2 * bond + 1] = s2
        head[2 * bond + 1] = s
        tg[2 * bond] = tag
        tg[2 * bond + 1] = tag

out_arcs = [[] for _ in range(NS)]
for a in range(NA):
    out_arcs[tail[a]].append(a)
succ = [[b for b in out_arcs[head[a]] if b != (a ^ 1)] for a in range(NA)]
assert all(len(x) == 5 for x in succ)


def rowstates(a0):
    cur = [[0] * 8 for _ in range(NA)]
    cur[a0][0] = 1
    res = [cur]
    for _ in range(N):
        new = [[0] * 8 for _ in range(NA)]
        for b in range(NA):
            vb = cur[b]
            if not any(vb):
                continue
            for c in succ[b]:
                nc = new[c]
                s = tg[c]
                for x in range(8):
                    v = vb[x]
                    if v:
                        nc[x ^ s] += v
        res.append(new)
        cur = new
    return res


oa = out_arcs[0]
assert len(oa) == 6
D = {}
rows = {}
for a in oa + [1]:
    st = rowstates(a)
    if a in oa:
        D[a] = [[0] * 8] + [list(st[i][a]) for i in range(1, N + 1)]
    if a in (0, 1):
        rows[a] = st

# c_j = 2 tr W^j with trace via translation invariance (64 translates of 6 arcs)
cj = [[0] * 8 for _ in range(N + 1)]
for j in range(1, N + 1):
    for t in range(8):
        cj[j][t] = 128 * sum(D[a][j][t] for a in oa)
for j in range(1, N + 1, 2):
    assert not any(cj[j])

Zl = [[0] * 8 for _ in range(N + 1)]
Zl[0][0] = 1
for n in range(1, N + 1):
    acc = [0] * 8
    for j in range(1, n + 1):
        cc = cj[j]
        zz = Zl[n - j]
        for x in range(8):
            if cc[x]:
                for y in range(8):
                    if zz[y]:
                        acc[x ^ y] += cc[x] * zz[y]
    for t in range(8):
        q, r = divmod(acc[t], n)
        assert r == 0
        Zl[n][t] = q
for n in range(1, N + 1, 2):
    assert not any(Zl[n])

Zt = [[Zl[n][t] for n in range(N + 1)] for t in range(8)]


def pack(lst, B):
    w = B // 8
    return int.from_bytes(b''.join(c.to_bytes(w, 'little') for c in lst), 'little')


def unpack(x, B):
    w = B // 8
    x &= (1 << (B * (N + 1))) - 1
    by = x.to_bytes((N + 1) * w, 'little')
    return [int.from_bytes(by[i * w:(i + 1) * w], 'little') for i in range(N + 1)]


def packs(S, B):
    return [pack(S[t], B) if any(S[t]) else 0 for t in range(8)]


def gmul(pa, pb, B):
    o = [0] * 8
    for x in range(8):
        if pa[x]:
            ax_ = pa[x]
            for y in range(8):
                if pb[y]:
                    o[x ^ y] += ax_ * pb[y]
    return o


def unpacks(p, B):
    return [unpack(p[t], B) for t in range(8)]


# U per axis
U = []
for ax in range(3):
    af = [a for a in oa if (a >> 1) % 3 == ax and (a & 1) == 0]
    ab = [a for a in oa if (a >> 1) % 3 == ax and (a & 1) == 1]
    assert len(af) == 1 and len(ab) == 1
    af = af[0]
    ab = ab[0]
    U.append([[2 * (D[af][j][t] + D[ab][j][t]) for j in range(N + 1)] for t in range(8)])
for j in range(N + 1):
    for t in range(8):
        assert 64 * sum(U[ax][t][j] for ax in range(3)) == cj[j][t]

BS = 320
BL = 1024
pZ = packs(Zt, BL)
pU = [packs(U[ax], BS) for ax in range(3)]
Ix = unpacks(gmul(pZ, packs(U[0], BL), BL), BL)
UU = [unpacks(gmul(pU[0], pU[ax], BS), BS) for ax in range(3)]

# packed rows from arcs 0 and 1
pk = {}
for a in (0, 1):
    st = rows[a]
    pk[a] = []
    for b in range(NA):
        lst = []
        for t in range(8):
            lst.append(pack([0] + [st[i][b][t] for i in range(1, N + 1)], BS))
        pk[a].append(lst)

Hd = []
for d in range(NB):
    acc = [0] * 8
    for a in (0, 1):
        for b in (2 * d, 2 * d + 1):
            A = pk[a][b]
            Bo = pk[a ^ 1][b ^ 1]
            s = tg[a] ^ tg[b]
            Bs = [0] * 8
            for x in range(8):
                Bs[x ^ s] = Bo[x]
            for x in range(8):
                if A[x]:
                    for y in range(8):
                        if Bs[y]:
                            acc[x ^ y] += A[x] * Bs[y]
    Td = unpacks(acc, BS)
    ax = d % 3
    Q = [[UU[ax][t][i] + 2 * Td[t][i] for i in range(N + 1)] for t in range(8)]
    Hd.append(unpacks(gmul(pZ, packs(Q, BL), BL), BL))

# Euler identity check: sum_d H_{e0,d} = (n-1) I_e0
for n in range(N + 1):
    for t in range(8):
        assert sum(Hd[d][t][n] for d in range(NB)) == (n - 1) * Ix[t][n]

E = list(range(4, N + 1, 2))
Hall = {}
H0 = {}
for n in E:
    v = []
    for d in range(NB):
        for t in range(8):
            v.append(Hd[d][t][n])
    Hall[n] = v
    H0[n] = [Hd[d][0][n] for d in range(NB)]
Iv = {n: [Ix[t][n] for t in range(8)] for n in range(N + 1)}
Zv = {n: Zl[n] for n in range(N + 1)}
Hee = {n: [Hd[0][t][n] for t in range(8)] for n in E}

lines = []
for n in range(0, N + 1, 2):
    lines.append('degree %d %s' % (n, ' '.join(map(str, Zv[n]))))
for n in E:
    for m in E:
        T = sum(map(mul, Zv[n], Zv[m]))
        T0 = Zv[n][0] * Zv[m][0]
        L = 192 * sum(map(mul, Iv[n], Iv[m]))
        L0 = 192 * Iv[n][0] * Iv[m][0]
        J = 192 * (sum(map(mul, Hall[n], Hall[m]))
                   + sum(map(mul, Hee[n], Iv[m]))
                   + sum(map(mul, Iv[n], Hee[m])))
        J0 = 192 * (sum(map(mul, H0[n], H0[m]))
                    + Hee[n][0] * Iv[m][0]
                    + Iv[n][0] * Hee[m][0])
        lines.append('pair %d %d %d %d %d %d %d %d' % (n, m, T, L, J, T0, L0, J0))
sys.stdout.write('\n'.join(lines) + '\n')

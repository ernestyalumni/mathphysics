import sys, struct, math, importlib.util, copy
from fractions import Fraction


def lcm(a, b):
    return a // math.gcd(a, b) * b


def main():
    gpath, rpath, tpath, mpath = sys.argv[1:5]
    D = 420 ** 4
    U = 10 ** 18
    L = 10 ** 60
    out = []

    # ---------- part 1: eigenvalue rows ----------
    A2 = [[0, 0], [0, 0]]
    B2 = [[0, 0], [0, 0]]
    pos = {76: 0, 77: 1}
    with open(tpath) as f:
        for line in f:
            p = line.split()
            if len(p) < 7:
                continue
            d, J, i, j, g, k, s = [int(x) for x in p[:7]]
            if d != 20 or J != 5 or i > j or i not in pos or j not in pos:
                continue
            pi, pj = pos[i], pos[j]
            A2[pi][pj] = A2[pj][pi] = D * k - s
            B2[pi][pj] = B2[pj][pi] = D * g
    spec = importlib.util.spec_from_file_location("ext_solver", mpath)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for n in (18, 24, 30, 36, 42, 48, 60):
        mod.N = 10 ** n
        mod._cache.clear()
        r1 = mod.solve_kth(copy.deepcopy(A2), copy.deepcopy(B2), 1)
        r2 = mod.solve_kth(copy.deepcopy(A2), copy.deepcopy(B2), 2)
        Am = copy.deepcopy(A2)
        Am[0][1] = 0
        Am[1][0] = 0
        mod._cache.clear()
        m1 = mod.solve_kth(copy.deepcopy(Am), copy.deepcopy(B2), 1)
        m2 = mod.solve_kth(copy.deepcopy(Am), copy.deepcopy(B2), 2)
        out.append(" ".join(str(int(x)) for x in
                            (n, r1[0], r1[1], r2[0], r2[1], m1[0], m1[1], m2[0], m2[1])))

    # ---------- graph ----------
    with open(gpath, "rb") as f:
        data = f.read()
    N = struct.unpack_from("<Q", data, 0)[0]
    words = struct.unpack_from("<%dQ" % N, data, 8)
    off = 8 + 8 * N
    rest = memoryview(data)[off:]
    rest = rest[:len(rest) - (len(rest) % 16)]

    kmap = [-1] * N
    kw = []       # kept words
    kdeg = []
    kK = []
    kmx = []
    klab = []
    for idx, W in enumerate(words):
        labs = [(W >> (4 * e)) & 15 for e in range(12)]
        n = sum(labs)
        if n <= 20:
            kmap[idx] = len(kw)
            kw.append(W)
            kdeg.append(n)
            kK.append(sum(l * (l + 2) for l in labs) // 2)
            kmx.append(max(labs))
            klab.append(labs)
    nk = len(kw)
    wordidx = {W: i for i, W in enumerate(kw)}
    allword = {}
    for idx, W in enumerate(words):
        allword[W] = idx

    edges = []
    dens = set()
    for src, dst, num, den in struct.iter_unpack("<IIiI", rest):
        if src >= N or dst >= N:
            continue
        cs = kmap[src]
        cd = kmap[dst]
        if cs < 0 or cd < 0 or num == 0:
            continue
        edges.append((cs, cd, num, den))
        dens.add(den)
    Dm = D
    for den in dens:
        Dm = lcm(Dm, den)
    cols = [[] for _ in range(nk)]
    for cs, cd, num, den in edges:
        cols[cs].append((cd, num * (Dm // den)))
    del edges

    # ---------- metric ----------
    fact = [1] * 80
    for i in range(1, 80):
        fact[i] = fact[i - 1] * i
    R0 = (fact[10] * fact[6] ** 3) ** 8
    ed = []
    for v in range(8):
        ed.append([4 * a + ((v >> ((a + 1) % 3)) & 1) + 2 * ((v >> ((a + 2) % 3)) & 1)
                   for a in range(3)])
    fracs = []
    Lc = R0
    for labs in klab:
        num = 1
        for l in labs:
            num *= (l + 1)
        den = 1
        ok = True
        for v in range(8):
            A, B, C = labs[ed[v][0]], labs[ed[v][1]], labs[ed[v][2]]
            h = (A + B + C) // 2
            if h - A < 0 or h - B < 0 or h - C < 0:
                ok = False
                break
            den *= fact[h + 1] * fact[h - A] * fact[h - B] * fact[h - C]
        if not ok:
            fracs.append(None)
            continue
        fr = Fraction(num, den)
        fracs.append(fr)
        Lc = lcm(Lc, fr.denominator)
    R = [0 if fr is None else fr.numerator * (Lc // fr.denominator) for fr in fracs]

    # ---------- cyclic permutation ----------
    perm = [-1] * nk
    for i in range(nk):
        labs = klab[i]
        nw = 0
        for e in range(12):
            k, j = divmod(e, 4)
            ne = 4 * ((k + 1) % 3) + j
            nw |= labs[e] << (4 * ne)
        perm[i] = wordidx.get(nw, -1)
    perm2 = [(perm[perm[i]] if perm[i] >= 0 else -1) for i in range(nk)]

    # ---------- faces ----------
    faces = []
    for f in range(6):
        a = f // 2
        bv = f % 2
        es = set()
        for v in range(8):
            if ((v >> a) & 1) == bv:
                for a2 in range(3):
                    if a2 != a:
                        es.add(ed[v][a2])
        W = 0
        for e in es:
            W |= 1 << (4 * e)
        faces.append(wordidx.get(W, -1))

    classes = [[] for _ in range(16)]
    for i in range(nk):
        classes[kmx[i]].append(i)

    Icache = {}

    def getI(d):
        if d not in Icache:
            Icache[d] = [i for i in range(nk) if kK[i] >= 9 and kdeg[i] <= d]
        return Icache[d]

    def forms(x, y):
        rx = rk = rs = 0
        for i, xi in enumerate(x):
            if xi:
                t = R[i] * xi
                tx = t * xi
                rx += tx
                rk += kK[i] * tx
                rs += t * y[i]
        return rx, rk, rs

    # ---------- cases ----------
    with open(rpath) as f:
        lines = f.read().splitlines()
    for line in lines:
        p = line.split()
        if len(p) < 8 or p[3] != "E":
            continue
        a, b, d = int(p[0]), int(p[1]), int(p[2])
        m = int(p[7])
        ys = [int(x) for x in p[8:8 + m]]
        I = getI(d)
        w = (1, 1, -1, -1, 0, 0)
        v = [0] * nk
        for fi, wc in zip(faces, w):
            if fi >= 0:
                v[fi] += U * wc
        for ii, yy in zip(I, ys):
            v[ii] -= yy
        X0 = [0] * nk
        X1 = [0] * nk
        X2 = [0] * nk
        Y0 = [0] * nk
        Y1 = [0] * nk
        Y2 = [0] * nk
        den2 = 2 * b * Dm
        for J in range(1, 6):
            cls = (0, 1) if J == 1 else (J,)
            for k in cls:
                for i in classes[k]:
                    val = v[i]
                    if val == 0:
                        continue
                    for X, Y, t in ((X0, Y0, i), (X1, Y1, perm[i]), (X2, Y2, perm2[i])):
                        if t < 0:
                            continue
                        X[t] += val
                        for dst, s in cols[t]:
                            Y[dst] += s * val
            xA = [p_ + q_ + r_ for p_, q_, r_ in zip(X0, X1, X2)]
            yA = [p_ + q_ + r_ for p_, q_, r_ in zip(Y0, Y1, Y2)]
            xu = [3 * p_ - s_ for p_, s_ in zip(X0, xA)]
            yu = [3 * p_ - s_ for p_, s_ in zip(Y0, yA)]
            rxv, rkv, rsv = forms(X0, Y0)
            rxu, rku, rsu = forms(xu, yu)
            rxA, _, _ = forms(xA, yA)
            ev = Fraction(rkv * den2 - a * rsv, den2 * rxv) if rxv else Fraction(0)
            eu = Fraction(rku * den2 - a * rsu, den2 * rxu) if rxu else Fraction(0)
            g = Fraction(rxA, 9 * rxv) if rxv else Fraction(0)
            delta = abs(ev - eu)
            out.append(" ".join(str(x) for x in (
                d, a, b, J,
                math.floor(L * ev), math.floor(L * eu), math.floor(L * g),
                math.ceil(L * delta),
                int(delta == 0), int(delta <= 120 * g),
                int(delta < Fraction(1, 10 ** 23)))))

    sys.stdout.write("\n".join(out) + "\n")


main()

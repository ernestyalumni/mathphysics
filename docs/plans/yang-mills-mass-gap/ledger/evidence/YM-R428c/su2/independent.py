import sys, re

def fail(m):
    sys.stderr.write("REJECT: " + str(m) + "\n")
    sys.exit(1)

def parse(path, nrows):
    with open(path, 'rb') as f:
        data = f.read(40_000_000)
    if len(data) >= 40_000_000:
        fail(path + " too large")
    text = data.decode('ascii')
    lines = text.split('\n')
    if lines and lines[-1] == '':
        lines.pop()
    if len(lines) != nrows:
        fail("%s: expected %d rows, got %d" % (path, nrows, len(lines)))
    rows = []
    for i, ln in enumerate(lines):
        t = ln.split()
        if len(t) != 26:
            fail("%s line %d: need 26 columns" % (path, i + 1))
        r = []
        for x in t:
            if not re.fullmatch(r'[0-9]{1,20}', x):
                fail("%s line %d: bad token" % (path, i + 1))
            v = int(x)
            if v >= 1 << 64:
                fail("%s line %d: exceeds 64 bits" % (path, i + 1))
            r.append(v)
        rows.append(r)
    return rows

def rank(vs):
    basis = {}
    for v in vs:
        while v:
            h = v.bit_length()
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return len(basis)

def main():
    if len(sys.argv) != 4:
        fail("usage: independent.py electric.txt supports.txt faces.txt")
    # geometry
    src = {}; dst = {}
    for v in range(8):
        for a in range(3):
            L = 3 * v + a
            src[L] = v
            dst[L] = v ^ (1 << a)
    if sorted(src) != list(range(24)) or any(src[L] == dst[L] for L in src):
        fail("geometry")
    inc = [0] * 8
    for L in range(24):
        inc[src[L]] |= 1 << L
        inc[dst[L]] |= 1 << L
    if any(bin(m).count('1') != 6 for m in inc):
        fail("vertex incidence")
    pairs = {}
    for L in range(24):
        k = frozenset((src[L], dst[L]))
        pairs[k] = pairs.get(k, 0) + 1
    if len(pairs) != 12 or set(pairs.values()) != {2}:
        fail("parallel bonds")
    seam1 = [0] * 3; seam0 = [0] * 3
    for L in range(24):
        a = L % 3
        if (src[L] >> a) & 1:
            seam1[a] |= 1 << L
        else:
            seam0[a] |= 1 << L
    if any(bin(m).count('1') != 4 for m in seam1 + seam0):
        fail("seam sizes")
    # spanning tree basis of cycle space
    P = {0: 0}
    order = [0]
    tree = set()
    for u in order:
        for L in range(24):
            for (s, t) in ((src[L], dst[L]), (dst[L], src[L])):
                if s == u and t not in P:
                    P[t] = P[u] ^ (1 << L)
                    tree.add(L)
                    order.append(t)
    if len(P) != 8 or len(tree) != 7:
        fail("tree")
    cyc = []
    for L in range(24):
        if L not in tree:
            m = (1 << L) ^ P[src[L]] ^ P[dst[L]]
            if any(bin(m & inc[v]).count('1') % 2 for v in range(8)):
                fail("cycle not even")
            cyc.append(m)
    if len(cyc) != 17 or rank(cyc) != 17:
        fail("cycle basis")
    mult = {0: 1, 2: 1, 4: 2, 6: 5}
    h = [[0] * 25 for _ in range(8)]
    sup = [[0] * 25 for _ in range(8)]
    cur = 0
    nad = 0
    for i in range(1 << 17):
        if i:
            cur ^= cyc[(i & -i).bit_length() - 1]
        w = 1
        for v in range(8):
            d = (cur & inc[v]).bit_count()
            w *= mult.get(d, 0)
            if not w:
                break
        if not w:
            fail("odd degree in cycle space")
        f = 0
        for a in range(3):
            p1 = (cur & seam1[a]).bit_count() & 1
            p0 = (cur & seam0[a]).bit_count() & 1
            if p1 != p0:
                fail("opposite seams disagree")
            f |= p1 << a
        k = cur.bit_count()
        h[f][k] += w
        sup[f][k] += 1
        nad += 1
    # magnetic
    pl = []
    for v in range(8):
        for a in range(3):
            for b in range(a + 1, 3):
                ls = [3 * v + a, 3 * (v ^ (1 << a)) + b, 3 * (v ^ (1 << b)) + a, 3 * v + b]
                if len(set(ls)) != 4:
                    fail("plaquette")
                m = 0
                for L in ls:
                    m ^= 1 << L
                pl.append(m)
    if len(pl) != 24 or len(set(pl)) != 24:
        fail("plaquette count")
    rk = rank(pl)
    S = 32
    D = {0: 1}
    for m in pl:
        N = dict(D)
        for b, p in D.items():
            k = b ^ m
            N[k] = N.get(k, 0) + (p << S)
        D = N
    if rk != 14 or len(D) != 1 << 14:
        fail("magnetic rank")
    mask32 = (1 << S) - 1
    faces = []
    for b in sorted(D):
        p = D[b]
        co = [(p >> (S * k)) & mask32 for k in range(25)]
        if p >> (S * 25):
            fail("overflow")
        if sum(co) != 1024:
            fail("preimage count")
        for a in range(3):
            if (b & seam1[a]).bit_count() & 1 or (b & seam0[a]).bit_count() & 1:
                fail("boundary not center neutral")
        faces.append([b] + co)
    # compare with files
    E = parse(sys.argv[1], 8)
    Sp = parse(sys.argv[2], 8)
    F = parse(sys.argv[3], len(faces))
    for f in range(8):
        if E[f] != [f] + h[f]:
            fail("electric mismatch flux %d" % f)
        if Sp[f] != [f] + sup[f]:
            fail("supports mismatch flux %d" % f)
    for i in range(len(faces)):
        if F[i] != faces[i]:
            fail("faces mismatch row %d" % i)
    # report
    print("OK all files match independent computation")
    print("admissible supports:", nad, "per flux:", [sum(sup[f]) for f in range(8)])
    print("weighted totals per flux:", [sum(h[f]) for f in range(8)])
    print("size-4 per flux:", [h[f][4] for f in range(8)], "size-2:", [h[f][2] for f in range(8)])
    print("size-24 neutral:", h[0][24], "5^8 =", 5 ** 8, "size-22 flux1:", h[1][22])
    print("boundaries:", len(D), "rank:", rk, "preimages each: 1024")
    cp = faces[0][1:]
    assert faces[0][0] == 0
    print("closed-face polynomial coefficients (size: count):",
          " ".join("%d:%d" % (k, c) for k, c in enumerate(cp) if c))
    print("closed-face constant:", cp[0], "odd-size sum:", sum(cp[1::2]), "size-4:", cp[4])

try:
    main()
except SystemExit:
    raise
except BaseException as e:
    sys.stderr.write("REJECT: %r\n" % (e,))
    sys.exit(1)

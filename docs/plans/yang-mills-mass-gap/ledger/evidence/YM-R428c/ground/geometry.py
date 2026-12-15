from itertools import product

def run(L):
    def vid(x, y, z):
        return ((x % L) * L + (y % L)) * L + (z % L)

    def color(x, y, z):
        return (x + y + z) % 2  # 0 = black, 1 = white

    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    edge_set = set()
    for x, y, z in product(range(L), repeat=3):
        for d in dirs:
            a = vid(x, y, z)
            b = vid(x + d[0], y + d[1], z + d[2])
            edge_set.add((a, b) if a < b else (b, a))
    edges = sorted(edge_set)
    eid = {e: i for i, e in enumerate(edges)}
    E = len(edges)

    def edge(p, q):
        a = vid(*p)
        b = vid(*q)
        return eid[(a, b) if a < b else (b, a)]

    # colors/degree checks
    deg = [0] * (L ** 3)
    coords = {}
    for x, y, z in product(range(L), repeat=3):
        coords[vid(x, y, z)] = (x, y, z)
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
        assert color(*coords[a]) != color(*coords[b])
    assert all(d == 6 for d in deg)

    face_set = set()
    for x, y, z in product(range(L), repeat=3):
        for i in range(3):
            for j in range(i + 1, 3):
                p0 = (x, y, z)
                p1 = (x + dirs[i][0], y + dirs[i][1], z + dirs[i][2])
                p2 = (p1[0] + dirs[j][0], p1[1] + dirs[j][1], p1[2] + dirs[j][2])
                p3 = (x + dirs[j][0], y + dirs[j][1], z + dirs[j][2])
                face_set.add(frozenset((edge(p0, p1), edge(p1, p2),
                                        edge(p2, p3), edge(p3, p0))))
    faces = sorted(face_set, key=lambda f: sorted(f))
    F = len(faces)

    inc = [[] for _ in range(E)]
    for fi, f in enumerate(faces):
        for e in f:
            inc[e].append(fi)
    bs = [len(l) for l in inc]
    bmin, bmax = min(bs), max(bs)

    pairs = set()
    nb = [set() for _ in range(F)]
    for l in inc:
        for i in range(len(l)):
            for j in range(i + 1, len(l)):
                a, b = l[i], l[j]
                pairs.add((a, b) if a < b else (b, a))
                nb[a].add(b)
                nb[b].add(a)
    A = len(pairs)
    ns = [len(s) for s in nb]
    nmin, nmax = min(ns), max(ns)

    # R: black endpoint becomes white endpoint under unit positive shift
    R = 0
    for a, b in edges:
        ca, cb = coords[a], coords[b]
        black = a if color(*ca) == 0 else b
        white = b if black == a else a
        for d in dirs:
            bx, by, bz = coords[black]
            wx, wy, wz = coords[white]
            nbk = (bx + d[0], by + d[1], bz + d[2])
            nwh = (wx + d[0], wy + d[1], wz + d[2])
            # Check that the translated black endpoint is white.
            if color(*nbk) == 1 and color(*nwh) == 0:
                R += 1

    sigs = set()
    for a, b in pairs:
        s = faces[a] ^ faces[b]
        assert len(s) == 6
        sigs.add(s)
    P = len(sigs)

    return (L, E, F, A, bmin, bmax, nmin, nmax, R, P)

for L in (4, 6, 8, 12):
    r = run(L)
    print("grid", *r)

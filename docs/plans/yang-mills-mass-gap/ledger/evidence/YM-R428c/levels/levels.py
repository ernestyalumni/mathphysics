"""K5c3. Sparse trial discovery, exact Schur residual tests and sector order."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import fsum, lcm
from pathlib import Path
import sys

SOURCE = Path(__file__).resolve().parents[1]/"floors"
sys.path.insert(0, str(SOURCE))
from cubeio import Cube, D, SECTORS, check, labels
from floors import C
from orbit import edge_actions

CUTS = (12, 16, 20)
SECT = ("G", "A", "E", "T")
Z, U, R = 10**14, 10**18, 10**30


def ceiling(q):
    return -(-q.numerator//q.denominator)


def read_floors():
    data = SOURCE/"certified.txt"
    h = sha256(data.read_bytes()).hexdigest()
    check(f"{h}  certified.txt" in (SOURCE/"portable.sha256").read_text().splitlines(),
          "K5c2 summary pin")
    out = {}
    for line in data.read_text().splitlines():
        a, b, E, g, d, n, m = map(int, line.split())
        if E == 9:
            check(n > 0 and m > 0 and g > 6*d, "positive Q witness")
            out[F(a, b)] = F(g, d)
    check(list(out) == C, "coupling list")
    return out


def moved(l, action):
    return sum(a << (4*e) for a, e in zip(l, action))


def signed_maps(G):
    values = {w: i for i, w in enumerate(G.w)}
    table = {}
    for action in edge_actions():
        p = tuple(G.faces.index(values[moved(labels(G.w[j]), action)]) for j in G.faces)
        for name, w in SECTORS.items():
            pw = tuple(w[j] for j in p)
            if pw == w:
                sign = 1
            elif pw == tuple(-a for a in w):
                sign = -1
            else:
                continue
            table.setdefault(name, []).append((action, sign))
    check({s: len(t) for s, t in table.items()} == {"A": 48, "E": 16, "T": 16},
          "signed stabilizers")
    groups = {}
    for name, maps in table.items():
        blocks, assigned = [], set()
        for i, word in enumerate(G.w):
            if i in assigned or G.degree[i] > 20 or G.K[i] < 9:
                continue
            targets = set()
            l = labels(word)
            for action, sign in maps:
                targets.add((values[moved(l, action)], sign))
            indices = {j for j, sign in targets}
            check(not assigned.intersection(indices) and i == min(indices), "orbit")
            check(all(G.K[i] == G.K[j] and G.R[i] == G.R[j] and G.degree[i] == G.degree[j]
                      for j in indices), "stabilizer labels")
            assigned.update(indices)
            if len(targets) == len(indices):
                blocks.append(sorted(targets))
            else:
                check(len(targets) == 2*len(indices), "sign conflict")
        groups[name] = blocks
    return groups


def charts(G):
    groups = signed_maps(G)
    for d in CUTS:
        I = [i for i in range(G.n) if G.degree[i] <= d and G.K[i] >= 9]
        loc = {i: a for a, i in enumerate(I)}
        maps = {tag: [[(loc[j], sign) for j, sign in block] for block in vec
                      if block[0][0] in loc] for tag, vec in groups.items()}
        maps["G"] = maps["A"]
        yield d, I, maps


def branch(tag):
    return "A" if tag == "G" else tag


def iterate(c, tag, H, col):
    import numpy as np
    from scipy.optimize import brentq
    from scipy.sparse import eye
    from scipy.sparse.linalg import cg

    n = len(col)
    unit = eye(n, format="csr")
    N = sum(t*t for t in SECTORS[branch(tag)])
    pole = 1.5*c*c if tag in ("G", "A") else 0.0

    def step(z, vector=False):
        A = H-z*unit
        Y, status = cg(A, col, rtol=3e-14, atol=0, maxiter=800)
        check(status == 0 and np.all(np.isfinite(Y)), ("solve", z, status))
        return Y if vector else 6.-z+pole/z-np.dot(col, Y)/N

    lo, hi = (-6*c, -1e-9) if tag == "G" else (1., 6.)
    probe = brentq(step, lo, hi, xtol=2e-15, rtol=1e-15)
    t = round(probe*Z)
    return t, step(t/Z, True)


def discover(G, floors):
    import numpy as np
    from scipy.sparse import diags

    root, S = G.orthogonal_matrix()
    with open("trials.txt", "x") as f:
        for d, I, maps in charts(G):
            K = diags([G.K[i] for i in I], dtype=float)
            M = S[I, :][:, I]/2
            faces = S[I, :][:, list(G.faces)]/2
            print("cut", d, len(I), "packed", {s: len(v) for s, v in maps.items()}, flush=True)
            for c, gamma in floors.items():
                H = K-float(c)*M
                for tag in SECT:
                    col = -float(c)*(faces @ np.asarray(SECTORS[branch(tag)]))
                    t, Y = iterate(float(c), tag, H, col)
                    val = Y/root[I]
                    compact = [round(U*fsum(sign*val[i] for i, sign in block)/len(block))
                               for block in maps[tag]]
                    print(c.numerator, c.denominator, d, tag, t, len(compact), *compact, file=f)
                print(d, c, "done", flush=True)


def unpack(G, floors, src):
    with open(src) as f, open("expanded.txt", "x") as dest:
        for d, I, maps in charts(G):
            for c, gamma in floors.items():
                for tag in SECT:
                    a, b, ds, sect, test, n, *vec = next(f).split()
                    t = int(test)
                    check((int(a), int(b), int(ds), sect, int(n), len(vec)) ==
                          (c.numerator, c.denominator, d, tag, len(maps[tag]), len(maps[tag])),
                          "compressed input")
                    full = [0]*len(I)
                    for block, value in zip(maps[tag], vec):
                        for i, sign in block:
                            full[i] = sign*int(value)
                    print(a, b, d, tag, t, gamma.numerator, gamma.denominator,
                          len(I), *full, file=dest)
        check(not f.read().strip(), "end of trials")


def probe(G, weights, den, c, d, tag, gamma, t, I, vec):
    a, b = c.numerator, c.denominator
    z = F(t, Z)
    bounds = (-6*c, F(0)) if tag == "G" else (F(1), F(6))
    check(bounds[0] <= z <= bounds[1] < gamma and z, "trial point")
    mark = G.mark(branch(tag))
    N = sum(x*x for x in mark.values())
    Y = {i: v for i, v in zip(I, vec) if v}
    scale = 2*b*D*Z*U
    C0 = {i: -a*Z*U*v for i, v in G.scaled(mark).items() if G.K[i] >= 9}
    residual = dict(C0)
    for i, v in Y.items():
        residual[i] = residual.get(i, 0)-2*b*D*(G.K[i]*Z-t)*v
    for i, v in G.scaled(Y).items():
        if G.K[i] >= 9:
            residual[i] = residual.get(i, 0)+a*Z*v
    norm_in, norm_out, cross = 0, 0, 0
    grouped = defaultdict(int)
    for i, v in residual.items():
        check(G.K[i] >= 9 and G.degree[i] <= d+4, "residual support")
        value = weights[i]*v*v
        if G.degree[i] <= d:
            norm_in += value
        else:
            norm_out += value
        grouped[G.K[i]-33 if G.degree[i] > 20 else 0] += value
        if i in Y:
            cross += weights[i]*Y[i]*(C0.get(i, 0)+v)
    B0 = F(norm_in, den*scale**2)
    B1 = F(norm_out, den*scale**2)
    e0 = (B0+B1)/(N*(gamma-z))
    e1 = sum(v/(gamma-z+k) for k, v in grouped.items())/(N*den*scale**2)
    pole = 3*c*c/(2*z) if tag in ("A", "G") else F(0)
    approx = 6-z+pole-F(cross, den*U*scale*N)
    lo = max(bounds[0], z+min(0, approx-e1))
    hi = min(bounds[1], z+max(0, approx))
    check(bounds[0] <= lo <= hi <= bounds[1] and 0 <= e1 <= e0, "residual bound")
    # An artificial missing shell must lose a strictly positive correction
    # in the registered high-coupling control. A reversed pole also fails
    # the ordering of negative probes.
    if d == 20 and c == 1 and tag == "G":
        check(B1 > 0 and e1 > B0/(N*(gamma-z)), "outgoing shell")
        check(approx-2*pole > 1 and abs(approx) < 1, "pole direction")
        check(all(G.K[i] == 6 and G.degree[i] == 4 for i in mark), "kinetic factor")
        check(all(2*G.K[i] != 6 for i in mark), "doubled kinetic mutant")
    return (a, b, d, tag, t, (U*lo).__floor__(), ceiling(U*hi),
            ceiling(U*e0), ceiling(U*e1), ceiling(R*B0), ceiling(R*B1))


def certify(G, floors):
    den = lcm(*(w.denominator for w in G.R))
    weights = [w.numerator*(den//w.denominator) for w in G.R]
    with open("expanded.txt") as f, open("primary.txt", "w") as g:
        for d in CUTS:
            I = [i for i in range(G.n) if G.K[i] >= 9 and G.degree[i] <= d]
            for c, gamma in floors.items():
                for tag in SECT:
                    a, b, ds, name, t, gn, gd, n, *coords = next(f).split()
                    check((F(int(a), int(b)), int(ds), name, F(int(gn), int(gd)), int(n)) ==
                          (c, d, tag, gamma, len(I)) and len(coords) == len(I), "expanded key")
                    row = probe(G, weights, den, c, d, tag, gamma, int(t), I,
                                list(map(int, coords)))
                    print(*row, file=g)
        check(not f.read().strip(), "end of expanded trials")


def fixed(i):
    return ("-" if i < 0 else "")+f"{abs(i)//U}.{abs(i)%U:018d}"


def compare(floors):
    left = Path("primary.txt").read_text().splitlines()
    right = Path("independent.txt").read_text().splitlines()
    check(len(left) == len(right) == 228, "row count")
    records = {}
    for x, y in zip(left, right):
        check(x == y, ("independent disagreement", x, y))
        a, b, d, s, t, *values = x.split()
        i = F(int(a), int(b)), int(d), s
        check(i not in records, "repeated probe")
        records[i] = tuple(map(int, values))
    check(not Path("independent.err").read_text().strip(), "independent diagnostics")
    print("individual matches", len(records))
    print("nonpositive outgoing norm", [k for k, v in records.items() if not v[5]])
    with open("levels.txt", "w") as summary, open("widths.txt", "w") as details:
        for c, gamma in floors.items():
            combined = {}
            for s in SECT:
                lo = max(records[c, d, s][0] for d in CUTS)
                hi = min(records[c, d, s][1] for d in CUTS)
                check(lo <= hi < gamma*U, ("intersection", c, s))
                combined[s] = (lo, hi)
                if records[c, 20, s][3] >= records[c, 12, s][3]:
                    print("error not resolved as smaller", c, s)
            for d in (*CUTS, 0):
                bands = {s: records[c, d, s][:2] if d else combined[s] for s in SECT}
                lower = min(bands[s][0] for s in SECT[1:])-bands["G"][1]
                upper = min(bands[s][1] for s in SECT[1:])-bands["G"][0]
                order = sorted(SECT[1:], key=lambda s: bands[s][0])
                strict = all(bands[a][1] < bands[b][0] for a, b in zip(order, order[1:]))
                actual = "".join(order) if strict else "?"
                sign = "+" if lower > 6*U else "-" if upper < 6*U else "?"
                print(c, d, actual, sign, fixed(lower), fixed(upper), upper-lower, file=details)
                if not d:
                    check(bands["G"][1] < 0 and min(bands[s][0] for s in SECT[1:]) > 0,
                          "vacuum isolated")
                    print(c, *(v for s in SECT for v in bands[s]), lower, upper, file=summary)
                    print(c, actual, sign, fixed(lower), fixed(upper), "width", upper-lower)
    for c in (F(1, 4), F(1), F(2)):
        print(c, "d=20 upward errors x10^-18", *(records[c, 20, s][3] for s in SECT))


if __name__ == "__main__":
    floors = read_floors()
    if sys.argv[1] == "compare":
        compare(floors)
    else:
        G = Cube(sys.argv[2])
        if sys.argv[1] == "search":
            discover(G, floors)
        elif sys.argv[1] == "expand":
            unpack(G, floors, sys.argv[3])
        else:
            check(sys.argv[1] == "verify", "mode")
            certify(G, floors)

"""K5c2 proposed lower forms, exact witness verification and coupling intervals."""
from fractions import Fraction as F
from math import floor, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubeio import Cube, D, SECTORS, check, valid

C = [F(1, 64), F(1, 32), F(1, 16)] + [F(j, 8) for j in range(1, 17)]
LEVELS = (9, 12, 13, 15, 16, 18)


def indices(G, E):
    return [i for i, (n, k) in enumerate(zip(G.degree, G.K)) if n <= 20 and k >= E]


def penalty(c, z):
    return 36*c*c/(33-6*c-z)


def margin(G, I, E, c, z, weight):
    """Return the minimum cleared integer margin, before any rounding."""
    if not weight:
        check(z == E-6*c, "baseline")
        return 0
    check(E-6*c < z <= E < 33-6*c, "spectral range")
    check(len(I) == len(weight) and min(weight) > 0, "positive witness")
    a, b = c.numerator, c.denominator
    p = penalty(c, z)
    check(p > 0 and all(G.degree[i] <= 20 for i in I), "exterior")
    den = z.denominator*p.denominator
    zm = z.numerator*p.denominator
    pm = p.numerator*z.denominator
    test = [0]*G.n
    for i, h in zip(I, weight):
        check(G.degree[i] < 18 or G.degree[i] in (18, 20), "boundary")
        test[i] = 2*b*D*(den*G.K[i] - zm - (pm if G.degree[i] >= 18 else 0))*h
    for j, h in zip(I, weight):
        hd = a*den*h
        for i, v in G.moves[j]:
            if G.K[i] >= E and G.degree[i] <= 20:
                test[i] -= abs(v)*hd
    return min(test[i] for i in I)


def search(G, root, S, E, I, c):
    import numpy as np
    from scipy.sparse import diags
    from scipy.sparse.linalg import cg, eigsh

    H = diags([G.K[i] for i in I], dtype=float)-float(c)*abs(S)/2
    edge = np.array([G.degree[i] >= 18 for i in I], dtype=float)
    one = np.ones(len(I))
    target = float(E)
    for _ in range(3):
        H1 = H-diags(edge*penalty(float(c), target))
        target = min(float(E), eigsh(H1, k=1, which="SA", v0=one,
                     return_eigenvectors=False, tol=1e-7)[0])
    for offset in range(1, 9):
        gamma = F(floor(64*target)-offset, 64)
        if gamma <= E-6*c:
            break
        A = H-diags(float(gamma)+edge*float(penalty(c, gamma)))
        x, error = cg(A, one, rtol=1e-11, atol=0, maxiter=512)
        if error or np.min(x) <= 0 or not np.all(np.isfinite(x)):
            continue
        h = [round(float(value)) for value in x/root[I]*10**12]
        if min(h) > 0 and margin(G, I, E, c, gamma, h) > 0:
            return gamma, h
    return E-6*c, []


def generate(G):
    root, S = G.orthogonal_matrix()
    sub = {}
    for E in LEVELS:
        I = indices(G, E)
        sub[E] = I, S[I, :][:, I]
    with open("weights.txt", "x") as f:
        for c in C:
            for E in LEVELS:
                I, A = sub[E]
                z, h = search(G, root, A, E, I, c)
                print(c.numerator, c.denominator, E, z.numerator, z.denominator,
                      len(h), *h, file=f)
            print("complete", c, flush=True)


def certify(G):
    floors = {}
    negative = False
    check(not valid([1]*12), "parity")
    check(20 in G.degree and 3*20//2 == 30 < 33, "last retained linear bound")
    check(all(2*k >= 5*n-24 for k, n in zip(G.K, G.degree)), "sharper linear bound")
    check(any(k != 33 and n == 20 for k, n in zip(G.K, G.degree)), "last retained energy")
    check(all(k >= 33 for k, n in zip(G.K, G.degree) if n >= 22), "exterior energy")
    check(all(G.degree[i] >= 18 for i in range(G.n) if G.degree[i] <= 20
              and any(G.degree[j] >= 22 for j, v in G.moves[i])), "shell width")
    with open("weights.txt") as f, open("certified.txt", "w") as dst:
        for c in C:
            for E in LEVELS:
                a, b, e, g, d, n, *h = map(int, next(f).split())
                z = F(g, d)
                check((a, b, e, n) == (c.numerator, c.denominator, E, len(h)),
                      "witness header")
                I = indices(G, E)
                m = margin(G, I, E, c, z, h)
                if n:
                    check(m > 0, ("nonpositive row", c, E, m))
                    if not negative:
                        try:
                            margin(G, I, E, c, z, [0]+h[1:])
                        except ValueError as exc:
                            negative = str(exc) == "positive witness"
                print(a, b, e, g, d, n, m, file=dst)
                floors[c, E] = z
        check(not f.read().strip() and negative, "witness length or control")
    return floors


def free_masses(name):
    """Direct diagonal entry plus adjacent and opposite entries, free shell order."""
    adj = {"A": 4, "E": -2, "T": 0}[name]
    opposite = {"A": 1, "E": 1, "T": -1}[name]
    return {9: F(4+adj, 16), 12: F(1+opposite, 4), 13: F(3*(4+adj), 16), 16: F(1, 4)}


def compute_terms(G, name):
    start = G.mark(name)
    norm = sum(value**2 for value in start.values())
    x = {j: y for j, y in G.scaled(start).items() if G.K[j] >= 9}
    scale = 2*D
    mass = {}
    for i, v in x.items():
        k = G.K[i]
        mass[k] = mass.get(k, 0)+G.R[i]*v**2/(norm*scale**2)
    mass = {k: mass.get(k, F(0)) for k in set(mass) | {9, 12, 13, 16}}
    check(all(isinstance(value, F) for value in mass.values()), "exact zero fill")
    check(mass == free_masses(name), ("free shell masses", name, mass))
    out = [sum(mass.values())]
    for depth in range(5):
        check(max(G.degree[i] for i in x) <= 8+4*depth, "resolvent support")
        mult = lcm(*(G.K[j]-6 for j in x))
        y = {j: v*(mult//(G.K[j]-6)) for j, v in x.items()}
        scale *= mult
        level = sum(G.R[j]*v*v*(G.K[j]-6) for j, v in y.items())/(norm*scale**2)
        check(level > 0, "quadratic form")
        out.append(level)
        if depth < 4:
            x = {j: v for j, v in G.scaled(y).items() if G.K[j] >= 9}
            scale *= 2*D
    check(out[1] == sum(v/(k-6) for k, v in mass.items()), "first term")
    return out


def coupling_test(data, omega, r):
    r2 = r*r
    vacuum = sum(v/(k+r2/4) for k, v in free_masses("A").items())
    eta = F(3, 2)/(6+r2*max(0, F(1, 4)-vacuum))
    table = []
    for name, (W, m, m1, m2, m3, m4) in data.items():
        P = m1+r2*(m2+r2*(m3+r2*m4/(1-r2/omega**2)))
        table.append((W, m, P, int(name == "A")))

    def succeeds(i):
        a = eta-F(i, 100000)
        return (0 < a and a*r2 < 6 and
                all(a+F(d, 4)-m+r2*min(0, d*a/24+a*m*m/(W+a*r2*m)-P) > 0
                    for W, m, P, d in table))

    left, right = -1, 2001
    while right-left > 1:
        mid = (left+right)//2
        if succeeds(mid):
            left = mid
        else:
            right = mid
    check(left < 0 or succeeds(left), "best")
    check(right > 2000 or not succeeds(right), "next")
    return left


def make_tables(G, floors):
    omega = max((c for c in C if floors[c, 9] > 6), default=F(1, 4))
    Path("omega.txt").write_text(f"{omega.numerator} {omega.denominator}\n")
    data = {name: compute_terms(G, name) for name in SECTORS}
    slopes = {}
    for name, (W, m, *rest) in data.items():
        slopes[name] = F(1+int(name == "A"), 4)-m
    check(slopes == dict(A=F(3, 280), E=F(13, 280), T=F(29, 840)), "slope")
    check(F(1, 4)-data["A"][1] < 0, "missing pole")
    check(slopes["A"]-F(1, 168) != slopes["A"], "degree-five adjacency mutant")
    with open("sign.txt", "w") as f:
        for name, sequence in data.items():
            print(name, *sequence, file=f)
        for j in range(1, 201):
            if F(j, 100) < omega:
                print(j, coupling_test(data, omega, F(j, 100)), file=f)
    print("omega", omega, "slopes", *slopes.values())


def compare():
    for a, b in (("certified", "independent"), ("sign", "bands")):
        left = Path(a+".txt").read_text().splitlines()
        right = Path(b+".txt").read_text().splitlines()
        check(len(left) == len(right), (a, b, "count"))
        for x, y in zip(left, right):
            check(x == y, (a, x, b, y))
        check(not Path(b+".err").read_text().strip(), b+" warnings")
        print(a, len(left), "matching rows")
    rows = [tuple(map(int, line.split())) for line in Path("certified.txt").read_text().splitlines()]
    print("improvements", sum(n > 0 for *_, n, v in rows), "tested rows", sum(n for *_, n, v in rows))
    print("direct baseline", [(str(F(a, b)), E) for a, b, E, g, d, n, v in rows if not n])
    print("c", *LEVELS)
    for c in C:
        print(c, *(F(g, d) for a, b, E, g, d, n, v in rows if F(a, b) == c))
    table = dict(tuple(map(int, line.split())) for line in Path("sign.txt").read_text().splitlines()[3:])
    print("endpoints", [(j, table.get(j)) for j in [1, 5, 10, 20, 25, 50, 75, 100, 125, 150, 175]])
    print("largest positive", max((j for j, m in table.items() if m > 0), default=0))
    print("first nonpositive", min((j for j, m in table.items() if m <= 0), default=None))
    print("last tested", max(table))


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare()
    else:
        G = Cube(sys.argv[2])
        if sys.argv[1] == "search":
            generate(G)
        else:
            check(sys.argv[1] == "verify", "mode")
            make_tables(G, certify(G))

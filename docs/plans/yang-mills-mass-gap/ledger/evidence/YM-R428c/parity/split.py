"""L4e. Split exterior costs by the initial center grade."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from struct import unpack_from
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"cover"))
from primary import BETAS, NCOL, H, K, Q, read_graph, shells, word_scale, check
from bounds import urad, tails, up
from cubeio import labels, faceword


def grade(w):
    acc = 0
    for e, j in enumerate(labels(w)):
        i, u = divmod(e, 4)
        x = [0, 0, 0]
        x[(i+1) % 3], x[(i+2) % 3] = u % 2, u//2
        acc += j*sum(x[:i])
    return acc % 2


def sectors(graph, folder):
    data = Path(graph).read_bytes()
    n, = unpack_from("<Q", data)
    words = unpack_from("<%dQ" % n, data, 8)
    check(all(grade(faceword(j)) for j in range(6)), "negative curvature signs")
    out = []
    for line in (folder/"orbits.txt").read_text().splitlines():
        d, size, *idx = map(int, line.split())
        if d > 16:
            continue
        s = {grade(words[i]) for i in idx}
        check(len(s) == 1 and len(idx) == size, "orbit parity")
        out.append(s.pop())
    check(len(out) == NCOL and set(out) == {0, 1}, "both signs")
    return out


def poisson(beta):
    u = 6*beta
    p = [u**n/factorial(n) for n in range(202)]
    den = sum(p[:201])
    z = [p[-1]/(1-u/202)]*2
    table = [(0, 0)]*163
    for j in reversed(range(2, 201)):
        z[j % 2] += p[j]
        if j < len(table):
            table[j] = tuple((H*x/den).__ceil__() for x in z)
    return table


def split(g, low, signs, exit_pairs, i, out):
    b = word_scale(BETAS[i])
    n = [len(col)*b(x)**2 for col, x in zip(g, low)]
    m = []
    for r in (0, 1):
        cols = [j for j, p in enumerate(signs) if p == r]
        mass = sum(n[j] for j in cols)
        z = [sum(n[j]*exit_pairs[j][2*k+1] for j in cols) for k in range(K+1)]
        check(not any(z[:4]) and mass > 0, "locality and mass")
        print(i, r, mass, *z, file=out)
        m.append([0]*4+[min(H, urad(z[k], 48*Q**2)
                          +urad((400*k+560)**2*mass, Q**2)+2)
                        for k in range(4, K+1)])
    return m


def product(m):
    # Convolve first, contract with the two survival arrays afterward.
    corr = [[[0]*163 for _ in range(2)] for _ in range(2)]
    for k in range(4, K+1):
        for l in range(4, K+1):
            for r in range(2):
                for q in range(2):
                    corr[r][q][k+l+2] += m[r][k]*m[q][l]
    check(corr[0][1] == corr[1][0], "symmetric coefficients")
    return corr


def main(graph, old, raw):
    g, low, *_ = read_graph(graph, Path(old), Path(raw))
    signs = sectors(graph, Path(old))
    exit_pairs = list(shells(Path(raw)))
    T = [poisson(beta) for beta in BETAS]
    with open("split.txt", "x") as out:
        for i in range(len(BETAS)):
            corr = product(split(g, low, signs, exit_pairs, i, out))
            for j in range(min(len(BETAS), i+2)):
                def entry(a, b):
                    return sum(w*t[a ^ b] for w, t in zip(corr[a][b], T[j]))
                a, b, c = entry(0, 0), entry(0, 1), entry(1, 1)
                radical = urad((a-c)**2+4*b*b)
                end = tails(j)[1]
                print(i, j, a, b, c, end, end+up(a+c+radical, 2*H**2))


if __name__ == "__main__":
    main(*sys.argv[1:])

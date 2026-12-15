"""K5c5. Exact products of consecutive trial columns, including outgoing shells."""
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/"floors"))
from cubeio import Cube, D, check


def build(graph, trials):
    G = Cube(graph)
    U = 10**18
    kappa = lcm(*range(1, 17))
    denom = 2*D*U*kappa
    den = lcm(*(w.denominator for w in G.R))
    weights = [int(w*den) for w in G.R]
    tags = "GAET"
    file = Path(trials)
    h = sha256(file.read_bytes()).hexdigest()
    check(h+"  expanded.txt" in (HERE/"levels/results.sha256").read_text().splitlines(),
          "K5c3 witness digest")
    idx = [i for i in range(G.n) if G.degree[i] <= 20 and G.K[i] >= 9]
    columns = {}
    norms = {}
    for tag in tags:
        w = G.mark("A" if tag == "G" else tag)
        columns[tag] = {j: v*U*kappa for j, v in G.scaled(w).items() if G.K[j] >= 9}
        norms[tag] = sum(t*t for t in w.values())
    for line in file.read_text().splitlines():
        a, b, d, tag, t, g, r, n, *ys = line.split()
        q = F(int(a), int(b))
        k = int(q*8)
        if int(d) != 20 or k < 5:
            continue
        check(k == 8*q and len(ys) == int(n) == len(idx), "anchor")
        fac = int(kappa/q)
        check(q*fac == kappa, "common grid")
        y = {i: -int(z)*fac for i, z in zip(idx, ys) if int(z)}
        m = {i: val for i, val in G.scaled(y).items() if G.K[i] >= 9}
        y = {i: 2*D*v for i, v in y.items()}
        ky = {i: G.K[i]*v for i, v in y.items()}
        columns[tag, k] = (y, ky, m)
        if k == 8:
            check(any(G.degree[i] > 20 and v for i, v in m.items()), "outgoing support")
            z = F(int(t), 10**14)
            linear = sum(weights[i]*v*y.get(i, 0) for i, v in columns[tag].items())
            quad = sum(weights[i]*v*(ky[i]-m.get(i, 0)-z*v) for i, v in y.items())
            check(2*linear > quad > 0 > -2*linear-quad, "negative trial control")
    for k in range(5, 16):
        for tag in tags:
            v = [columns[tag]]
            for lo, hi in zip(columns[tag, k], columns[tag, k+1]):
                v.extend((lo, hi))
            entries = {}
            for i in range(7):
                for j in range(i, 7):
                    x, y = v[i], v[j]
                    terms = sum(weights[a]*b*y.get(a, 0) for a, b in x.items())
                    entries[i, j] = F(terms, den*denom**2*norms[tag])
                    print(k, tag, i, j, entries[i, j])
            check(entries[0, 0] == (F(11, 4) if tag in "GA" else F(5, 4)), "mark")
            check(entries[1, 4] == entries[2, 3] and entries[1, 6] == entries[2, 5],
                  "symmetry")


if __name__ == "__main__":
    build(sys.argv[1], sys.argv[2])

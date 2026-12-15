"""K5c1 CRT reconstruction, graph checks and comparison to sphere integration."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt, prod
from pathlib import Path
import struct
import sys


def require(x, what):
    if not x:
        raise ValueError(what)


def labels(word):
    return [(word >> (4 * e)) & 15 for e in range(12)]


def triples(ls):
    for v in range(8):
        yield tuple(ls[4*a + ((v >> ((a+1) % 3)) & 1) + 2*((v >> ((a+2) % 3)) & 1)]
                    for a in range(3))


def admissible(ls, parity=True, triangle=True):
    return all((not parity or sum(t) % 2 == 0)
               and (not triangle or 2*max(t) <= sum(t)) for t in triples(ls))


def metric(ls):
    norm = 1
    for t in triples(ls):
        h = sum(t) // 2
        norm *= factorial(h+1) * prod(factorial(h-i) for i in t)
    return F(prod(i+1 for i in ls), norm)


def graph():
    content = Path("desktop.bin").read_bytes()
    digest = sha256(content).hexdigest()
    n, = struct.unpack_from("<Q", content)
    W = struct.unpack_from("<%dQ" % n, content, 8)
    require(sorted(set(W)) == list(W) and W[0] == 0, "state set")
    R, deg = [], Counter()
    for word in W:
        ls = labels(word)
        require(max(ls) <= 6 and sum(ls) <= 24 and admissible(ls), word)
        require(sum(ls) % 2 == 0 and 4*max(ls) <= sum(ls), ("degree bound", word))
        deg[sum(ls)] += 1
        R.append(metric(ls))
    require((deg[0], deg[2], deg[4], deg[6]) == (1, 0, 6, 16), "low counts")
    require(not admissible([1]*12) and admissible([1]*12, parity=False), "parity control")
    require(not admissible([2]+[0]*11) and admissible([2]+[0]*11, triangle=False),
            "triangle control")
    entries = {}
    rows = struct.iter_unpack("<IIiI", memoryview(content)[8+8*n:])
    neg = 0
    D = 420**4
    for i, j, a, b in rows:
        require(i < n and j < n and i != j and a and b and D % b == 0,
                ("row", i, j, a, b))
        require(i*n+j not in entries, "duplicate row")
        entries[i*n+j] = (a, b)
        neg += a < 0
    for index, (a, b) in entries.items():
        i, j = divmod(index, n)
        c, d = entries[j*n+i]
        require(a*d*R[j].numerator*R[i].denominator == c*b*R[i].numerator*R[j].denominator,
                ("adjoint", i, j))
    starts = [j for j in range(n) if j in entries]
    require(len(starts) == 6 and all(entries[j] == (1, 1) and R[j] == 1
                                     and sum(labels(W[j])) == 4 for j in starts), "seeds")
    require(all(entries[j][0]*16 != entries[j][1] for j in starts), "old edge dimensions")
    require(neg > 0, "signed entries")
    summary = "".join(f"COUNT {s} {deg[s]}\n" for s in range(25))
    summary += f"EDGES {len(entries)} {neg}\n"
    for dev in ("desktop", "laptop", "mac"):
        require(Path(dev+".digest").read_text().strip() == digest, dev+" digest")
        require(Path(dev+".txt").read_text() == summary, dev+" counts")
    print("states", n, "rows", len(entries), "negative", neg, "digest", digest)
    print("counts", sorted(deg.items()))
    print("adjoint rows", len(entries), "parity triangle dimensions rejected")


def primes():
    p, P = 1000000007, []
    while len(P) < 17:
        if all(p % a for a in range(2, isqrt(p)+1)):
            P.append(p)
        p += 2
    return P


def rows(name):
    return [tuple(map(int, line.split())) for line in Path(name).read_text().splitlines()]


def verify():
    graph()
    P, D = primes(), 420**4
    modulus = prod(P)
    bound = 192*(12*D)**12
    require(2*bound < modulus, "CRT range")
    coeff = [(modulus//p)*pow(modulus//p, -1, p) for p in P]
    combos = [(i, j) for i in range(43) for j in range(i, 43)]
    raw = rows("desktop.mod")
    require(raw == rows("laptop.mod"), "device contraction")
    require(len(raw) == len(combos)*len(P), "length")
    values = {}
    records = []
    for k, (i, j) in enumerate(combos):
        n = i//7 + j//7
        pair, mult = [0, 0], D**n
        for a, p in enumerate(P):
            b, l, r, g, h = raw[k+a*len(combos)]
            require((b, l, r) == (p, i, j) and 0 <= g < p and 0 <= h < p, "residue key")
            pair[0] += coeff[a] * (g*mult % p)
            pair[1] += coeff[a] * (h*mult % p)
        pair = [(x+modulus//2) % modulus-modulus//2 for x in pair]
        require(max(map(abs, pair)) <= bound, "CRT range after reconstruction")
        g, h = (F(x, mult) for x in pair)
        values[i, j] = (g, h)
        records.append((i, j, g.numerator, g.denominator, h.numerator, h.denominator))
    Path("moments.txt").write_text("".join(" ".join(map(str, row))+"\n" for row in records))
    other = rows("surface.txt")
    require(len(other) == len(records), "surface length")
    for x, y in zip(records, other):
        require(x == y, ("surface difference", x, y))
    controls = Path("desktop.ctrl").read_text()
    require(controls == Path("laptop.ctrl").read_text(), "mutation consistency")
    require([line.split()[0] for line in controls.splitlines()] == ["unweighted", "positive"],
            "mutation types")
    for line in controls.splitlines():
        p, i, j, g, h, g1, h1, n = map(int, line.split()[1:])
        require(raw[combos.index((i, j))] == (p, i, j, g, h), "clean output")
        require(n > 0 and (g, h) != (g1, h1), "failed mutation")
    print("exact scalar agreements", 2*len(records), "paired residues per device", len(raw))
    print("CRT bits", modulus.bit_length(), "signed bound bits", (2*bound).bit_length())
    print(controls, end="")
    vacuum = [values[7*(k//2), 7*((k+1)//2)][0] for k in range(13)]
    require(vacuum[2] == 6 and vacuum[4] == 102 and all(x == 0 for x in vacuum[1::2]),
            "low moments")
    independent_six = 6*5 + 6*5*15*2 + 20*90
    require(vacuum[6] - independent_six == F(factorial(6), 16) == 45, "surface contribution")
    require(values[14, 14][1] == 16*vacuum[4] > 0, "kinetic factor")
    print("vacuum 0..12", *vacuum)
    print("independent-six", independent_six, "surface", vacuum[6]-independent_six)
    print("kinetic 2,2", values[14, 14][1])
    discrepancies = [(l, r, values[7*l+1, 7*r+3][1], values[7*l+1, 7*r+2][1])
                     for l in range(6) for r in range(l, 6)
                     if values[7*l+1, 7*r+3][1] != values[7*l+1, 7*r+2][1]]
    require(discrepancies, "adjacency signal")
    print("first adjacent vs opposite", *discrepancies[0], "different pairs", len(discrepancies))


if __name__ == "__main__":
    require(len(sys.argv) == 1, "run in the output directory")
    verify()

"""K5c6a. Construct exact Schur columns, verify irreps, prepare fixed-width GPU input."""
from fractions import Fraction
from hashlib import sha256
from math import factorial, isqrt, prod
from pathlib import Path
import struct
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"floors"))
from cubeio import Cube, D, TRIPLES, check, labels
from floors import C

CUTS = (12, 16, 20)
U, Z = 10**18, 10**14
R0 = (factorial(10)*factorial(6)**3)**8
KEYS = [(i, j) for i in range(80) for j in range(i, 80)
        if i % 4 == j % 4 or (i % 4 < 2 and j % 4 < 2)]
check(len(KEYS) == 1240, "block dimensions")


def primes(n=36):
    v, result = 1000000007, []
    while len(result) < n:
        if all(v % t for t in range(3, isqrt(v)+1, 2)):
            result.append(v)
        v += 2
    return result


def pin(path):
    digest = sha256(Path(path).read_bytes()).hexdigest()
    check(f"{digest}  expanded.txt" in
          (ROOT/"levels/results.sha256").read_text().splitlines(), "K5c3 expanded input")


def generators(graph):
    # Permute the graph geometrically from vertex stars, including reflections.
    ids = {q: i for i, q in enumerate(graph.w)}
    neighbors = [dict(m) for m in graph.moves]
    check(sum(map(len, neighbors)) == 687912, "no repeated directed entries")
    table = {}
    for name, ax, mask in (("x", (0, 1, 2), 1), ("y", (0, 1, 2), 2),
                           ("z", (0, 1, 2), 4), ("r", (1, 2, 0), 0),
                           ("s", (1, 0, 2), 0), ("h", (0, 2, 1), 0)):
        mapping = {}
        for v in range(8):
            w = sum(((v >> i) & 1) << ax[i] for i in range(3)) ^ mask
            for i in range(3):
                a, b = TRIPLES[v][i], TRIPLES[w][ax[i]]
                check(mapping.setdefault(a, b) == b, "consistent edge action")
        check(sorted(mapping.values()) == list(range(12)), "edge permutation")
        p = [ids[sum(v << (4*mapping[i]) for i, v in enumerate(labels(word)))]
             for word in graph.w]
        check(sorted(p) == list(range(graph.n)), "label permutation")
        for j, k in enumerate(p):
            check((graph.R[j], graph.K[j], graph.degree[j]) ==
                  (graph.R[k], graph.K[k], graph.degree[k]), "generator metric")
            check(len(neighbors[j]) == len(neighbors[k]) and
                  all(neighbors[k].get(p[q]) == v for q, v in graph.moves[j]),
                  "generator S")
        table[name] = p
    return table


def check_signs(x, tag, gen):
    signs = {"G": "++++++", "A": "++++++", "E": "+++.-.", "T": "-++..+"}
    for key, sign in zip("xyzrsh", signs[tag].replace(" ", "")):
        if sign == ".":
            continue
        p = gen[key]
        a = 1 if sign == "+" else -1
        check(all(x[p[j]] == a*v for j, v in enumerate(x)), ("signed stabilizer", tag, key))
    if tag == "E":
        p = gen["r"]
        check(all(v+x[p[i]]+x[p[p[i]]] == 0 for i, v in enumerate(x)), "E cyclic projector")


def build(graph, expanded):
    pin(expanded)
    check(graph.n == 30388 and max(graph.K) <= 96, "K5c1 shape")
    check(all(R0 % r.denominator == 0 and r <= 7**12 for r in graph.R), "metric denominator")
    check(max(max(labels(w)) for w in graph.w) == 6, "maximal label")
    gen = generators(graph)
    # Abstract sign character is + on flips and 3-cycles, - on transpositions.
    sign_rep = (1, 1, 1, 1, -1, -1)
    check(all(char == (1 if sign == "+" else -1)
              for char, sign in zip(sign_rep, "+++.-.") if sign != ".") and
          1+sign_rep[3]+sign_rep[3]**2 != 0, "E sign control")
    B = changed = 0
    with open(expanded) as rows, open("packed.bin", "xb") as target, open("scale.txt", "x") as scales:
        for d in CUTS:
            active = [j for j, n in enumerate(graph.degree) if n <= d]
            check(all(4*max(labels(graph.w[j])) <= d for j in active), "cap saturation")
            index = {j: i for i, j in enumerate(active)}
            q = [i for i, j in enumerate(active) if graph.K[j] >= 9]
            p = {g: [index[perm[j]] for j in active] for g, perm in gen.items()}
            cycle = p["r"]
            pos = index[0]
            seeds = {}
            for tag in "GAET":
                w = [0]*len(active)
                for j, v in graph.mark("A" if tag == "G" else tag).items():
                    w[index[j]] = v
                seeds[tag] = w
            target.write(struct.pack("<II", d, len(active)))
            largest = 0
            for k, c in enumerate([Fraction(0), *C]):
                for t, tag in enumerate("GAET"):
                    if not c:
                        col = seeds[tag][:]
                        if tag == "G":
                            col = [0]*len(active)
                            col[pos] = 1
                        denom = 1
                    else:
                        a, b, cut, channel, probe, g, h, count, *tail = next(rows).split()
                        a, b, z = int(a), int(b), int(probe)
                        check((a, b, int(cut), channel, int(count), len(tail)) ==
                              (c.numerator, c.denominator, d, tag, len(q), len(q)), "probe key")
                        check((z < 0 if tag == "G" else z > 0) and int(g) > 6*int(h), "sign")
                        raw = [v*U for v in seeds[tag]]
                        for i, y in zip(q, tail):
                            raw[i] = -int(y)
                        if tag in "GA":
                            sign = -1 if tag == "G" else 1
                            col = [sign*b*z*v for v in raw]
                            col[pos] = -sign*3*a*Z*U
                            denom = col[pos] if tag == "G" else b*z*U
                        elif tag == "E":
                            col = [2*v-raw[cycle[i]]-raw[cycle[cycle[i]]] for i, v in enumerate(raw)]
                            changed += int(any(v != 3*u for v, u in zip(col, raw)))
                            denom = 3*U
                        else:
                            col, denom = raw, U
                    check(len(col) == len(active) and denom > 0, "column")
                    check_signs(col, tag, p)
                    cur = max(abs(x) for x in col)
                    check(cur < 2**255, "signed word overflow")
                    largest = max(largest, cur)
                    print(d, 4*k+t, c, tag, denom, file=scales)
                    target.write(b"".join(x.to_bytes(32, "little", signed=True) for x in col))
            B = max(B, largest)
            print("cut", d, "labels", len(active), "largest bits", largest.bit_length())
        check(not rows.read().strip(), "extra rows")
    lhs = 2*96*D*R0*graph.n*7**12*B**2
    modulus = prod(primes())
    print("E projected rows changed", changed, "of", len(C)*len(CUTS))
    print("bound bits", lhs.bit_length(), "CRT bits", modulus.bit_length())
    check(lhs < modulus, "centered CRT uniqueness")


if __name__ == "__main__":
    build(Cube(sys.argv[1]), sys.argv[2])

"""K5c4a. Check a CPU integer table against one pilot or all 84 finite fields."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt, lcm, prod
from pathlib import Path
import struct
import sys

D = 420**4
L = 24*D*lcm(*range(1, 97))
R0 = (factorial(10)*factorial(6)**3)**8
GRAPH = "a1d10f32d92a52308ad704d968e4056334adce1b53091da56313dd1f47bd89d7"
BLOCKS = (0, 0, 1, 2)
KEYS = [(family, J, a, b) for family in "BVUC" for J in range(1, 7)
        for a in range(24) for b in range(a, 24) if BLOCKS[a % 4] == BLOCKS[b % 4]]


def require(ok, info):
    if not ok:
        raise ValueError(info)


def primes():
    p, out = 1000000007, []
    while len(out) < 84:
        if all(p % i for i in range(2, isqrt(p)+1)):
            out.append(p)
        p += 2
    bound = 96*144*8**10*R0*D**3*L**10
    require(2*bound < prod(out), "CRT range")
    for n in range(1, 6):
        require(L % (12*n*D) == 0, "linear denominator")
        for q in (1152, 8*432, 8*1872, 11232, 44928):
            require(L**2 % (n*D**2*q) == 0, "quadratic denominator")
    print("signed bound bits", (2*bound).bit_length(), "CRT bits", prod(out).bit_length())
    return out


def scales(i, j):
    base = R0*D**2*L**(i//4+j//4)
    return (base, base, base*D)


def cpu(path):
    table = {}
    with open(path) as src:
        for key in KEYS:
            family, J, a, b, g, k, s = next(src).split()
            require((family, int(J), int(a), int(b)) == key, ("CPU input", key))
            table[key] = tuple(map(int, (g, k, s)))
        require(not src.read().strip(), "CPU count")
    return table


def check_metric(graph):
    data = Path(graph).read_bytes()
    require(sha256(data).hexdigest() == GRAPH, "graph")
    n, = struct.unpack_from("<Q", data)
    words = struct.unpack_from(f"<{n}Q", data, 8)
    doubled = {i: words.index(2*w) for i, w in enumerate(words)
               if sum((w >> (4*e)) & 15 for e in range(12)) == 4}
    seen = set()
    for i, j, a, b in struct.iter_unpack("<IIiI", memoryview(data)[8*n+8:]):
        if doubled.get(i) == j:
            # Each of the four active vertices of a doubled face has N=12.
            require(F(a*a, b*b)*F(3, 12)**4 == 1 and a*a != b*b, "metric mutant")
            seen.add(i)
    require(len(seen) == 6, "doubled loops")


def controls(table):
    raw = {}
    for key, record in table.items():
        family, cap, i, j = key
        l, r = i//4, j//4
        a, b = i % 4, j % 4
        g, k, s = (F(v, denominator) for v, denominator in zip(record, scales(i, j)))
        require(max(abs(g), abs(k), abs(s)) <= 96*144*8**(l+r), "height")
        raw[key] = g, k, s
        if (l+r+(a > 0)+(b > 0)) % 2:
            require(g == k == 0, ("odd unmarked form", key))
        else:
            require(s == 0, ("odd magnetic form", key))
        if l == r == 0:
            norm = (1, 6, 4, 2)[a] if a == b else 0
            require((g, k) == (norm, (6 if a else 0)*norm), "seed normalizations")
            require(s == (6 if (a, b) == (0, 1) else 0), "vacuum transition")
        if family == "B" and l == 0 and r > 0:
            require(g == k == 0, "P annihilation")
        if cap > max(1, l+(a > 0), r+(b > 0)):
            require(record == table[family, cap-1, i, j], ("stable caps", key))
    for cap in range(1, 7):
        for i in range(0, 24, 4):
            for j in range(i, 24, 4):
                require(raw["U", cap, i, j] == raw["C", cap, i, j], "vacuum log")
                if j <= 4:
                    require(raw["U", cap, i, j] == raw["V", cap, i, j], "first vacuum")
        require(raw["V", cap, 0, 8][0] == 0 and raw["U", cap, 0, 8][0] == F(1, 48),
                "second vacuum coefficient")
        for fam, target in zip("BVUC", (0, 1, 1, 0)):
            actual = raw[fam, cap, 0, 5][0]+raw[fam, cap, 1, 4][0]
            require(actual == target, ("overlap", fam, cap))
        require(raw["B", cap, 0, 1][2]/2 == 3 and raw["B", cap, 0, 1][2] != 3,
                "missing half trace")
    changes = []
    for m in "BVUC":
        changes.append([sum(table[key] != table[m, J-1, key[2], key[3]]
                            for key in KEYS if key[0] == m and key[1] == J) for J in range(2, 7)])
    require(sum(v[-1] for v in changes) > 0, "spin-six signal")
    print("seed, projection, normalization, metric, parity, stable caps and overlap controls pass")
    print("changed triples at J 2..6 in BVUC", *changes)
    return raw


def verify(mode, graph):
    check_metric(graph)
    P = primes()
    table = cpu("integers.txt")
    control = controls(table)
    pilot = mode == "pilot"
    require(mode in ("pilot", "full"), "mode")
    path = Path("desktop."+mode)
    require(path.read_bytes() == Path("laptop."+mode).read_bytes(), "CUDA disagreement")
    pset = P[:1] if pilot else P
    modulus = prod(pset)
    integers = {key: [0, 0, 0] for key in KEYS}
    with path.open() as stream:
        for p in pset:
            co = (modulus//p)*pow(modulus//p, -1, p)
            mod_scale = {n: R0*D**2*pow(L, n, p) % p for n in range(11)}
            for key in KEYS:
                q, family, J, i, j, g, k, s = next(stream).split()
                require((int(q), family, int(J), int(i), int(j)) == (p, *key), ("key", p, key))
                base = mod_scale[key[2]//4+key[3]//4]
                for a, value in enumerate(map(int, (g, k, s))):
                    require(0 <= value < p, "noncanonical residue")
                    z = value*base*(D if a == 2 else 1) % p
                    require(z == table[key][a] % p, ("CPU residue", key, a, p, value, z,
                                                       table[key][a] % p))
                    integers[key][a] += z*co
        require(not stream.read().strip(), "unexpected output")
    print("CPU vs two GPU residue triples", len(pset)*len(KEYS))
    if not pilot:
        require(path.read_bytes().startswith(Path("desktop.pilot").read_bytes()), "pilot prefix")
        with open("forms.txt", "w") as out:
            for key in KEYS:
                cleared = tuple((x+modulus//2) % modulus-modulus//2 for x in integers[key])
                require(cleared == table[key], ("CRT difference", key))
                print(*key, *control[key], file=out)
        print("centered CRT exact scalars", len(KEYS)*3)


if __name__ == "__main__":
    verify(sys.argv[1], sys.argv[2])

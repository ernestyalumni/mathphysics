"""L1a comparison, symmetry and forbidden-distance checks."""
from hashlib import sha256
from pathlib import Path
from struct import unpack, unpack_from
from array import array
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import K, Q, BETAS, check


def equal(paths):
    streams = [open(p, "rb") for p in paths]
    h = sha256()
    n = 0
    while True:
        buf = streams[0].read(1 << 20)
        for f in streams[1:]:
            check(f.read(len(buf) or 1) == buf, ("byte comparison", paths, n))
        if not buf:
            break
        n += len(buf)
        h.update(buf)
    for f in streams:
        f.close()
    print("bytes", n, "sha256", h.hexdigest(), *paths)
    return n


def main(mode):
    check(mode in ("inputs", "pilot", "full"), "mode")
    equal(["input.bin", "alternate.bin"])
    if mode == "inputs":
        return
    check(sys.byteorder == "little", "host byte order")
    with open("input.bin", "rb") as f:
        n, m, g, a, h, l, k, b = unpack("<8I", f.read(32))
        f.seek(4*(n+1)+12*m, 1)
        reps = list(unpack("<%dI" % g, f.read(4*g)))
        rows = list(unpack("<%dI" % a, f.read(4*a)))
    check(K == k and b == len(BETAS) and n == a+l, "header")
    where = {j: i for i, j in enumerate(rows)}
    degree = {}
    for record in Path("orbits.txt").read_text().splitlines():
        d, size, *group = map(int, record.split())
        check(len(group) == size, "orbit size")
        for i in group:
            degree[i] = d
    check(set(degree) == set(range(n)), "all orbits")
    prefix = mode == "pilot"
    count = 3 if prefix else g
    stride = 32*(K+1)+8*a*b
    names = [x+("-pilot" if prefix else "")+".bin" for x in ("desktop", "laptop", "mac")]
    check(equal(names) == count*stride, "output size")
    actions = array("I")
    actions.frombytes(Path("perms.bin").read_bytes())
    check(len(actions) == 5*n, "generators")
    perms = [tuple(actions[i:i+n]) for i in range(0, len(actions), n)]
    # Full permutation group from the actions already checked on the signed graph.
    ident = tuple(range(n))
    group = [ident]
    seen = {ident}
    for p in group:
        for hperm in perms:
            y = tuple(p[j] for j in hperm)
            if y not in seen:
                seen.add(y)
                group.append(y)
    check(len(group) == 48, "full cube group")
    forbidden = improvement = reached = sym = 0
    maxdiff = 0
    low = [[0]*count for _ in range(count)]
    with open(names[0], "rb") as data:
        if not prefix:
            with open("desktop-pilot.bin", "rb") as early:
                check(early.read() == data.read(3*stride), "pilot prefix")
            data.seek(0)
        for t, rep in enumerate(reps[:count]):
            raw = data.read(32*(k+1))
            yes = False
            for j in range(k+1):
                v, w, y, z = unpack_from("<QQQQ", raw, 32*j)
                f = v+(w << 64)
                o = y+(z << 64)
                check(0 <= f <= (Q+200*j)**2 and f <= o <= 48*f, "shell norm")
                if degree[rep]+4*j < 22:
                    check(f == o == 0, "locality")
                    forbidden += 1
                if f:
                    yes = True
                improvement += o < 48*f
            reached += yes
            Z = array("q")
            Z.frombytes(data.read(8*a*b))
            check(all(abs(v) <= Q+25000 for v in Z), "column coordinates")
            for j, other in enumerate(reps[:count]):
                low[t][j] = tuple(Z[r*a+where[other]] for r in range(b))
                if j < t:
                    diff = max(abs(p-q) for p, q in zip(low[t][j], low[j][t]))
                    maxdiff = max(maxdiff, diff)
            for p in group[1:]:
                if p[rep] != rep:
                    continue
                perm = [where[p[i]] for i in rows]
                for i, u in enumerate(perm):
                    if i != u:
                        check(all(Z[i+j*a] == Z[u+j*a] for j in range(b)), "stabilizer")
                sym += 1
    check(maxdiff <= 50000 and improvement, "rounding and orbit controls")
    print("columns", count, "forbidden shell zeros", forbidden, "strict reductions", improvement)
    print("columns reaching boundary", reached, "nonidentity stabilizers", sym)
    print("max representative asymmetry in grid units", maxdiff)


if __name__ == "__main__":
    main(sys.argv[1])

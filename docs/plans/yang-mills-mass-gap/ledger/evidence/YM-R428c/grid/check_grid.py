"""L4a. Verify input mapping and match the old columns before use."""
from array import array
from hashlib import sha256
from pathlib import Path
from struct import unpack, unpack_from
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from restrict import Q, OLD, GRID, ROOT, validate, check
sys.path.insert(0, str(ROOT/"onehop"))
from verify_one import OLD as HASHES, equal, old_group


def inputs(root, past):
    check(sys.byteorder == "little", "byte order")
    for file in ("orbits.txt", "perms.bin"):
        check(sha256((root/file).read_bytes()).hexdigest() == HASHES[file], file)
    validate(past/"desktop.bin")
    equal(["input.bin", "alternate.bin"])
    degrees, starts = [None]*30388, []
    for line in (root/"orbits.txt").read_text().splitlines():
        d, n, *members = map(int, line.split())
        if d <= 20:
            starts.append(min(members))
        for j in members:
            check(degrees[j] is None, "group overlap")
            degrees[j] = d
    rows = [i for i, d in enumerate(degrees) if d <= 20]
    def slim(old):
        idx = [i for i, j in enumerate(old) if degrees[j] <= 16]
        return idx, [old[i] for i in idx]
    ai, ids = slim(rows)
    gi, reps = slim(starts)
    check((len(ids), len(rows), len(starts)) == (1922, 8168, 291), "old shape")
    big = []
    for line in (past/"orbits.txt").read_text().splitlines():
        d, n, *members = map(int, line.split())
        if d <= 24:
            big.extend(members)
    big.sort()
    check(len(big) == 30388, "home")
    with open("input.bin", "rb") as f:
        n, m, g, a, h, l, k, b = unpack("<8I", f.read(32))
        check((g, a, k, b) == (len(reps), len(ids), 81, len(GRID)), "header")
        f.seek(4*(n+1)+12*m, 1)
        for target in (reps, ids):
            u = unpack("<%dI" % len(target), f.read(4*len(target)))
            check(u == tuple(big[j] for j in target), "mapped indices")
    return reps, ids, [degrees[j] for j in reps], gi, ai


def check_outputs(root, past, mode):
    reps, rows, start, gi, ai = inputs(root, past)
    if mode == "inputs":
        return
    r, c, h, z = 32, 400, 560, 40000
    oldstride = 32*82+8*8168*len(OLD)
    matches = [(GRID.index(x), i) for i, x in enumerate(OLD)]
    prefix = mode == "pilot"
    count = 3 if prefix else len(reps)
    a, b = len(rows), len(GRID)
    stride = 32*82+8*a*b
    names = [x+("-pilot" if prefix else "")+".bin" for x in ("desktop", "laptop", "mac")]
    check(equal(names) == count*stride, "output size")
    if not prefix:
        with open("desktop-pilot.bin", "rb") as p, open("desktop.bin", "rb") as f:
            check(p.read() == f.read(3*stride), "pilot")
    group = old_group(root)
    where = {j: i for i, j in enumerate(rows)}
    forbidden = improvement = reached = sym = 0
    maxdiff = 0
    low = []
    with open(names[0], "rb") as data, open(past/"desktop.bin", "rb") as old:
        for t, rep in enumerate(reps[:count]):
            check(data.read(32) == bytes(32), "zero first exterior component")
            raw = data.read(32*81)
            yes = False
            for j in range(81):
                v, w, y, zz = unpack_from("<QQQQ", raw, 32*j)
                f = v+(w << 64)
                o = y+(zz << 64)
                check(0 <= f <= (Q+c*j+h)**2 and f <= o <= 48*f, "exit norm")
                if start[t]+4*(j+1) <= r:
                    check(f == o == 0, "one-hop locality")
                    forbidden += 1
                yes |= bool(f)
                improvement += o < 48*f
            reached += yes
            payload = data.read(8*a*b)
            old.seek(gi[t]*oldstride)
            check(old.read(32*82) == bytes(32)+raw, "all L2b exits")
            prior = array("q")
            prior.frombytes(old.read(8*8168*len(OLD)))
            Z = array("q")
            Z.frombytes(payload)
            for u, v in matches:
                check(all(Z[u*a+i] == prior[v*8168+j] for i, j in enumerate(ai)), "L2b Z")
            check(all(abs(v) <= Q+z for v in Z), "low coordinates")
            low.append([tuple(Z[k*a+where[j]] for k in range(b)) for j in reps[:count]])
            for j in range(t):
                diff = max(abs(p-q) for p, q in zip(low[t][j], low[j][t]))
                maxdiff = max(maxdiff, diff)
            for p in group[1:]:
                if p[rep] != rep:
                    continue
                for i, x in enumerate(rows):
                    u = where[p[x]]
                    if i != u:
                        check(all(Z[i+k*a] == Z[u+k*a] for k in range(b)), "stabilizer")
                sym += 1
    check(maxdiff <= 2*z and reached == count and improvement, "exit and orbit controls")
    print("R", r, "columns", count, "forbidden zeros", forbidden, "strict reductions", improvement)
    print("reached", reached, "nonidentity stabilizers", sym, "max grid asymmetry", maxdiff)
    print("identical old Z entries", count*a*len(OLD), "identical old pairs", count*82)
    print("asymmetry prediction", maxdiff < 20)


if __name__ == "__main__":
    check(sys.argv[3] in ("inputs", "pilot", "full"), "mode")
    check_outputs(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])

"""L2b. Verify all bytes including the extra zero pair at index zero."""
from array import array
from hashlib import sha256
from pathlib import Path
from struct import unpack, unpack_from
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"isostep"))
from prepare import Q, BETAS, check
from verify import equal

SIZES = {24: (30388, 99784, 200, 270, 25000),
         28: (99784, 294741, 270, 380, 30000),
         32: (294741, 798849, 400, 560, 40000)}
OLD = {"orbits.txt": "e6a63ca2d741844e4fb2eb0cfb8f7445b3fe64dce3b2c5b392251f1c68f7fc08",
       "perms.bin": "7f93c7b88cfa2d4e2d39c1e23b32ea8e6a19e54cb390547de56c3ac32cd8f0f8",
       "desktop.bin": "2890d7af3e0c59491ee5ee9fa95f4dd24e14b0d49112ca6676d4fe4f7b9bfd0e"}


def old_group(root):
    actions = array("I")
    actions.frombytes((root/"perms.bin").read_bytes())
    n = 30388
    check(len(actions) == 5*n, "permutation table")
    generators = [actions[i:i+n] for i in range(0, 5*n, n)]
    identity = tuple(range(n))
    group = [identity]
    seen = {identity}
    for p in group:
        for g in generators:
            y = tuple(p[j] for j in g)
            if y not in seen:
                seen.add(y)
                group.append(y)
    check(len(group) == 48, "full cube group")
    return group


def inputs(root, r):
    check(sys.byteorder == "little", "host byte order")
    for name, digest in OLD.items():
        if name == "desktop.bin" and r != 24:
            continue
        with open(root/name, "rb") as f:
            roll = sha256()
            while x := f.read(1 << 20):
                roll.update(x)
            check(roll.hexdigest() == digest, name)
    equal(["input.bin", "alternate.bin"])
    equal(["orbits.txt", "other_orbits.txt"])
    with open("input.bin", "rb") as f:
        n, m, g, a, h, l, k, b = unpack("<8I", f.read(32))
        f.seek(4*(n+1)+12*m, 1)
        reps = unpack("<%dI" % g, f.read(4*g))
        rows = unpack("<%dI" % a, f.read(4*a))
        f.seek(4*(h+1+l), 1)
        check(f.read(6561) == Path("../weights.bin").read_bytes(), "weights")
    inside, size, *_ = SIZES[r]
    check((n, g, a, l, k, b) == (size, 291, 8168, size-inside, 81, len(BETAS)), "header")
    degrees = bytearray([255])*n
    with open("orbits.txt") as f:
        for line in f:
            d, length, *members = map(int, line.split())
            check(d <= r+4 and length == len(members) and 48 % length == 0, "orbits")
            for x in members:
                check(degrees[x] == 255, "duplicate")
                degrees[x] = d
    check(255 not in degrees, "missing")
    home = [i for i, d in enumerate(degrees) if d <= 24]
    check(len(home) == 30388, "old states")
    mapped = {i: j for j, i in enumerate(home)}
    old_rows = [mapped[i] for i in rows]
    old_reps = [mapped[i] for i in reps]
    with open(root/"input.bin", "rb") as f:
        f.seek(32+4*30389+12*687912)
        check(old_reps == list(unpack("<291I", f.read(4*291))), "old representative order")
        check(old_rows == list(unpack("<8168I", f.read(4*8168))), "old row order")
    return old_reps, old_rows, [degrees[i] for i in reps]


def check_outputs(root, r, mode):
    reps, rows, start = inputs(root, r)
    if mode == "inputs":
        return
    _, _, c, h, z = SIZES[r]
    prefix = mode == "pilot"
    count = 3 if prefix else len(reps)
    a, b = len(rows), len(BETAS)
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
    with open(names[0], "rb") as data, open(root/"desktop.bin", "rb") as old:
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
            if r == 24:
                old.seek(32*81, 1)
                check(payload == old.read(8*a*b), "unchanged R24 low block")
            Z = array("q")
            Z.frombytes(payload)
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
    if r == 24:
        print("identical old low entries", count*a*b)


if __name__ == "__main__":
    check(sys.argv[3] in ("inputs", "pilot", "full"), "mode")
    check_outputs(Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3])

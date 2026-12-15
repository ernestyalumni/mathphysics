"""L4a. Restrict observations, keep full L2b transition and exit groups."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from struct import pack, unpack_from
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"isostep"))
from prepare import Q, BETAS as OLD, poisson, check

GRID = tuple(F(i, 10000) for i in (
    5000, 7500, 10000, 12500, 15000, 17500, 20000, 22500, 23898, 25000, 27500,
    30000, 31000, 32000, 33000, 34000, 35000, 36000, 37000, 37500, 38000, 38500,
    39000, 39250, 39500, 39750, 40000))
OLDHASH = {x.split()[1][4:]: x.split()[0] for x in
           (ROOT/"onehop"/"results.sha256").read_text().splitlines()
           if x.split()[1].startswith("r32/")}


def validate(path):
    h = sha256()
    with path.open("rb") as f:
        while b := f.read(1 << 20):
            h.update(b)
    check(h.hexdigest() == OLDHASH[path.name], path.name)


def main(folder):
    check(len(GRID) == 27 and list(GRID) == sorted(set(GRID)) and set(OLD) <= set(GRID), "grid")
    for name in ("orbits.txt", "other_orbits.txt", "input.bin", "alternate.bin"):
        validate(folder/name)
    labels = set()
    for line in (folder/"orbits.txt").read_text().splitlines():
        d, size, *idx = map(int, line.split())
        if d <= 16:
            check(len(idx) == size and 48 % size == 0 and labels.isdisjoint(idx), "members")
            labels.update(idx)
    old = (folder/"input.bin").read_bytes()
    n, m, g, a, h, l, k, nb = unpack_from("<8I", old)
    check((n, g, a, l, k, nb) == (798849, 291, 8168, 798849-294741, 81, 10), "dimensions")
    off = 32+4*(n+1)+12*m
    def take(count):
        nonlocal off
        indices = unpack_from("<%dI" % count, old, off)
        off += 4*count
        return tuple(j for j in indices if j in labels)
    csr = memoryview(old)[32:off]
    starts, rows = take(g), take(a)
    check(len(rows) == 1922 and set(rows) == labels and set(starts) <= labels, "row order")
    groups = memoryview(old)[off:off+4*(h+1+l)]
    ws = {x: pack("<82q", *poisson(x), 0) for x in GRID}
    check(b"".join(ws[x] for x in OLD) == old[off+len(groups):], "old weights")
    check(96*81*400 < Q and 4*(400-97)**2 >= 294741 and 4*(560-97)**2 >= n, "rounding")
    check(4*46**2 >= len(rows) and 80*400+81*(2+46)+8 <= 40000, "Z")
    check(48*(Q+80*400+560)**2 < 2**127 and (Q+96)*(Q+81*400) < 2**127, "width")
    with open("input.bin", "xb") as f:
        f.write(pack("<8I", n, m, len(starts), len(rows), h, l, k, len(GRID)))
        f.write(csr)
        for x in (starts, rows):
            f.write(pack("<%dI" % len(x), *x))
        f.write(groups)
        f.write(b"".join(ws.values()))
    print("sources", len(starts), "rows", len(rows), "couplings", len(ws), "complete CSR", n, m)


if __name__ == "__main__":
    main(Path(sys.argv[1]))

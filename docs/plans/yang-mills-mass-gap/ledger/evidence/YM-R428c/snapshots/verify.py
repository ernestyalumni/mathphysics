"""K5c6a. Test both accelerator streams, reconstruct and check controls."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare import C, D, R0, CUTS, KEYS, check, primes


def records():
    for d in CUTS:
        for cap in range(1, 6):
            for i, j in KEYS:
                yield d, cap, i, j


def compare(pilot):
    ending = "-pilot.txt" if pilot else ".txt"
    desk, lap = (Path(machine+ending) for machine in ("desktop", "laptop"))
    check(desk.read_bytes() == lap.read_bytes(), "accelerators disagree")
    print("identical streams", sha256(desk.read_bytes()).hexdigest())
    cpu = {}
    with open("independent.txt") as f:
        for key in records():
            *head, g, k, s = map(int, next(f).split())
            check(tuple(head) == key and key not in cpu, "independent key")
            cpu[key] = g, k, s
        check(not f.read(), "extra independent data")
    values = [[0, 0, 0] for _ in cpu]
    modulus = 1
    with desk.open() as f:
        for p in primes(1 if pilot else 36):
            inv = pow(modulus, -1, p)
            for (key, triple), row in zip(cpu.items(), values):
                h, *head, g, k, s = map(int, next(f).split())
                check(h == p and tuple(head) == key, "GPU key")
                for j, v in enumerate((g, k, s)):
                    check(v == triple[j] % p, ("modular value", p, key, j))
                    row[j] += ((v-row[j])*inv % p)*modulus
            modulus *= p
        check(not f.read(), "extra GPU data")
    print("matched triples", len(cpu)*(1 if pilot else 36))
    if not pilot:
        for (key, triple), row in zip(cpu.items(), values):
            exact = tuple(v-modulus if 2*v > modulus else v for v in row)
            check(exact == triple, ("CRT", key))
        print("matched centered scalars", 3*len(cpu))
    return cpu


def controls(cpu):
    for d in CUTS:
        for j in range(1, 6):
            for i, norm in enumerate((1, 6, 4, 2)):
                check(cpu[d, j, i, i] == (norm*R0, (6 if i else 0)*norm*R0, 0),
                      "seed normalization")
            check(cpu[d, j, 0, 1] == (0, 0, 6*D*R0), "seed mixing")
            if j >= 2:
                changes = sum(cpu[d, j, m, n] != cpu[d, j-1, m, n] for m, n in KEYS)
                if j > d//4:
                    check(not changes, "cap saturation")
                if j == 5 and d == 20:
                    check(changes > 0, "last cap")
                print("changed triples", d, j, changes)
    i, j = 4*len(C), 4*len(C)+1
    check(C[-1] == F(2) and j == 77, "last coupling")
    g, k, s = cpu[20, 5, i, j]
    check(g or k*D != s, "scalar cross")
    print("nonzero G,A Gram and Hamiltonian", bool(g), k*D != s)
    check(cpu[20, 5, 0, j][0] < 0, "A vacuum pole")
    with open("packed.bin", "rb") as f:
        for d in CUTS:
            cut, n = struct.unpack("<II", f.read(8))
            check(cut == d, "input header")
            if d == 20:
                f.seek(i*n*32, 1)
                column = [int.from_bytes(f.read(32), "little", signed=True) for _ in range(n)]
                check(R0*sum(v*v for v in column) != cpu[20, 5, i, i][0], "metric ignored")
            else:
                f.seek(80*n*32, 1)
    print("pole and metric negative controls passed")


if __name__ == "__main__":
    check(sys.argv[1] in ("pilot", "full"), "select pilot or full")
    controls(compare(sys.argv[1] == "pilot"))

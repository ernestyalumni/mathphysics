"""C7d-1. Recover exact loop insertions and test the centered series."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"floors"))
from cubeio import DIGEST, D, check


def fields():
    a = 1000000007
    ps = []
    while len(ps) < 14:
        if all(a % k for k in range(3, isqrt(a)+1, 2)):
            ps.append(a)
        a += 2
    return ps


def recover(path):
    check(sha256(Path(path).read_bytes()).hexdigest() == DIGEST, "graph")
    raw = Path("desktop.txt").read_bytes()
    check(raw == Path("laptop.txt").read_bytes(), "device records")
    lines = iter(raw.decode().splitlines())
    print("modular rows", len(raw.splitlines()))
    v = {(a, b, n): 0 for a in range(23) for b in range(7) for n in range(11)}
    product = 1
    for p in fields():
        inv = pow(product, -1, p)
        for n in range(11):
            for b in range(7):
                for a in range(23):
                    *key, r = map(int, next(lines).split())
                    check(key == [p, n, b, a] and 0 <= r < p, "residue record")
                    z = v[a, b, n]
                    v[a, b, n] = z + product*((r-z)*inv % p)
        product *= p
    check(next(lines, None) is None and product > 2*(12*D)**10, "CRT coverage")
    for (a, b, n), z in v.items():
        if 2*z > product:
            z -= product
        check(abs(z) <= (12*D)**n, ("moment bound", a, b, n))
        v[a, b, n] = z
    flips = []
    for a in range(7, 23):
        first = next(n for n in range(11) if v[a, 0, n])
        check(first == (2 if a < 19 else 3), "phase anchor")
        if v[a, 0, first] < 0:
            flips.append(a)
            for b in range(7):
                for n in range(11):
                    v[a, b, n] = -v[a, b, n]
    print("hexagon phases flipped", len(flips), flips)
    with open("primary.txt", "w") as out:
        for key, value in v.items():
            print(*key, value, file=out)
    check(Path("primary.txt").read_bytes() == Path("surface.txt").read_bytes(), "surface")
    print("matched integers", len(v))
    return {k: F(t, D**k[2]*factorial(k[2])) for k, t in v.items()}


def prod(x, y, d):
    return sum(x[j]*y[d-j] for j in range(d+1))


def center(mom):
    order = range(11)
    Z = [mom[0, 0, n] for n in order]
    check(Z[0] == 1 and Z[6]*factorial(6) == 2775, "partition control")
    print("partition derivative at six", Z[6]*factorial(6))

    def mean(a, b):
        res = []
        for n in order:
            res.append(mom[a, b, n]-sum(Z[j]*res[n-j] for j in range(1, n+1)))
        return res

    one = [mean(i, 0) for i in range(23)]
    check(all(mean(0, j) == one[j] for j in range(7)), "face symmetry")
    cov = {}
    for i in range(1, 23):
        for j in range(1, 7):
            q = mean(i, j)
            cov[i, j-1] = [q[n]-prod(one[i], one[j], n) for n in order]
    return cov


def verify(q):
    pairs = [(a, b) for a in range(6) for b in range(a+1, 6) if a//2 != b//2]
    bad = 0
    for a, pair in enumerate(pairs, start=7):
        for j in range(6):
            d = int(j in pair)
            expected = [0, F(d, 2), 0, -F(d, 3)+F(1-d, 8), 0]
            check(q[a, j][:5] == expected, ("pair", pair, j))
            bad += q[a, j][3] != -F(d, 3)
    check(bad == 48, "pair mutation")
    for a in range(19, 23):
        for j in range(6):
            check(q[a, j][:4] == [0, 0, F(1, 4), 0], ("corner", a, j))
    print("pair and corner coefficients checked", 12*6*5, 4*6*4)
    print("misses without complementary disk", bad)
    for i in range(6):
        for j in range(6):
            diag = int(i == j)
            c, g = 1-diag, int(i//2 != j//2)
            x = [diag, 0, -F(diag, 2), 0, F(5*diag, 24)+F(c, 16), 0,
                 -F(7*diag, 90)-F(diag, 16)-F(5*c, 48), 0]
            check(q[i+1, j][:8] == x, ("spatial covariance", i, j))
            expected = [0, 0, F(4*diag+g, 4), 0,
                        -F(13*diag, 12)-F(11*g, 24)+F(3*c, 4), 0]
            for d, e in enumerate(expected):
                parts = [prod(q[a, i], q[a, j], d) for a in range(7, 23)]
                check(sum(parts) == e, ("hexagon product", i, j, d))
                if d == 4:
                    check(e-sum(parts[:12]) == F(1, 4), "corner mutation")
    print("covariance and hexagon product coefficients checked", 36*8, 36*6)
    print("misses without corner rows", 36)


if __name__ == "__main__":
    verify(center(recover(sys.argv[1])))

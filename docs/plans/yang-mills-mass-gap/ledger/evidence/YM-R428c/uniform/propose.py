"""K5c7b. Propose polynomial witness samples in a fixed Galerkin space."""
from decimal import Decimal, localcontext
from math import factorial
from pathlib import Path
from hashlib import sha256
import sys

U = 10**18
D = 420**4
R0 = (factorial(10)*factorial(6)**3)**8
NORMS = {"A": 6, "E": 4, "T": 2}
GRID = 10**30


def require(ok, key):
    if not ok:
        raise ValueError(key)


def tables(path):
    data = Path(path).read_bytes()
    manifest = Path(__file__).resolve().parents[1]/"residuals/results.sha256"
    require(sha256(data).hexdigest()+"  primary.txt" in manifest.read_text().splitlines(),
            "residual input pin")
    out = {}
    for line in data.decode().splitlines():
        cap, tag, h, i, j, v = line.split()
        key = (int(cap), tag, int(h))
        a, b = int(i), int(j)
        bucket = out.setdefault(key, {})
        require((a, b) not in bucket and a <= b, "residual key")
        bucket[a, b] = bucket[b, a] = int(v)
    return out


def solve(A, b):
    # Only the proposal step uses Decimal. The certificate reads exact integers.
    n = len(b)
    M = [row+[v] for row, v in zip(A, b)]
    for i in range(n):
        p = M[i][i]
        require(p > 0, "lost definite pivot in proposal")
        for j in range(i+1, n):
            t = M[j][i]/p
            for k in range(i+1, n+1):
                M[j][k] -= t*M[i][k]
    x = [Decimal(0)]*n
    for i in range(n-1, -1, -1):
        x[i] = (M[i][n]-sum(M[i][j]*x[j] for j in range(i+1, n)))/M[i][i]
    return x


def prepare(raw, tag):
    m = 8 if tag == "A" else 4
    scale = [2*D]+[U]*(2*m)+[2*D*U]*m
    def w(i, j):
        return Decimal(raw[i, j])/(R0*NORMS[tag]*scale[i]*scale[j])
    x = [w(i+1, 0) for i in range(m)]
    g, k, v = ([[w(i+1, j+1+l*m) for j in range(m)] for i in range(m)] for l in range(3))
    return x, g, k, v


def sample(tag, n, payload):
    ground = tag == "G"
    x, g, k, v = payload
    size = len(x)
    if n == 0:
        return [GRID//4 if ground else 6*GRID]+[0]*size
    c = Decimal(n)/32
    h = [[a-c*b for a, b in zip(r, s)] for r, s in zip(k, v)]
    rhs = [c*b for b in x]

    def probe(a):
        z = -c*c*a if ground else a
        mat = [[q-z*r for q, r in zip(row, scale)] for row, scale in zip(h, g)]
        y = solve(mat, rhs)
        F = 6-z-sum(q*u for q, u in zip(rhs, y))
        if tag == "A":
            F += 3*c*c/(2*z)
        if ground:
            F -= 3/(2*a)
        return (F if ground else -F), y

    lo, hi = ((Decimal("0.2"), Decimal("0.3")) if ground else (Decimal(1), Decimal("6.125")))
    require(probe(lo)[0] < 0 < probe(hi)[0], ("root probe", tag, n))
    for _ in range(130):
        mid = (lo+hi)/2
        if probe(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    z = (lo+hi)/2
    values = [z]+probe(z)[1]
    return [int((v*GRID).to_integral_value()) for v in values]


def main(path):
    data = tables(path)
    with localcontext() as ctx:
        ctx.prec = 90
        for j in (3, 4, 5):
            for label in "GAET":
                tag = "A" if label == "G" else label
                payload = prepare(data[j, tag, 0], tag)
                for n in range(65):
                    print(j, label, n, *sample(label, n, payload))
                sys.stdout.flush()


if __name__ == "__main__":
    main(sys.argv[1])

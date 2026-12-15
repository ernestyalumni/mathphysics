"""K5c7b. Exact power polynomials, then Bernstein elevation and outward rounding."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from propose import D, GRID, NORMS, R0, U, require, tables

DEG = 36
L = factorial(8)*GRID
B = 16*L
R = B*L*U*2*D
M = 4**DEG*factorial(DEG)
T = 10**24
GAMMA = F(411, 64)


def plus(*terms):
    v = [0]*max(map(len, terms), default=1)
    for pol in terms:
        for i, x in enumerate(pol):
            v[i] += x
    return v


def times(poly, val):
    return [val*x for x in poly]


def mul(p, q):
    z = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                z[i+j] += a*b
    return z


def basis():
    # Nodal integers have denominator GRID. Clear all eight factorials at once.
    for l in range(9):
        p = [(-1)**(8-l)*comb(8, l)]
        for k in range(9):
            if k != l:
                p = mul(p, [-k, 8])
        yield p


INTERPOLATION = list(basis())


def interpolate(vals):
    v = plus(*(times(p, a) for p, a in zip(INTERPOLATION, vals)))
    for i, a in enumerate(vals):
        require(sum(x*i**j*8**(8-j) for j, x in enumerate(v))
                == a*factorial(8)*8**8, "interpolation")
    return v


def bernstein_map(i):
    # Multiply degree-36 Bernstein coefficients by M to give an integer matrix.
    # First expand w^d = ((i+t)/4)^d, then elevate each t^j to degree 36.
    mat = [[0]*(DEG+1) for _ in range(DEG+1)]
    for k, row in enumerate(mat):
        for d in range(DEG+1):
            for j in range(min(k, d)+1):
                row[d] += (M//(4**d*comb(DEG, j)))*comb(d, j)*i**(d-j)*comb(k, j)
        require(row[0] == M and row[1]*4*DEG == M*(DEG*i+k), "Bernstein control")
    return mat


MAPS = [bernstein_map(i) for i in range(4)]


def interval(p, mat, denom):
    require(len(p) <= DEG+1, "polynomial degree")
    v = [sum(a*b for a, b in zip(p, row)) for row in mat]
    return F(min(v), M*denom), F(max(v), M*denom)


def read_samples(path):
    src = {}
    for row in Path(path).read_text().splitlines():
        j, label, n, *values = row.split()
        key = (int(j), label, int(n))
        require(key not in src and len(values) == (9 if label in "GA" else 5), "witness")
        src[key] = tuple(map(int, values))
    require(len(src) == 3*4*65, "witness count")
    return src


def build(j, label, nodes, V):
    A, *Y = [interpolate(x) for x in zip(*nodes)]
    m = len(Y)
    C = [j, 1]
    CC = mul(C, C)
    Z = times(mul(CC, A), -1) if label == "G" else times(A, 16)
    # c=C/4, a=A/L, z=Z/B, y=Y/L. Coordinates below are against raw H,
    # with a common denominator R for both residual and test vector.
    r = ([times(C, R//(8*D))]
         + [times(mul(Z, y), 2*D) for y in Y]
         + [times(y, -B*2*D) for y in Y]
         + [times(mul(C, y), B//4) for y in Y])
    W = R*R*R0*NORMS["A" if label == "G" else label]
    # The Gram entries are already scaled by R0.
    prod = {(i, k): mul(x, r[k]) for i, x in enumerate(r) for k in range(i, len(r))}
    squares = {}
    for h, tab in V.items():
        high = 2*m+1 if h else 0
        require(len(tab) == (3*m+1-high)**2, "bucket cardinality")
        squares[h] = plus(*(times(prod[i, k], v if i == k else 2*v)
                            for (i, k), v in tab.items() if i <= k and v))
    # q_i is opposite in sign to the coordinate of K u_i in the residual.
    # v has two copies of its zeroth term. Q/W = <q, r + cx>/N.
    Q = plus(*(times(prod[min(i+m, k), max(i+m, k)],
                     -V[0][i, k]*(2 if k == 0 else 1))
               for i in range(1, m+1) for k in range(len(r))))
    pole = ([-3*L*B*W//2] if label == "G" else
            times(CC, 3*L*B*W//32) if label == "A" else [0])
    f = plus(mul(A, plus([6*B*W], times(Z, -W), times(Q, -B))), pole)
    return A, Z, f, squares, W


def floor(x):
    return (x*T).__floor__()


def ceil(x):
    return (x*T).__ceil__()


def cell(label, mat, A, Z, f, squares, W):
    lower, upper = interval(A, mat, L)
    if label == "G":
        require(F(1, 5) <= lower <= upper <= F(3, 10), "ground chart")
    else:
        require(1 <= lower <= upper <= F(49, 8), "positive chart")
    zz = interval(Z, mat, B)[1]
    require(zz < GAMMA, "separation")
    error_f = max(map(abs, interval(f, mat, L*B*W)))/lower
    pieces = {}
    for h, p in squares.items():
        d = GAMMA+(h-33 if h else 0)-zz
        top = interval(p, mat, W)[1]
        require(d > 0 and top >= 0, "square and denominator")
        pieces[h] = top/d
    low = pieces.pop(0)
    return (floor(lower), ceil(upper), ceil(zz), ceil(error_f), ceil(low),
            ceil(sum(pieces.values())))


def certify(residuals, witnesses):
    data = tables(residuals)
    proposals = read_samples(witnesses)
    for cap in (3, 4, 5):
        for label in "GAET":
            block = "A" if label == "G" else label
            V = {h: matrix for (k, tag, h), matrix in data.items()
                 if (k, tag) == (cap, block)}
            require(len(V) == 31 and 0 in V and min(h for h in V if h) >= 43, "buckets")
            for j in range(8):
                args = build(j, label, [proposals[cap, label, 8*j+i] for i in range(9)], V)
                for i, mat in enumerate(MAPS):
                    print(cap, label, 4*j+i, *cell(label, mat, *args))
            sys.stdout.flush()


def summarize():
    raw = Path("primary.txt").read_bytes()
    require(raw == Path("independent.txt").read_bytes(), "different readers")
    cells = {}
    for line in raw.decode().splitlines():
        j, tag, m, *a = line.split()
        key = int(j), tag, int(m)
        require(key not in cells and len(a) == 6, "repeated or short row")
        cells[key] = tuple(map(int, a))
    require(len(cells) == 384, "cell count")
    print("matched cells", len(cells))
    print("positive shell corrections", sum(q[-1] > 0 for q in cells.values()))
    require(cells[5, "A", 31][-1] > 0, "uncut control")
    for j in (3, 4, 5):
        failures = set()
        for tag in "GAET":
            err = [sum(cells[j, tag, m][-3:]) for m in range(32)]
            bound = (2 if tag == "G" else 39)*T//10**6
            missed = [i for i, v in enumerate(err) if v > bound]
            failures.update(missed)
            m = err.index(max(err))
            print(j, tag, "peak", m, err[m], "parts", *cells[j, tag, m][-3:],
                  "missed", missed)
        limit = min(failures, default=32)
        print("cap", j, "consecutive length in sixteenths", limit,
              "later passes", sorted(set(range(limit, 32))-failures))
    print("cap five last A", *cells[5, "A", 31])


if __name__ == "__main__":
    if sys.argv[1] == "certify":
        certify(*sys.argv[2:])
    else:
        require(sys.argv[1] == "compare", "mode")
        summarize()

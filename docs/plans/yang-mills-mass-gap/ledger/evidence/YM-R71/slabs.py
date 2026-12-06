"""Exact periodic slab and winding checks on a Z2 square, with normalized Haar."""
from fractions import Fraction as R
from functools import lru_cache

U = R(1, 2)
V = R(1, 3)
STATES = range(16)
IDENTITY = ((1, 0), (0, 1))


def flux(x):
    return (-1) ** x.bit_count()


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def power(a, n):
    out = tuple(tuple(int(i == j) for j in range(len(a))) for i in range(len(a)))
    while n:
        if n & 1:
            out = multiply(out, a)
        n //= 2
        if n:
            a = multiply(a, a)
    return out


def product(xs):
    ans = 1
    for x in xs:
        ans *= x
    return ans


def eval_poly(poly, z):
    return sum(v * z**k for k, v in enumerate(poly))


def poly_mul(a, b, bound):
    c = [0] * min(bound + 1, len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b[:len(c) - i]):
            if i + j < len(c):
                c[i+j] += x*y
    return c


@lru_cache(maxsize=None)
def slab(n, v):
    # Normalized single-step temporal transitions on the sixteen square-link states.
    def transition(x, y):
        return product((1 + U * (-1)**(((x ^ y) >> e) & 1))/2 for e in range(4))
    bare = tuple(tuple(transition(x,y) for y in STATES) for x in STATES)
    dressed = tuple(tuple((1 + v*flux(x))*bare[x][y] for y in STATES) for x in STATES)
    bare_n = power(bare, n)
    dressed_n = power(dressed, n)
    matrix = []
    for x in (0, 1):  # representatives of the even and odd spatial square flux
        row = []
        for y_flux in (1, -1):
            coefficients = [R(0)] * 6
            for y in STATES:
                if flux(y) != y_flux:
                    continue
                # Integrate conditional bridges with the normalized electric law.
                magnetic = dressed_n[x][y] / bare_n[x][y] - 1
                factors = [((-1)**(((x ^ y) >> e) & 1))*U**n for e in range(4)]
                assert bare_n[x][y] == product(1 + r for r in factors)/16
                poly = [1]
                for mark in [*factors, magnetic]:
                    poly = poly_mul(poly, [1, mark], 5)
                for k, coeff in enumerate(poly):
                    coefficients[k] += R(coeff, 16)
            row.append(coefficients)
        matrix.append(row)
    return matrix


def trace_series(blocks, bound):
    # Formal product of 2 by 2 polynomial matrices, truncated only after convolution.
    out = [[[1], [0]], [[0], [1]]]
    for block in blocks:
        new = [[None,None],[None,None]]
        for i in range(2):
            for j in range(2):
                a = poly_mul(out[i][0], block[0][j], bound)
                b = poly_mul(out[i][1], block[1][j], bound)
                new[i][j] = [x+y for x,y in zip(a,b)]
        out = new
    return [a+b for a,b in zip(out[0][0],out[1][1])]


def log_series(z):
    assert z[0] == 1
    out = [R(0)] * len(z)
    for n in range(1, len(z)):
        out[n] = z[n] - R(1,n)*sum(j*out[j]*z[n-j] for j in range(1,n))
    return out


def trace_at(blocks, marks):
    out = IDENTITY
    for block, z in zip(blocks, marks):
        out = multiply(out, [[eval_poly(p,z) for p in row] for row in block])
    return out[0][0] + out[1][1]


def run(v):
    lengths = (2,3,2,2,3)
    m, t = len(lengths), sum(lengths)
    blocks = [slab(n,v) for n in lengths]
    # The normalized direct flux transfer is independent of the marked expansion.
    signs = (1,-1)
    direct = [[(1+v*x)*(1+U**4*x*y)/2 for y in signs] for x in signs]
    for reps in (1, 2):
        actual = trace_at(blocks*reps, [1]*(m*reps))
        direct_n = power(direct, reps*t)
        assert actual == direct_n[0][0] + direct_n[1][1]
    for j in range(m):
        marks = [R(i+2, i+3) for i in range(m)]
        marks[j] = 0
        assert trace_at(blocks,marks)**2 == trace_at(blocks*2,marks*2)
    bound = 4*m
    one = log_series(trace_series(blocks,bound))
    double = log_series(trace_series(blocks*2,bound))
    defect = [2*x-y for x,y in zip(one,double)]
    assert all(a == 0 for a in defect[:m])
    degree = next(i for i,x in enumerate(defect) if x)
    if v == 0:
        assert degree == 4*m and defect[degree] == 2*U**(4*t)
    print(f"spatial_weight={v} slab_lengths={lengths} short_time={t}")
    print(f"short_Z={trace_at(blocks,[1]*m)}")
    print(f"first_nonzero_log_coefficient_degree={degree} coefficient={defect[degree]}")
    print(f"direct flux traces agree at both periods; all {m} missing-slab identities pass")


if __name__ == "__main__":
    delta = R(1,100*257**2)
    q = R(3,4)**80
    x = R(160, 2**31)
    assert (1+q)/(1-q)**3 - 1 < delta and x/(1-x) < delta
    t, m = 65536, 65536//80
    assert m == 819 and 8*6*(2*t)**3*m < 2**(m-750)
    print("finite SU2 example: both mark bounds < delta and cost < 2^(-750)")
    run(R(0))
    run(V)

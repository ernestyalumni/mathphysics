"""YM-R428c E. Directed O(3) full-action bounds and registered comparisons."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, isqrt
from pathlib import Path
import sys

from column import BETAS, polynomials

DS = (32, 64, 96)
LS = (4, 8, 16, 32, 64, 128, 256, 512)
UNIT = 10**15
ROOT = 10**18


def ceil_div(a, b):
    return -(-a//b)


def ceil_out(q):
    return ceil_div(UNIT*q.numerator, q.denominator)


def root(q, n):
    """Outward grid by taking integer roots of the floor of the scaled power."""
    assert n in (2, 4) and q >= 0
    z = q*ROOT**n
    a = isqrt(z.numerator//z.denominator)
    if n == 4:
        a = isqrt(a)
    if a**n < z:
        a += 1
    assert a**n >= z and (a == 0 or (a-1)**n < z)
    return Q(a, ROOT)


@lru_cache(None)
def il(l, b, upper=False):
    f = b**l
    for j in range(1, 2*l+2, 2):
        f /= j
    s = f
    for j in range(1, 25):
        f *= b*b/(2*j*(2*l+2*j+1))
        s += f
    if upper:
        assert l == 0 and 0 <= b <= 8
        s += (f*b*b/(50*51))/(1-b*b/(52*53))
    return s


@lru_cache(None)
def reference(b):
    norm = il(0, 2*b, True)
    A = sum((2*l+1)*(il(l,b)*il(l,2*b))**2 for l in range(9))/norm
    B = root(norm**2*il(0,4*b,True), 2)
    assert 0 < A <= B
    return A, B


def read(path):
    out = {}
    for line in path.read_text().splitlines():
        j, k, m, K, num, den = map(int, line.split())
        key = Q(j,k), m, K
        assert key not in out and den > 0 and num > 0
        out[key] = Q(num, den)
        if j == 0:
            assert out[key] == 1
    assert set(out) == set(product(BETAS, (1,2), (3,4)))
    return out


def bound(beta, m, K, R, omit=False):
    p, c = polynomials(beta)
    eps = beta**13/factorial(13)/(1-beta/14)
    a = sum(p)**m * max(c[K+1:]) * c[0]**(m-1)
    b = (sum(p)**m - sum((2*l+1)*c[l] for l in range(K+1))**m)*c[0]**m
    assert a >= 0 and b >= 0
    delta = root(a**3*b,4) if not omit else Q(0)
    return ((1+eps)**(2*m)*(root(R,4)+delta))**(4//m)


def retained(D, L, q, ratio, wrong_rank=False):
    # Avoid gcd of very large powers. Compare the rational numerator and
    # denominator directly. ratio is upper sqrt(Tr T2^2) divided by lower lambda2.
    if q >= 1:
        assert ratio >= 1
        return UNIT, 0, 0
    pre = min((D if wrong_rank else D**2)*q, D*ratio)
    power = L//2-1
    a = pre.numerator*q.numerator**power
    b = pre.denominator*q.denominator**power
    return min(UNIT, ceil_div(UNIT*a, b)), int(2*a < b), int(10*a < b)


def rows(values, omit=False, wrong_rank=False):
    for (beta, m, K), R in sorted(values.items()):
        A, B = reference(beta)
        U = bound(beta, m, K, R, omit)
        q = U/A**2
        for D, L in product(DS, LS):
            yield (int(10*beta), m, K, D, L, ceil_out(U), ceil_out(q),
                   *retained(D,L,q,B/A,wrong_rank))


def compare(source, expected):
    actual = {tuple(map(int, line.split())) for line in source.read_text().splitlines()}
    if len(actual) != 672 or actual != expected:
        raise ValueError(("mismatch", next(iter(actual-expected), None),
                          next(iter(expected-actual), None)))


def main(folder):
    assert __debug__
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    values = read(folder/"column.txt")
    assert values == read(folder/"oracle.txt")
    print("28 exact fourth traces matched")
    registered = set(rows(values))
    with (folder/"bounds.txt").open("w") as f:
        for row in sorted(registered):
            print(*row, file=f)
    compare(folder/"independent.txt", registered)
    print(len(registered), "directed results and decisions matched")
    for error in ["omit", "wrong_rank"]:
        changed = set(rows(values, **{error: True}))
        try:
            compare(folder/"independent.txt", changed)
        except ValueError:
            print("rejected", error, len(registered-changed))
        else:
            raise AssertionError("ineffective mutant")
    lookup = {row[:5]:row[5:] for row in registered}
    with (folder/"best.txt").open("w") as f:
        for beta in BETAS:
            j = int(beta*10)
            caps = {(m,K): bound(beta,m,K,values[beta,m,K]) for m,K in product((1,2),(3,4))}
            print("q", j, *[lookup[j,m,K,96,64][1] for m,K in product((1,2),(3,4))])
            for D in DS:
                chosen = []
                for L in LS:
                    m,K = min(product((1,2),(3,4)), key=lambda p: caps[p])
                    v = lookup[j,m,K,D,L]
                    chosen.append(v)
                    print(j,D,L,m,K,*v, file=f)
                if D == 96:
                    print("D96", j, *(v[2] for v in chosen), "first",
                          *(next((L for L,v in zip(LS,chosen) if v[t]), None) for t in [3,4]))
    def passes(j, L, t):
        return any(lookup[j,m,K,96,L][t] for m,K in product((1,2),(3,4)))
    print("E1-4", bool(passes(20,64,4)), bool(passes(14,128,3)), not passes(6,64,3),
          bound(Q(2),2,4,values[2,2,4]) < bound(Q(2),1,4,values[2,1,4]))


if __name__ == "__main__":
    main(Path(sys.argv[1]))

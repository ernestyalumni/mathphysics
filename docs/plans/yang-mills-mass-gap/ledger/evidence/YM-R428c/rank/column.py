"""Pinned O(3) column integrals in a polynomial angular basis, exact rationals."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, comb, lcm
from pathlib import Path
import sys

BETAS = (Q(0), Q(3,5), Q(6,5), Q(7,5), Q(3,2), Q(8,5), Q(2))
P = 12


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v:
                    c[i+j] += u*v
    return tuple(c)


@lru_cache(None)
def leg(l, m=0):
    """2**l times the |m|-th derivative of the Legendre polynomial."""
    m = abs(m)
    assert m <= l
    p = [0]*(l-m+1)
    for j in range((l-m)//2+1):
        n = l-2*j
        p[n-m] = ((-1)**j*comb(l,j)*comb(2*l-2*j,l)*factorial(n)//factorial(n-m))
    return tuple(p)


@lru_cache(None)
def norm(a):
    l, m = a
    m = abs(m)
    return Q(4**l*factorial(l+m), (2*l+1)*factorial(l-m))


@lru_cache(None)
def integral(p):
    return sum((Q(p[k], k+1) for k in range(0, len(p), 2)), Q(0))


@lru_cache(None)
def gaunt_poly(args):
    p = (1,)
    k = 0
    for l, m in args:
        p = multiply(p, leg(l, m))
        k += m
    assert k % 2 == 0
    k //= 2
    # The square roots from the associated harmonics cancel.
    return multiply(p, tuple(0 if i%2 else (-1)**(i//2)*comb(k,i//2) for i in range(2*k+1)))


def indices(*args):
    return tuple(sorted((l,abs(m)) for l,m in args))


def polynomials(beta):
    p = tuple(beta**i/factorial(i) for i in range(P+1))
    c = tuple(integral(multiply(p, leg(l)))/2**l for l in range(P+1))
    assert min(c) >= 0 and sum((2*l+1)*a for l, a in enumerate(c)) == sum(p)
    assert max(c) == c[0]
    return p, c


def moment4(h):
    # A common denominator makes the two dense contractions integer-only.
    d = lcm(*(q.denominator for row in h for q in row))
    a = [[q.numerator*(d//q.denominator) for q in row] for row in h]
    n = len(a)
    cols = list(zip(*a))
    square = [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]
    return Q(sum(square[i][j]*square[j][i] for i in range(n) for j in range(n)), d**4)


def pinned(beta, m, K, fault=False):
    p, c = polynomials(beta)
    if fault and beta == 0:
        raise ValueError("use nonzero beta")
    single = [(l,k) for l in range(K+1) for k in range(-l,l+1)]
    basis = defaultdict(list)
    for state in product(single, repeat=m):
        total = sum(k for l,k in state)
        basis[total].append(state)
    if fault:
        basis[-m*K].pop()
    if sum(map(len,basis.values())) != (K+1)**(2*m):
        raise ValueError("missing magnetic partner")

    @lru_cache(None)
    def north(args):
        return integral(multiply(p, gaunt_poly(args)))

    def field(a, b):
        # Same total azimuth on the two sides. The vertical leg is fixed by its shift.
        if m == 1:
            return north(indices(a[0], b[0]))
        r = a[0][1]-b[0][1]
        lo = max(abs(r), *(abs(l-u) for (l,k),(u,v) in zip(a[1:],b[1:])))
        hi = min(P,a[1][0]+b[1][0])
        z = Q(0)
        for j in range(lo, hi+1):
            if (a[1][0]+b[1][0]+j) % 2:
                continue
            bond = (j,r)
            z += (c[j]/norm(bond) * north(indices(a[0], b[0], bond))
                  *integral(gaunt_poly(indices(a[1], b[1], bond))))
        return z

    trace = Q(0)
    fourth = Q(0)
    for t, group in sorted(basis.items()):
        if t < 0:
            continue
        mult = 1 if t == 0 else 2
        assert len(group) == len(basis[-t])
        block = []
        for a in group:
            scale = Q(1)
            for v in a:
                scale *= c[v[0]]/norm(v)
            block.append([scale*field(a,b) for b in group])
        trace += mult*sum(block[i][i] for i in range(len(group)))
        fourth += mult*moment4(block)
    ck = sum((2*l+1)*c[l] for l in range(K+1))
    assert trace == (ck*c[0])**m
    assert 0 < fourth <= trace**4
    return fourth


def main(directory):
    assert __debug__
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    with (Path(directory)/"column.txt").open("w") as f:
        for beta, m, K in product(BETAS, (1, 2), (3, 4)):
            r = pinned(beta, m, K)
            print(beta.numerator, beta.denominator, m, K, r.numerator, r.denominator, file=f, flush=True)
            print(beta, m, K, f"{float(r):.8g}", flush=True)
    try:
        pinned(Q(2), 2, 4, True)
    except ValueError as e:
        assert str(e) == "missing magnetic partner"
        print("rejected", e)
    else:
        raise AssertionError("undetected magnetic fault")


if __name__ == "__main__":
    main(sys.argv[1])

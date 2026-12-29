"""Independent finite algebra checks, standard library only. No lattice data."""
from fractions import Fraction as Q
from itertools import product
from math import prod, comb


def count_columns(r):
    # Enumerate the kernels by binary subset sums, without Gaussian elimination.
    d = b = 0
    for columns in product(range(2**r), repeat=4):
        sums = {0}
        for x in columns:
            sums |= {y ^ x for y in sums}
        d += len(sums) == 16
        b += len(sums) == 8 and 0 in columns
    triple = prod(2**r - 2**j for j in range(3))
    assert (d, b) == (triple * (2**r - 8), 4 * triple)
    print("rank, D, B, D/B:", r, d, b, Q(d,b))


def inverse(k, leak, length):
    # Compose the actual edge channels on one row of the translation group.
    row = [Q(1)] + [Q(0)] * (k-1)
    edge = [1-leak + leak/k] + [leak/k] * (k-1)
    for _ in range(length):
        row = [sum(row[i^j]*edge[j] for j in range(k)) for i in range(k)]
    a = (1-leak)**length
    restored = [(v-(1-a)/k)/a for v in row]
    assert restored == [1] + [0]*(k-1)
    print("one line inverted:", k, leak, length)


for r in (4,5):
    count_columns(r)
    for ell in (Q(0),Q(1,7),Q(2,3)):
        inverse(2**r, ell, 4)

s = Q(16*11,30)-Q(1,16)  # pi squared < 10
assert s > Q(45,8) and Q(4,5)*s > Q(9,2) and Q(8,3)*s > 15
assert Q(44,45)**32 > Q(44,100) > Q(44,45)**64
assert 4 * Q(1,3**15)/(1-Q(1,3**11)) < Q(1,10**6)
c = Q(169,10)
q = c*Q(591,10000)
assert q == Q(99879,100000)
assert q**1024 > c/100 > q**2048
# Independent upper bound using only degree 3 of (1+x)^2048, x=1/q-1.
assert sum(comb(2048,i)*(1/q-1)**i for i in range(4)) > 100/c
print("s lower bound, q, dyadic multiplier:", s, q, 2048)


def signed_tensor():
    # All 16^4 possible predictions, including tilted and deficient tuples.
    # a = (1-1/7)^4. Apply (2) as an integer numerator, then apply
    # the forward channel in reverse axis order. Check every entry.
    k = 16
    num, den = 6**4, 7**4
    f = []
    # For each triple find its annihilator directly by parity.
    signs = [[(-1)**bin(w & x).count("1") for x in range(k)] for w in range(k)]
    normal = {}
    for triple in product(range(k), repeat=3):
        annihilator = [w for w in range(1,k)
                       if all(signs[w][x] == 1 for x in triple)]
        if len(annihilator) == 1:
            normal[triple] = annihilator[0]
    assert len(normal) == 2520
    for cols in product(range(k), repeat=4):
        basis = {}
        for x in cols:
            while x and x.bit_length() in basis:
                x ^= basis[x.bit_length()]
            if x:
                basis[x.bit_length()] = x
        f.append(101 if len(basis)==4 else -200 if len(basis)==3 and 0 in cols else 0)
        # 8 * 100 * f_original = sum over four choices in (5).
        score = 0
        for i, x in enumerate(cols):
            nu = normal.get(cols[:i]+cols[i+1:])
            if nu:
                score += 1-201*signs[nu][x]-100*sum(
                    signs[w][x] for w in range(1,k) if w != nu)
        assert score == 8*f[-1]
    print("character identity:", len(f), "entries")
    assert (f.count(101), f.count(-200)) == (20160, 10080)

    def channel(v, stride, top, bottom):
        out = [0]*len(v)
        for start in range(0, len(v), stride*k):
            for offset in range(stride):
                line = range(start+offset, start+stride*k, stride)
                total = sum(v[i] for i in line)
                for i in line:
                    out[i] = k*top*v[i] + (bottom-top)*total
        return out  # denominator k * bottom

    v = f
    for axis in range(4):
        v = channel(v, k**axis, den, num)
    assert max(map(abs, v)) <= 200*(k*(2*den-num))**4
    for axis in reversed(range(4)):
        v = channel(v, k**axis, num, den)
    assert v == [x*(k*k*num*den)**4 for x in f]
    print("signed tensor restored:", len(v), "entries")


signed_tensor()


def triple_obstruction():
    from collections import Counter
    views = [Counter() for _ in range(4)]
    b = d = 0
    for x, y, z in product(range(16), repeat=3):
        t = x ^ y ^ z
        cols = (x, y, z, 1-t if t in (0, 1) else t)
        for i in range(4):
            views[i][cols[:i]+cols[i+1:]] += 1
        span = {0}
        for v in cols:
            span |= {w ^ v for w in span}
        b += 0 in cols and len(span) == 8
        d += len(span) == 16
    assert all(len(view) == 4096 and set(view.values()) == {1} for view in views)
    assert (b,d) == (168,0)
    print("four uniform triples, B, D:", b, d)


triple_obstruction()


def one_line():
    # Work directly from the return threshold through (7), avoiding
    # the closed-form simplification in (8).
    for target, tau in [(629, Q(1,45)), (635, Q(591,10000))]:
        e = Q(16*target,9999)-1
        d = Q(1)
        for k in (1, 2, 4):
            d -= Q(k,16)*(d+e)
        assert d == (315-197*e)/512 > e
        assert (d+e)/(d-e) < 1+tau
        assert e < 315*tau/(1024+709*tau)
        print("return numerator, excess, ratio ceiling:", target, e, (d+e)/(d-e))

    # Exact finite analogue of (6). Two disconnected regular orbits,
    # a nonscalar symmetric half-kernel, and a shift on one boundary.
    def half(i,j):
        return (1+(i^j)%7)*(1+(i//16)*(j//16))

    values = [sum(half(i,j)*half(j,i^g) for i,j in product(range(32),repeat=2))
              for g in range(16)]
    for w in range(16):
        chi = [(-1)**bin(w & g).count("1") for g in range(16)]
        moment = sum(a*b for a,b in zip(chi,values))
        norm = sum(sum(chi[g]*half(i^g,j) for g in range(16))**2
                   for i,j in product(range(32),repeat=2))
        assert 16*moment == norm
    print("projection identity: 16 characters")


one_line()


def determinant_extremizer():
    # Unnormalised integer weights at t=1/3. Check every spatial
    # triple, each character, and the joint equality in (8).
    zero = total = b = d = 0
    signs = [[(-1)**bin(x & w).count("1") for x in range(16)] for w in range(16)]
    for cols in product(range(16), repeat=3):
        span = {0}
        for x in cols:
            span |= {v ^ x for v in span}
        row = []
        for x in range(16):
            rank_size = len(span) * (1 if x in span else 2)
            weight = 2 if rank_size == 16 else 4
            row.append(weight)
            if rank_size == 16:
                d += weight
            if rank_size == 8 and (x == 0 or 0 in cols):
                b += weight
        zero += row[0]
        total += sum(row)
        assert all(sum(a*v for a,v in zip(chi,row)) >= 0 for chi in signs)
    lam = Q(2*b,d)
    e = Q(16*zero,total)-1
    assert lam == 2 and e == 315*(lam-1)/(709*lam+315)
    print("determinant tilt: ratio, excess:", lam, e)


determinant_extremizer()


def joint_bound():
    # Uniform background minus full rank and all-one character patterns.
    # A deleted all-one pattern contributes a nonnegative Fourier
    # coefficient on its own character in each one-column slice.
    mass = zero = triple = full = short = 0
    ones = [sum(1 << w for w in range(1,16) if bin(w & x).count("1") % 2)
            for x in range(16)]
    for x,y,z in product(range(16), repeat=3):
        span = {0, x, y, z, x^y, x^z, y^z, x^y^z}
        independent = len(span) == 8
        for g in range(16):
            det = independent and g not in span
            common = ones[x] & ones[y] & ones[z] & ones[g]
            weight = 32 - 3*det - bin(common).count("1")
            mass += weight
            zero += weight * (g == 0)
            triple += weight * independent
            full += weight * det
            short += weight * (independent and g == 0)
    d, e = Q(triple,mass), Q(16*zero,mass)-1
    delta = d-(315-197*e)/512
    assert delta > 0 and d > e
    assert Q(8*short,full) == (d+e-delta)/(d-e+Q(32,11)*delta)
    print("joint bound attained, rank surplus:", delta)


joint_bound()

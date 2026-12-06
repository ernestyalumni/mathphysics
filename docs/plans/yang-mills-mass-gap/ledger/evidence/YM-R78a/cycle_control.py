"""Finite checks for the width-one marked SU(2) transfer, using exact rational arithmetic."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def bessel(d, x, terms=36):
    """Outward rational enclosure for I_d(x), x in {1, 2}."""
    term = Q(x, 2) ** d / factorial(d)
    total = term
    for k in range(1, terms):
        term *= Q(x*x, 4*k*(d+k))
        total += term
    ratio = Q(x*x, 4*terms*(d+terms))
    return total, total + term*ratio/(1-ratio)


def compact_coefficient(g, cycles, m, cutoff=12):
    exponent = g*m
    low_norm, high_norm = bessel(1, 1)
    low = high = Q(0)
    for d in range(2, cutoff+1):
        lo, hi = bessel(d, 1)
        low += (lo/high_norm)**exponent
        high += (hi/low_norm)**exponent
    # Termwise series comparison gives I_(d+1)/I_d <= 1/[2(d+1)].
    first = (bessel(cutoff+1, 1)[1]/low_norm)**exponent
    high += first / (1-Q(1, 2*(cutoff+2))**exponent)
    return 2*cycles*low, 2*cycles*high


def decimal_interval(interval, digits):
    scale = 10**digits
    lo, hi = interval
    a = (lo*scale).__floor__()
    b = (hi*scale).__ceil__()
    assert b-a <= 2
    return f"[{a}/{scale}, {b}/{scale}]"


def periodic_cycles(side):
    nodes = set(product(range(side), repeat=3))
    neighbors = {v: set() for v in nodes}
    for v in nodes:
        for axis in range(3):
            u = list(v)
            u[axis] = (u[axis]+1) % side
            u = tuple(u)
            neighbors[v].add(u)
            neighbors[u].add(v)
    by_size = {3: set(), 4: set()}
    def visit(path):
        v = path[-1]
        if len(path) >= 3 and path[0] in neighbors[v]:
            edges = frozenset(tuple(sorted((p,q))) for p,q in zip(path, path[1:]+path[:1]))
            by_size[len(path)].add(edges)
        if len(path) < 4:
            for u in neighbors[v]:
                if u not in path and u > path[0]:
                    visit(path+[u])
    for v in nodes:
        visit([v])
    return tuple(len(by_size[k]) for k in (3,4))


def add(a, b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]


def mul(a,b):
    out = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def matmul(a,b):
    return [[add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j])) for j in range(2)] for i in range(2)]


def finite_square():
    states = [[h,1,1,1] for h in (1,-1)]
    matrix = []
    u = Q(1,2)
    for x in states:
        row = []
        for y in states:
            body = [0]
            for gauges in product((-1,1), repeat=4):
                term = [1]
                for i in range(4):
                    term = mul(term,[1,u*x[i]*gauges[i]*y[i]*gauges[(i+1)%4]])
                body = add(body,term)
            # Sixteen gauges and Haar probability 1/2 for the target orbit.
            magnetic = [1, Q(2)**prod(x)-1]
            row.append(mul(magnetic,[a/32 for a in body]))
        matrix.append(row)
    short=matmul(matrix,matrix)
    double=matmul(short,short)
    zs=add(short[0][0],short[1][1])
    zd=add(double[0][0],double[1][1])
    defect=add(mul(zs,zs),[-e for e in zd])
    assert zs[0]==zd[0]==1
    assert all(x==0 for x in defect[:8])
    assert defect[8]==2*u**8==Q(1,128)
    return defect[8]


def main():
    for side, expected in [(3,(27,81)),(4,(0,240)),(5,(0,375)),(6,(0,648))]:
        counts=periodic_cycles(side)
        assert counts==expected
        print(f"periodic side {side}: triangles={counts[0]} four-cycles={counts[1]}")
    loop=compact_coefficient(1,2,2)
    z1,Z1=bessel(0,1)
    z2,Z2=bessel(0,2)
    n,N=bessel(1,1)
    closed=(2*(z2-Z1**2)/N**2-4, 2*(Z2-z1**2)/n**2-4)
    assert max(loop[0],closed[0])<min(loop[1],closed[1])
    for label,coeff in [('one-site two-loop',loop),('one-site addition formula',closed),
                        ('one square',compact_coefficient(4,1,2)),
                        ('cubic side 5',compact_coefficient(4,375,2))]:
        print(label,decimal_interval(coeff,19))
    print('Z2 square, nonzero spatial coupling, first coefficient',finite_square())


if __name__=='__main__':
    main()

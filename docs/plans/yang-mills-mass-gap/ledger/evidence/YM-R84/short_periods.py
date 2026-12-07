"""Exact finite Wilson transfer and shorter-time full-tail certificate. Standard library only."""
from fractions import Fraction as F
from itertools import product


def multiply(left, right):
    columns = list(zip(*right))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns]
            for row in left]


def trace_power(mat, n):
    size = len(mat)
    acc = [[int(i == j) for j in range(size)] for i in range(size)]
    while n:
        if n % 2:
            acc = multiply(acc, mat)
        n //= 2
        if n:
            mat = multiply(mat, mat)
    return sum(acc[i][i] for i in range(size))


def face_weight(left, right):
    # One integer-scaled plaquette weight.  w(+)=3 and w(-)=1.
    return 3 if left == right else 1


def pair_transfer():
    pairs = list(product(range(2), repeat=2))
    return [[face_weight(y[0], y[1])**2
             * face_weight(y[0], v[0]) * face_weight(y[1], v[1])
             for v in pairs] for y in pairs]


def full_transfer():
    states = list(product(range(2), repeat=5))
    # The first of the two x-links is the tree edge, fixed to 0.
    def entry(u, v):
        x, y0, y1, z0, z1 = u
        spatial = face_weight(y0, y1)**2 * face_weight(z0, z1)**2
        edge_left = (0, x, y0, y1, z0, z1)
        edge_right = (0, *v)
        temporal = 0
        for d in range(2):
            weight = 1
            for k, (a, b) in enumerate(zip(edge_left, edge_right)):
                weight *= face_weight(a, b ^ (d if k < 2 else 0))
            temporal += weight
        return spatial * temporal
    return [[entry(u, v) for v in states] for u in states]


def main():
    link = [[10, 6], [6, 10]]
    pair = pair_transfer()
    def z(n):
        return trace_power(link, n) * trace_power(pair, n)**2
    full = full_transfer()
    for n in (1, 2, 4, 8, 12, 16):
        assert trace_power(full, n) == z(n)
    b = 4
    # Enclose the dimensionless s_j=Z_{jb}/Z_{4b}^{j/4} by fourth powers.
    centers = [F(180663,100000), F(123635,100000), F(106175,100000)]
    width = F(1,100000)
    for j, low in enumerate(centers, start=1):
        fourth = F(z(j*b)**4,z(4*b)**j)
        assert low**4 < fourth < (low+width)**4
    kappa, c = F(49,50), F(29,100)
    s1, s2, s3 = centers
    # Round each negative term outward; allow an extra 10^-4 in every input.
    err = F(1,10000)
    lower_F = (1 - (2*c+kappa)*(s3+width+err)
               + (c*c+2*kappa*c)*(s2-err)
               - kappa*c*c*(s1+width+err))
    assert lower_F > F(1,1000)
    cap = (1/kappa**4-1)**2
    assert cap < F(71,10000)
    print('scale-free F lower with absolute error 1/10000',float(lower_F))
    print('scale-free upper bound on u32',float(cap))
    raw_bound = (F(z(3*b)**4, z(4*b)**3) - 1)**2
    assert raw_bound > F(1,90)
    print('unshifted-filter bound on u32',float(raw_bound))
    # e^H=Z_m^2/Z_{2m}.  1+t <= e^t <= (1-t)^-1 for 0<=t<1.
    ratios = {m: F(z(m)**2,z(2*m)) for m in (16,32)}
    assert ratios[16] > F(45,44) and ratios[32] < F(46,45)
    for m, ratio in ratios.items():
        print('period',m,'exp(H)',float(ratio))
    p=(F(5,9),F(2,9),F(2,9))
    q=(F(61,117),F(40,117),F(16,117))
    assert sum(p)==sum(q)==1
    assert sum(v*v for v in p)==sum(v*v for v in q)==F(11,27)
    assert 2*F(2,5)**8 < F(1,90)
    assert 44*40**8 > 61**8
    print('equal shorter purity',F(11,27),'opposite H8 threshold sides')
    print('PASS')


if __name__ == '__main__':
    main()

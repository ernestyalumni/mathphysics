"""Plaquette-star witnesses and rigorous hemisphere intervals for normalized SU(2)."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def atan_box(q):
    terms = [F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(32)]
    lower = sum(terms)
    return lower, lower + F(1, 65*q**65)


def pi_box():
    a, b = atan_box(5)
    c, d = atan_box(239)
    return 16*a - 4*d, 16*b - 4*c


def hemisphere(beta):
    # E |X|^(m+2) / E |X|^m = (m+1)/(m+4) for X uniform on S^3's first coordinate.
    # For odd moments remove the common factor 4/(3 pi).
    degree = 50
    coeff = [F(1), F(1)]
    for m in range(degree-1):
        coeff.append(coeff[m]*F(m+1, m+4))
    den = sum(coeff[m]*beta**m/factorial(m) for m in range(0,degree+1,2))
    odd = sum(coeff[m]*beta**m/factorial(m) for m in range(1,degree+1,2))
    # Every absolute moment is <=1. Bound the omitted exponential tail in both integrals.
    tail = beta**(degree+1)/factorial(degree+1)/(1-beta/(degree+2))
    lo, hi = pi_box()
    return (4*odd/(3*hi)/(den+tail), (4*odd/(3*lo)+tail)/den)


def shift(point, axis, amount, side):
    v = list(point)
    v[axis] += amount
    if axis < 3:
        v[axis] %= side
    return tuple(v)


def face(point, a, b, side):
    return [((point,a),1), ((shift(point,a,1,side),b),1),
            ((shift(point,b,1,side),a),-1), ((point,b),-1)]


def star(point, axis, side):
    e = (point,axis)
    faces = []
    for other in range(4):
        if axis == other:
            continue
        a,b = sorted((axis,other))
        for start in (point,shift(point,other,-1,side)):
            edges = face(start,a,b,side)
            sign = dict(edges)[e]
            # The normalized trace is unchanged on taking the inverse.
            # The common torus is commutative, so normalize the marked link's sign to +.
            # For arbitrary central U the other edges combine by cyclicity into one staple.
            faces.append({edge: s*sign for edge,s in edges if edge != e})
    return faces


def verify_star(point, axis, side, duration):
    faces = star(point,axis,side)
    e = (point,axis)
    peers = set().union(*(f.keys() for f in faces))
    assert len(faces) == 6 and len(peers) == 18
    assert all(0 < o[3] < duration for (o,i) in peers if i < 3)
    same_slice = [q for q in peers if q[1] < 3 and q[0][3] == point[3]]
    assert len(same_slice) == 12
    for j in peers:
        # Work in tenth roots of unity inside the diagonal SU(2) torus.
        # Exponents 0,2,4,6,8 are a complete set of fifth roots.
        values = {}
        phases = iter(range(0,10,2))
        chosen = None
        for face_index, f in enumerate(faces):
            if j in f:
                assert chosen is None
                chosen = face_index
                continue
            opposite, = [q for q in f if q[1] == axis]
            assert opposite != e and opposite not in values
            values[opposite] = f[opposite]*next(phases)
        assert j not in values and chosen is not None
        def staples(jvalue):
            values[j] = jvalue
            return [sum(sign*values.get(edge,0) for edge,sign in f.items())%10 for f in faces]
        before = staples(0)
        after = staples(5)
        assert before[chosen] == 0 and after[chosen] == 5
        assert sorted(before[:chosen]+before[chosen+1:]) == [0,2,4,6,8]
        assert before[:chosen]+before[chosen+1:] == after[:chosen]+after[chosen+1:]
    return len(peers)


def decimal_out(q, upper=False):
    scale=10**12
    v=-((-q*scale).__floor__()) if upper else (q*scale).__floor__()
    return f"{v//scale}.{v%scale:012d}"


def main():
    print("transverse-side strip-width bulk-spatial-stars single-neighbor-witnesses")
    for side,duration in product((4,6),repeat=2):
        points=[(*x,t) for x in product(range(side),repeat=3) for t in range(2,duration-1)]
        count=sum(verify_star(o,a,side,duration) for o in points for a in range(3))
        print(side,duration,3*len(points),count)
    print("beta tau-lower tau-upper full-row-18-certificate spatial-row-12-certificate")
    for beta in map(F,("1/10","2/15","1/4","1","2","3")):
        lo,hi=hemisphere(beta)
        assert lo <= hi and hi-lo < F(1,10**18)
        def decision(n):
            if n*lo>1:
                return "above-one"
            if n*hi<1:
                return "below-one"
            return "unresolved"
        print(beta,decimal_out(lo),decimal_out(hi,True),decision(18),decision(12))


if __name__ == "__main__":
    main()

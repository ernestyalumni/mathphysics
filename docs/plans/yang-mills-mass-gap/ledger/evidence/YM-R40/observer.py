"""Exact plaquette witnesses, SU(2) gauge controls and Haar moment bounds."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
from runpy import run_path

geometry = run_path(str(Path(__file__).resolve().parents[1] / "YM-R34" / "star.py"))
star = geometry["star"]
decimal_out = geometry["decimal_out"]


def detector(x):
    return (15*x-10*x**3+3*x**5)/8


def witnesses(point, axis, side):
    faces = star(point, axis, side)
    peers = set().union(*faces)
    assert len(peers) == 18 and sum(j[1] < 3 and j[0][3] == point[3] for j in peers) == 12
    for j in peers:
        varied, = [i for i, edges in enumerate(faces) if j in edges]
        rest = [i for i in range(6) if i != varied]
        observer = rest[0]
        values = {}
        for phase, i in enumerate(rest):
            opposite, = [e for e in faces[i] if e[1] == axis]
            assert opposite not in values
            values[opposite] = (2*phase*faces[i][opposite]) % 10
        assert j not in faces[observer] and all(values.get(e, 0) == 0 for e in faces[observer])
        for j_phase in (0, 5):
            values[j] = j_phase
            staples = [sum(sign*values.get(e, 0) for e, sign in face.items()) % 10 for face in faces]
            assert [staples[i] for i in rest] == [0, 2, 4, 6, 8]
            assert staples[varied] == j_phase
    return len(peers)


def quat(x, y):
    a,b,c,d=x
    p,q,r,s=y
    return (a*p-b*q-c*r-d*s, a*q+b*p+c*s-d*r,
            a*r-b*s+c*p+d*q, a*s+b*r-c*q+d*p)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def gauge_controls():
    one = (F(1), F(0), F(0), F(0))
    group = [one, (0,1,0,0), (0,0,1,0), (F(1,3),F(2,3),0,F(2,3))]
    count = 0
    for u in group:
        for orientation in (1, -1):
            links = [u if orientation == 1 else inv(u), one, one, one]
            for frame in product(group, repeat=4):
                hol = one
                for i, link in enumerate(links):
                    hol = quat(hol, quat(quat(frame[i], link), inv(frame[(i+1) % 4])))
                assert hol[0] == u[0] and detector(hol[0]) == detector(u[0])
                count += 1
    return count


def moment(k):
    assert k % 2 == 0
    m = F(1)
    for j in range(0,k,2):
        m *= F(j+1, j+4)
    return m


def response(beta):
    degree = 32
    z = sum(moment(k)*beta**k/factorial(k) for k in range(0,degree+1,2))
    def coeff(k):
        return (15*moment(k+1)-10*moment(k+3)+3*moment(k+5))/8
    a = sum(coeff(k)*beta**k/factorial(k) for k in range(1,degree+1,2))
    tail = beta**(degree+1)/factorial(degree+1)/(1-beta/(degree+2))
    assert coeff(1) == F(175,512)
    simple = beta*coeff(1)/(1+beta**2/(4*(2-beta**2)))
    return simple, a/(z+tail), (a+tail)/z


if __name__ == "__main__":
    print("transverse-side strip-width central-links observer-and-neighbor-witnesses")
    for side, duration in product((4,6), repeat=2):
        points = [(*p,t) for p in product(range(side),repeat=3) for t in range(2,duration-1)]
        count = sum(witnesses(o,a,side) for o in points for a in range(3))
        print(side,duration,3*len(points),count)
    print("exact noncommuting quaternion gauge checks", gauge_controls())
    print("beta degree simple-row-lower delta-lower delta-upper")
    for beta,degree in [(F(1,6),18),(F(1,4),12)]:
        simple,lo,hi=response(beta)
        assert 1 < degree*simple <= degree*lo
        print(beta,degree,degree*simple,decimal_out(lo),decimal_out(hi,True))

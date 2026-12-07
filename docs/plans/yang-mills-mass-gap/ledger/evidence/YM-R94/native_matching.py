"""Exact tests of local SU(2) calibration and two-volume disintegration."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def haar_moment(j, squared_length):
    if j % 2:
        return F(0)
    k = j//2
    return F(comb(2*k,k),k+1)*(F(squared_length,4)**k)


def ward_series():
    # A=q.H with four staples I and two staples i*sigma_1, hence |H|^2=20.
    R2 = 20
    def coeff(n,j):
        return haar_moment(n+j,R2)/factorial(n) if n >= 0 else F(0)
    for n in range(25):
        J = R2*coeff(n-1,0) - coeff(n-1,2)
        assert J - 3*coeff(n,1) == 0
        W2 = (R2**2*coeff(n-2,0)-2*R2*coeff(n-2,2)+coeff(n-2,4)
              -6*(R2*coeff(n-1,1)-coeff(n-1,3)) + 9*coeff(n,2))
        rhs = (2*(R2*coeff(n-1,1)-coeff(n-1,3))
               +3*(R2*coeff(n,0)-coeff(n,2)))
        assert W2 == rhs
    print('SU2 one-link first and second Ward identities through order 24: pass')



def window(x):
    left, right = x[0], x[3]
    walls = sum((x[k]^x[k+1]).bit_count() for k in range(3))
    psi = (-1)**(((x[0]^x[1]) & 1) + (((x[2]^x[3]) >> 1) & 1))
    other = (-1)**(((x[1]^x[2]) >> 2) & 1)
    return (left,right), walls, psi, psi + F(1,3)*other


def torus(L,w):
    masses = Counter()
    num0, num1 = 0,0
    for x in product(range(8),repeat=L):
        walls = sum((x[k]^x[(k+1)%L]).bit_count() for k in range(L))
        # Use integer weights; a common denominator cancels.
        a = w.denominator**(3*L-walls) * w.numerator**walls
        xi,s,psi,psi1 = window(x)
        masses[xi,s] += a
        num0 += a*psi
        num1 += a*psi1
    Z = sum(masses.values())
    return {xs:F(a,Z) for xs,a in masses.items()}, F(num0,Z), F(num1,Z)


def window_control():
    p,mp,_ = torus(4,F(1,2))
    q,_,mq = torus(5,F(1,3))
    cells = Counter()
    obs0,obs1 = Counter(),Counter()
    for x in product(range(8),repeat=4):
        xi,s,f,g = window(x)
        cells[xi,s] += 1
        obs0[xi,s] += f
        obs1[xi,s] += g
    insert,retune,bound,w1 = F(0),F(0),F(0),F(0)
    for xi in product(range(8),repeat=2):
        allowed = [s for s in range(10) if (xi,s) in cells]
        P = sum(p[xi,s] for s in allowed)
        Q = sum(q[xi,s] for s in allowed)
        freqp = [cells[xi,s]*F(1,2)**s for s in allowed]
        freqq = [cells[xi,s]*F(1,3)**s for s in allowed]
        normp, normq = sum(freqp),sum(freqq)
        distp,distq = {},{}
        for s,wp,wq in zip(allowed,freqp,freqq):
            distp[s],distq[s] = wp/normp,wq/normq
            assert P*distp[s] == p[xi,s] and Q*distq[s] == q[xi,s]
            f,g=F(obs0[xi,s],cells[xi,s]),F(obs1[xi,s],cells[xi,s])
            insert += P*distp[s]*(f-g)
            retune += P*(distp[s]-distq[s])*g
            bound += (P-Q)*distq[s]*g
        mean = sum(F(2*s,9)*(distp[s]-distq[s]) for s in allowed)
        cdf = F(0)
        for k in range(9):
            diff = sum(distq[s]-distp[s] for s in allowed if s <= k)
            assert diff >= 0
            cdf += F(2,9)*diff
        assert mean == cdf
        w1 += P*mean
    assert mp-mq == insert+retune+bound
    assert insert and retune and bound
    print('active Z2 local torus: insert, retune, collar, total',
          *(float(a) for a in (insert,retune,bound,mp-mq)))
    print('averaged ordered-energy Wasserstein distance',float(w1))


def area_check():
    z=F(1,2)
    def loop(A,S):
        return (z**A+z**(S-A))/(1+z**S)
    def character_sum(A,S):
        # Independent plaquette parity count with an even total number of defects.
        w=(1-z)/(1+z)
        num,den=F(0),F(0)
        for i in range(A+1):
            for j in range(S-A+1):
                if (i+j) % 2 == 0:
                    weight=comb(A,i)*comb(S-A,j)*w**(i+j)
                    num+=(-1)**i*weight
                    den+=weight
        return num/den
    for S in (9,16):
        assert all(loop(A,S)==character_sum(A,S) for A in (2,3,4))
        assert (loop(2,S)+loop(4,S))/(2*loop(3,S))==F(5,4)
    assert loop(3,9)==F(8,57) and loop(3,16)==F(8200,65537)
    print('physical area calibrator 5/4 on both tori; middle loops',loop(3,9),loop(3,16))


if __name__ == '__main__':
    ward_series()
    window_control()
    area_check()
    print('PASS')

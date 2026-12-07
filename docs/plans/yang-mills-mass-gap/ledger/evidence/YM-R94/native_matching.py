"""Exact tests of local SU(2) calibration and two-volume disintegration."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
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


def window_control(wp_in=F(1,2),wq_in=F(1,3)):
    p,mp,_ = torus(4,wp_in)
    q,_,mq = torus(5,wq_in)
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
        freqp = [cells[xi,s]*wp_in**s for s in allowed]
        freqq = [cells[xi,s]*wq_in**s for s in allowed]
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


def collar_geometry():
    for n in range(2, 6):
        def step(x, direction):
            return tuple(v + int(i == direction) for i,v in enumerate(x))
        interior = {(x,i) for x in product(range(n+1), repeat=4)
                    for i in range(4) if x[i] < n}
        points = product(range(-1,n+1), repeat=4)
        candidates = [(x,i,j) for x in points for i,j in combinations(range(4),2)]
        parity = Counter(sum(x)%2 for x in product(range(1,n), repeat=3))
        color = max(parity, key=parity.get)
        stars = {(x,0) for x,i in interior if i==0 and all(0<v<n for v in x[1:])
                 and sum(x[1:])%2==color}
        internal = boundary = time_faces = 0
        star_face_count = Counter()
        for x,i,j in candidates:
            edges = {(x,i), (step(x,i),j), (step(x,j),i), (x,j)}
            count = len(edges & interior)
            if count:
                assert count in (1,4)
                directions = edges & stars
                assert len(directions) <= 1
                star_face_count.update(directions)
                internal += int(count==4)
                boundary += int(count==1)
                time_faces += int(count==4 and i==0)
        assert len(interior)==4*n*(n+1)**3
        assert internal==6*n**2*(n+1)**2 and boundary==24*n*(n+1)**2
        assert time_faces==3*n**2*(n+1)**2
        assert len(stars)==n*(((n-1)**3+1)//2)
        assert set(star_face_count)==stars and set(star_face_count.values())=={6}
        forest={(x,0) for x,i in interior if i==0 and x[0]<n-1
                and all(0<v<n for v in x[1:])}
        assert len(forest)==(n-1)**4
        assert len(interior)-len(forest)-time_faces==10*n**3+3*n**2+8*n-1
    print('direct 4D collar, conditional forest, independent faces and disjoint stars: sides 2 to 5')


def conditional_stars():
    # All other 4D links are pinned to identity. Each active link sees six
    # aligned staples. Its Haar integral is one semicircle integral.
    def moments(x, degree=3):
        cut=80
        error = F(x**(cut+1),factorial(cut+1))/(1-F(x,cut+2))
        raw = [sum(haar_moment(k+j,1)*F(x**k,factorial(k))
                   for k in range(cut+1)) for j in range(degree+1)]
        return [(v/(raw[0]+error), (v+error)/raw[0]) for v in raw]

    r1=moments(6)[1]
    r2=moments(12)[1]
    wlo,whi=r2[0]-r1[1],r2[1]-r1[0]
    assert wlo > r1[1]**2/12 and whi < F(1,4)
    b=F(3,2)
    _,r,m2,m3=moments(9)
    vlo,vhi=6*(m2[0]-r[1]**2),6*(m2[1]-r[0]**2)
    assert vlo > r[1]**2/(6*b*b)
    # Independent raw-moment evaluation of E[W H] = E[J] at the midpoint.
    def linear_combination(terms,constant):
        intervals=[(min(c*lo,c*hi),max(c*lo,c*hi)) for c,(lo,hi) in terms]
        return tuple(constant+sum(pair[i] for pair in intervals) for i in range(2))
    residual=linear_combination([(-216*b-108,r),(-216*b+144,m2),
                                 (216*b,m3)], 216*b-36)
    assert residual[0] <= 0 <= residual[1] and residual[1]-residual[0]<F(1,10**24)
    print('compact pinned SU2 stars; W1 from b=1 to 2 and P Var(u) at b=3/2',
          float(wlo),float(vlo))
    assert whi-wlo<F(1,10**24) and vhi-vlo<F(1,10**24)


if __name__ == '__main__':
    ward_series()
    window_control()
    window_control(F(1,9),F(1,16))
    collar_geometry()
    conditional_stars()
    area_check()
    print('PASS')

"""Exact finite-spectrum controls for the full-purity quadrature comparison."""
from fractions import Fraction as Q
from itertools import product


def add(z,w):
    return z[0]+w[0],z[1]+w[1]


def smul(t,z):
    return t*z[0],t*z[1]


def times(z,w):
    return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]


def star(z):
    return z[0],-z[1]


def norm2(z):
    return z[0]**2+z[1]**2


def total(zs):
    out=(Q(0),Q(0))
    for z in zs:
        out=add(out,z)
    return out


def compound(D,w,s):
    n=len(w)
    return [[total(smul(w[i]**s,times(star(D[i][j]),D[i][k])) for i in range(n))
             for k in range(n)] for j in range(n)]


def thermal(K,w,B,d,r):
    assert 0<r<B-2*d
    z=sum(t**B for t in w)
    first=smul(1/z,total(smul(t**(B-d),K[i][i]) for i,t in enumerate(w)))
    second=sum(x**r*y**(B-2*d-r)*norm2(K[i][j]) for i,x in enumerate(w)
               for j,y in enumerate(w))/z
    return first,second


def test(w,n,k,amp):
    m=2**k*n
    B=2*m
    s=2*n
    half=sum(x**m for x in w)
    full=sum(x**B for x in w)
    impurity=half**2/full-1
    cap=3*Q(44,45)**(2**k)/44
    accepted=impurity<=cap
    if accepted:
        assert all(x**n <= Q(44,45) for x in w[1:])
        assert full-1<=cap**2
    N=len(w)
    D=[[(Q(amp*(2+i-3*j),3),Q(amp*(2*i-j+1),5)) for j in range(N)] for i in range(N)]
    assert D[0][1] != star(D[1][0])
    g0=compound(D,w,0)
    gs=compound(D,w,s)
    b2=norm2(D[0][0])
    assert g0[0][0][1]==gs[0][0][1]==0
    if accepted:
        assert gs[0][0][0]-b2<=Q(44,45)**2*(g0[0][0][0]-b2)
    for K,d in ((D,1),(g0,2),(gs,2+s)):
        F,J=thermal(K,w,B,d,1)
        assert norm2(add(F,smul(-1,K[0][0]))) <= (full-1)*(J-norm2(F))
        # Common change of the top eigenvalue and of every dressed source kernel.
        scale=Q(3,2)
        dressed=[[smul(scale**d,z) for z in row] for row in K]
        FF,JJ=thermal(dressed,tuple(scale*x for x in w),B,d,1)
        assert (FF,JJ)==(F,J)
    return accepted


def main():
    spectra=[(Q(1),Q(0)),(Q(1),Q(1,100)),(Q(1),Q(1,4),Q(1,4)),
             (Q(1),Q(4,5),Q(1,7)),(Q(1),Q(99,100),Q(1,8)),(Q(1),Q(1),Q(0))]
    passed=failed=0
    print("excited-ratios accepted-margin rejected-margin")
    for w in spectra:
        ok=bad=0
        for n,k,fixed in product((1,2,3),(3,4,5,6),(True,False)):
            amp=1 if fixed else 2**k
            if test(w,n,k,amp):
                ok+=1
            else:
                bad+=1
        passed+=ok
        failed+=bad
        print(",".join(map(str,w[1:])),ok,bad)
    print("cases",passed+failed,"passing",passed,"outside",failed)
    print("same-period centered comparisons and normalization cross-checks",3*(passed+failed))
    print("all decisions use exact rational arithmetic")


if __name__=="__main__":
    main()

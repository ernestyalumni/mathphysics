"""Magnetic Taylor coefficient on an isotropic compact cubic box and an adjacent-face group check."""
from fractions import Fraction as Q
from itertools import permutations, product
from cycle_control import bessel, decimal_interval


def compact_magnetic(cycles, m, cutoff=12):
    low_norm, high_norm = bessel(1,1)
    lo=hi=Q(0)
    for d in range(2,cutoff+1):
        ir=bessel(d,1)
        terms=[(2*k,bessel(k,1)) for k in range(3,2*d,2)]
        lo+=(ir[0]/high_norm)**(4*m)*sum(w*b[0] for w,b in terms)
        hi+=(ir[1]/low_norm)**(4*m)*sum(w*b[1] for w,b in terms)
    first=(bessel(cutoff+1,1)[1]/low_norm)**(4*m)
    hi+=3*first/(1-Q(1,2*(cutoff+2))**(4*m))
    return 2*m*cycles*lo,2*m*cycles*hi


def two_face_control():
    group=list(permutations(range(3)))
    mul=[[group.index(tuple(g[h[k]] for k in range(3))) for h in group] for g in group]
    inv=[next(j for j in range(6) if row[j]==0) for row in mul]
    # Both boundaries are oriented cycles; the common edge has opposite signs.
    hist=[[0]*6 for _ in group]
    for s,a,b,c,d,e,f in product(range(6), repeat=7):
        first=mul[mul[mul[a][b]][s]][c]
        second=mul[mul[mul[d][e]][inv[s]]][f]
        hist[first][second]+=1
    assert all(v==6**5 for row in hist for v in row)
    chi=[sum(g[k]==k for k in range(3))-1 for g in group]
    # Standard dimension-two character, F the indicator of the identity class.
    local=sum(Q(hist[i][j],6**7)*(chi[i]**2-1)*(i==0) for i,j in product(range(6),repeat=2))
    remote=sum(Q(hist[i][j],6**7)*(chi[i]**2-1)*(j==0) for i,j in product(range(6),repeat=2))
    assert local==Q(1,2) and remote==0
    return local,remote


if __name__=='__main__':
    for cycles in (1,375):
        print(f"beta=lambda=1, m=2, {cycles} cycle(s), degree-nine coefficient",decimal_interval(compact_magnetic(cycles,2),19))
    print("two adjacent S3 faces, local and remote magnetic covariance",*two_face_control())

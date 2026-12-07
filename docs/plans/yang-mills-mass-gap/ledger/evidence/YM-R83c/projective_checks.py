"""Exact quaternion flat sectors and gauge-fixed Hessian controls on small tori."""
from collections import Counter
from itertools import combinations,product
from math import comb,prod
from fractions import Fraction


def mul(a,b):
    sign=1 if a*b>0 else -1
    i,j=abs(a),abs(b)
    if i==1: return sign*j
    if j==1: return sign*i
    if i==j: return -sign
    k=9-i-j
    return sign*k if (i,j) in [(2,3),(3,4),(4,2)] else -sign*k


def twist(tup):
    return tuple(int(mul(a,b)==-mul(b,a)) for a,b in combinations(tup,2))


def rank(bits):
    rows=[0]*4
    for (i,j),f in zip(combinations(range(4),2),bits):
        rows[i] |= f<<j; rows[j] |= f<<i
    piv={}
    for v in rows:
        while v:
            k=v.bit_length()-1
            if k not in piv:
                piv[k]=v; break
            v^=piv[k]
    return len(piv)


def det(mat):
    # All matrices passed are positive definite, hence need no pivot permutations.
    a=[r.copy() for r in mat]
    prev=1
    for k in range(len(a)-1):
        pivot=a[k][k]
        assert pivot>0
        for j in range(k+1,len(a)):
            for i in range(k+1,len(a)):
                val=a[j][i]*pivot-a[j][k]*a[k][i]
                q,r=divmod(val,prev)
                assert not r
                a[j][i]=q
        prev=pivot
    return a[-1][-1]


def gram(rows,n):
    g=[[0]*n for _ in range(n)]
    for row in rows:
        for i,x in row.items():
            for j,y in row.items(): g[i][j]+=x*y
    return g


def cochains(N,b,full=False):
    points=list(product(*(range(v) for v in N)))
    where={p:i for i,p in enumerate(points)}
    dim=len(N)
    def nextpoint(p,i):
        q=list(p);q[i]=(q[i]+1)%N[i];return tuple(q)
    e=lambda p,i:dim*where[p]+i
    sign=lambda p,i:-1 if b[i] and p[i]+1==N[i] else 1
    d0=[]
    for p in points:
        for i in range(dim):
            d0.append({where[p]:1,where[nextpoint(p,i)]:-sign(p,i)})
    delta=det(gram(d0,len(points)))
    if not full: return delta
    d1=[]
    for p in points:
        for i,j in combinations(range(dim),2):
            row={e(p,i):1,e(nextpoint(p,i),j):sign(p,i),
                 e(nextpoint(p,j),i):-sign(p,j),e(p,j):-1}
            comp=Counter()
            for idx,coef in row.items():
                for ind,v in d0[idx].items(): comp[ind]+=coef*v
            assert all(x==0 for x in comp.values())
            d1.append(row)
    trans=[{} for _ in points]
    for i,row in enumerate(d0):
        for j,v in row.items(): trans[j][i]=v
    h=det(gram(d1+trans,len(d0)))
    assert h==delta**dim
    return delta


def b_vectors(tup):
    axes=(2,3,4)
    return sorted(tuple(int(mul(x,a)==-mul(a,x)) for x in tup) for a in axes)


def two_grid_formula(b):
    t=sum(b);d=len(b)
    return prod((2*t+4*j)**(2**t*comb(d-t,j)) for j in range(d-t+1))


if __name__=='__main__':
    samples=list(product((-4,-3,-2,-1,1,2,3,4),repeat=4))
    groups=Counter(twist(t) for t in samples)
    ranks=Counter()
    for bits in product((0,1),repeat=6):
        r=rank(bits);ranks[r]+=1
        assert groups[bits]==({0:736,2:96,4:0}[r])
    print('forms by rank',sorted(ranks.items()),'quaternion solutions per form 736, 96, 0')
    # Quotient the rank-two solutions by independent even-axis signs and
    # permutations preserving the oriented quaternion multiplication table.
    def images(t):
        for a in (-4,-3,-2,2,3,4):
            for b in (-4,-3,-2,2,3,4):
                if abs(a)==abs(b): continue
                v={1:1,2:a,3:b,4:mul(a,b)}
                yield tuple(v[abs(x)]*(1 if x>0 else -1) for x in t)
    canon=Counter()
    for t in samples:
        f=twist(t)
        if rank(f)==2 and min(images(t))==t: canon[f]+=1
    assert set(canon.values())=={4} and len(canon)==35
    print('four quaternion-frame conjugacy orbits in each of the 35 rank-two forms')
    for dim in (2,4):
        N=(2,)*dim
        for b in product((0,1),repeat=dim):
            if not any(b): continue
            assert cochains(N,b,full=True)==two_grid_formula(b)
        print('signed exact 0- and 1-form Hessian identity on',N,'all nonzero sign vectors')
    ext=(3,3,3,2)
    coeff=[]
    for s in (1,2,3):
        tup=tuple([2]*s+[1]*(3-s)+[3])
        signs=b_vectors(tup)
        denom=prod(cochains(ext,b) for b in signs)
        coeff.append(Fraction(2,denom))
        print('absolute rank-two trace limit on',ext,'temporal twist',s,coeff[-1])
    assert coeff[0]>coeff[1]>coeff[2]
    for j in range(2):
        print('adjacent pure temporal limit ratio on',ext,j+1,coeff[j+1]/coeff[j])

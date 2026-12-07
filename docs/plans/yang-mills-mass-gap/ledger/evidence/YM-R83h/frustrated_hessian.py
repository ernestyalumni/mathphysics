"""Exact sphere-tangent Hessians and orbit metrics at the magnetic-pairing saddles."""
from fractions import Fraction as F
from itertools import combinations
from math import prod

def ident(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def mm(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in a]
def tr(a):return sum(row[i] for i,row in enumerate(a))
def det3(matrix):
    a,b,c=matrix[0]
    d,e,f=matrix[1]
    g,h,i=matrix[2]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def elementary(a):
    n=len(a);t=[F(0)];e=[F(1)];pow=ident(n)
    for m in range(1,n+1):
        pow=mm(pow,a);t.append(tr(pow))
        e.append(sum((-1)**(k-1)*e[m-k]*t[k] for k in range(1,m+1))/m)
    return e

def calc(name,v,neg,orbits):
    n=[sum(a*a for a in p) for p in v]
    P=[[[F(i==j)-F(a[i]*a[j],w) for j in range(3)]for i in range(3)]for a,w in zip(v,n)]
    G=[[sum(a[i][j] for a in P) for j in range(3)]for i in range(3)]
    K=[F(0)]*4
    H=[[F(0)]*12 for j in range(12)]
    for i,j in combinations(range(4),2):
        alpha=1 if (i,j) in neg else -1
        vi,vj=v[i],v[j]
        d=sum(x*y for x,y in zip(vi,vj))
        d2=F(d*d,n[i]*n[j])
        K[i]+=alpha*(1-d2);K[j]+=alpha*(1-d2)
        for u,w in ((i,j),(j,i)):
            diagonal=[[4*alpha*(F(v[w][a]*v[w][b],n[w])-d2*(a==b)) for b in range(3)] for a in range(3)]
            off=[[4*alpha*F(v[w][a]*v[u][b]+d*(a==b),n[w]) for b in range(3)] for a in range(3)]
            zd=mm(mm(P[u],diagonal),P[u]);zo=mm(mm(P[u],off),P[w])
            for a in range(3):
                for b in range(3):
                    H[3*u+a][3*u+b]+=zd[a][b]
                    H[3*u+a][3*w+b]+=zo[a][b]
    es=elementary(H)
    assert all(a>0 for a in es[1:6]) and all(a==0 for a in es[6:])
    eig=[4*t for t in K]
    g=det3(G)
    csq=16*orbits**2*g/(es[5]*prod(eig))
    print(name,'SO3 orbit count',orbits,'radial Hessian',*(str(x) for x in eig))
    print('det orbit metric',g,'orientation elementary symmetric polynomials',*(str(x) for x in es[:6]))
    print('normalized leading coefficient squared',csq,'approximate coefficient',float(csq)**.5)
    return csq

if __name__=='__main__':
    calc('triangle-pendant',[(2,1,1),(1,1,0),(1,0,1),(-1,1,1)],{(0,3),(1,2),(1,3),(2,3)},8)
    calc('complete',[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)],set(combinations(range(4),2)),16)

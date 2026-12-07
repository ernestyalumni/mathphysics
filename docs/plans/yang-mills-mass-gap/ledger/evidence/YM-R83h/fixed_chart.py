"""Independent five-variable gauge-fixed Laplace calculation from dot-product ratios."""
from fractions import Fraction as F
from itertools import combinations
from math import prod

def vec(a):return tuple(F(q) for q in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,k):return tuple(x*k for x in a)
def det(a):
    if len(a)==1:return a[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]]) for i,x in enumerate(a[0]))
def calc(name,raw,neg,M):
    v=list(map(vec,raw));n=[dot(q,q) for q in v];d=dot(v[0],v[1])
    base=plus(v[0],scale(v[1],-d/n[1]))
    deriv=[(1,base)]
    jac2=dot(v[0],base)**2/(n[0]*n[1])
    for i in [2,3]:
        p=cross(v[i],vec((1,0,0)))
        if dot(p,p)==0:p=cross(v[i],vec((0,1,0)))
        q=cross(v[i],p)
        deriv.extend(((i,p),(i,q)))
        jac2*=dot(cross(p,q),cross(p,q))/n[i]**2
    def second(h):
        t=[vec((0,0,0)) for i in range(4)]
        for s,(i,u) in zip(h,deriv):t[i]=plus(t[i],scale(u,s))
        ans=F(0)
        # Every displacement is perpendicular to the corresponding raw vector.
        assert all(dot(p,w)==0 for p,w in zip(v,t))
        for i,j in combinations(range(4),2):
            d=dot(v[i],v[j]);d1=dot(t[i],v[j])+dot(v[i],t[j]);d2=dot(t[i],t[j])
            coef=(d1*d1+2*d*d2-d*d*(dot(t[i],t[i])/n[i]+dot(t[j],t[j])/n[j]))/(n[i]*n[j])
            ans+=(1 if (i,j) in neg else -1)*4*coef
        return ans
    axes=[tuple(F(a==i) for a in range(5)) for i in range(5)]
    quad=[second(a) for a in axes]
    hess=[[quad[i] if i==j else (second(plus(a,b))-quad[i]-quad[j])/2 for j,b in enumerate(axes)]for i,a in enumerate(axes)]
    minors=[det([r[:i] for r in hess[:i]]) for i in range(1,6)]
    assert min(minors)>0
    rad=[]
    for i in range(4):
        f=0
        for j in range(4):
            if i==j:continue
            d=dot(v[i],v[j])
            f+=(1 if tuple(sorted((i,j))) in neg else -1)*(1-d*d/(n[i]*n[j]))
        rad.append(4*f)
    coeffsquare=16*M*M*jac2/(minors[-1]*prod(rad))
    print(name,'fixed-chart Jacobian squared',jac2,'positive principal minors',*(str(t) for t in minors))
    print('normalized orientation determinant',minors[-1]/jac2,'coefficient squared',coeffsquare)
    return coeffsquare
if __name__=='__main__':
    paw=calc('triangle-pendant',[(2,1,1),(1,1,0),(1,0,1),(-1,1,1)],{(0,3),(1,2),(1,3),(2,3)},8)
    whole=calc('complete',[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)],set(combinations(range(4),2)),16)
    assert paw==F(1,2268) and whole==F(19683,16777216)

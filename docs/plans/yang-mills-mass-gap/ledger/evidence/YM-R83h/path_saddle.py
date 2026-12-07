"""Independent second-order raw plaquette and quartic integral controls for the path."""
from decimal import Decimal,localcontext
from fractions import Fraction as F
from itertools import combinations,product
from math import gamma,pi,sin,sqrt
edges=tuple(combinations(range(4),2))
neg={(0,2),(0,3),(1,3)}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,b):return tuple(sum(a[k]*b[j-k] for k in range(j+1)) for j in range(3))
def sq(a):return mul(a,a)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):
    z=(0,0,0)
    for u,v in zip(a,b):z=add(z,mul(u,v))
    return z
def half(x):
    out=(F(3),0,0)
    for i,j in edges:
        area=sub(mul(dot(x[i],x[i]),dot(x[j],x[j])),sq(dot(x[i],x[j])))
        out=(sub if (i,j) in neg else add)(out,area)
    return out
def hard(y):
    a1,a4,p,q,r,s=map(F,y)
    x1=[(1,0,-(p*p+q*q+a1*a1)/2),(0,p,0),(0,q,0)]
    x4=[(0,r,0),(1,0,-(r*r+s*s+a4*a4)/2),(0,s,0)]
    x2=[(1,0,0),(0,0,0),(0,0,0)]
    x3=[(0,0,0),(1,0,0),(0,0,0)]
    out=half([x1,x2,x3,x4])
    assert out[:2]==(1,0)
    assert out[2]==2*a1*a1+2*a4*a4+3*p*p+3*r*r+2*p*r+q*q+s*s
def regular(r,a,y):
    assert r*r+a*a==1
    h,j,b,v,w,p,q,phi=map(F,y)
    x1=[(1,0,-h*h/2),(0,0,0),(0,0,0)]
    x4=[(0,phi,0),(1,0,-(phi*phi+j*j)/2),(0,0,0)]
    x2=[(r,0,-r*(v*v+w*w)/2),(0,v,0),(0,w,0)]
    x3=[(0,p,0),(1,0,-(p*p+q*q+b*b)/2),(0,q,0)]
    out=half([x1,x2,x3,x4])
    exact=2*h*h+(1+r*r)*j*j+(v+r*(phi-p))**2+w*w+q*q+a*a*b*b+2*phi*phi+2*a*a*p*p-2*a*a*p*phi
    assert out[:2]==(1,0) and out[2]==exact
def angular():
    # Direct one-dimensional integration after the a-Gaussian and polar
    # transformation. theta=(pi/2)u^2 regularizes the endpoint.
    N=1024
    def f(i):
        u=i/N
        return sqrt(2*pi) if i==0 else pi*u/sqrt(sin(pi*u*u/2))
    total=(f(0)+f(N)+sum((4 if i%2 else 2)*f(i) for i in range(1,N)))/(3*N)
    numerical=sqrt(pi/2)*2**.25*gamma(.25)*total
    exact=2**(-1.25)*pi*gamma(.25)**2/gamma(.75)
    assert abs(numerical-exact)<2e-11
    coeff=exact/(64*pi**1.5)
    print('soft integral closed',format(exact,'.12g'),'direct quadrature',format(numerical,'.12g'),'coefficient',format(coeff,'.12g'))
def shape():
    with localcontext() as ctx:
        ctx.prec=70
        d=Decimal
        for k in (1,2,4,8):
            h=d(1)/(10**k);a=h*2;b=h*3;t=h*4
            u=1-a*a;v=1-b*b;z=u*v*(1-t*t);dd=((u-v)**2+4*z).sqrt()
            A=(1-u)*(1+v)+u*v*t*t;B=(1-v)*(1+u)+u*v*t*t
            fact=2*A*B/(1+z+dd)
            if k<=4: assert abs(fact-2*(1+z-dd))<d('1e-65')
            ratio=fact/((2*a*a+t*t)*(2*b*b+t*t)/2)
            assert abs(ratio-1)<50*h*h
            print('soft ray h',h,'exact/quartic',format(ratio,'.16g'))
if __name__=='__main__':
    for y in product((-1,1),repeat=6):hard(y)
    for a,r in ((F(1),F(0)),(F(4,5),F(3,5)),(F(3,5),F(4,5)),(F(0),F(1))):
        for y in product((-1,1),repeat=8):regular(r,a,y)
    print('raw signed-plaquette second-order checks: 64 hard probes, 1024 regular-branch probes')
    shape();angular()

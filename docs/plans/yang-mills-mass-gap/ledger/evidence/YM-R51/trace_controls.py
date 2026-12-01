"""Polynomial verification of the SU(2) trace identity and integer threshold examples."""
from math import isqrt
from sympy import expand, symbols

def product(p,q):
    a,b,c,d=p
    w,x,y,z=q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)

def adjoint(p):
    return (p[0],-p[1],-p[2],-p[3])

u=symbols("u0:4")
v=symbols("v0:4")
uv=product(u,v)
comm=product(product(uv,adjoint(u)),adjoint(v))[0]
nu=sum(x*x for x in u)
nv=sum(x*x for x in v)
fricke=2*(u[0]**2*nv+v[0]**2*nu+uv[0]**2-2*u[0]*v[0]*uv[0])-nu*nv
assert expand(comm-fricke)==0
print("commutator scalar minus homogeneous Fricke polynomial: zero identically (eight variables).")
print("beta=2^p ; largest even n certified using log(2)<1")
for p in (20,32,48,64,80,128):
    upper=136+12*p
    half=isqrt(isqrt((1<<p)//(4096*upper)))//2
    n=2*half
    assert 4096*n**4*upper<=1<<p and 4096*(n+2)**4*upper>1<<p
    print(p,n)

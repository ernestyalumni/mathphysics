"""Independent SU(2) Haar character check of the positive common-event identity."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,factorial,prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83c'))
import center_response as cf
PI=F(cf.PI[0],cf.S),F(cf.PI[1],cf.S)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def div(x,y):
    assert y[0]>0
    vals=[a/b for a in x for b in y]
    return min(vals),max(vals)
def power(x,n):
    v=[a**n for a in x]
    if x[0]<=0<=x[1]:v.append(F(0))
    return min(v),max(v)
def output(i,places=9):
    k=10**places
    def form(x):
        a,b=divmod(abs(x),k);return ('-' if x<0 else '')+f'{a}.{b:0{places}d}'
    return '['+form((i[0]*k).__floor__())+', '+form((i[1]*k).__ceil__())+']'

@lru_cache(None)
def halfmom(k):
    h=k//2
    if k%2: return F(2**h*factorial(h),prod(range(1,2*h+4,2)))
    return F(comb(2*h,h)//(h+1),4**(h+1)) # multiply by pi at the end

def hat_h(d,b):
    # U_{d-1}(x); exact signed polynomial in monomials.
    n=d-1
    U=[(n-2*j,(-1)**j*comb(n-j,j)*2**(n-2*j)) for j in range(n//2+1)]
    J=37
    total=4*sum(b**j/factorial(j)*sum(a*halfmom(k+j) for k,a in U) for j in range(1,J+1,2))/d
    out=div((total,total),PI) if d%2 else (total,total)
    remainder=16*b**(J+1)/factorial(J+1)
    return out[0]-remainder,out[1]+remainder
def hat_w(d,b):
    x=(b/2)**(d-1)/factorial(d);out=x
    for j in range(1,25):
        x*=b*b/(4*j*(d+j));out+=x
    ratio=b*b/(4*25*(d+25))
    return out,out+x*ratio/(1-ratio)

def calculation(b,A):
    D=42
    w=[(F(0),F(0)) for _ in range(2)];h=w.copy()
    for d in range(1,D+1):
        wh=hat_w(d,b);hh=hat_h(d,b)
        if d%2==0:assert max(wh[0],hh[0])<=min(wh[1],hh[1])
        for s in (0,1):
            op=sub if s and d%2==0 else add
            w[s]=op(w[s],power(wh,A));h[s]=op(h[s],power(hh,A))
    # Plancherel: sum d^2 |hat f_d|^2 <= ||f||_infty^2 and hence the
    # genus-one tail is <= (||f||_infty/(D+1))^A for A>=2.
    expmax=F(cf.exp_i(cf.rat(b.numerator,b.denominator))[1],cf.S)
    tail=(expmax/(D+1))**A
    w=[(a-tail,z+tail) for a,z in w];h=[(a-tail,z+tail) for a,z in h]
    g=[sub(a,c) for a,c in zip(w,h)]
    probs=[div(x,y) for x,y in zip(g,w)]
    exact=div(w[1],w[0]);overlap=div(probs[0],probs[1])
    assert max(g[0][0],g[1][0])<=min(g[0][1],g[1][1])
    assert max(exact[0],overlap[0])<=min(exact[1],overlap[1])
    print('beta',b,'area',A,'direct ratio',output(exact),'common-event ratio',output(overlap),'good0',output(probs[0]),'good1',output(probs[1]))
if __name__=='__main__':
    for b,A in [(F(1,2),4),(F(1),8),(F(2),16)]:calculation(b,A)

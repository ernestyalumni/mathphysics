"""Generate checked rational approximations to a positive one-cell Haar rule."""
from array import array
from fractions import Fraction as F
from pathlib import Path
import sys
import os
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'YM-R83c'))
import center_response as cf

BITS=int(os.environ.get('YM_HAAR_BITS','44'))
Q=1<<BITS
GRID=1<<int(os.environ.get('YM_HAAR_GRID_BITS','15'))


def bound_round(ab,den,weight=False):
    lo,hi=F(ab[0],den),F(ab[1],den)
    if weight:
        n=lo.numerator*Q//lo.denominator
        assert F(n,Q)<=lo and hi-F(n,Q)<=F(2,Q)
    else:
        mid=(lo+hi)/2
        n=mid.numerator*Q//mid.denominator
        assert lo>=F(n-2,Q) and hi<=F(n+2,Q)
    return n


def cosine(k,m):
    k=min(k%m,m-(k%m))
    a,b=cf.sine_sq(2*k,m)
    return cf.S-2*b,cf.S-2*a


def legendre(n,x):
    a,b=F(1),x
    if n==0: return a
    for j in range(1,n): a,b=b,((2*j+1)*x*b-j*a)/(j+1)
    return b


def positive_polar_nodes(N):
    order=2*((N+2)//2)
    brackets=[]
    a=F(0); old=legendre(order,a)
    grid=4*order*order
    for j in range(1,grid+1):
        b=F(j,grid);new=legendre(order,b)
        assert new!=0
        if old*new<0: brackets.append((a,b))
        a,old=b,new
    assert len(brackets)==order//2
    result=[]
    for a,b in brackets:
        side=legendre(order,a)>0
        for _ in range(66):
            mid=(a+b)/2
            if (legendre(order,mid)>0)==side: a=mid
            else: b=mid
        z=bound_round((a,b),1)
        sine=cf.root((int((1-b*b)*cf.S),cf.up(((1-a*a)*cf.S).numerator,((1-a*a)*cf.S).denominator)))
        v=bound_round(sine,cf.S)
        # |P'_j| <= j(j+1)/2 on [-1,1].
        value=abs(legendre(order-1,(a+b)/2));err=order**2*(b-a)
        assert value>err
        wt=(2*(1-b*b)/(order**2*(value+err)**2),2*(1-a*a)/(order**2*(value-err)**2))
        result.append((z,v,bound_round(wt,1,True)))
    assert 0<=Q-sum(n[2] for n in result)<=2*len(result)
    return result


def make(N,beta,out):
    out.mkdir(exist_ok=True)
    M=N+2
    radial=[]
    for j in range(M//2+1):
        co=cosine(j,M)
        r=((cf.S+co[0])//2,cf.up(cf.S+co[1],2))
        mult=1 if j==0 or 2*j==M else 2
        weight=(F(2*mult*r[0],M*cf.S),F(2*mult*r[1],M*cf.S))
        wi=bound_round(weight,1,True)
        if wi: radial.append((bound_round(r,cf.S),wi))
    polar=positive_polar_nodes(N)
    assert 0<=Q-sum(w for a,w in radial)<=2*(len(radial)+1)
    angles=[bound_round(cosine(k,2*N+1),cf.S) for k in range(2*N+1)]
    with (out/'nodes.txt').open('w') as f:
        print(N,beta.numerator,beta.denominator,len(radial),len(polar),len(angles),file=f)
        for row in radial+polar: print(*row,file=f)
        print(*angles,file=f)
    # An equally spaced exp(-u) table, built by a 112-bit positive recurrence.
    # A single power's integer error is bounded and checked before storage.
    U=1<<112
    lo,hi=cf.exp_i(cf.neg(cf.rat(1,GRID)))
    al=lo*U//cf.S;ah=cf.up(hi*U,cf.S)
    nsteps=F(6*GRID)*beta
    assert nsteps.denominator==1
    arr=array('q')
    l=h=U
    for i in range(nsteps.numerator+1):
        val=l*Q//U
        assert F(val,Q)<=F(l,U) and h*Q<=U*(val+2)
        arr.append(val)
        l=l*al//U;h=cf.up(h*ah,U)
    if sys.byteorder!='little': arr.byteswap()
    with (out/'exp.bin').open('wb') as f:arr.tofile(f)


if __name__=='__main__':
    make(int(sys.argv[1]),F(sys.argv[2]),Path(sys.argv[3]))

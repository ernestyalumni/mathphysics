"""Exact Fourier positivity and both quantization-box extrema for archived G=0 bins."""
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from math import isqrt,lcm
from pathlib import Path
import sys

D=10**17  # fixed denominator for normalized means, bin sums and half-units
Q=10**20  # cosine approximation denominator

def as_int(token,n):
    v=F(Decimal(token))*D/n
    assert v.denominator==1
    return v.numerator

def half_unit(token,n):
    u=F(10)**Decimal(token).as_tuple().exponent * D/(2*n)
    assert u.denominator==1
    return u.numerator

def cosines():
    # Integer lower approximations to sqrt(2)/2, sqrt(2+-sqrt(2))/2.
    r=isqrt(2*Q*Q)
    c1=isqrt((2*Q+r)*Q)//2
    c2=r//2
    c3=isqrt((2*Q-r-1)*Q)//2
    # Prove upper errors <4/Q without transcendental arithmetic.
    assert (2*c1)**2 <= (2*Q+r)*Q < (2*Q+r+1)*Q < (2*(c1+4))**2
    assert (2*c3)**2 <= (2*Q-r-1)*Q < (2*Q-r)*Q < (2*(c3+4))**2
    assert (2*c2)**2<=2*Q**2<(2*(c2+4))**2
    vals=[Q,c1,c2,c3,0,-c3,-c2,-c1,-Q]
    return vals+vals[-2:0:-1]

def positive(a):
    # Bareiss pivots are the leading principal minors of the integer matrix.
    prev=1
    for k in range(4):
        pivot=a[k][k]
        assert pivot>0
        for i in range(k+1,4):
            for j in range(k+1,4):
                num=pivot*a[i][j]-a[i][k]*a[k][j]
                value,left=divmod(num,prev)
                assert left==0
                a[i][j]=value
        prev=pivot

def enclosure(x):
    q=10**16
    left=x*q//1
    return f"[{left}/{q}, {(left+1)}/{q}]"

def main():
    bins,means,results=map(Path,sys.argv[1:])
    directions={}
    for line in results.read_text().splitlines():
        parts=line.split()
        if parts[0]=='beta': beta=parts[1]
        if parts[0]=='frozen':
            v=[F.from_float(float(t)) for t in parts[3:7]]
            den=lcm(*(x.denominator for x in v))
            directions[beta]=[int(x*den) for x in v],den
    mu={}
    for line in means.read_text().splitlines():
        seed,idx,count,*values=line.split()
        mu[int(seed),int(idx)]=[as_int(t,int(count)) for t in values]
    c=cosines()
    weights=[[Q]+[2*c[(k*t)%16] for t in range(1,8)]+[(-1)**k*Q] for k in range(9)]
    pairs=[(i,j) for i in range(4) for j in range(i,4)]
    signed=defaultdict(list);counts=defaultdict(int);seen=set()
    coeff=(1,-4,5,-2)  # twice the q=1/2 stencil
    for line in bins.read_text().splitlines():
        beta,seed,idx,n,*tokens=line.split()
        seed,idx,n=map(int,(seed,idx,n))
        if seed%2: continue
        assert n==100 and len(tokens)==90 and (seed,idx) not in seen
        seen.add((seed,idx));m=mu[seed,idx];v,den=directions[beta]
        for sgn in (-1,1):
            numerators=[];value=0
            for h,(i,j) in enumerate(pairs):
                ts=tokens[9*h:9*h+9]
                C=[as_int(t,n) for t in ts]
                for t,a in enumerate(coeff,1):
                    direction=(a*v[i]*v[j]>0)-(a*v[i]*v[j]<0)
                    C[t]+=sgn*direction*half_unit(ts[t],n)
                assert all(abs(x)<=D for x in C)
                if i==j:
                    var=C[0]*D-m[i]**2
                    assert var>=0 and 64*var<(D-abs(m[i]))**2 and abs(m[i])<D
                value+=(1 if i==j else 2)*v[i]*v[j]*sum(a*C[t] for t,a in enumerate(coeff,1))
                numerators.append(C)
            for k,w in enumerate(weights):
                mat=[[0]*4 for _ in range(4)]
                for h,(i,j) in enumerate(pairs):
                    a=D*sum(x*y for x,y in zip(w,numerators[h]))
                    if k==0: a-=16*Q*m[i]*m[j]
                    if i==j:
                        # At most 14 entries times 4/Q per matrix coefficient,
                        # then 4 matrix entries per row. Certify an extra 1e-10.
                        a-=(224+Q//10**10)*D**2
                    mat[i][j]=mat[j][i]=a
                positive(mat)
            signed[beta,seed,sgn].append(value)
        counts[beta]+=1
    assert seen==mu.keys()
    for beta in sorted(directions):
        v,den=directions[beta];scale=2*D*den**2
        for sgn in (-1,1):
            vals=[F(sum(items),len(items)*scale) for (b,i,s),items in sorted(signed.items()) if b==beta and s==sgn]
            assert len(vals)==3
            mean=sum(vals)/3
            assert sgn*mean>0
            print(beta,"closure endpoint",sgn, "exact sample statistic enclosed in",enclosure(mean))
        print(beta,counts[beta],"bins, two extrema, all 9 centered Fourier matrices strictly exceed 1e-10 I")
    print("Every bin passes the 8*sqrt(variance) bounded-observation realization test.")
if __name__=='__main__': main()

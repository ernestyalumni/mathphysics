"""Independent tensor checks through second order and one-face exact integrals."""
from fractions import Fraction as F
from itertools import combinations
from math import factorial,exp
from pathlib import Path
import sys
from haar_nodes import Q

def moments(s):
    faces=list(combinations(range(4),2))
    sign=[-1 if (s==4 and f in [(0,1),(2,3)] or s<4 and f[1]==3 and f[0]<s) else 1 for f in faces]
    # Tr commutator conditioned on a shared SU(2) link has mean (tr U/2)^2.
    joint=sum(a*b*(F(1,8) if set(i)&set(j) else F(1,16)) for (i,a),(j,b) in combinations(zip(faces,sign),2))
    return 6-F(sum(sign),4),36-3*sum(sign)+6*F(1,3)+2*joint

def read_case(path):
    lines=(path/'nodes.txt').read_text().splitlines()
    N,p,q,nr,nz,na=map(int,lines[0].split())
    rr=[tuple(map(int,v.split())) for v in lines[1:1+nr]]
    zz=[tuple(map(int,v.split())) for v in lines[1+nr:1+nr+nz]]
    vals=[F(0)]*5
    for i,(_,_,wt) in enumerate(zz):
        row=list(map(int,(path/f'tile-{i}.txt').read_text().split()))
        assert row[0]==i and len(row)==6
        vals=[v+F(wt*x,Q**2) for v,x in zip(vals,row[1:])]
    return N,F(p,q),rr,zz,vals

def check(path):
    N,b,rr,zz,out=read_case(path)
    for s,v in enumerate(out):
        a,d=moments(s)
        expected=1-b*a+b*b*d/2
        assert expected-(12*b)**3/6-F(1,10**7)<=v<=expected+F(1,10**7)
        print('control',str(b),s,'mean',a,'second',d,'quadrature',float(v))
    # Independent, two-link sector. Compare the node tables against the closed
    # expression (I0 denotes the modified Bessel function).
    beta=float(b)
    if b:
        bessel=sum((beta/2)**(2*j)/factorial(j)**2 for j in range(16))
        for sign in [1,-1]:
            direct=sum(w*v*t/Q**3*exp(-beta*((1-sign)+2*sign*(r/Q)*(u/Q)*(1-(z/Q)**2))) for r,w in rr for u,v in rr for z,_,t in zz)
            exact=(1-exp(-beta)*bessel)/beta if sign==1 else exp(-beta)*(bessel-exp(-beta))/beta
            assert abs(direct-exact)<2e-8
            print('isolated face',sign,'direct',direct,'closed',exact)

if __name__=='__main__':
    for arg in sys.argv[1:]: check(Path(arg))

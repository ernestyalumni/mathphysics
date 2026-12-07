"""Enclose the compact one-site Wilson integrals using only the integer tiles."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys
from finite_controls import read_case
from haar_nodes import Q,GRID,cf

def expo(b):
    e=cf.exp_i(cf.rat(b.numerator,b.denominator))
    return F(e[0],cf.S),F(e[1],cf.S)

def error(n,b):
    t=(3*b)**(n+1)/factorial(n+1)
    return 4*expo(-6*b+9*b*b/(n+2))[1]*t/(1-3*b/(n+2))

def jnorm(b):
    term=F(1); total=term
    for j in range(1,90):
        term*=b*b/(4*j*(j+1))
        total+=term
    ratio=b*b/(4*90*91)
    ex=expo(-b)
    return ex[0]*total,ex[1]*(total+term*ratio/(1-ratio))

def show(x,places):
    fac=10**places
    def label(a):
        n,d=divmod(abs(a),fac)
        return ('-' if a<0 else '')+f'{n}.{d:0{places}d}'
    return '['+label((x[0]*fac).__floor__())+', '+label((x[1]*fac).__ceil__())+']'

def analyze(path):
    n,b,rr,zz,vals=read_case(path)
    assert 0<=b<=4 and n<=30
    num=F(8,GRID**2)+F(100000,Q)
    poly=error(n,b)
    data=[(v-num-poly,v+num+poly) for v in vals]
    jlo,jup=jnorm(b)
    print('beta',b,'degree',n,'polynomial error',show((poly,poly),12),'arithmetic error',show((num,num),12))
    for s,ab in enumerate(data):
        ratio=(ab[0]/data[0][1],ab[1]/data[0][0]) if s else (F(1),F(1))
        norm=(ab[0]/jup**3,ab[1]/jlo**3)
        print('s',s,'I',show(ab,10),'I/I0',show(ratio,9),'Z',show(norm,8))
    assert all(data[i+1][1]<data[i][0] for i in range(3))
    assert data[4][1]<data[2][0]
    ratio=[(data[s][0]/data[0][1],data[s][1]/data[0][0]) for s in (1,2,3)]
    for h,row in enumerate(((3,3,1),(1,-1,-1),(-1,-1,1),(-3,3,-1))):
        low=(1+sum(min(k*a,k*b) for k,(a,b) in zip(row,ratio)))/8
        high=(1+sum(max(k*a,k*b) for k,(a,b) in zip(row,ratio)))/8
        assert 0<low<high<1
        print('flux Hamming weight',h,'probability per character',show((low,high),9))
    single=ratio[0]
    for s in (2,4):
        c=(data[s][0]/data[0][1]-single[1]**2,data[s][1]/data[0][0]-single[0]**2)
        assert (c[0]>0 if s==2 else c[1]<0)
        print('s',s,'r_s-r_1^2',show(c,9))
    print('temporal ordering, disjoint vs shared two-sheet ordering: separated intervals')

if __name__=='__main__':
    for arg in sys.argv[1:]: analyze(Path(arg))

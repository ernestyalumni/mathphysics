"""Exact direct/inverse Walsh and total-variation checks in the magnetic sector."""
from fractions import Fraction as F
from itertools import permutations
from collections import Counter
def dot(x,y): return (x&y).bit_count()%2
def transform(a):
    return [sum(x*(-1)**dot(j,k) for j,x in enumerate(a)) for k in range(8)]
def check(m,coeff):
    odd=[j for j in range(8) if dot(j,m)]
    r=[F(0)]*8;r[0]=F(1)
    for e,t in zip(odd,coeff):r[e]=t
    p=[v/8 for v in transform(r)]
    assert sum(p)==1 and min(p)>0 and transform(p)==r
    tv=sum(abs(p[f]-p[f^m]) for f in range(8))/2
    a,b,c,d=sorted(coeff,reverse=True)
    assert tv==max(a,(a+b+c-d)/2)
    assert p[0]-p[m]==sum(coeff)/4 and a<=tv<=3*a/2
    return tv

def rates(m,e):
    weight=m.bit_count()+e.bit_count()
    return {2:F(2),3:F(2),4:F(3,2),6:F(4,3)}[weight]

if __name__=='__main__':
    tuples=0
    for m in range(1,8):
        for vals in permutations((F(4,64),F(3,64),F(2,64),F(1,64))):
            check(m,vals);tuples+=1
        for vals in [(F(1,8),)*4,(F(1,8),)*3+(F(0),),(F(1,8),F(1,32),F(1,64),F(1,128))]:
            check(m,vals);tuples+=1
        classes=Counter(rates(m,e) for e in range(8) if dot(m,e))
        print('magnetic bits',m,'Hamming weight',m.bit_count(),'odd temporal sheet rates',
              ', '.join(f'{k} x {v}' for k,v in sorted(classes.items())))
    assert check(1,(F(1,8),)*3+(F(0),))==F(3,16)
    assert check(1,(F(1,8),)*4)==F(1,8)
    print('exact positive-probability transforms',tuples,'sharp TV/max witnesses',1,F(3,2))

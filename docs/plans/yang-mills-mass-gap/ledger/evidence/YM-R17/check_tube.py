"""Check the four-face Haar contraction exactly in the defining Q8 representation."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import importlib.util

src=Path(__file__).resolve().parents[1]/'YM-R13/check_quaternion.py'
spec=importlib.util.spec_from_file_location('quaternions',src)
q=importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
G=tuple(range(8))
mul=q.mul
inv=q.inverse
def trace(x):
    return 1-q.energy(x)

def holonomy(edges):
    u=0
    for e in edges:
        u=mul(u,e)
    return u

def audit(a,b):
    # Prefix sums for every subset of the four actual face insertions.
    totals=[0]*16
    face=[[[trace(mul(mul(a[j],v),mul(inv(b[j]),inv(u)))) for v in G] for u in G] for j in range(4)]
    for v in product(G,repeat=4):
        values=[1]
        for j in range(4):
            f=face[j][v[j]][v[(j+1)%4]]
            values += [x*f for x in values]
        for i,x in enumerate(values):
            totals[i]+=x
    assert totals[0]==len(G)**4
    assert all(t==0 for t in totals[1:-1])
    assert Fraction(totals[-1],len(G)**4)==Fraction(trace(holonomy(a))*trace(holonomy(b)),64)


if __name__=='__main__':
    for u,v in product(G,repeat=2):
        audit((0,0,0,u),(0,0,0,v))
    audit((1,2,3,4),(5,1,2,6))
    audit((2,5,1,7),(3,6,4,1))
    print('66 boundary pairs; all 14 nonempty proper subsets vanish and all four-wall contractions equal the predicted product divided by 64.')

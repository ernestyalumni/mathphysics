"""Exact local character integrals via the binary tetrahedral subgroup of SU(2).

Its defining 2 and its spin-1 representation are irreducible, so the Schur
orthogonality used in the calculation is the same as in Haar SU(2). This
checker only uses their low moments, and verifies the moments explicitly.
"""
from fractions import Fraction as F
from itertools import product

group=list(product((-1,1),repeat=4))
for k in range(4):
    for sign in (-2,2):
        group.append(tuple(sign if k==i else 0 for i in range(4)))

def multiply(q,r):
    a,b,c,d=q; e,f,g,h=r
    raw=(a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
         a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)
    assert not any(n%2 for n in raw)
    return tuple(n//2 for n in raw)

def inverse(q):
    return q[:1]+tuple(-n for n in q[1:])

table={(q,r):multiply(q,r) for q in group for r in group}
assert set(table.values())==set(group)
chars=[q[0] for q in group]
assert [sum(chars)/24,F(sum(x*x for x in chars),24),F(sum(x**4 for x in chars),24)]==[0,1,2]
# Verify the local shared-link projection for every pair of outside holonomies.
projected=F(0); norm=F(0)
for a,b in product(group,repeat=2):
    values=[table[u,a][0]*table[inverse(u),b][0] for u in group]
    mean=F(sum(values),24)
    assert mean==F(table[a,b][0],2)
    projected+=mean**2
    norm+=F(sum(v*v for v in values),24)
projected/=24**2; norm/=24**2
assert (projected,norm-projected)==(F(1,4),F(3,4))
same=(F(1,6)-F(1,10))/4
adjacent=(-projected/3-(norm-projected)/7)/4
far=-F(1,24)
relative=same-far+12*(adjacent-far)
hopping=F(1,24)+adjacent
print("13,824 shared-link samples; scalar and adjoint squared norms",projected,norm-projected)
print("diagonal pieces: repeated",same,"adjacent",adjacent,"disjoint",far)
print("vacuum-subtracted onsite",relative,"nearest hopping",hopping)
print("uniform band's dimensionless quadratic shift",relative+12*hopping)
assert (relative,hopping,relative+12*hopping)==(-F(11,840),-F(1,168),-F(71,840))

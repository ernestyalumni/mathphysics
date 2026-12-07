"""Exact finite rotation second moment and source quadratic concentration."""
from itertools import permutations,product

from sympy import Matrix, zeros

rot=[]
for perm in permutations(range(3)):
    for signs in product((-1,1),repeat=3):
        R=zeros(3)
        for i,j in enumerate(perm): R[i,j]=signs[i]
        if R.det()==1: rot.append(R)
assert len(rot)==24 and sum(rot,zeros(3))==zeros(3)
B=Matrix([[1,2,0],[0,1,1]])
C=Matrix([[1,0,-1],[1,2,1]])
D=Matrix([[2,-1],[3,2]])
S=B.T*D*C
values=[(R*S).trace() for R in rot]
average=sum(values)/len(values)
variance=sum(v*v for v in values)/len(values)
assert average==0 and variance==(S*S.T).trace()/3
print('24 proper signed rotations: one-pair mean',average,'variance',variance,'equals Frobenius norm squared/3')
# Check the exact contraction for a real two-form forward block from a finite projection.
U=Matrix([[1,1],[2,0],[-1,2],[0,3]])
P=U*(U.T*U).inv()*U.T
assert P==P*P
G=P[:2,2:]
cross=B.T*G*C
mean=(B.T*P[:2,:2]*B).trace()+(C.T*P[2:,2:]*C).trace()
full=[mean+2*(R*cross).trace() for R in rot]
assert sum(full)/24==mean
var=sum((x-mean)**2 for x in full)/24
assert var==4*(cross*cross.T).trace()/3
print('two-site projected quadratic: mean',mean,'variance',var)

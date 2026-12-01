"""Exact product-spectrum controls for an initially poorly aligned Haar boundary."""
from fractions import Fraction as F

p=F(17,13)**2/2  # squared overlap of unit Haar vector (1,1)/sqrt(2) and (12,5)/13

def matmul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

def power(A,n):
    R=[[F(i==j) for j in range(len(A))] for i in range(len(A))]
    while n:
        if n%2:
            R=matmul(R,A)
        A=matmul(A,A)
        n//=2
    return R

def one(r):
    return [[F(144+25*r,169),F(60*(1-r),169)],[F(60*(1-r),169),F(25+144*r,169)]]

def tensor(A,B):
    return [[x*y for x in row for y in col] for row in A for col in B]

for r in (F(1,2),F(99,100)):
    K=one(r)
    for dim,A in ((1,K),(2,tensor(K,K))):
        for n in range(11):
            P=power(A,n)
            assert sum(map(sum,P))/len(A)==(p+(1-p)*r**n)**dim
            assert sum(P[i][i] for i in range(len(A)))==(1+r**n)**dim
print("independent direct matrix powers: 44 open and 44 periodic matches")
print("sites\tratio\tshort\tdressing_s\tfraction\tfull_purity\tseed_certified")
for sites,r,n in ((32,F(1,2),16),(16,F(99,100),1000),(16,F(99,100),16)):
    mass=lambda s:p+(1-p)*r**s
    full=((1+r**(2*n))/(1+r**n)**2)**sites
    last=0
    for s in (0,2,8,32,128,512,1024):
        q=(mass(s+n)/(mass(s)*(1+r**n)))**sites
        assert last<=q and q*q<=full
        last=q
        print(sites,r,n,s,f"{float(q):.8g}",f"{float(full):.8g}",1/(q*q)-1<=F(1,45),sep="\t")

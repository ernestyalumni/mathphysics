"""YM-R428b primary exact reduction."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
import sys,csv

src=list(csv.DictReader(open(sys.argv[1])))
assert len(src)==48
data={}
for row in src:
    p,q,L,m,S,A,B,X,c=map(int,row.values())
    assert c==(q**(L+1)*(5*q*q)**L)**(2*m)
    assert S>=A>=X>0 and X**2<=B<=X*A and A*A<=(1+3*L)*B
    t=S-A
    data[p,q,L,m]=F(t,S),F(B,S*S),F(B+t*(2*X+t),S*S),F(S,c),F(A,c),F(B,c*c)
sign=[Counter(),Counter()]
for k in sorted(data):
    print(*k,*data[k][:3])
for q,L in product([2,3,4,10],[2,4,8,16,32,64]):
    a,b=[data[1,q,L,m] for m in [1,2]]
    assert a[5]==b[4] and a[1]<=b[3]/a[3]**2<=a[2]
    for c,v in zip(sign,[b[0]-a[0],(b[2]-b[1])-(a[2]-a[1])]):
        c[(v>0)-(v<0)]+=1
print("changes",sign)
print("P1",data[1,10,4,2][0]<data[1,10,4,1][0])
print("P2",data[1,2,32,2][0]>=F(9,10))
print("P3",sign[0][1]>0)
print("P4",min(v[2]-v[1] for k,v in data.items() if k[-1]==1)<F(1,100))

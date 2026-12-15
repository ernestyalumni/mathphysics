"""YM-R428b exact producer, standard library only."""
import csv
import itertools
import sys
from fractions import Fraction as F
from collections import defaultdict

def square(a):
    # Each block and every power are symmetric.
    return [[sum(x*y for x,y in zip(row,col)) for col in a] for row in a]

def full(p,q,n):
    local={}
    for j in itertools.product(range(4), repeat=4):
        v=[x for x in j if x]
        if any(v.count(i)%2 for i in (1,2,3)):
            continue
        if not v: x=5*q*q
        elif len(v)==2: x=5*p*q
        else: x=3*p*p*(3 if len(set(v))==1 else 1)
        local[j]=x
    def entry(a,b):
        acc=0
        for first in range(4):
            paths={first:1}
            for x,y in zip(a,b):
                nxt=defaultdict(int)
                for left,w in paths.items():
                    for right in range(4):
                        t=local.get((left,right,x,y),0)
                        if t:nxt[right]+=w*t
                paths=nxt
            acc+=paths.get(first,0)
        return acc
    sectors=defaultdict(list)
    for word in itertools.product(range(4),repeat=n):
        sectors[tuple(word.count(k)%2 for k in (1,2,3))].append(word)
    totals=defaultdict(int)
    r=F(p,q)
    den=(5*q*q)**n
    for words in sectors.values():
        block=[[entry(a,b) for b in words] for a in words]
        assert block==list(map(list,zip(*block)))
        for i,a in enumerate(words):
            if a.count(0)<n-1:continue
            for j,b in enumerate(words):
                if b.count(0)<n-1:continue
                v=1+3*r**n
                if any(a):
                    c=max(a)
                    d=(b.index(c)-a.index(c))%n
                    v=r*v if not d else r**(1+d)+r**(1+n-d)
                assert block[i][j]==v*den
        for L in (2,4,8,16,32,64):
            block=square(block)
            totals[L]+=sum(row[i] for i,row in enumerate(block))
    return {L:F(t,den**L) for L,t in totals.items()}

def conv(x):
    n=len(x)
    return [sum(t*x[(j-i)%n] for i,t in enumerate(x)) for j in range(n)]

def integer(a):
    assert a.denominator==1
    return a.numerator

def run():
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow("p q L m S A B X scale".split())
    for p,q in [(1,10),(1,4),(1,3),(1,2)]:
        T={m:full(p,q,2*m) for m in [1,2]}
        for L in (2,4,8,16,32,64):
            unit=q**(L+1)
            a=q*(q**L+3*p**L)
            b=[p*(q**L+3*p**L)]+[p**(d+1)*q**(L-d)+p**(L+1-d)*q**d for d in range(1,L)]
            u=max(a,sum(b))
            print(p,q,L,"vac" if a>=sum(b) else "vector",F(u,unit),file=sys.stderr)
            assert a>=sum(b) or L>=3
            for m in [1,2]:
                b=conv(b)
                A=F(a**(2*m)+3*L*b[0],unit**(2*m))
                B=F(a**(4*m)+3*L*sum(x*x for x in b),unit**(4*m))
                X=F(u,unit)**(2*m)
                S=T[m][L]
                assert S>=A>=X>0 and X**2<=B<=X*A and A*A<=(1+3*L)*B
                scale=(unit*(5*q*q)**L)**(2*m)
                out.writerow([p,q,L,m,integer(S*scale),integer(A*scale),
                              integer(B*scale**2),integer(X*scale),scale])
                if L in [2,4]:
                    actual=T[L//2][4*m]/S**2
                    err=S-A
                    assert B<=actual*S**2<=B+2*X*err+err**2
                    print("check",p,q,L,m,actual,file=sys.stderr)

if __name__=="__main__":
    run()

#!/usr/bin/env python3
"""Gauge-sum transfer and direct joint-law prediction, all exact rational."""
import csv
from fractions import Fraction as F
from hashlib import sha256
import sys

if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

EDGES=((0,1),(0,2),(0,3),(1,4),(2,4),(1,5),(3,5),(2,6),(3,6))
CHORDS=(4,6,8)
COUPLINGS=((F(1),F(1)),(F(3,4),F(9,16)),(F(1,2),F(1,4)),
           (F(1,4),F(1,16)),(F(1),F(1,4)),(F(1),F(1,16)))
Q=F(1,2)
FIELDS=("w","z","period","b","hash","T1","T2","T12","tagT1","tagT2","tail","sign")


def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def powers(t, p):
    out={1:t}
    for j in range(2,p+1):
        a=j//2
        out[j]=multiply(out[a],out[j-a])
    return out


def physical_mask(x):
    return sum(((x>>i)&1)<<e for i,e in enumerate(CHORDS))


def gauge_masks():
    out=[]
    for g in range(64):
        g <<= 1
        out.append(sum((((g>>a)^(g>>b))&1)<<e
                       for e,(a,b) in enumerate(EDGES)))
    assert len(set(out))==64
    return out


def transfer(w,z):
    gauge=gauge_masks()
    assert len({physical_mask(s)^g for s in range(8) for g in gauge})==512
    d=[[sum(z**((physical_mask(x)^physical_mask(y)^g).bit_count())
            for g in gauge)/(1+z)**9 for y in range(8)] for x in range(8)]
    assert all(sum(row)==1 and min(row)>0 for row in d)
    h=[w**x.bit_count() for x in range(8)]
    return [[h[x]*d[x][y]*h[y] for y in range(8)] for x in range(8)]


def conditional_joint(p,t,b,j):
    a,k,r=p[t-j],p[j],p[max(p)-t]
    zb=p[max(p)][b][b]
    table=[[a[b][x]*k[x][y]*r[y][b]/zb for y in range(8)] for x in range(8)]
    assert sum(map(sum,table))==1 and all(min(row)>0 for row in table)
    return table


def predict(table):
    u=[sum(row) for row in table]
    v=[sum(col) for col in zip(*table)]
    assert min(u+v)>0
    k=[[sum(row[y]*row[yp]/(pu*v[y]) for row,pu in zip(table,u))
        for yp in range(len(v))] for y in range(len(v))]
    assert all(sum(row)==1 for row in k)
    assert all(v[y]*k[y][yp]==v[yp]*k[yp][y]
               for y in range(len(v)) for yp in range(len(v)))
    return v,k


def direct_replica(p,t,b,j,nu):
    period=max(p)
    zb=p[period][b][b]
    f=p[t][b]
    r=[p[period-t][y][b] for y in range(8)]
    assert nu==[f[y]*r[y]/zb for y in range(8)]
    a=p[t-j][b]
    h=[p[period-t+j][x][b] for x in range(8)]
    tj=p[j]
    return [[nu[yp]*zb/(f[y]*f[yp])*sum(a[x]*tj[x][y]*tj[x][yp]/h[x]
              for x in range(8)) for yp in range(8)] for y in range(8)]


def psd(a):
    """Exact positive-pivot Schur test with the necessary zero-row test."""
    assert all(a[i][j]==a[j][i] for i in range(len(a)) for j in range(len(a)))
    while a:
        for i,row in enumerate(a):
            if row[i]<0 or (row[i]==0 and any(row)):
                return False
        positive=[i for i,row in enumerate(a) if row[i]>0]
        if not positive:
            return True
        k=positive[0]
        rest=[i for i in range(len(a)) if i!=k]
        a=[[a[i][j]-a[i][k]*a[k][j]/a[k][k] for j in rest] for i in rest]
    return True


def symmetric_weight(v,a):
    return [[v[i]*a[i][j] for j in range(len(v))] for i in range(len(v))]


def digest(v,*matrices):
    numbers=list(v)
    for matrix in matrices:
        numbers.extend(value for row in matrix for value in row)
    return sha256(",".join(map(str,numbers)).encode("ascii")).hexdigest()


def row(w,z,P,b,p):
    t=P//3
    joint1=conditional_joint(p,t,b,1)
    joint2=conditional_joint(p,t,b,2)
    v,k1=predict(joint1)
    v2,k2=predict(joint2)
    assert v==v2
    assert k1==direct_replica(p,t,b,1,v)
    assert k2==direct_replica(p,t,b,2,v)
    tags1=[[sum(row[y] for y in range(8) if y&1==tag) for tag in (0,1)]
           for row in joint1]
    tags2=[[sum(row[y] for y in range(8) if y&1==tag) for tag in (0,1)]
           for row in joint2]
    tv,t1=predict(tags1)
    tv2,t2=predict(tags2)
    assert tv==tv2
    M=[[(1+Q)*k1[i][j]-k2[i][j] for j in range(8)] for i in range(8)]
    assert all(sum(row)==Q for row in M)
    assert psd(symmetric_weight(v,M))
    assert psd(symmetric_weight(v,[[k1[i][j]-k2[i][j]
                                    for j in range(8)] for i in range(8)]))
    upper=[[(Q if i==j else F(0))-M[i][j] for j in range(8)] for i in range(8)]
    sign="pass" if psd(symmetric_weight(v,upper)) else "fail"
    tvals=(trace(k1),trace(k2),trace(multiply(k1,k2)),trace(t1),trace(t2))
    tail=tvals[0]-tvals[3]
    assert tail>=0
    if w==z==1:
        assert tvals==(1,1,1,1,1) and tail==0 and sign=="pass"
    return (w,z,P,b,digest(v,k1,k2,t1,t2),*tvals,tail,sign)


def main():
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(FIELDS)
    for w,z in COUPLINGS:
        t=transfer(w,z)
        p=powers(t,18)
        for P in (9,18):
            pp={j:a for j,a in p.items() if j<=P}
            for b in range(8):
                writer.writerow(row(w,z,P,b,pp))
                sys.stdout.flush()


if __name__=="__main__":
    main()

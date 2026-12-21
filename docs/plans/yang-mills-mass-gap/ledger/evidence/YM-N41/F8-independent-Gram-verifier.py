#!/usr/bin/env python3
"""Independent exact checker of cap-one invariant positive Gram candidates."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

CENT=("n1","n2","n3","r1","r2","r3","ell","R","A")
FOUR=("j1","j2","j3","R1","R2","R3")
RAW=("n1","p1","q1","n2","p2","q2","n3","p3","q3")
TOT=("tn1","tn2","tn3","r1","r2","r3","ell","R","A")
MOM=("M","Z","U","V","U0","V0")
COMPLEX=("re_num","re_den","im_num","im_den")
TARGETS=(("closed",".03"),("open",".04"),("u",".06"),("w0",".025"),
         ("w",".22"),("negative_w",".10"),("negative_u",".05"))
LOCKS={
 "map":"cff95c89450bfd490e3c1eb9dfa584348685bf62591c897d9f7a2ad6389efc5a",
 "fourier":"011f6d4ced470b6a2e2e210ea834aae438e50e158d0154d4298058d4f4f88e2b",
 "inverse":"e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a",
}
DELTA=F(2,10**20); EPS=6*8*DELTA*5**5+5**6*((1+285*DELTA)**11-1)
ZERO=(0,)*6


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rows(p,header):
    with Path(p).open(newline="") as s:
        r=csv.DictReader(s);assert tuple(r.fieldnames)==header
        return list(r)


def key(row,fields):
    return tuple(int(row[f]) for f in fields)


def frac(num,den):
    n,d=int(num),int(den);r=F(n,d)
    assert (n,d)==(r.numerator,r.denominator)
    return r


def real(row):
    assert frac(row["im_num"],row["im_den"])==0
    return frac(row["re_num"],row["re_den"])


def allowed(a,b):
    return range(abs(a-b),a+b+1,2)


def center_keys():
    out=[]
    for n in product((0,1),repeat=3):
        for colors in product(*(range(0,2*j+1,2) for j in n)):
            a,b,c=colors
            for ell in allowed(a,b):
                for R in allowed(ell,c):
                    out.append((*n,*colors,ell,R,R//2))
    return {R:tuple(sorted(t for t in out if t[-2]==R)) for R in (0,2,4,6)}


def fourier_keys():
    return tuple((*j,*colors) for j in product(range(3),repeat=3)
                 for colors in product(*(range(0,2*n+1,2) for n in j))
                 if max(colors)<=sum(colors)-max(colors))


def clean(d):
    return {k:v for k,v in d.items() if v}


def check_conjugation(inverse,centers):
    functions=defaultdict(dict)
    for r in rows(inverse,RAW+TOT+("num","den")):
        t=key(r,TOT);R=t[-2]
        if t[-1]!=R//2:continue
        a=key(r,RAW); assert a not in functions[t]
        functions[t][a]=frac(r["num"],r["den"])
    assert set(functions)=={t for group in centers.values() for t in group}
    for t,original in functions.items():
        conjugate=defaultdict(F)
        for a,v in original.items():
            sign=(-1)**(sum(p-q for p,q in zip(a[1::3],a[2::3]))%2)
            a2=tuple(x for n,p,q in zip(a[::3],a[1::3],a[2::3]) for x in (n,n-p,n-q))
            conjugate[a2]+=v*sign
        assert clean(conjugate)=={a:v*((-1)**(t[-2]//2)) for a,v in original.items()}


def load(args,centers,keys):
    for name,h in LOCKS.items():assert digest(getattr(args,name))==h
    check_conjugation(args.inverse,centers)
    sparse={}
    for row in rows(args.map,tuple("l_"+x for x in CENT)+tuple("r_"+x for x in CENT)+FOUR+("num","den")):
        l,r=key(row,tuple("l_"+x for x in CENT)),key(row,tuple("r_"+x for x in CENT))
        assert l[-2]==r[-2] and l in centers[l[-2]] and r in centers[r[-2]]
        k=key(row,FOUR);a=(l,r,k)
        assert k in keys and a not in sparse
        sparse[a]=frac(row["num"],row["den"]);assert sparse[a]
    assert len(sparse)==1370
    moments={(k,m):F(0) for k in keys for m in MOM}
    table=rows(args.fourier,FOUR+("moment",)+COMPLEX)
    assert [(key(r,FOUR),r["moment"]) for r in table]==list(product(keys,MOM))
    for row in table:moments[key(row,FOUR),row["moment"]]=real(row)
    return sparse,moments


def mean_square(sparse,moments,centers,mean_error):
    m={t:moments[t[:6],"M"] for t in centers[0]}
    const=(0,)*9
    assert const in m and all(v==0 for (k,moment),v in moments.items()
                              if moment=="M" and max(k[:3])>1)
    m[const]+=mean_error
    result=defaultdict(F)
    for (l,r,k),value in sparse.items():
        if l[-2]==0:
            result[k]+=value*m[l]*m[r]
    return result


def target_poly(target,bound,sparse,moments,centers,keys):
    if target=="identity":
        result=defaultdict(F)
        for (l,r,k),value in sparse.items():
            if l==r:result[k]+=((-1)**(l[-2]//2))*value
        return {k:result[k] for k in keys}
    if target in ("closed","open","u","negative_u"):
        sq=mean_square(sparse,moments,centers,-EPS)
        name={"closed":"U0","open":"U","u":"Z","negative_u":"Z"}[target]
        return {k:(1+bound)*sq[k]-moments[k,name]-(EPS if k==ZERO else 0) for k in keys}
    sq=mean_square(sparse,moments,centers,EPS)
    u,v=("U0","V0") if target=="w0" else ("U","V")
    return {k:moments[k,u]+moments[k,"Z"]-moments[k,v]-(1-bound)*sq[k]-(3*EPS if k==ZERO else 0) for k in keys}


def schur_PD(matrix):
    A=[r[:] for r in matrix]
    n=len(A)
    for i in range(n):
        d=A[i][i]
        if d<=0:return False
        for j in range(i+1,n):
            for k in range(j,n):
                A[j][k]-=A[j][i]*A[k][i]/d
                A[k][j]=A[j][k]
    return True


def read_candidate(test,centers,sparse,truth):
    target=test["target"]
    if test["decision"]=="UNRESOLVED":
        assert test["blocks"] is None
        return {"target":target,"decision":"UNRESOLVED"}
    assert test["decision"]=="CERTIFIED" and not target.startswith("negative")
    blocks=test["blocks"]
    assert [int(b["R"]) for b in blocks]==list(centers)
    coefficient={}
    pivots=0
    for b in blocks:
        R=int(b["R"]); ts=centers[R];n=len(ts)
        matrix=[[F(0)]*n for _ in ts]
        entries=b["upper"]
        assert [(int(i),int(j)) for i,j,*_ in entries]==[(i,j) for i in range(n) for j in range(i,n)]
        for i,j,num,den in entries:
            i,j=int(i),int(j);v=frac(num,den)
            matrix[i][j]=matrix[j][i]=v
        assert schur_PD(matrix),(target,R)
        pivots+=n
        for i,l in enumerate(ts):
            for j,r in enumerate(ts):
                coefficient[l,r]=(-1)**(R//2)*matrix[i][j]
    out=defaultdict(F)
    for (l,r,k),value in sparse.items():
        out[k]+=coefficient[l,r]*value
    assert all(out[k]==v for k,v in truth.items()),target
    assert pivots==45
    return {"target":target,"decision":"CERTIFIED","verified_pivots":pivots}


def main(args):
    centers=center_keys();keys=fourier_keys()
    assert [len(c) for c in centers.values()]==[15,21,8,1]
    assert len(keys)==99
    sparse,moments=load(args,centers,keys)
    assert schur_PD([[F(2),F(1)],[F(1),F(1)]])
    assert not schur_PD([[F(1),F(2)],[F(2),F(1)]])
    print("PASS exact map conjugation and synthetic Schur controls",flush=True)
    candidate=json.loads(Path(args.candidates).read_text())
    tests=candidate["tests"]
    assert [(t["target"],F(t["bound"])) for t in tests]==[(a,F(b)) for a,b in TARGETS]
    records=[]
    synthetic=candidate["synthetic"];assert synthetic["target"]=="identity" and F(synthetic["bound"])==0
    for test in [synthetic,*tests]:
        target=test["target"];bound=F(test["bound"])
        truth=target_poly(target,bound,sparse,moments,centers,keys)
        result=read_candidate(test,centers,sparse,truth)
        if target=="identity":assert result["decision"]=="CERTIFIED"
        records.append(result)
        print("PASS",target,result["decision"],flush=True)
    report={"inputs":LOCKS,"candidate_sha256":digest(args.candidates),"centers":45,
            "pure_map_entries":1370,"directed_targets":7,"records":records}
    with Path(args.report).open("x") as f:
        json.dump(report,f,indent=2,sort_keys=True);f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in (*LOCKS,"candidates","report"):
        parser.add_argument("--"+k,required=True)
    main(parser.parse_args())


#!/usr/bin/env python3
"""Known-target cap-one Gram shift scout. Numerical search, exact certificate."""

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

LOCKS = {
    "forward.csv":"c2e356a41bd1ded8ec1d2899930955b21a6f4f5bfb0e4e1c9c74f1597039e380",
    "inverse.csv":"e863f084614daed3d84e63e544a51399bc4bf8580626ac55c4d462748d5f863a",
    "reduced-mean.csv":"c059f6d96f1bde44aae8c0ed7c12dbf4edc946c3d62c2854833fa84568f50489",
    "reduced-pairs.csv":"175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8",
}
MOMENTS=("Z","U","V","U0","V0")
TARGETS=(("closed",".03"),("open",".04"),("u",".06"),("w0",".025"),
         ("w",".22"),("negative_w",".10"),("negative_u",".05"))
RAW=("n1","p1","q1","n2","p2","q2","n3","p3","q3")
TOTAL=("tn1","tn2","tn3","r1","r2","r3","ell","R","A")
CENTER=("n1","n2","n3","r1","r2","r3","ell","R","A")
DELTA=F(2,10**20)
EPSILON=6*8*DELTA*5**5+5**6*((1+285*DELTA)**11-1)
NORM_GROUPS=tuple(product((0,1),repeat=3))
DIMS=tuple(math.prod(n+1 for n in g) for g in NORM_GROUPS)


def read(path,header):
    with path.open(newline="") as f:
        r=csv.DictReader(f)
        assert tuple(r.fieldnames)==header,(path,r.fieldnames)
        return list(r)


def rat(row,n,d):
    x,y=int(row[n]),int(row[d])
    q=F(x,y)
    assert (q.numerator,q.denominator)==(x,y)
    return q


def real(row):
    assert rat(row,"im_num","im_den")==0
    return rat(row,"re_num","re_den")


def key(row,fields):
    return tuple(int(row[f]) for f in fields)


def data(input_dir):
    for name,expected in LOCKS.items():
        assert hashlib.sha256((input_dir/name).read_bytes()).hexdigest()==expected
    local=tuple((n,p,q) for n in (0,1) for p in range(n+1) for q in range(n+1))
    raw=tuple(a+b+c for a,b,c in product(local,repeat=3))
    assert len(raw)==125
    indices={k:i for i,k in enumerate(raw)}
    forward=defaultdict(dict); inverse=defaultdict(dict)
    for name,out in (("forward.csv",forward),("inverse.csv",inverse)):
        for row in read(input_dir/name,RAW+TOTAL+("num","den")):
            i,t=indices[key(row,RAW)],key(row,TOTAL)
            v=rat(row,"num","den")
            if name=="forward.csv":
                assert i not in out or t not in out[i]; out[i][t]=v
            else:
                assert t not in out or i not in out[t]; out[t][i]=v
    assert len(forward)==len(inverse)==125
    assert sum(map(len,forward.values()))==sum(map(len,inverse.values()))==691
    mean=defaultdict(F)
    for row in read(input_dir/"reduced-mean.csv",CENTER+("re_num","re_den","im_num","im_den")):
        t=key(row,CENTER); assert t[-2:]==(0,0)
        for i,v in inverse[t].items(): mean[i]+=real(row)*v
    pairs={m:defaultdict(F) for m in MOMENTS}
    counts=defaultdict(int)
    for row in read(input_dir/"reduced-pairs.csv",("moment",)+tuple("l_"+k for k in CENTER)+tuple("r_"+k for k in CENTER)+("re_num","re_den","im_num","im_den")):
        moment=row["moment"]; counts[moment]+=1
        left,right=key(row,tuple("l_"+k for k in CENTER)),key(row,tuple("r_"+k for k in CENTER))
        R=left[-2]
        assert left[-2:]==right[-2:]==(R,R//2) and R%2==0
        v=real(row)
        if not v: continue
        for A in range(R+1):
            ratio=F((-1)**((A-R//2)%2)*math.comb(R,R//2),math.comb(R,A))
            for i,x in inverse[(*left[:-1],A)].items():
                for j,y in inverse[(*right[:-1],R-A)].items():
                    pairs[moment][i,j]+=v*ratio*x*y
    assert dict(counts)==dict.fromkeys(MOMENTS,731)
    for matrix in pairs.values():
        assert all(v==matrix.get((j,i),0) for (i,j),v in matrix.items())
    group_index=tuple(NORM_GROUPS.index((a[0],a[3],a[6])) for a in raw)
    assert tuple(group_index.count(i) for i in range(8))==tuple(d*d for d in DIMS)
    partners=[]; signs=[]
    for a in raw:
        partner=tuple(v for n,p,q in zip(a[::3],a[1::3],a[2::3]) for v in (n,n-p,n-q))
        partners.append(indices[partner])
        signs.append((-1)**(sum(p-q for p,q in zip(a[1::3],a[2::3]))%2))
    assert all(partners[partners[i]]==i and signs[partners[i]]==signs[i] for i in range(125))
    # Fundamental exact conjugation and Hilbert-Schmidt norm checks.
    for q in ((F(1),F(0),F(0),F(0)),tuple(F(x,5) for x in (1,2,2,4))):
        a,b,c,d=q
        D=(((a,b),(c,d)),((-c,d),(a,-b)))
        assert sum(re*re+im*im for row in D for re,im in row)==2
        for p in range(2):
            for q in range(2):
                s=(-1)**((p-q)%2)
                assert (D[p][q][0],-D[p][q][1])==tuple(s*x for x in D[1-p][1-q])
    return raw,forward,mean,pairs,group_index,partners,signs


def signed_Q(target,threshold,raw,mean,pairs,partners,signs):
    B=defaultdict(F)
    if target in ("closed","open","u","negative_u"):
        name={"closed":"U0","open":"U","u":"Z","negative_u":"Z"}[target]
        factors=((name,-1),)
        mean_factor=1+threshold
        margin=-EPSILON
        mu=mean.copy(); mu[0]-=EPSILON
    else:
        u,v=("U0","V0") if target=="w0" else ("U","V")
        factors=((u,1),("Z",1),(v,-1))
        mean_factor=threshold-1
        margin=-3*EPSILON
        mu=mean.copy(); mu[0]+=EPSILON
    for name,factor in factors:
        for ij,value in pairs[name].items(): B[ij]+=factor*value
    for i,a in mu.items():
        for j,b in mu.items(): B[i,j]+=mean_factor*a*b
    B[0,0]+=margin
    return [[(signs[i]*B.get((partners[i],j),F(0))+signs[j]*B.get((i,partners[j]),F(0)))/2
             for j in range(len(raw))] for i in range(len(raw))]


def balance(shifts):
    total=sum(q*d for q,d in zip(shifts,DIMS))
    if total>0: return None
    result=list(shifts); result[0]-=total
    assert sum(q*d for q,d in zip(result,DIMS))==0
    return result


def exact_PD(A):
    """Integer fraction-free leading-pivot check with positive denominator."""
    D=math.lcm(*(q.denominator for row in A for q in row))
    M=[[int(D*q) for q in row] for row in A]
    n=len(M); old=1
    for k in range(n):
        pivot=M[k][k]
        if pivot<=0: return False
        for i in range(k+1,n):
            for j in range(i,n):
                a=pivot*M[i][j]-M[i][k]*M[k][j]
                q,r=divmod(a,old); assert r==0
                M[i][j]=M[j][i]=q
        old=pivot
    return True


def exact_check(Q,shifts,groups,forward):
    # Positive-definiteness is tested in the rigorously identical total-color
    # congruence. Verify that there are no off-block entries at all.
    transformed=defaultdict(F)
    for i,row in enumerate(Q):
        for j,q in enumerate(row):
            if i==j: q+=shifts[groups[i]]
            if not q: continue
            for t,a in forward[i].items():
                for u,b in forward[j].items(): transformed[t,u]+=q*a*b
    assert all(not q or t[-2:]==u[-2:] for (t,u),q in transformed.items())
    blocks=defaultdict(list)
    for t in sorted({t for m in forward.values() for t in m}):
        blocks[t[-2:]].append(t)
    for labels in blocks.values():
        A=[[transformed.get((t,u),F(0)) for u in labels] for t in labels]
        assert all(A[i][j]==A[j][i] for i in range(len(A)) for j in range(len(A)))
        if not exact_PD(A): return False
    return True


def scout(Q,groups,forward):
    dominance=[max(sum(abs(q) for j,q in enumerate(row) if j!=i)-row[i]
                   for i,row in enumerate(Q) if groups[i]==g) for g in range(8)]
    candidate=balance(dominance)
    if candidate is not None and exact_check(Q,candidate,groups,forward):
        return candidate,"diagonal",0
    A=np.asarray([[float(x) for x in row] for row in Q],dtype=float)
    group_array=np.asarray(groups)
    delta=1e-8
    box=1000*max(1.,float(np.max(np.sum(np.abs(A),axis=1))))
    lower=[max(-A[i,i]+delta for i in range(125) if groups[i]==g) for g in range(8)]
    cuts=[]; caps=[]
    for it in range(1,101):
        result=linprog(np.asarray(DIMS,dtype=float),
                       A_ub=np.asarray(cuts) if cuts else None,
                       b_ub=np.asarray(caps) if cuts else None,
                       bounds=[(max(-box,lo),box) for lo in lower],method="highs")
        if not result.success: return None,"lp_failure",it
        if result.fun>=0: return None,"nonnegative_numeric_objective",it
        vals,vecs=np.linalg.eigh(A+np.diag(result.x[group_array]))
        if vals[0]>=delta/2:
            candidate=balance([F(math.ceil(float(q)*10**10),10**10) for q in result.x])
            if candidate is not None and exact_check(Q,candidate,groups,forward):
                return candidate,"cutting_plane",it
            return None,"exact_check_failure",it
        for k in np.flatnonzero(vals<delta/2)[:8]:
            vec=vecs[:,k]
            weights=np.bincount(group_array,weights=vec*vec,minlength=8)
            cuts.append(-weights)
            caps.append(float(vec@A@vec)-delta)
    return None,"iteration_cap",100


def main(args):
    raw,forward,mean,pairs,groups,partners,signs=data(Path(args.input))
    result=[]
    for target,bound in TARGETS:
        threshold=F(bound)
        Q=signed_Q(target,threshold,raw,mean,pairs,partners,signs)
        assert all(isinstance(q,F) for row in Q for q in row)
        assert all(Q[i][j]==Q[j][i] for i in range(125) for j in range(125))
        shifts,reason,it=scout(Q,groups,forward)
        if target.startswith("negative"):
            assert shifts is None,"negative control has an apparent certificate"
        result.append({"target":target,"bound":str(threshold),
                       "decision":"CERTIFIED" if shifts is not None else "UNRESOLVED",
                       "shifts":None if shifts is None else [str(x) for x in shifts],
                       "reason":reason,"iterations":it})
        print(target,result[-1]["decision"],reason,it,flush=True)
    with open(args.output,"x") as f:
        json.dump({"tests":result},f,indent=2,sort_keys=True);f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input");parser.add_argument("output")
    main(parser.parse_args())


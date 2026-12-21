#!/usr/bin/env python3
"""Exact rational dual witnesses against the restricted Gram-shift class."""

import argparse
import importlib.util
import json
import math
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

SPEC=importlib.util.spec_from_file_location("f5r",Path(__file__).with_name("F5r-gram-shift-scout.py"))
f5r=importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(f5r)


def exact_constraint(vector,Q,groups):
    weight=[F(0)]*8
    for i,x in vector.items(): weight[groups[i]]+=x*x
    q=sum((x*Q[i][j]*y for i,x in vector.items() for j,y in vector.items()),F(0))
    return weight,q


def exact_dual(marginals,vectors,weights,values):
    multipliers=[F(math.floor(max(0.,-float(m))*10**10),10**10) for m in marginals]
    totals=[sum(a*w[g] for a,w in zip(multipliers,weights)) for g in range(8)]
    factor=min([F(1)]+[F(d,t) for d,t in zip(f5r.DIMS,totals) if t])
    multipliers=[a*factor for a in multipliers]
    for g,d in enumerate(f5r.DIMS):
        deficit=d-sum(a*w[g] for a,w in zip(multipliers,weights))
        assert deficit>=0 and weights[g][g]==1
        multipliers[g]+=deficit
    assert all(a>=0 for a in multipliers)
    assert [sum(a*w[g] for a,w in zip(multipliers,weights)) for g in range(8)]==list(f5r.DIMS)
    trace=sum((a*q for a,q in zip(multipliers,values)),F(0))
    if trace>=0: return None
    return {"trace":str(trace),"vectors":[
                 {"alpha":str(a),"entries":[[i,str(x)] for i,x in sorted(v.items())]}
                 for a,v in zip(multipliers,vectors) if a]}


def scout(Q,groups):
    vectors=[{min((i for i,g in enumerate(groups) if g==group),key=lambda i:(Q[i][i],i)):F(1)}
             for group in range(8)]
    pairs=[exact_constraint(v,Q,groups) for v in vectors]
    weights=[w for w,q in pairs];values=[q for w,q in pairs]
    A=np.asarray([[float(x) for x in row] for row in Q],dtype=float)
    group_array=np.asarray(groups)
    for iteration in range(1,21):
        result=linprog(np.asarray(f5r.DIMS,dtype=float),
                       A_ub=-np.asarray(weights,dtype=float),b_ub=np.asarray(values,dtype=float),
                       bounds=[(None,None)]*8,method="highs")
        if not result.success:return None,"lp_failure",iteration
        if result.fun>1e-9:
            witness=exact_dual(result.ineqlin.marginals,vectors,weights,values)
            return witness,"exact_dual" if witness else "rounding_unresolved",iteration
        eigenvalues,eigenvectors=np.linalg.eigh(A+np.diag(result.x[group_array]))
        fresh=0
        for k in np.flatnonzero(eigenvalues<-1e-9)[:8]:
            rounded=np.rint(eigenvectors[:,k]*10**8)
            vector={i:F(int(q),10**8) for i,q in enumerate(rounded) if q}
            if not vector or vector in vectors: continue
            w,q=exact_constraint(vector,Q,groups)
            vectors.append(vector);weights.append(w);values.append(q);fresh+=1
        if not fresh:return None,"no_new_cut",iteration
    return None,"iteration_cap",20


def main(args):
    raw,forward,mean,pairs,groups,partners,signs=f5r.data(Path(args.input))
    rows=[]
    for target,bound in f5r.TARGETS:
        threshold=F(bound);Q=f5r.signed_Q(target,threshold,raw,mean,pairs,partners,signs)
        assert all(isinstance(q,F) for row in Q for q in row)
        witness,reason,it=scout(Q,groups)
        row={"target":target,"bound":str(threshold),
             "decision":"OBSTRUCTED" if witness else "UNRESOLVED",
             "witness":witness,"reason":reason,"iterations":it}
        rows.append(row)
        print(target,row["decision"],reason,it,flush=True)
    with Path(args.output).open("x") as f:
        json.dump({"tests":rows},f,indent=2,sort_keys=True);f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input");parser.add_argument("output")
    main(parser.parse_args())


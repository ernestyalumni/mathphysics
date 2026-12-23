#!/usr/bin/env python3
"""Compare already-sealed JSON trees with the PAIR1fp registered tolerance."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def read(path, digest):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch: {path}")
    return json.loads(data)


def compare(left,right):
    mismatches=[]
    numeric_count=0
    max_scaled=0.0
    max_field=None

    def visit(a,b,path):
        nonlocal numeric_count,max_scaled,max_field
        if isinstance(a,dict) and isinstance(b,dict):
            if a.keys()!=b.keys():
                mismatches.append((path,"key mismatch",sorted(a.keys()-b.keys()),sorted(b.keys()-a.keys())))
            for key in sorted(a.keys() & b.keys()):
                visit(a[key],b[key],path+"."+key)
        elif isinstance(a,list) and isinstance(b,list):
            if len(a)!=len(b):
                mismatches.append((path,"length mismatch",len(a),len(b)))
            for i,(x,y) in enumerate(zip(a,b)):
                visit(x,y,f"{path}[{i}]")
        elif (type(a) in (int,float) and type(b) in (int,float)):
            numeric_count+=1
            if not math.isfinite(a) or not math.isfinite(b):
                mismatches.append((path,"nonfinite",a,b))
                return
            scaled=abs(a-b)/max(1.0,abs(a),abs(b))
            if scaled>max_scaled:
                max_scaled,max_field=scaled,path
            if scaled>1e-10 or (type(a)==type(b)==int and a!=b):
                mismatches.append((path,"numeric mismatch",a,b))
        elif type(a)!=type(b) or a!=b:
            mismatches.append((path,"exact type/value mismatch",a,b))
    visit(left,right,"$")
    return {"passed":not mismatches,"numeric_count":numeric_count,
            "max_scaled":max_scaled,"max_field":max_field,"mismatches":mismatches}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("independent","independent_sha","primary","primary_sha","output"):
        p.add_argument(x)
    args=p.parse_args()
    result=compare(read(args.independent,args.independent_sha),read(args.primary,args.primary_sha))
    result["independent_sha256"]=args.independent_sha
    result["primary_sha256"]=args.primary_sha
    with open(args.output,"x",encoding="utf-8") as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")
    return int(not result["passed"])


if __name__=="__main__":
    raise SystemExit(main())

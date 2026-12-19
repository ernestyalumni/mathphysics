#!/usr/bin/env python3
"""Verify exact row equality and report sign counts for each coupling and period."""
import csv
from collections import Counter
from fractions import Fraction as F
import json
import sys


def load(path):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==96
    table={}
    for row in rows:
        key=(F(row["w"]),F(row["z"]),int(row["period"]),int(row["b"]))
        assert key not in table
        table[key]=(row["hash"],*(F(row[k]) for k in
             ("T1","T2","T12","tagT1","tagT2","tail")),row["sign"])
    return table


a,b=map(load,sys.argv[1:3])
assert a.keys()==b.keys()
diffs=[list(map(str,k)) for k in a if a[k]!=b[k]]
groups={}
for (w,z,p,pin),value in a.items():
    key=f"w={w},z={z},P={p}"
    groups.setdefault(key,Counter())[value[-1]]+=1
print(json.dumps({"records":len(a),"matching":len(a)-len(diffs),
    "differences":diffs,"sign_counts":groups,"pass":not diffs},indent=2))
sys.exit(bool(diffs))

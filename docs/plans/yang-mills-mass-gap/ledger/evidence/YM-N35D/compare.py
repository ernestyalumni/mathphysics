#!/usr/bin/env python3
import csv
from fractions import Fraction as F
import json
import sys


def read(path,keys,value,n):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==n
    out={}
    for row in rows:
        k=tuple(F(row[key]) for key in keys)
        assert k not in out
        out[k]=F(row[value])
    return out


g1,g2=[read(path,("beta","i","j"),"S",320) for path in sys.argv[1:3]]
t1,t2=[read(path,("beta","p"),"trace",20) for path in sys.argv[3:5]]
assert g1.keys()==g2.keys() and t1.keys()==t2.keys()
gd=[list(map(str,k)) for k in g1 if g1[k]!=g2[k]]
td=[list(map(str,k)) for k in t1 if t1[k]!=t2[k]]
print(json.dumps({"gram_entries":len(g1),"trace_entries":len(t1),
                  "gram_differences":gd,"trace_differences":td,
                  "pass":not(gd or td)},indent=2))
sys.exit(bool(gd or td))

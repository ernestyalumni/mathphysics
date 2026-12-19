#!/usr/bin/env python3
"""Compare all registered rows, independent of output ordering."""
import csv
from fractions import Fraction as F
import json
import sys


def load(path):
    with open(path, newline="") as stream:
        records = list(csv.DictReader(stream))
    assert len(records) == 30
    table = {}
    for record in records:
        key = tuple(record[k] for k in ("period", "t", "rates", "tag"))
        assert key not in table
        table[key] = {k: F(v) for k,v in record.items()
                      if k not in ("period", "t", "rates", "tag")}
    return table


a,b=map(load,sys.argv[1:3])
assert a.keys()==b.keys()
differences=[]
for key in a:
    assert a[key].keys()==b[key].keys()
    for field,v in a[key].items():
        if v != b[key][field]:
            differences.append([key,field,str(v),str(b[key][field])])
result={"records":len(a),"compared_numeric_fields":sum(map(len,a.values())),
        "differences":differences,"pass":not differences}
print(json.dumps(result,indent=2))
sys.exit(bool(differences))

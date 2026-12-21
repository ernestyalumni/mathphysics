#!/usr/bin/env python3
"""Whole-array paired midpoint native control, large signed integers."""
import argparse
import importlib.util
import json
from pathlib import Path
from time import perf_counter
import product_simplex_bernstein as psb


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("--helper",type=Path,required=True)
    parser.add_argument("--report",type=Path,required=True)
    args=parser.parse_args()
    spec=importlib.util.spec_from_file_location("native_split",Path(__file__).with_name("F11-native-split.py"))
    native=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    giant=10**240+17
    initial=psb.Controls(8,tuple(((i*17)%31-15)*giant+(i*i%101)-50 for i in range(66825)),7*10**241)
    checks=[]
    def compare(controls,g,i,j,case):
        start=perf_counter(); expected=psb.bisect(controls,g,i,j); old=perf_counter()-start
        start=perf_counter(); actual=native.bisect(controls,g,i,j,args.helper); new=perf_counter()-start
        if actual!=expected:
            raise ValueError(f"child mismatch {case} {g,i,j}")
        row={"case":case,"group":g,"i":i,"j":j,"controls":2*len(controls.values),
             "reference_seconds":old,"native_seconds":new}
        checks.append(row)
        print(json.dumps(row,sort_keys=True),flush=True)
        return actual
    for g,d in enumerate(psb.DIMS):
        for i in range(d+1):
            for j in range(i+1,d+1):
                compare(initial,g,i,j,"all_edges")
    current=initial
    for depth,(g,i,j,child) in enumerate(((2,1,3,1),(0,0,1,0),(1,0,2,1),(2,0,1,0))):
        current=compare(current,g,i,j,f"mixed_{depth}")[child]
    with args.report.open("x",encoding="ascii") as stream:
        json.dump({"checks":checks,"total_coefficients":sum(x["controls"] for x in checks),
                   "mixed_chain_sha256":psb.normalized_digest(current)},stream,indent=2,sort_keys=True)
        stream.write("\n")
    print("PASS all edges and mixed-chain full exact arrays",flush=True)


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""Registered cross-reader decision rules for the cube disk pilot."""
import csv
import json
import math
import sys

QUANTITIES=("Z","var","D2","D3","R")
BETAS=(0,.01,.05,.1,.5,1,2.3898,3,4)


def main():
    with open(sys.argv[1]) as stream:
        cpu={round(float(x["beta"]),8):x for x in csv.DictReader(stream)}
    with open(sys.argv[2]) as stream:
        gpu={(round(float(x["beta"]),8),int(x["cap"]),int(x["order"])):x
             for x in csv.DictReader(stream)}
    assert len(cpu)==9 and len(gpu)==81
    report=[]
    for b in BETAS:
        high=gpu[b,32,128]
        cap=gpu[b,16,128]
        order=gpu[b,32,64]
        independent=cpu[b]
        values={k:float(high[k]) for k in QUANTITIES}
        rel=max(abs(values[k]-float(row[k]))/max(abs(values[k]),1e-300)
                for k in QUANTITIES for row in (cap,order,independent))
        norm=max(abs(float(row[k])) for k in ("norm2","norm3") for row in (high,independent))
        positive=all(math.isfinite(v) and v>0 for v in values.values())
        positive &= 0<values["R"]<=7
        positive &= float(high["minA2"])>0 and float(high["minA3"])>0
        passed=positive and rel<=1e-8 and norm<=1e-11
        coefficient=None
        if b==0:
            expected=(1,1.5,.5,.75,3)
            passed &= all(abs(values[k]-v)<=1e-10 for k,v in zip(QUANTITIES,expected))
        if b in (.01,.05,.1):
            coefficient=(3-values["R"])/b**2
            passed &= .10<=coefficient<=.15
        low_misses=[]
        for n in (8,16,32):
            for l in (32,64,128):
                row=gpu[b,n,l]
                delta=max(abs(values[k]-float(row[k]))/max(abs(values[k]),1e-300)
                          for k in QUANTITIES)
                if delta>1e-8:
                    low_misses.append([n,l,delta])
        report.append({"beta":b,**values,"relative_max_error":rel,
                       "normalization_error":norm,"small_beta_coefficient":coefficient,
                       "lower_cap_or_order_misses":low_misses,"pass":passed})
    result={"total":len(report),"passed":sum(x["pass"] for x in report),"cells":report}
    print(json.dumps(result,sort_keys=True,indent=2))
    return 0 if result["passed"]==result["total"] else 1


if __name__=="__main__":
    sys.exit(main())

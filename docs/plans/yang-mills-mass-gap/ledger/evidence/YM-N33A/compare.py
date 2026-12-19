#!/usr/bin/env python3
"""Compare frozen CPU and CUDA quadrature outputs by registered gates."""
import csv
import json
import math
import sys


def main():
    with open(sys.argv[1]) as stream:
        cpu = {(row["pin"], float(row["beta"])):row for row in csv.DictReader(stream)}
    with open(sys.argv[2]) as stream:
        gpu = {(row["pin"], float(row["beta"]), int(row["order"])):
               float(row["partition"]) for row in csv.DictReader(stream)}
    betas = (0., .0625, 1., 4., 16., 64., 256., 1024., 4096.)
    constants = {"good": 2**-4.5 * math.pi**-1.5,
                 "bad": 2**-.75 * math.gamma(.75) / math.pi**2}
    outputs = []
    assert len(cpu)==18 and len(gpu)==54
    for pin in ("good","bad"):
        power = 4.5 if pin=="good" else 3.75
        for beta in betas:
            c = cpu[pin,beta]
            cv = float(c["partition"])
            lo = gpu[pin,beta,48]
            hi = gpu[pin,beta,96]
            relative = max(abs(lo-hi),abs(cv-hi))/hi
            passes = all(math.isfinite(v) and v>0 for v in (lo,hi,cv))
            passes &= int(c["n_warnings"])==0
            if beta==0:
                passes &= max(abs(hi-1),abs(lo-1),abs(float(c["quadrature_value"])-1))<=1e-10
            else:
                jensen = math.exp(-(6 if pin=="good" else 4)*beta)
                passes &= all(v<1 and v>=jensen*(1-2e-7) for v in (lo,hi,cv))
                passes &= relative<=2e-7
            scaled = hi*beta**power/constants[pin] if beta else None
            asymptotic = None
            if beta>=256:
                asymptotic = .8<=scaled<=1.2
                passes &= asymptotic
            stretch = None
            stretch_resolved = None
            stretch_pass = None
            if beta in (64.,256.):
                stretch_power = 2 if pin=="good" else 1
                vals = [beta**stretch_power*(v*beta**power/constants[pin]-1)
                        for v in (lo,hi,cv)]
                stretch = vals[1]
                stretch_resolved = max(vals)-min(vals)<=.01
                limits = (-.07,-.01) if pin=="good" else (-.30,-.04)
                stretch_pass = stretch_resolved and limits[0]<=stretch<=limits[1]
            outputs.append({"pin":pin,"beta":beta,"cpu":cv,
                            "gpu24":gpu[pin,beta,24],"gpu48":lo,"gpu96":hi,
                            "relative_max_error":relative,"pass":bool(passes),
                            "scaled_ratio":scaled,"asymptotic_pass":asymptotic,
                            "stretch_value":stretch,"stretch_resolved":stretch_resolved,
                            "stretch_pass":stretch_pass})
    report={"primary_passes":sum(v["pass"] for v in outputs),
            "total":len(outputs),"stretch_passes":sum(v["stretch_pass"] is True for v in outputs),
            "cells":outputs}
    print(json.dumps(report,sort_keys=True,indent=2))
    return 0 if report["primary_passes"]==report["total"] else 1


if __name__=="__main__":
    sys.exit(main())

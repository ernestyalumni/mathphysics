#!/usr/bin/env python3
"""Deterministic YM-N24B summary and N24A overlap check."""
import csv
import json
import math
import sys
from pathlib import Path

def read(path):
    with path.open() as handle:
        return [json.loads(line) for line in handle if line.strip()]

def records(data, kind):
    return [row for row in data if row['type'] == kind]

def prior_path(root, beta, ell, cap):
    if (beta, ell, cap) == ("0.1", 1, 8):
        return root / "beta01-ell1-8.jsonl"
    return root / "remaining" / f"b{beta}-ell{ell}-cap{cap}.jsonl"

def main(inp, prior, out):
    fields = ["coupling_orth","invariant_residual","offblock","magnetic","spectrum_error",
              "isometry_orth","projector_residual"]
    result = dict(cases=[], max_structural_error=0, min_gram_scaled=0,
                  max_raw_gram_error=0, max_raw_projection_error=0, max_overlap_error=0,
                  total_merges=0, direct_merges=0, multiple_chunks=0,
                  max_planned_device_bytes=0, max_avoided_raw_bytes=0,
                  first_low_beta_transfer_failures=0, transfers=[])
    for beta, ell in [("0.1",1),("1.2",2),("2.0",2)]:
        for cap in (8,16,24):
            name=f"b{beta}-ell{ell}-cap{cap}"
            path=inp / (name+".jsonl")
            # The runner may use b2 in lieu of b2.0.
            if beta=="2.0" and not path.exists():
                path=inp / (name.replace("b2.0", "b2")+".jsonl")
            if not path.exists():
                result["cases"].append([name, "missing"])
                continue
            data=read(path)
            merges=records(data,"merge")
            transfers=records(data,"transfer")
            decision=records(data,"decision")
            shape_ok=[m['stage'] for m in merges]==list(range(1,9))
            shape_ok &= [(t['stage'],t['direction']) for t in transfers]==[(s,d) for s in (2,4,6,8) for d in ('y','x')]
            status="pass" if (shape_ok and all(m["pass"] for m in merges)
                              and decision==[{"type":"decision","pass":True}]) else "incomplete_or_fail"
            result["cases"].append([name,status])
            for m in merges:
                result["total_merges"]+=1
                result["max_structural_error"]=max(result["max_structural_error"],*(m[f] for f in fields))
                result["min_gram_scaled"]=min(result["min_gram_scaled"],m["dense_min"]/m["gram_scale"],
                    m["coupled_min"]/m["gram_scale"])
                result["max_planned_device_bytes"]=max(result["max_planned_device_bytes"],m["planned_device_bytes"])
                result["multiple_chunks"]+=m["chunks"]>1
                if m["raw_control"]:
                    result["direct_merges"]+=1
                    result["max_raw_gram_error"]=max(result["max_raw_gram_error"],m["raw_gram_error"])
                    result["max_raw_projection_error"]=max(result["max_raw_projection_error"],m["raw_projection_error"])
                else:
                    result["max_avoided_raw_bytes"]=max(result["max_avoided_raw_bytes"],m["raw_merge_bytes"])
                if m["stage"]<=2 and beta!="2.0":
                    old=[v for v in records(read(prior_path(prior,beta,ell,cap)),"merge")
                         if v["case"]=={1:"v",2:"vh"}[m["stage"]]]
                    assert len(old)==1
                    result["max_overlap_error"]=max(result["max_overlap_error"],
                        abs(m["retained_fraction"]-old[0]["retained_fraction"]))
            for t in transfers:
                result["transfers"].append(dict(beta=beta,ell=ell,cap=cap,
                    size=t["physical_width"],dir=t["direction"],
                    positive=t["positive_resolved"],odd=t["odd_resolved"],
                    trace=t["trace_resolved"],odd_gap=t["odd_gap_per_site"],
                    cost=t["purity_cost"],signed_min_rel=t["signed_min"]/t["norm"],
                    odd_top_rel=t["odd_top"]/t["norm"],asym=t["asym"],off=t["off_parity"],
                    log_Z=t["log_Z"]))
                if beta=="0.1" and t["stage"]==2 and not (t["positive_resolved"] and t["odd_resolved"]):
                    result["first_low_beta_transfer_failures"]+=1
    rows=result.pop("transfers")
    with (out/"transfer.csv").open("w", newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result["positivity_resolved"]=sum(r["positive"] for r in rows)
    result["odd_resolved"]=sum(r["odd"] for r in rows)
    result["trace_resolved"]=sum(r["trace"] for r in rows)
    result["transfer_count"]=len(rows)
    # Finite rank variation and directional anisotropy, only when resolved.
    groups={}
    for r in rows:
        if r["odd"]:
            groups.setdefault((r["beta"],r["size"],r["dir"]),[]).append((r["cap"],r["odd_gap"]))
    result["odd_cap_variation"]=[
        dict(beta=k[0],size=k[1],dir=k[2],values=sorted(v),span=max(item[1] for item in v)-min(item[1] for item in v))
        for k,v in sorted(groups.items()) if len(v)>1
    ]
    pairs={}
    for r in rows:
        if r["odd"]:
            pairs.setdefault((r["beta"],r["size"],r["cap"]),{})[r["dir"]]=r["odd_gap"]
    result["odd_direction_variation"]=[
        dict(beta=k[0],size=k[1],cap=k[2],abs_difference=abs(v["x"]-v["y"]))
        for k,v in sorted(pairs.items()) if set(v)=={"x","y"}
    ]
    (out/"summary.json").write_text(json.dumps(result, indent=2)+"\n")
if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))

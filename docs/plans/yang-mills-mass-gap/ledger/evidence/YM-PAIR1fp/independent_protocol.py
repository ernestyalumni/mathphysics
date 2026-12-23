#!/usr/bin/env python3
"""Hash, common exact-key and per-column gates from registration appendix 9134e1de."""
import argparse
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import re

import independent_reader as independent


SIDE_HEADER = (
    "cell","chain","root","column","middle_attempts","left_attempts","right_attempts",
    "vmf_max","ambiguous","failed","field_error","logZ_width",
)


def check_hash(path, expected):
    actual = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    independent.require(actual == expected, f"sealed input digest differs: {path}")
    return actual


def control_values(sealed):
    independent.require(sealed["status"] == "PASS", "independent controls not passed")
    ideal={k:Fraction(v) for k,v in sealed["ideal"].items()}
    lazy={k:Fraction(v) for k,v in sealed["lazy"].items()}
    complete={k:Fraction(v) for k,v in sealed["complete"].items()}
    shared = sum(p*Fraction(u*u,4) for c,z in itertools.product(independent.SIGN,repeat=2)
                 for u,p in independent.s_law(c,z))
    leaked_b=Fraction(sealed["observed_u_B"])
    out=dict(ideal)
    out.update({"ratio":ideal["V"]/ideal["E"],"leaked_B":leaked_b,
                "leaked_V":ideal["A"]-leaked_b,
                "same_slice_V":Fraction(sealed["same_slice_V"]),
                "shared_observed_A":shared,
                "lazy_V_a":lazy["V_a"],"lazy_delta":lazy["U_S"]-lazy["L_S"],
                "lazy_E_L":max(Fraction(0),lazy["L_C"]-lazy["U_S"]),
                "lazy_E_U":min(Fraction(1),lazy["U_C"]-lazy["L_S"]),
                "complete_E":complete["L_C"]-complete["U_S"],
                "complete_V":complete["V_a"]})
    for q,squared_mean in (("C",ideal["D"]),("S",ideal["A"])):
        variance=shared-squared_mean
        out.update({f"lazy_{q}_W":variance,f"lazy_{q}_L":lazy[f"L_{q}"],
                    f"lazy_{q}_U":lazy[f"U_{q}"],f"lazy_{q}_bias":lazy[f"U_{q}"]-variance})
    return {k:str(v) for k,v in out.items()}


def compare_controls(own_path,own_sha,primary_path,primary_sha):
    check_hash(own_path,own_sha)
    check_hash(primary_path,primary_sha)
    want=control_values(json.loads(Path(own_path).read_text()))
    primary=json.loads(Path(primary_path).read_text())
    independent.require(primary == {"passed":True,"values":want}, "exact fixture disagreement")
    return {"passed":True,"independent_sha256":own_sha,"primary_sha256":primary_sha,
            "matching_values":len(want),"values":want}


def sidecar_gate(raw_path,side_path,cell):
    rows,side_sha=independent.contents(side_path,SIDE_HEADER,end=True)
    nroots=1 if cell=="timing" else 16
    roots=list(itertools.product(range(4),range(nroots)))
    independent.require(len(rows)==len(roots)*32,"sidecar count")
    summaries={}
    for index,(chain,root) in enumerate(roots):
        block=rows[32*index:32*(index+1)]
        counts=[]
        errors=[]
        widths=[]
        for col,row in enumerate(block):
            key=(row["cell"],independent.integer(row["chain"]), independent.integer(row["root"]),
                 independent.integer(row["column"]))
            independent.require(key==(cell,chain,root,col),"sidecar order/key")
            mid,left,right,vmf,amb,fail=(independent.integer(row[k]) for k in
                ("middle_attempts","left_attempts","right_attempts","vmf_max","ambiguous","failed"))
            independent.bounded(mid,1,128,"column middle counter")
            independent.bounded(left,1,8,"column left counter")
            independent.bounded(right,1,8,"column right counter")
            independent.bounded(vmf,1,4096,"column vmf maximum")
            independent.require(amb==fail==0,"column failure in complete cell")
            if cell=="haar":
                independent.require((mid,left,right)==(1,1,1),"Haar column counters")
            err=independent.binary_rational(row["field_error"])
            width=independent.binary_rational(row["logZ_width"])
            independent.bounded(err,0,independent.EPSILON,"column field error")
            independent.require(width>=0,"column log width")
            counts.append((mid,left,right,vmf,amb,fail))
            errors.append(err)
            widths.append(width)
        summaries[(chain,root)]=(
            sum(x[0] for x in counts),max(x[0] for x in counts),
            sum(x[1]+x[2] for x in counts),max(max(x[1],x[2]) for x in counts),
            max(x[3] for x in counts),int(any(x[4] for x in counts)),
            int(any(x[5] for x in counts)),max(errors),max(widths),
        )
    raw,_=independent.contents(raw_path,independent.RAW_HEADER,end=True)
    used=set()
    for row in raw:
        key=(independent.integer(row["chain"]),independent.integer(row["root"]))
        independent.require(row["cell"]==cell and key in summaries,"raw sidecar root mismatch")
        summary=tuple(independent.integer(row[k]) for k in independent.COUNTERS)
        summary+=(independent.binary_rational(row["H_field_error_max"]),
                  independent.binary_rational(row["H_logZ_width_max"]))
        independent.require(summary==summaries[key],f"sidecar aggregate mismatch at {key}")
        used.add(key)
    independent.require(used==set(summaries),"unused sidecar roots")
    return {"hcolumns_sha256":side_sha,"column_rows":len(rows),"roots":len(summaries)}


def timing_values(path):
    saved=Path(path).read_text()
    result=[]
    for name in ("outer_seconds","H_seconds","inner_seconds"):
        values=re.findall(r"(?<![\w])"+name+r"=([0-9]+\.[0-9]{9})(?![0-9.])",saved)
        independent.require(len(values)==1,f"timing receipt missing or ambiguous {name}")
        result.append(independent.number(values[0]))
    return result


def read_cell(raw_path,raw_sha,side_path,side_sha,timing_path=None,timing_sha=None):
    check_hash(raw_path,raw_sha)
    check_hash(side_path,side_sha)
    raw,_=independent.contents(raw_path,independent.RAW_HEADER,end=True)
    independent.require(raw and raw[0]["cell"] in ("haar","timing","benchmark"),"cell type")
    cell=raw[0]["cell"]
    side=sidecar_gate(raw_path,side_path,cell)
    independent.require(side["hcolumns_sha256"]==side_sha,"sidecar hash changed")
    if cell=="timing":
        independent.require(timing_path is not None and timing_sha is not None,
                            "timing source receipt required")
        check_hash(timing_path,timing_sha)
        seconds=timing_values(timing_path)
    else:
        independent.require(timing_path is None and timing_sha is None,"unexpected timing receipt")
        seconds=None
    report,diagnostics=independent.physical(cell,raw_path,seconds)
    independent.require(report["raw_sha256"]==raw_sha,"raw hash changed")
    report["hcolumns_sha256"]=side_sha
    diagnostics["sidecar"]=side
    if timing_sha is not None:
        diagnostics["timing_sha256"]=timing_sha
    return report,diagnostics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    ctrl=sub.add_parser("compare-controls")
    for name in ("own","own_sha","primary","primary_sha"):
        ctrl.add_argument(name)
    cell=sub.add_parser("cell")
    cell.add_argument("raw")
    cell.add_argument("raw_sha")
    cell.add_argument("--hcolumns",required=True)
    cell.add_argument("--hcolumns-sha",required=True)
    cell.add_argument("--timing-log")
    cell.add_argument("--timing-log-sha")
    cell.add_argument("--diagnostic-output",type=Path)
    geom=sub.add_parser("geometry")
    for name in ("geometry","geometry_sha","columns","columns_sha"):
        geom.add_argument(name)
    arith=sub.add_parser("arithmetic")
    for name in ("normalizer","normalizer_sha","field","field_sha"):
        arith.add_argument(name)
    syn=sub.add_parser("synthetic")
    syn.add_argument("raw")
    syn.add_argument("raw_sha")
    for cmd in sub.choices.values():
        cmd.add_argument("output",type=Path)
    args=parser.parse_args()
    if args.command=="compare-controls":
        report=compare_controls(args.own,args.own_sha,args.primary,args.primary_sha)
    elif args.command=="cell":
        report,diag=read_cell(args.raw,args.raw_sha,args.hcolumns,args.hcolumns_sha,
                              args.timing_log,args.timing_log_sha)
        if args.diagnostic_output:
            independent.write_report(diag,args.diagnostic_output)
    elif args.command=="geometry":
        check_hash(args.geometry,args.geometry_sha)
        check_hash(args.columns,args.columns_sha)
        report=independent.geometry(args.geometry,args.columns)
        independent.require(report["geometry_sha256"]==args.geometry_sha and
                            report["columns_sha256"]==args.columns_sha,"geometry digest changed")
    elif args.command=="arithmetic":
        check_hash(args.normalizer,args.normalizer_sha)
        check_hash(args.field,args.field_sha)
        report=independent.arithmetic(args.normalizer,args.field)
        independent.require(report["normalizer_sha256"]==args.normalizer_sha and
                            report["field_sha256"]==args.field_sha,"arithmetic digest changed")
    else:
        check_hash(args.raw,args.raw_sha)
        report=independent.synthetic(args.raw)
        independent.require(report["raw_sha256"]==args.raw_sha,"synthetic digest changed")
    independent.write_report(report,args.output)
    return int(report.get("passed") is False or report.get("decision") in ("HAAR_FAIL","TIMING_FAIL"))


if __name__=="__main__":
    raise SystemExit(main())

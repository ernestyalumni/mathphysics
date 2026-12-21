#!/usr/bin/env python3
"""Pure certificate housekeeping: assemble disjoint selected roots, never assert proof."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path


def require(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()


def roots(text):
    out=[]
    for field in text.split(","):
        values=field.split("-")
        require(len(values) in (1,2),"root range")
        start,end=int(values[0]),int(values[-1])
        require(0<=start<=end<12,"root range")
        out.extend(range(start,end+1))
    require(out and len(out)==len(set(out)),"root overlap")
    return set(out)


def read_json(path):
    with path.open(encoding="ascii") as f:
        return json.load(f)


def check_record(record,budget,target,chart,root,manifest):
    require((record["budget"],record["target"],record["chart"],record["root"])
            ==(budget,target,chart,root),"root key")
    tokens=record["tokens"]
    require(isinstance(tokens,list) and tokens,"tree list")
    def visit(i,depth):
        require(i<len(tokens) and depth<=manifest["max_depth"]+1,"tree depth or missing child")
        token=tokens[i]
        if token in ("P","U"):
            return i+1, int(token=="P"), int(token=="U"), 0, depth
        require(isinstance(token,list) and len(token)==3 and
                all(type(x) is int for x in token),"split token")
        g,a,b=token
        require(0<=g<3 and 0<=a<b<=g+1,"split edge")
        i,p,u,s,d1=visit(i+1,depth+1)
        i,p2,u2,s2,d2=visit(i,depth+1)
        return i,p+p2,u+u2,s+s2+1,max(d1,d2)
    end,p,u,split,depth=visit(0,0)
    require(end==len(tokens) and p==record["certified_leaves"]
            and u==record["unresolved_leaves"],"tree counters")
    require(p+split<=record["nodes"]<=min(len(tokens),manifest["max_nodes"])
            and 0<=record["max_depth"]<=min(depth,manifest["max_depth"]),"visit bounds")
    expected="FAIL" if record["witness"] else "UNRESOLVED" if u else "PASS"
    require(record["status"]==expected,"root status")


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("--part",action="append",required=True,
                        help="sealed chart directory followed by = and disjoint root range")
    parser.add_argument("--output-dir",required=True,type=Path)
    args=parser.parse_args()
    config=("fourier_sha256","conversion_sha256","invariant_sha256","epsilon",
            "budgets","targets","chart","max_nodes","max_depth")
    union=set()
    sources={}
    reference=None
    first=None
    baseline_heldout=None
    for item in args.part:
        path_text,selector=item.rsplit("=",1)
        path=Path(path_text)
        selected=roots(selector)
        require(not union.intersection(selected),"duplicate selected roots")
        manifest=read_json(path/"manifest.json")
        require(selected<=set(manifest.get("selected_roots",range(12))),"unselected source root")
        require(sha(path/"invariant.csv")==manifest["invariant_sha256"],"invariant seal")
        heldout_sha=sha(path/"heldout.json")
        heldout=read_json(path/"heldout.json")
        require(heldout["equal_fields"]==6,"held-out gate")
        current={key:manifest[key] for key in config}
        if reference is None:
            reference=current; first=path; baseline_heldout=heldout_sha
        else:
            require(current==reference and heldout_sha==baseline_heldout,"part input/held-out/geometry mismatch")
        for root in selected:
            sources[root]=(path,manifest)
        union.update(selected)
    require(union==set(range(12)),"selected root partition incomplete")
    chart=reference["chart"]
    statuses={}
    files=[]
    for budget in reference["budgets"]:
        statuses[budget]={}
        for target in reference["targets"]:
            states=[]
            for root in range(12):
                path,manifest=sources[root]
                name=f"root-{budget}-{target}-{chart}-{root:02d}.json"
                record=read_json(path/name)
                check_record(record,budget,target,chart,root,manifest)
                require(manifest["complete"] or record["status"] in ("PASS","FAIL"),
                        "unfinished invocation may contribute only completed mathematical root reports")
                states.append(record["status"])
                files.append((path/name,name))
            statuses[budget][target]=( "FAIL" if "FAIL" in states else
                                       "PASS" if all(x=="PASS" for x in states) else "UNRESOLVED")
    args.output_dir.mkdir(exist_ok=False)
    shutil.copyfile(first/"invariant.csv",args.output_dir/"invariant.csv")
    shutil.copyfile(first/"heldout.json",args.output_dir/"heldout.json")
    for source,name in files:
        shutil.copyfile(source,args.output_dir/name)
    merged={**reference,"selected_roots":list(range(12)),"statuses":statuses,"complete":True}
    with (args.output_dir/"manifest.json").open("x",encoding="ascii") as stream:
        json.dump(merged,stream,sort_keys=True,indent=2)
        stream.write("\n")
    print(json.dumps(statuses,sort_keys=True))


if __name__=="__main__":
    main()

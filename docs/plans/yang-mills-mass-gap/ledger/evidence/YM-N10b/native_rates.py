"""Replay native throughput from immutable job arguments and per-process events."""
import csv
import json
import math
from pathlib import Path
import sys

def rate(manifest,root,device):
    with manifest.open() as f:
        assigned=[r for r in csv.DictReader(f,delimiter="\t") if r["device"]==device]
        jobs={r["name"]:r for r in assigned}
        assert len(jobs)==len(assigned) and len({r["seed"] for r in assigned})==len(jobs)
    if not jobs:
        raise ValueError("empty device manifest")
    folder=root/device
    starts,ends={},{}
    for line in (folder/"events.jsonl").read_text().splitlines():
        e=json.loads(line); name=e["chain"];j=jobs[name]
        t=float(e["epoch"])
        if not math.isfinite(t): raise ValueError("bad event epoch")
        if e["action"]=="start":
            if name in starts: raise ValueError("duplicate start")
            args=e["code"]
            assert len(args)==13 and Path(args[0]).name=="twist_node"
            assert args[1:4]==["6","2.3467","012"]
            assert abs(float(args[4])-float(j["z"]))<1e-15
            assert args[5:11]==[j["seed"],j["start"],j["burn"],j["measured"],"1","100"]
            assert Path(args[11]).name==name+".part" and args[12]=="gpu"
            starts[name]=t
        elif e["action"]=="done":
            if name in ends or name not in starts or t<=starts[name]:raise ValueError("unmatched completion")
            ends[name]=t
        else: raise ValueError("unexpected event")
    assert set(starts)==set(ends)==set(jobs)
    begin=json.loads((folder/"start.json").read_text()); end=json.loads((folder/"end.json").read_text())
    t0,t1=min(starts.values()),max(ends.values())
    updates=sum(int(j["burn"])+int(j["measured"]) for j in jobs.values())
    assert begin["epoch"]<=t0<t1<=end["epoch"]
    assert begin["chains"]==end["complete"]==len(jobs) and end["updates"]==updates
    return {"chains":len(jobs),"updates":updates,"first_process_start_epoch":t0,"last_process_done_epoch":t1,
            "seconds":t1-t0,"updates_per_second":updates/(t1-t0)}
def main():
    manifest,root=map(Path,sys.argv[1:3])
    print(json.dumps({d:rate(manifest,root,d) for d in ("desktop","laptop")},indent=2))
if __name__=="__main__":main()

"""Synthetic native-event and partial-panel checks. No Wilson configurations are generated."""
from pathlib import Path
import csv
import io
import json
import subprocess
import sys
import tempfile

program=Path(sys.argv[1]).resolve()
here=Path(__file__).resolve().parent
random=here/"randomization.tsv"
def run(*args):
    return subprocess.check_output([str(x) for x in args],text=True)
with tempfile.TemporaryDirectory() as temp:
    root=Path(temp)
    pilot=root/"pilot.tsv"
    pilot.write_text(run(program,"pilot-jobs",random))
    with pilot.open() as f: rows=list(csv.DictReader(f,delimiter="\t"))
    for device,elapsed in [("desktop",115.),("laptop",230.)]:
        d=root/device;d.mkdir()
        assigned=[j for j in rows if j["device"]==device]
        start=1000.;end=start+elapsed
        with (d/"events.jsonl").open("w") as output:
            for i,j in enumerate(assigned):
                t=start+elapsed*i/len(assigned)
                cmd=["twist_node","6","2.3467","012",j["z"],j["seed"],j["start"],j["burn"],j["measured"],"1","100",j["name"]+".part","gpu"]
                for obj in [{"action":"start","epoch":t,"code":cmd},{"action":"done","epoch":start+elapsed*(i+1)/len(assigned)}]:
                    print(json.dumps(dict(obj,chain=j["name"])),file=output)
        (d/"start.json").write_text(json.dumps({"epoch":start-.2,"chains":50}))
        (d/"end.json").write_text(json.dumps({"epoch":end+.2,"complete":50,"updates":1150000}))
    rates=json.loads(run(sys.executable,here/"native_rates.py",pilot,root))
    assert rates["desktop"]["updates_per_second"]==10000. and rates["laptop"]["updates_per_second"]==5000.
    print("native event and manifest replay: 10000 and 5000 updates/s")
    gate=root/"gate.tsv"
    gate.write_text("decision\tGO\ndesktop_panels\t16\nlengths\t5000,5000,5000,5000,5000,5000,5000,5000\n")
    jobs=list(csv.DictReader(io.StringIO(run(program,"confirm-jobs",random,gate)),delimiter="\t"))
    for job in jobs[:17]:
        dest=root/job["device"]/(job["name"]+".tsv")
        with dest.open("w") as f:
            print(f"# twist_node sides=[12, 12, 12, 6] beta=2.3467 axes=012 z={job['z']} seed={job['seed']} replica={job['start']} burn=3000 meas=5000 overrelax=1 block=100 stack=432",file=f)
            print("block\tplain\tintegrated",file=f)
            for i in range(50):print(i,.02,.02,sep="\t",file=f)
            print("# done seconds=1.0 plaquette=0.6",file=f)
    rows=run(program,"partial-analysis",random,gate,root).splitlines()
    assert "panel_count_0\t16 of 16" in rows and "panel_count_1\t1 of 16" in rows
    assert "complete_panels\t1 of 32" in rows and "decision\tdescriptive_only" in rows
    print("partial-panel fixture: 17 signed chains, one complete panel, descriptive only")

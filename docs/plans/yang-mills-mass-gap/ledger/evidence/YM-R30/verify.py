"""Recheck the smooth Wilson source criterion on the compiled original project."""
import argparse
import re
import subprocess
from pathlib import Path

PIN="3456e5e75cf8d4cd558955a5c7638fba2d68f464"
HERE=Path(__file__).resolve().parent
MODULES=[("YM-R26","ChamberGap"),("YM-R26","BoundaryGap"),
         ("YM-R30","SmearedWords"),("YM-R30","SmearedBand")]


def main(modules=MODULES, description=__doc__):
    parser=argparse.ArgumentParser(description=description)
    parser.add_argument("checkout",type=Path)
    parser.add_argument("--image",default="ym-lean:4.32.0")
    args=parser.parse_args()
    tree=args.checkout.resolve()
    if subprocess.check_output(["git","-C",str(tree),"rev-parse","HEAD"],text=True).strip()!=PIN:
        parser.error("checkout does not match the project pin")
    command=["docker","run","--rm","--pull","never","--network","none","--read-only",
             "--cap-drop","ALL","--security-opt","no-new-privileges","--cpus","1",
             "--memory","4g","--memory-swap","4g","--tmpfs","/tmp:size=128m",
             "--mount",f"type=bind,src={tree},dst=/work,readonly"]
    for peer in sorted({peer for peer,_ in modules}):
        command.extend(["--mount",f"type=bind,src={HERE.parent / peer},dst=/{peer},readonly"])
    script=["set -eu","export LEAN_PATH=/tmp:/work/.lake/build/lib/lean",
            'for pkg in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$pkg"; done']
    expected=set()
    for peer,module in modules:
        source=(HERE.parent/peer/(module+".lean")).read_text()
        names=re.findall(r"^#print axioms (\w+)$",source,re.MULTILINE)
        if not names or expected.intersection(names):
            raise ValueError("missing or duplicate audit declarations")
        expected.update(names)
        script.extend([f"cd /{peer}",f"nice -n 15 lean -j 1 -o /tmp/{module}.olean {module}.lean"])
    command.extend(["--entrypoint","bash",args.image,"-c","\n".join(script)])
    result=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(result.stdout,end="")
    result.check_returncode()
    lines=re.findall(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$",result.stdout,re.MULTILINE)
    if "warning:" in result.stdout or len(lines)!=len(expected) or {n.rsplit(".",1)[-1] for n,_ in lines}!=expected:
        raise ValueError("incomplete or non-clean kernel audit")
    for name,axioms in lines:
        if not set(axioms.split(", ")) <= {"propext","Classical.choice","Quot.sound"}:
            raise ValueError(f"unexpected axiom in {name}")

if __name__=="__main__":
    main()

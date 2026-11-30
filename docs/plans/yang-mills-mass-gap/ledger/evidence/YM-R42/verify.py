"""Replay the finite spectral and thermal identities in the pinned Wilson toolchain."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from runpy import run_path

HERE=Path(__file__).resolve().parent
PIN="3456e5e75cf8d4cd558955a5c7638fba2d68f464"
MODULES=("Portable","TraceWords","Scale","KernelSlab","TopBasis","ActualSlab")


def main(extra=(), description=__doc__):
    modules=list(MODULES)+[name for _,name in extra]
    opts=argparse.ArgumentParser(description=description)
    opts.add_argument("checkout",type=Path)
    opts.add_argument("--image",default="ym-lean:4.32.0")
    args=opts.parse_args()
    tree=args.checkout.resolve()
    if subprocess.check_output(["git","-C",str(tree),"rev-parse","HEAD"],text=True).strip()!=PIN:
        opts.error("unexpected source revision")
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        (root/"Portable.lean").write_text(run_path(str(HERE/"portable.py"))["portable_source"]())
        for mod in MODULES[1:]:
            shutil.copyfile(HERE/(mod+".lean"),root/(mod+".lean"))
        for sibling,mod in extra:
            shutil.copyfile(HERE.parent/sibling/(mod+".lean"),root/(mod+".lean"))
        expected=set()
        shell=["set -eu","cd /audit","export LEAN_PATH=/tmp:/work/.lake/build/lib/lean",
               'for p in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$p"; done']
        for mod in modules:
            names=re.findall(r"^#print axioms (\w+)$",(root/(mod+".lean")).read_text(),re.M)
            if not names or expected.intersection(names):
                raise ValueError("missing or duplicate audit names")
            expected.update(names)
            shell.append(f"nice -n 15 lean -j 1 -o /tmp/{mod}.olean {mod}.lean")
        cmd=["docker","run","--rm","--pull","never","--network","none","--read-only",
             "--cap-drop","ALL","--security-opt","no-new-privileges","--memory","5g","--memory-swap","5g",
             "--cpus","1","--tmpfs","/tmp:size=96m","--mount",f"type=bind,src={tree},dst=/work,readonly",
             "--mount",f"type=bind,src={root},dst=/audit,readonly","--entrypoint","bash",args.image,"-c","\n".join(shell)]
        result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    print(result.stdout,end="")
    result.check_returncode()
    found=re.findall(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$",result.stdout,re.M)
    if "warning:" in result.stdout or len(found)!=len(expected) or {n.rsplit(".",1)[-1] for n,_ in found}!=expected:
        raise ValueError("incomplete or non-clean audit")
    for name,axioms in found:
        if not set(axioms.split(", ")) <= {"propext","Classical.choice","Quot.sound"}:
            raise ValueError(f"unexpected axiom in {name}")


if __name__=="__main__":
    main()

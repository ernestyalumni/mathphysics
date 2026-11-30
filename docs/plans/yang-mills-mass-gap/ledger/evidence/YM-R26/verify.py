"""Recheck the two R26 companions against the existing compiled pinned project."""
import argparse
import re
import subprocess
from pathlib import Path

PIN = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
HERE = Path(__file__).resolve().parent
LINE = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", re.MULTILINE)
CHECK = """
set -eu
export LEAN_PATH=/tmp:/work/.lake/build/lib/lean
for pkg in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$pkg"; done
cd /audit
nice -n 15 lean -j 1 -o /tmp/ChamberGap.olean ChamberGap.lean
exec nice -n 15 lean -j 1 BoundaryGap.lean
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("--image", default="ym-lean:4.32.0")
    args = parser.parse_args()
    tree = args.checkout.resolve()
    if subprocess.check_output(["git", "-C", str(tree), "rev-parse", "HEAD"], text=True).strip() != PIN:
        parser.error("the compiled checkout must be at the recorded project pin")
    expected = {name for name, _ in LINE.findall((HERE/"lean-audit.txt").read_text())}
    if len(expected) != 11:
        raise ValueError("incomplete reference declaration list")
    argv = ["docker", "run", "--rm", "--pull", "never", "--network", "none", "--read-only",
            "--cap-drop", "ALL", "--security-opt", "no-new-privileges", "--memory", "4g",
            "--memory-swap", "4g", "--cpus", "1", "--tmpfs", "/tmp:size=96m",
            "--mount", f"type=bind,src={tree},dst=/work,readonly",
            "--mount", f"type=bind,src={HERE},dst=/audit,readonly",
            "--entrypoint", "bash", args.image, "-c", CHECK]
    run = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(run.stdout, end="")
    run.check_returncode()
    rows = LINE.findall(run.stdout)
    if len(rows) != len(expected) or {name for name,_ in rows} != expected:
        raise ValueError("checked and reference declaration lists differ")
    for name, axioms in rows:
        if not set(axioms.split(", ")) <= ALLOWED:
            raise ValueError(f"unexpected axiom in {name}")


if __name__ == "__main__":
    main()

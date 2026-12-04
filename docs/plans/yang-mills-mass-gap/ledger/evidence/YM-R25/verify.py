"""Audit exact Wilson-family period selection against a compiled pinned checkout."""
import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PIN = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
EXPECTED = {"YangMills.PeriodSelection.dyadic_request", "YangMills.dyadic_period_family",
            "YM.Independent.constructionRunPeriod", "YangMills.jointExistence_regular_periods",
            "YangMills.jointExistence_dyadic_periods"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("--image", default="ym-lean:4.32.0")
    args = parser.parse_args()
    tree = args.checkout.resolve()
    if subprocess.check_output(["git", "-C", str(tree), "rev-parse", "HEAD"], text=True).strip() != PIN:
        parser.error("checkout does not match the project pin")
    status = subprocess.check_output(
        ["git", "-C", str(tree), "status", "--porcelain", "--untracked-files=no"], text=True
    )
    if status.strip():
        parser.error("tracked files of the pinned checkout are modified")
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / "PeriodAudit.lean"
        subprocess.run([sys.executable, str(HERE / "generate.py"), str(tree), str(source)], check=True)
        with source.open("a") as stream:
            stream.write(
                "\n#check @YangMills.jointExistence_regular_periods\n"
                "#check @YangMills.jointExistence_dyadic_periods\n"
            )
        script = """set -eu
export LEAN_PATH=/tmp:/work/.lake/build/lib/lean
for pkg in /work/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$pkg"; done
cd /evidence
nice -n 15 lean -j 1 -o /tmp/PeriodArithmetic.olean PeriodArithmetic.lean
nice -n 15 lean -j 1 -o /tmp/DyadicFamily.olean DyadicFamily.lean
nice -n 15 lean -j 1 /audit/PeriodAudit.lean
"""
        command = ["docker", "run", "--rm", "--pull", "never", "--network", "none", "--read-only",
                   "--cap-drop", "ALL", "--security-opt", "no-new-privileges", "--cpus", "1",
                   "--memory", "9g", "--memory-swap", "9g", "--tmpfs", "/tmp:size=64m"]
        for folder, target in [(tree, "/work"), (HERE, "/evidence"), (tmp, "/audit")]:
            command.extend(["--mount", f"type=bind,src={folder},dst={target},readonly"])
        command.extend(["--entrypoint", "bash", args.image, "-c", script])
        run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(run.stdout, end="")
    run.check_returncode()
    declarations = re.findall(r"^'([^']+)' depends on axioms: \[([^\]]+)\]$", run.stdout, re.M)
    if len(declarations) != len(EXPECTED) or {n for n, _ in declarations} != EXPECTED or "warning:" in run.stdout:
        raise ValueError("incomplete or non-clean audit")
    for name in ("jointExistence_regular_periods", "jointExistence_dyadic_periods"):
        if not re.search(rf"^@?YangMills\.{name}\b", run.stdout, re.M):
            raise ValueError(f"missing public statement for {name}")
    for name, axioms in declarations:
        if not set(axioms.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}:
            raise ValueError(f"unexpected axiom in {name}")


if __name__ == "__main__":
    main()

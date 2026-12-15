"""Compare devices, then require the independent reader to reject four faults."""
from pathlib import Path
import subprocess
import sys
import tempfile

folder = Path(sys.argv[1])
reader = Path(__file__).with_name("independent.py")
A, B = folder/"desktop", folder/"laptop"
for stem in "electric supports faces dropped seam vertex".split():
    filename = stem+".txt"
    if (A/filename).read_bytes() != (B/filename).read_bytes():
        raise ValueError("device mismatch in "+filename)


def run(electric, faces, expect):
    p = subprocess.run([sys.executable, "-I", "-B", str(reader),
                        str(electric), str(A/"supports.txt"), str(faces)],
                       capture_output=True, text=True)
    if p.returncode != expect or (expect and not p.stderr.startswith("REJECT: ")):
        raise ValueError((p.stdout, p.stderr))
    print(p.stdout or p.stderr, end="")


run(A/"electric.txt", A/"faces.txt", 0)
for fault in ("dropped", "seam", "vertex"):
    print(fault, end=" ")
    run(A/(fault+".txt"), A/"faces.txt", 1)
with tempfile.NamedTemporaryFile(mode="w", dir=folder) as f:
    # Keep the number of preimages but shift one entry by two in face count.
    lines = (A/"faces.txt").read_text().splitlines()
    row = list(map(int, lines[0].split()))
    row[5] -= 1
    row[7] += 1
    lines[0] = " ".join(map(str, row))
    f.write("\n".join(lines)+"\n")
    f.flush()
    print("boundary", end=" ")
    run(A/"electric.txt", f.name, 1)

"""Replay both readers and require agreement on the grid and rejection of three faults."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
src, dst = map(Path, sys.argv[1:])
data = [src/q for q in ("ell3.jsonl", "ell4.jsonl", "repeat.jsonl")]
data += [dst/q for q in ("hot.csv", "gaps.csv")]


def call(reader, path, ok):
    p = subprocess.run([sys.executable, "-I", "-B", str(ROOT/(reader+".py")), path, *data[1:]],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if (ok and p.returncode != 0) or (not ok and p.returncode != 1):
        raise ValueError((reader, p.returncode, p.stderr[-1600:]))
    if not ok:
        print(reader, p.stderr.splitlines()[-1])
    else:
        (src/(reader+".log")).write_text(p.stderr)
        (src/(reader+".txt")).write_text(p.stdout)


for reader in ["reduce", "independent"]:
    call(reader, data[0], True)
with open(src/"reduce.txt") as f:
    first = {tuple(map(float, row[:5])): tuple(map(float, row[5:11]))
             for row in list(csv.reader(f))[1:]}
second = {}
for line in (src/"independent.txt").read_text().splitlines():
    v = tuple(map(float, line.split()))
    if len(v) != 11 or v[:5] in second:
        raise ValueError("second file")
    second[v[:5]] = v[5:]
if first.keys() != second.keys() or len(first) != 432:
    raise ValueError("grid")
errors = [max(abs(first[k][i]-second[k][i]) for k in first) for i in range(6)]
if not all(0 <= e <= 1.e-10 for e in errors):
    raise ValueError(errors)
print(len(first), "matched, maximum absolute errors", errors)
lines = data[0].read_text().splitlines()
for fault in ("missing", "multiplicity", "scale"):
    test = lines.copy()
    r = json.loads(test[1])
    if r["L"] != 4:
        raise ValueError("fixture ordering")
    if fault == "missing":
        test.pop(1)
    else:
        if fault == "multiplicity":
            r["blocks"][-1][0] += 1
        else:
            r["log_scale"] += 10.
        test[1] = json.dumps(r)
    print("fault", fault)
    with tempfile.NamedTemporaryFile(mode="w", dir=src) as g:
        g.write("\n".join(test)+"\n")
        g.flush()
        for reader in ["reduce", "independent"]:
            call(reader, g.name, False)

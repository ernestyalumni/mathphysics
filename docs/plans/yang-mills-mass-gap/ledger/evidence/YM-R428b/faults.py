"""Produce registered adversarial files in a separate output directory."""
import csv,sys
from pathlib import Path
rows=list(csv.reader(open(sys.argv[1])))
out=Path(sys.argv[2])
with (out/"missing.csv").open("x") as f:
    csv.writer(f).writerows(rows[:-1])
for row in rows[1:]:
    if row[:4]==["1","10","4","2"]:
        a=int(row[5])
        assert a%100==0
        row[5]=str(a*101//100)
        break
else:
    raise ValueError("target absent")
with (out/"changed.csv").open("x") as f:
    csv.writer(f).writerows(rows)

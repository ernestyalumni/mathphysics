"""Check every unscaled modular moment and each signed CRT result against exact CPU values."""
import csv
import json
import sys
from fractions import Fraction as F
from pathlib import Path

ORDER=("M","Z","U","V","U0","V0")


def main(preflight_path, exact_path, output_path):
    preflight=json.loads(preflight_path.read_text())
    exact=json.loads(exact_path.read_text())
    reference={name:F(value) for name,value in exact["moments"].items()}
    D=int(preflight["scalar_lcm_clearing"])
    B=int(preflight["scaled_component_bound"])
    assert all((D*x).denominator==1 and abs(D*x)<=B for x in reference.values())
    primes=preflight["primes"]
    with (output_path/"residues.csv").open() as f:
        rows=list(csv.DictReader(f))
    expected=[(p,name) for p in primes for name in ORDER]
    assert len(rows)==len(expected)
    for row,(p,name) in zip(rows,expected):
        value=reference[name]
        residue=(value.numerator*pow(value.denominator,-1,p))%p
        assert int(row["p"])==p and row["moment"]==name and int(row["status"])==0
        assert int(row["re"])==residue and int(row["im"])==0
    with (output_path/"moments.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert [row["moment"] for row in rows]==list(ORDER)
    for row in rows:
        assert F(int(row["re_num"]),int(row["re_den"]))==reference[row["moment"]]
        assert F(int(row["im_num"]),int(row["im_den"]))==0
    print(f"{len(expected)} exact prime/moment residues and six signed CRT moments agree.")


if __name__=="__main__":
    main(*(Path(p) for p in sys.argv[1:]))

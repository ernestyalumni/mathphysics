#!/usr/bin/env python3
"""Exercise N29's frozen indexed runner with wholly artificial scalar inputs."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

PRIMES = (1000000007,1000000009,0)
REPRESENTATIVES = ("plane0","plane1","side0-0")
FACES = ("plane0","plane1","plane2",*(f"side{x}-{i}" for x in range(2) for i in range(4)))


def encode(value, prime):
    value = Fraction(value)
    if prime:
        return value.numerator*pow(value.denominator,-1,prime)%prime
    return float(value)


def scalar_input(value, prime):
    header = f"MOD {prime} 2" if prime else "REAL 0 2"
    rows = [header]
    for _ in range(2):
        rows.extend(("1 1 1 1","1 1 1 1"))
    for plane in range(3):
        rows.append("1 1 1 1")
        for vertex in range(4):
            number = encode(value,prime) if plane == vertex == 0 else 1
            rows.append("1 "+str(number))
    return "\n".join(rows)+"\n"


def append_case(folder, rows, reference, cap, p, prime, face, lag, value,
                structural=False, reference_value=None):
    name = f"j{cap}-p{p}-{prime}-{face}-k{lag}"
    row = {
        "name":name,"nx":2,"cap":cap,"period":p,"lag":lag,
        "face":face,"weight":"unit","prime":prime,
    }
    if structural:
        row["zero_by_empty_transition"] = True
    else:
        row["file"] = name+".txt"
        (folder/row["file"]).write_text(scalar_input(value,prime))
    rows.append(row)
    reference.append({"name":name,"value":encode(value if reference_value is None
                                                     else reference_value,prime)})


def j0(folder, rows, reference, primes):
    for prime in primes:
        for p in (1,2):
            append_case(folder,rows,reference,0,p,prime,None,0,1)
            for face in REPRESENTATIVES:
                append_case(folder,rows,reference,0,p,prime,face,0,Fraction(1,4))
                if p == 2:
                    append_case(folder,rows,reference,0,p,prime,face,1,0,structural=True)


def j1(folder, rows, reference, primes, fault=None):
    for prime in primes:
        append_case(folder,rows,reference,1,2,prime,None,0,868)
        for face in FACES:
            orbit = 0 if face in ("plane0","plane2") else (1 if face == "plane1" else 2)
            for lag in (0,1):
                if fault == "missing-face" and face == "plane2" and lag == 1:
                    continue
                values = ((Fraction(1,2),Fraction(3,4),Fraction(1)),
                          (Fraction(1,8),Fraction(1,4),Fraction(3,8)))
                value = values[lag][orbit]
                if fault == "bad-orbit" and face == "plane2" and lag == 1:
                    value = Fraction(1,2)
                append_case(folder,rows,reference,1,2,prime,face,lag,value)


def launch(args, name, build):
    folder = args.scratch/name
    folder.mkdir(parents=True,exist_ok=True)
    rows, reference = [],[]
    build(folder,rows,reference)
    index = folder/"index.json"
    ref = folder/"reference.json"
    result = folder/"result.json"
    index.write_text(json.dumps(rows))
    ref.write_text(json.dumps(reference))
    child = subprocess.run(
        [sys.executable,str(args.runner.resolve()),"--index",str(index),
         "--reference",str(ref),"--cpu",str(args.cpu.resolve()),"--output",str(result)],
        text=True,capture_output=True,check=False,timeout=60,
    )
    if not result.exists():
        raise ValueError("runner did not leave a result: "+child.stderr)
    return child.returncode,json.loads(result.read_text())


def positive(folder, rows, reference):
    j0(folder,rows,reference,PRIMES)
    j1(folder,rows,reference,PRIMES)


def mismatched_reference(folder, rows, reference):
    append_case(folder,rows,reference,0,1,0,None,0,1,reference_value=2)


def verify(report, expected_status, substring=None):
    if report["status"] != expected_status:
        raise ValueError("unexpected runner status "+str(report["status"]))
    if substring is not None:
        description = report.get("error",report.get("failure",{}).get("error",""))
        if substring not in description:
            raise ValueError("wrong negative-control failure: "+description)


def main(args):
    rc, good = launch(args,"positive",positive)
    verify(good,"COMPLETED")
    if rc or good["completed_cases"] != 102 or good["structural_zeros"] != 9:
        raise ValueError("positive fixture case counts differ")
    if any(r["receipts"] for r in good["results"] if r["status"]=="STRUCTURAL_ZERO"):
        raise ValueError("runner executed a structural-zero file")
    responses = good["responses"]
    if len(responses) != 9:
        raise ValueError("wrong number of synthetic response groups")
    for row in responses:
        expected = Fraction(11*row["period"],4) if row["cap"] == 0 else Fraction(53,2)
        if row["R"] != encode(expected,row["prime"]):
            raise ValueError("incorrect synthetic response sum")
    full = [r for r in good["face_symmetry"] if r["cap"]==1 and r["full_orbit"]]
    if len(full) != 18:
        raise ValueError("missing full face-orbit receipts")
    if len(good["purity_derivative"]) != 3 or any(r["value"]!=0 for r in good["purity_derivative"]):
        raise ValueError("incorrect J0 purity derivative")
    failure_cases = (
        ("bad-orbit",lambda f,r,q:j1(f,r,q,(0,),fault="bad-orbit"),
         "FAILED_COMBINED_GATE","face orbit mismatch"),
        ("missing-face",lambda f,r,q:j1(f,r,q,(0,),fault="missing-face"),
         "FAILED_COMBINED_GATE","misses full face-orbit control"),
        ("reference-mismatch",mismatched_reference,
         "FAILED_CASE","supplied reference contraction mismatch"),
    )
    negative = []
    for name,build,status,message in failure_cases:
        rc, report = launch(args,name,build)
        verify(report,status,message)
        if not rc:
            raise ValueError("negative control returned success")
        negative.append({"case":name,"status":report["status"],
                         "completed_cases":report["completed_cases"],
                         "error":report.get("error",report.get("failure",{}).get("error"))})
    return {
        "status":"PASS","positive_completed":good["completed_cases"],
        "positive_executed":good["completed_cases"]-good["structural_zeros"],
        "structural_zeros":good["structural_zeros"],
        "full_orbit_records":len(full),"responses":responses,
        "purity_derivative":good["purity_derivative"],"negative":negative,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runner",type=Path,required=True)
    parser.add_argument("--cpu",type=Path,required=True)
    parser.add_argument("--scratch",type=Path,required=True)
    args = parser.parse_args()
    print(json.dumps(main(args),indent=2,allow_nan=False))

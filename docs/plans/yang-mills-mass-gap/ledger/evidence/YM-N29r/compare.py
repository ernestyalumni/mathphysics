#!/usr/bin/env python3
"""Compare frozen normalized-CG records to the separate rational source."""
import argparse
import importlib.util
import json
import math
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oracle",type=Path,required=True)
    p.add_argument("--poly-source",type=Path,required=True)
    a=p.parse_args()
    spec=importlib.util.spec_from_file_location("vertex_tables",a.poly_source)
    poly=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(poly)
    seen=set()
    maximum=maximum_relative=complement=0.0
    for line in a.oracle.read_text().splitlines():
        row=json.loads(line)
        assert set(row)=={"labels","outputs","hs","complement"}
        labels=tuple(row["labels"])
        outputs=tuple(row["outputs"])
        key=(labels,outputs)
        assert key not in seen
        seen.add(key)
        assert len(labels)==len(outputs)==4 and all(0<=x<=3 for x in labels)
        assert outputs[2:]==labels[2:]
        assert all(abs(outputs[i]-labels[i])==1 and outputs[i]>=0 for i in (0,1))
        expected=float(poly.marked_hs(tuple(zip(labels,outputs))))
        actual=row["hs"]
        assert math.isfinite(actual) and actual>=0
        error=abs(actual-expected)
        maximum=max(maximum,error)
        if expected:
            maximum_relative=max(maximum_relative,error/expected)
            assert error<=1e-11*expected,(key,expected,actual)
        else:
            assert error<=1e-12,(key,expected,actual)
        complement=max(complement,row["complement"])
    assert len(seen)==784
    assert complement<=1e-12
    print("records",len(seen),"passed")
    print("maximum absolute error",format(maximum,".17g"))
    print("maximum relative error",format(maximum_relative,".17g"))
    print("maximum invariant projection residual",format(complement,".17g"))


if __name__=="__main__":
    main()

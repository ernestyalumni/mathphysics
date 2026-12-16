"""Compare the exact R534 residual numerators."""

import json
from pathlib import Path
import sys


def compare(first, second):
    a = [json.loads(line) for line in Path(first).read_text(encoding="utf-8").splitlines()]
    b = [json.loads(line) for line in Path(second).read_text(encoding="utf-8").splitlines()]
    if len(a) != 2 or len(b) != 2:
        raise ArithmeticError("expected two materialized radii")
    keys = ("receipt", "dim", "bits", "numerators", "rational", "stop_go")
    for first, second in zip(a, b):
        if any(first[key] != second[key] for key in keys):
            raise ArithmeticError(f"independent residual disagreement in {first['receipt']}")
        print(json.dumps(first, sort_keys=True))
    print("matched gate records 2/2, all exact numerators")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare_residual.py PRIMARY INDEPENDENT")
    compare(sys.argv[1], sys.argv[2])

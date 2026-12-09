"""Compare every rounded control and two-plaquette entry in the two runs."""
from fractions import Fraction
from pathlib import Path
import re
import sys


def verify(independent, replay):
    rows = {}
    for line in independent.splitlines():
        kind, *parts = line.split()
        if kind in ("theta", "cycle"):
            key = Fraction(parts.pop(0)) if kind == "theta" else kind
            assert key not in rows
            rows[key] = dict(item.split("=") for item in parts)
    assert set(rows) == {"cycle", *(Fraction(k) for k in ("1/2", "1", "2", "3", "4", "6", "8", "12"))}

    before, theta = replay.split("== theta graph:")
    theta, _ = theta.split("== gauss:")
    chunks = re.split(r"   kappa = (\S+) \(dmax \d+\)\n", theta)[1:]
    assert len(chunks) == 16
    values = re.compile(r"(\d+\.\d{12}) \(\+-")
    cycle = rows["cycle"]
    assert values.findall(before) == [cycle[k] for k in ("C0", "C", "Z/Z0")]
    assert cycle["C"] == cycle["Ch"]
    names = "C0 m0 Zc/Z0 Cc Cc/C0 Zd/Z0 x y m mp x/C0 y/C0 m/m0".split()
    checked = set()
    for coupling, report in zip(chunks[::2], chunks[1::2]):
        key = Fraction(coupling)
        assert key not in checked
        checked.add(key)
        row = rows[key]
        assert values.findall(report) == [row[k] for k in names], coupling
    assert checked == set(rows) - {"cycle"}
    assert "ladder free=78/11 axes=265/124,265/124,26/15 field=5587/930 gain=11083/20460/kappa" in independent.splitlines()
    ladder_row = next(line for line in replay.splitlines() if "ladder 2 x 5," in line)
    assert "free 3 R_eff = 78/11 =" in ladder_row and "rho_(1,i,j,k) = (5587/930," in ladder_row
    print("107 rounded control and two-plaquette values agree. Ladder coefficients agree.")


if __name__ == "__main__":
    verify(*(Path(name).read_text() for name in sys.argv[1:]))

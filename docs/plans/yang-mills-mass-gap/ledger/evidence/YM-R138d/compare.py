"""Read only the frozen calibration records and implementation. No recomputation."""
from hashlib import sha256
from pathlib import Path
import re


def verify(path, key):
    data = path.read_bytes()
    if sha256(data).hexdigest() != key:
        raise ValueError(path.name)
    return data.decode("utf-8").splitlines()


here = Path(__file__).resolve().parent
author = verify(here.parent / "YM-R138b" / "diagonal.txt",
                "c6b33006e1c6fcb095bb7d170f7d5e4314bbf63ed0d71a6219e3e4a09863cddb")
report = verify(here / "third.txt",
                "346b9647230165237a820125f0e487c9e9670f39af414079f5d0f42d34d174ef")
verify(here / "third.py", "0b4530ef853938762fa0da68f94afa7933ca24706512ab90d4b3b65a85b2e5f0")
entries = [row for row in report if row.startswith("ENCL design-")]
if len(author) != 13 or len(entries) != 11 or report[-1] != "ALL 91 CHECKS PASSED":
    raise ValueError("incomplete report")
for index, line in enumerate(entries, 1):
    claim = re.fullmatch(r"ENCL design-(\d+): \[(\d+), (\d+)\] x 1e-16", line)
    if not claim or int(claim[1]) != index:
        raise ValueError("design index")
    i, j = int(claim[2]), int(claim[3])
    earlier = re.findall(r"\[(\d+), (\d+)\]", author[index])
    if len(earlier) != 2:
        raise ValueError("author margin")
    for lower, upper in earlier:
        if not 0 < int(lower) * 10**7 <= i <= j <= int(upper) * 10**7:
            raise ValueError(index)
print("PASS 11 positive margins contained in both author enclosures")

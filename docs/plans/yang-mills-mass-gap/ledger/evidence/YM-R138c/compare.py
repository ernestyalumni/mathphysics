"""Compare frozen records only. No imports of the numerical programs."""
from hashlib import sha256
from pathlib import Path
import re


def read(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(path.name)
    return raw.decode("utf-8").splitlines()


def intervals(line):
    return [(int(a), int(b)) for a, b in re.findall(r"\[(-?\d+), (-?\d+)\]", line)]


folder = Path(__file__).resolve().parent
original = read(folder.parent / "YM-R138" / "constants.txt",
                "1cd55df9d4f415c8ef354221e3232ebe50727a982858a97eb7d0306b5b8b43fe")
third = read(folder / "third.txt",
             "1076735ef70e76d291125cd5e6ba896320f6730a0fb94230fdfa4c52e7d3a1b9")
read(folder / "third.py", "7ff79016b7a64aad1643a136b73148ba45c2e822db8efe091ac144daf1278597")
if len(original) != 13 or len(third) != 14 or third[-1] != "PASS":
    raise ValueError("incomplete report")
for index in range(1, 12):
    old = intervals(original[index])
    [(lo, hi)] = intervals(third[index])
    if len(old) != 2 or not third[index].startswith(f"G{index} "):
        raise ValueError(index)
    for a, b in old:
        if not (0 < a * 10**9 <= lo <= hi <= b * 10**9):
            raise ValueError((index, a, b, lo, hi))
print("PASS all 11 new enclosures lie inside both earlier enclosures")

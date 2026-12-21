"""Independent known-integer and congruence checks for the narrow adapter."""
from itertools import permutations
from math import prod
from pathlib import Path
import runpy

folder = Path(__file__).resolve().parent
src = folder / "centered.py"
assert src.read_bytes().splitlines(keepends=True)[4:27] == (
    folder.parent / "qwen_core.py").read_bytes().splitlines(keepends=True)[:23]
crt = runpy.run_path(str(src))["centered_crt"]



def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError(("expected ValueError", fn.__name__, args))


def check_crt():
    count = 0
    for moduli in ([2], [5], [4, 9, 5], [7, 11, 13], [15, 8, 7]):
        period = 1
        for m in moduli:
            period *= m
        for x in range(-(period // 2), (period + 1) // 2):
            res = [x % m + (3 if i % 2 else -4) * m for i, m in enumerate(moduli)]
            a, b = res[:], moduli[:]
            got = crt(a, b)
            assert type(got) is int and got == x and a == res and b == moduli, (x, moduli, got)
            count += 1
    for x in (2**90 + 123, -(2**90 + 123)):
        mods = [2**64, 3**40, 5**20]
        assert crt([x % m for m in mods], mods) == x
        count += 1
    bad = [([], []), ([2], [2,3]), ([1,2], [2]), ([1], [1]), ([1], [0]),
           ([0], [-3]), ([2,2], [6,9]), ([0,1,2], [5,8,15])]
    for args in bad:
        reject(crt, *args)
    print("CRT", count, "positive/zero/negative representatives and", len(bad), "rejections")


if not __debug__:
    raise RuntimeError("checks require enabled assertions")
check_crt()
count = 0
for triple in ((8, 9, 25), (3, 5, 7), (2**65, 3**41, 5**19)):
    for order in permutations(triple):
        m = prod(order)
        for x in (0, 1, -1, m//2, -(m//2), (m//2)+1, -(m//2)-1, 3*m+2, -7*m-2):
            values = [x % mod for mod in order]
            actual = crt(values, list(order))
            assert type(actual) is int and -m <= 2*actual < m
            assert all(actual % mod == residue for mod, residue in zip(order, values))
            count += 1
print("additional uniqueness checks", count)
print("PASS")

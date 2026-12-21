"""Independent small checks using known integers and rational dot products."""
from fractions import Fraction
from pathlib import Path
import runpy

core = runpy.run_path(str(Path(__file__).with_name("qwen_core.py")))
crt, product = core["signed_crt"], core["sparse_product"]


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


def oracle(a, b, p):
    # Enumerate all contributing pairs as exact rationals, then search the tiny field.
    values = {}
    for i, j, x, y in a:
        for k, l, z, t in b:
            if j == k:
                pos = (i, l)
                values[pos] = values.get(pos, Fraction()) + Fraction(x, y) * Fraction(z, t)
    out = {}
    for pos, value in values.items():
        r = next(r for r in range(p) if (value.denominator*r - value.numerator) % p == 0)
        if r:
            out[pos] = r
    return out


def check_product():
    cases = [
        ([], [], 7), ([], [(1, 2, 3, 4)], 5),
        ([(4, 6, -3, 2)], [(6, 5, 2, -7)], 11),
        ([(0, 1, 1, 2), (0, 2, 3, 4)], [(1, 0, 3, 2), (2, 0, -1, 1)], 17),
        ([(3, 4, 2, 3), (3, 4, -2, 3)], [(4, 0, 2, 1)], 5),
        ([(0, 1, 3, 1)], [(1, 2, 1, 1), (1, 2, 4, 1)], 5),
        ([(10**9, 5, 1, 3)], [(5, 10**9, -3, 1)], 2),
        ([(3, 9, 2**100+1, -3), (3, 9, 1, 4), (7, 9, 1, -1), (3, 8, 7, 5)],
         [(9, 3, -3, 5), (9, 3, 2, 7), (9, 1, 1, 3), (8, 3, 3, 4), (4, 2, 9, 1)], 101),
    ]
    for a, b, p in cases:
        expected = oracle(a, b, p)
        for x, y in ((a[:], b[:]), (a[::-1], b[::-1])):
            before = (x[:], y[:])
            got = product(x, y, p)
            assert type(got) is dict and got == expected, (x, y, p, got, expected)
            assert all(type(r) is int and 0 < r < p for r in got.values())
            assert before == (x, y)
    for d in (0, -10, 5):
        reject(product, [(0, 0, 0, d)], [], 5)
        reject(product, [], [(0, 1, 2, d)], 5)
    print("product", 2*len(cases), "ordered cases and 6 rejections")


if not __debug__:
    raise RuntimeError("checks require enabled assertions")
failures = []
for check in (check_crt, check_product):
    try:
        check()
    except Exception as exc:
        failures.append((check.__name__, repr(exc)))
if failures:
    raise AssertionError(failures)
print("PASS")

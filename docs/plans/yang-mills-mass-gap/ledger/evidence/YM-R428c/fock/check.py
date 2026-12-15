"""Reconcile exact level counts and floating angular diagnostics."""
from decimal import Decimal
from pathlib import Path

assert Path('levels.txt').read_bytes() == Path('other-levels.txt').read_bytes()
primary = Path('intervals.txt').read_text().splitlines()
other = Path('angular.txt').read_text().splitlines()
assert len(primary) == len(other)+1 == 45
print(primary[0])
worst = Decimal(0)
for first, second in zip(primary[1:], other):
    a, b = first.split(), second.split()
    if a[0] == 'unfilled':
        assert a == b
        print(*a)
        continue
    i = 3 if a[0] == 'retained' else 2
    assert a[:i] == b[:i]
    lo, hi = map(Decimal, a[i:i+2])
    check = Decimal(b[i])
    diff = max(abs(lo-check), abs(hi-check))
    assert diff < Decimal('1e-9')
    worst = max(worst, diff)
    print(*a[:i], f'{lo:.12g}', *a[i+2:])
print('maximum absolute discrepancy at either endpoint', f'{worst:.6g}')

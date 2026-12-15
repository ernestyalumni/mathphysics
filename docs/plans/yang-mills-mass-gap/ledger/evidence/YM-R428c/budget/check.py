"""L6g. Compare independent thresholds and exact integers to all CUDA channels."""
from collections import Counter
from decimal import Decimal, localcontext
from functools import lru_cache
import math
from pathlib import Path
import struct


def size(j):
    return sum(k*k for k in range(1, j+2))


def score(entry):
    q,b,m,d,k = entry[:5]
    count = entry[-2]+entry[-1]
    return m,count,d,k


def best(old, new):
    if old is None:
        return new
    m, a, d, k = score(old)
    n, b, e, t = score(new)
    return old if (a**n,m,d,k) <= (b**m,n,e,t) else new


def describe(entry):
    q, b, m, d, k, j, cap, k0, k1, power = entry[:10]
    total = sum(entry[-2:])
    with localcontext() as ctx:
        ctx.prec = 32
        rate = Decimal(total)**(Decimal(1)/m)
        factor = Decimal(size(j))/rate
    band = next((s for s in (32,64,96) if total < s**m), 0)
    return (q,b,m,d,k,j,cap,size(j),f'{rate:.9f}',f'{factor:.8f}',band)


@lru_cache(None)
def prime(p):
    if p < 2 or p%2 == 0:
        return False
    return all(p % n != 0 for n in range(3, math.isqrt(p)+1, 2))


def parse(line):
    t = line.split()
    return (int(t[0]), t[1], *map(int,t[2:]))


def reconcile():
    table = {}
    for row in Path('other.txt').read_text().splitlines():
        e = parse(row)
        assert e[:5] not in table
        table[e[:5]] = e
    specs = list(map(parse, Path('schedule.txt').read_text().splitlines()))
    assert len(specs) == len(table)
    a = Path('desktop.bin').read_bytes()
    assert a == Path('laptop.bin').read_bytes()
    raw = Path('input.bin').read_bytes()
    magic, ng, nl = struct.unpack_from('<8sII',raw)
    assert magic == b'R428BUD1' and ng == len(specs)
    offset = 16+ng*776
    assert len(raw) == offset+8*nl and len(a) == 8*nl
    products = [1]*ng
    for j in range(nl):
        i, p = struct.unpack_from('<II',raw,offset+8*j)
        ae, ao = struct.unpack_from('<II',a,8*j)
        assert prime(p) and math.gcd(products[i],p) == 1
        products[i] *= p
        ev, od = table[specs[i][:5]][-2:]
        assert ae == ev % p and ao == od % p
    print('groups', ng, 'prime channels', nl, 'even/odd parity counts', 2*ng)
    matched = []
    for i, query in enumerate(specs):
        e = table.pop(query[:5])
        assert e[:-2] == query
        q, b, m, d, k, ref, cap = query[:7]
        ev, od = e[-2:]
        bound = size(cap)**m
        assert 0 <= od and 1 <= ev and od+ev <= bound < products[i]
        assert len(query) == 11+cap
        if q == 0:
            r = sum((-1)**n*(n+1)**2 for n in range(cap+1))
            assert (ev, od) == ((bound+r**m)//2, (bound-r**m)//2)
            # Three deliberately bad counts using the untruncated product.
            assert (cap+1)**m != ev+od
            assert sum(range(1,cap+2))**m != ev+od
            assert sum((n+1)**2 for n in range(0,cap+1,2))**m != ev+od
        else:
            matched.append(e)
    assert not table
    return matched


def report(entries):
    grid = {}
    best_md, best_d, global_best = {}, {}, {}
    for e in entries:
        q, b, m, d, k = e[:5]
        grid[q,b,m,d,k] = e[-2:]
        for dst, key in ((best_md,(q,b,m,d)),(best_d,(q,b,d)),(global_best,(q,b))):
            dst[key] = best(dst.get(key), e)
    assert len(global_best) == 18 and len(best_d) == 3*18
    for (q,b,m,d,k), counts in grid.items():
        loose = grid[q,b,m,32,k]
        assert counts[0] <= loose[0] and counts[1] <= loose[1]
    legend = 'q beta m D k J0 J1 rectangular effective improvement first-strict-threshold-or-0'
    for path, selected in [('per-block.txt',best_md),('per-dim.txt',best_d)]:
        with open(path,'w') as f:
            print(legend, file=f)
            for e in selected.values():
                print(*describe(e), file=f)
    with open('optima.txt','w') as f:
        print('q beta m D k J0 J1 capGrid0 capGrid1 charge even odd',file=f)
        for e in global_best.values():
            print(*e[:10],*e[-2:],file=f)
    print(legend)
    for e in global_best.values():
        print(*describe(e))
    row = best_d[6,'2.3898',96]
    m,total,d,k = score(row)
    print('comparison at D=96', *describe(row))
    print('factor at least two', (2**m)*total <= size(row[5])**m)
    print('stretch below 96',total < 96**m)
    for b in ('1','16'):
        m,t,d,k = score(global_best[16,b])
        print('q=16 beta',b,'strictly below 96',t<96**m,'strictly above 96',t>96**m)
    for q,b in ((4,'2.04'),(6,'2.27'),(8,'2.37'),(16,'2.60'),(32,'3'),(64,'4')):
        e = global_best[q,b]
        m,t,_,_ = score(e)
        print('R22 strictly improved',q,b,t<size(e[5])**m)
    print('optimizing dimensions',sorted(Counter(e[3] for e in global_best.values()).items()))


if __name__ == '__main__':
    report(reconcile())

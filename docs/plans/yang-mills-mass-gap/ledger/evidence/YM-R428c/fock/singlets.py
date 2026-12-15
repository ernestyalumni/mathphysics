"""L5c. Ordered singlets, integer root separation and the R83 positive trace."""
import importlib.util
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

source = Path(__file__).resolve().parents[2] / 'YM-R83' / 'gaussian_gluing.py'
spec = importlib.util.spec_from_file_location('gluing', source)
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)
g.ORDER = 384

W = 10**40
CAP = 8*W
RANKS = (1, 7, 32, 64, 96, 256, 1024, 4096)


@lru_cache(None)
def bounds(key):
    lo = hi = 0
    for d, c in key:
        root = math.isqrt(d * W**2)
        lo += c*root
        hi += c*(root + (root*root < d*W**2))
    assert lo > CAP or hi <= CAP
    return lo, hi


def modes(limit):
    result = Counter()
    for x, y, z in product(range(limit+1), repeat=3):
        multiplicity = 2 - (x == 0) - (y == 0) - (z == 0)
        if multiplicity > 0:
            result[x*x+y*y+z*z] += multiplicity
    return result


def grouped_levels():
    # A shell contains r positive, r zero and r negative weight oscillators.
    states = {(): {0: 1}}
    for s, r in sorted(modes(8).items(), reverse=True):
        if s > 64:
            continue
        a = max(n for n in range(1, 9) if s % (n*n) == 0)
        d = s//(a*a)
        old = list(states.items())
        states = {e: pol.copy() for e, pol in old}
        for n in range(1, math.isqrt(64//s)+1):
            angular = Counter()
            for pos in range(n+1):
                for neg in range(n-pos+1):
                    zer = n-pos-neg
                    angular[pos-neg] += math.prod(math.comb(r+k-1, k)
                                                   for k in (pos, zer, neg))
            assert sum(angular.values()) == math.comb(3*r+n-1, n)
            for key, pol in old:
                factors = dict(key)
                factors[d] = factors.get(d, 0) + n*a
                e = tuple(sorted(factors.items()))
                if bounds(e)[0] > CAP:
                    continue
                target = states.setdefault(e, {})
                for j, c in pol.items():
                    for k, b in angular.items():
                        target[j+k] = target.get(j+k, 0) + c*b
    assert states[((2, 1),)][0] == states[((2, 1),)][1] == 3
    out = []
    end = -1
    for key, pol in sorted(states.items(), key=lambda entry: bounds(entry[0])):
        lo, hi = bounds(key)
        assert lo > end
        end = hi
        assert all(pol[-j] == c for j, c in pol.items())
        multiplicity = pol.get(0, 0)-pol.get(1, 0)
        assert multiplicity >= 0
        if multiplicity:
            out.append((key, multiplicity))
    assert out[:2] == [((), 1), (((2, 2),), 6)]
    return out


def tail(cutoff, h):
    # max(k)=j has <= 6(j+1)^2 copies. Bound log of the all-color product.
    x = (g.ZERO-g.PI.times(h).over(4)).transcend('exp')
    j = cutoff+1
    inv = g.ONE/(g.ONE-x)
    terms = (inv.times((j+1)**2)+(x*inv.square()).times(2*(j+1))
             + x*(g.ONE+x)*inv.power(3))
    return (x.power(j)*terms).times(18)/(g.ONE-x.power(j))


def partition(weights, h):
    extra = tail(96, h)
    logz, _ = g.projected(weights, h, extra)
    raw = g.ZERO
    for q, m in weights:
        raw = raw-(g.ONE-q.power(h)).transcend('ln').times(3*m)
    all_color = g.Interval(raw.lo, raw.hi+extra.hi)
    assert logz.hi < all_color.lo
    return logz, all_color


def display(v):
    assert v.hi-v.lo < g.SCALE//10**11
    return ' '.join(v.output())


def prices(entries, h):
    w = []
    for key, mult in entries:
        a, b = bounds(key)
        en = g.Interval(a*g.SCALE//W, g.up(b*g.SCALE, W))
        w.append(((g.ZERO-(en*g.PI).times(h).over(4)).transcend('exp'), mult))
    return w


def main():
    levels = grouped_levels()
    with open('levels.txt', 'w', encoding='ascii') as out:
        for key, m in sorted(levels):
            print(key, m, file=out)
    print('levels', len(levels), 'states', sum(m for _, m in levels))
    weights = []
    for s, r in sorted(modes(96).items()):
        val = (g.ZERO-(g.PI*g.Interval.rational(s).sqrt()).over(4)).transcend('exp')
        weights.append((val, r))
    table = {h: partition(weights, h) for h in (1, 2, 4, 8, 16)}
    previous = {}
    for h in (1, 2, 4, 8):
        logz, all_color = table[h]
        z = logz.transcend('exp')
        entropy = logz.times(2)-table[2*h][0]
        if h == 2:
            assert entropy.lo*10**10 >= 14830860876*g.SCALE
            assert entropy.hi*10**10 <= 14830860877*g.SCALE
        print('logZ', h, display(logz))
        print('logAll', h, display(all_color))
        print('H', h, display(entropy))
        last = g.ZERO
        priced = prices(levels, h)
        for rank in RANKS:
            numerator = g.ZERO
            remain = rank
            for value, m in priced:
                used = min(remain, m)
                numerator = numerator+value.times(used)
                remain -= used
                if not remain:
                    break
            if remain:
                print('unfilled', h, rank)
                continue
            f = numerator/z
            assert 0 < f.lo <= f.hi <= g.SCALE
            assert f.lo > last.hi and f.lo > previous.get(rank, g.ZERO).hi
            label = 'PASS' if f.lo*100 >= 99*g.SCALE else (
                'FAIL' if f.hi*100 < 99*g.SCALE else 'OPEN')
            print('retained', h, rank, display(f), label)
            previous[rank] = last = f


if __name__ == '__main__':
    main()

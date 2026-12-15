"""Finite singlet rank intervals and comparisons to L5c/d."""
import hashlib
import json
import math
import struct
import sys
from fractions import Fraction
from pathlib import Path

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'quantile'))
from reduce import G, Q, TARGETS, a, ceiling, need, prefix_weight, exp_neg, invert_crt

H=8192
LENGTH=64*H
SIZES=(8,12,16,32,64,128)


def read_arrays(u, upward, report):
    h, c, count = H, 64, 6
    length = h*c
    modulus, primes, vectors = 1, [], []
    for ch in range(count):
        stem = 'L{}-{}-{:02d}.bin'.format(u,'up' if upward else 'down',ch)
        raw = (Path('newton')/stem).read_bytes()
        assert raw == (Path('angular')/stem).read_bytes()
        magic, a_u, a_h, n, sign, index, p, root = struct.unpack_from('<8I',raw)
        assert (magic,a_u,a_h,n,sign,index)==(0x35656d59,u,h,length,int(upward),ch)
        assert p>2**29 and p not in primes and p%2==1
        assert all(p%d for d in range(3,math.isqrt(p)+1,2))
        assert pow(root, 2**20,p)==1 and pow(root,2**19,p)==p-1
        primes.append(p)
        modulus *= p
        vectors.append(struct.unpack('<{}I'.format(length),raw[32:]))
    max_count = report['count_max']*G
    assert modulus*G > max_count
    factors = [modulus//p*pow(modulus//p,-1,p) for p in primes]
    counts = []
    for residues in zip(*vectors):
        number = sum(r*f for r,f in zip(residues,factors)) % modulus
        assert number*G <= max_count
        assert number == invert_crt(residues,primes)
        counts.append(number)
    assert sum(counts)*G <= max_count
    low=report['minimum']+int(upward)
    assert counts[0]==1 and not any(counts[1:2*low]) and counts[2*low]==6
    return counts


def price_table(upper):
    rate=exp_neg(a.PI.lo if upper else a.PI.hi,2*G*H)[int(upper)]
    prices=[Q]
    for i in range(1,LENGTH):
        x=prices[-1]*rate
        prices.append(ceiling(x,Q) if upper else x//Q)
    assert prices[-1]>0
    return prices


def table(report):
    L=report['L']
    assert report['H']==H
    assert hashlib.sha256(Path(f'modes-{L}.bin').read_bytes()).hexdigest()==report['sha256']
    zl,zh=report['true']
    assert report['up'][1] < zl < zh < report['down'][0]
    result={}
    head=[]
    tails=[]
    for up in (True,False):
        counts=read_arrays(L,up,report)
        # Up-rounded energies give lower weights. Use the upper numerical
        # endpoints on those weights when testing a necessary retained prefix.
        l,h=report['up' if up else 'down']
        w=price_table(up)
        v=price_table(not up)
        smaller,larger=(v,w) if up else (w,v)
        bottom=sum(n*p for n,p in zip(counts,smaller))
        top=sum(n*p for n,p in zip(counts,larger))
        assert bottom<=top and bottom*G<=h*Q
        assert all(x<=y for x,y in zip(smaller,larger))
        residual=(max(0,l*Q-top*G),h*Q-bottom*G)
        assert residual[0]<=residual[1]
        tails.append(ceiling(residual[1]*G,Q*zl))
        prev=0
        for f in TARGETS:
            req=(1000*l-(1000-f)*zh if up else 1000*h-(1000-f)*zl)
            allowance=(top if up else bottom)-ceiling(req*Q,1000*G)
            if allowance<0:
                result[f,up]=sum(counts)+1 if up else None
                continue
            r,j=need(counts,w,allowance)
            assert r>prev and j<LENGTH
            result[f,up]=prev=r
        mass=prefix_weight(counts,v,96)
        head.append(mass*G*G//(Q*zh) if up else ceiling(mass*G*G,Q*zl))
        del counts, w, v, smaller, larger
    assert 0<head[0]<=head[1]<G
    print('L',L,'rank96',*a.Interval(*head).output(),
          'tails_upper_up_down',*(a.Interval(v,v).output()[0] for v in tails),
          'tail_pass',max(tails)*10**5<G)
    for f in TARGETS:
        low,high=result[f,True],result[f,False]
        if high is None:
            print('L',L,'fraction',f,'rank',low,'unresolved')
            continue
        assert low<=high
        print('L',L,'fraction',f,'rank',low,high,'factor',
              f'{high/low:.8g}','accuracy',high*100<103*low)
    return (result[990,True],result[990,False]),head


def compare(x,y,scale=1):
    if None in x or None in y:
        return 'incomplete'
    if x[0]>scale*y[1]:
        return 'passed'
    if x[1]<=scale*y[0]:
        return 'failed'
    return 'overlap'


def main():
    records=[json.loads(s) for s in Path('bins.jsonl').read_text().splitlines()]
    by_size={row['L']:row for row in records}
    assert sorted(by_size)==list(SIZES) and len(records)==len(SIZES)
    sizes=tuple(map(int,sys.argv[1:])) or SIZES
    results={L:table(by_size[L]) for L in sizes}
    rows=(here.parent/'quantile'/'ranks.txt').read_text().split('u=1/4')[0]
    r=next(s.split() for s in rows.splitlines() if s.startswith('fraction 990 '))
    limiting_rank=tuple(map(int,r[3:5]))
    rows=(here.parent/'fock'/'intervals.txt').read_text().splitlines()
    h=next(s.split() for s in rows if s.startswith('retained 2 96 '))
    limiting_head=tuple(Fraction(s)*G for s in h[3:5])
    if 8 in results:
        print('test L8 tenfold',compare(results[8][0],limiting_rank,10))
    for L,(rank,head) in results.items():
        print('test L',L,'vs_limit',compare(rank,limiting_rank),
              'rank96_vs_limit',compare(limiting_head,head))
    for L,M in zip(SIZES,SIZES[1:]):
        if L in results and M in results:
            print('test L',L,M,'rank_order',compare(results[L][0],results[M][0]),
                  'rank96_order',compare(results[M][1],results[L][1]))


if __name__=='__main__':
    main()

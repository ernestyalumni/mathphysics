"""L5d rank intervals. Verify every modular output and include both energy tails."""
import ast
import math
import struct
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

here = Path(__file__).resolve().parent
fock = here.parent/'fock'
sys.path.insert(0, str(here.parents[1]/'YM-R83'))
import gaussian_gluing as a
sys.path.insert(0, str(here))
from rankcode import minimum_rank, invert_crt

Q = 10**240
G = a.SCALE
TARGETS = (900,950,990,999)


def ceiling(x, y):
    return -((-x)//y)


def setup(u):
    return (2048,64,7,20,6) if u == 2 else (256,384,1,5,18)


def load_fock(u):
    prefixes = {}
    for line in (fock/'intervals.txt').read_text().splitlines():
        t = line.split()
        if t[0] not in ('logZ','retained') or int(t[1])*u != 4:
            continue
        j = 2 if t[0] == 'logZ' else 3
        lo,hi = (Fraction(s)*G for s in t[j:j+2])
        assert lo.denominator == hi.denominator == 1
        if j == 2:
            z = a.Interval(int(lo),int(hi)).transcend('exp')
        else:
            prefixes[int(t[2])] = int(lo),int(hi)
    assert len(prefixes) == 8
    return z, prefixes


@lru_cache(None)
def all_color(u):
    h, c, num, den, limit = setup(u)
    # x = exp(-pi v (1-1/h)), with max triple coordinate j costing at least j.
    t = a.PI.times(num*(h-1)).over(den*h)
    x = (a.ZERO-t).transcend('exp')
    log_all = a.ZERO
    radius = 96
    counts = Counter()
    for i in range(radius+1):
        for j in range(i,radius+1):
            if j == 0:
                continue
            for k in range(j,radius+1):
                mult = 1 if i==k else (3 if i==j or j==k else 6)
                counts[i*i+j*j+k*k] += mult*(1+(i!=0))
    for r, m in counts.items():
        w = (a.ZERO-t*a.Interval.rational(r).sqrt()).transcend('exp')
        log_all = log_all-(a.ONE-w).transcend('ln').times(3*m)
    j = radius+1
    inv = a.ONE/(a.ONE-x)
    terms = (inv.times((j+1)**2)+(x*inv.square()).times(2*(j+1))
             + x*(a.ONE+x)*inv.power(3))
    rem = x.power(j)*terms.times(18)/(a.ONE-x.power(j))
    high = a.Interval(log_all.lo,log_all.hi+rem.hi)
    max_count = (high+a.PI.times(c*num).over(den)).transcend('exp').hi
    extra = (high-a.PI.times(c*(den-num*u)).over(den*u)).transcend('exp').hi
    return max_count, extra


def read_arrays(u, upward):
    h, c, _, _, count = setup(u)
    length = h*c
    modulus, primes, vectors = 1, [], []
    for ch in range(count):
        stem = 'u{}-{}-{:02d}.bin'.format(u,'up' if upward else 'down',ch)
        raw = (Path('newton')/stem).read_bytes()
        assert raw == (Path('angular')/stem).read_bytes()
        magic, a_u, a_h, n, sign, index, p, root = struct.unpack_from('<8I',raw)
        assert (magic,a_u,a_h,n,sign,index)==(0x35646d59,u,h,length,int(upward),ch)
        assert p>2**29 and p not in primes and p%2==1
        assert all(p%d for d in range(3,math.isqrt(p)+1,2))
        assert pow(root, 2**18,p)==1 and pow(root,2**17,p)==p-1
        primes.append(p)
        modulus *= p
        vectors.append(struct.unpack('<{}I'.format(length),raw[32:]))
    max_count, extra = all_color(u)
    assert modulus*G > max_count
    factors = [modulus//p*pow(modulus//p,-1,p) for p in primes]
    counts = []
    for residues in zip(*vectors):
        number = sum(r*f for r,f in zip(residues,factors)) % modulus
        assert number*G <= max_count
        assert number == invert_crt(residues,primes)
        counts.append(number)
    assert sum(counts)*G <= max_count
    return counts


def check_prefix(u, counts):
    h, c, _, _, _ = setup(u)
    j = next(i for i in range(1,len(counts)) if counts[i])
    assert counts[0]==1 and counts[j]==6 and j in (2*math.isqrt(2*h*h),2*math.isqrt(2*h*h)+2)
    # All levels entering the bins through energy 7 have less than 8 quanta.
    # Derive lower and upper cumulative bounds from L5c's exact radicals.
    lowers, uppers = Counter(), Counter()
    for row in (fock/'levels.txt').read_text().splitlines():
        key, m = row.rsplit(' ',1)
        terms = ast.literal_eval(key)
        w = 10**35
        lo = sum(c*math.isqrt(d*w*w) for d,c in terms)
        hi = sum(c*(math.isqrt(d*w*w)+int(d!=1)) for d,c in terms)
        lowers[max(0,ceiling(hi*h,w)+8)] += int(m)
        uppers[max(0,(lo*h)//w-8)] += int(m)
    lower = value = upper = 0
    for k in range(7*h+1):
        lower += lowers[k]
        upper += uppers[k]
        value += counts[k]
        assert lower <= value <= upper
    # The lowest single quantum would have positive weight before subtraction.
    unprojected_zero = Counter()
    for k in ((1,1,0),(1,0,1),(0,1,1)):
        unprojected_zero[j//2] += sum(v>0 for v in k)-1
    assert counts[j//2] == 0 and unprojected_zero[j//2] == 3


def exp_neg(numerator,denominator):
    # 0 < x <= 1. Alternating series for exp(-x), with an explicit next-term allowance.
    assert 0 < numerator <= denominator
    lo = hi = v = w = Q
    for i in range(1,500):
        v = v*numerator//(denominator*i)
        w = ceiling(w*numerator,denominator*i)
        if i%2:
            lo,hi = lo-w,hi-v
        else:
            lo,hi = lo+v,hi+w
        if w<=2:
            return lo-w,hi+w
    raise AssertionError('exponential convergence')


def weights(u, up, size):
    h=setup(u)[0]
    if up:
        r=exp_neg(a.PI.hi,G*u*h)[0]
    else:
        r=exp_neg(a.PI.lo,G*u*h)[1]
    assert 0<r<Q
    terms = [Q]
    for _ in range(size-1):
        n = terms[-1]*r
        terms.append(n//Q if up else ceiling(n,Q))
    assert terms[-1] > 0
    return terms


def need(counts,w,allowance):
    # Scan forward against the required kept sum and check adjacent ranks.
    total = sum(c*v for c,v in zip(counts,w))
    need = total-allowance
    assert need > 0
    rank = 0
    for k,(cnt,val) in enumerate(zip(counts,w)):
        if cnt*val >= need:
            used=ceiling(need,val)
            assert 1<=used<=cnt and (used-1)*val<need<=used*val
            answer=rank+used
            assert answer==minimum_rank(counts,w,allowance)
            return answer,k
        rank+=cnt
        need-=cnt*val
    raise AssertionError('insufficient tail allowance')


def prefix_weight(counts,w,r):
    s = 0
    for c,v in zip(counts,w):
        t=min(c,r)
        s+=t*v
        r-=t
        if r==0:
            return s
    raise AssertionError('missing prefix')


def table(u):
    h,cut,_,_,ch=setup(u)
    z,anchors=load_fock(u)
    max_count,extra=all_color(u)
    assert 10**4*extra < z.lo
    print('u=1/'+str(u),'H',h,'C',cut,'primes',ch,
          'max_count_bits',ceiling(max_count,G).bit_length(),
          'tail_relative_display',f'{extra/z.lo:.8g}')
    results = {}
    for up in (True,False):
        counts=read_arrays(u,up)
        check_prefix(u,counts)
        prices=weights(u,up,len(counts))
        whole=sum(n*v for n,v in zip(counts,prices))
        if up:
            assert whole*G <= z.lo*Q
        else:
            assert whole*G+extra*Q >= z.hi*Q
        for r,(a_lo,a_hi) in anchors.items():
            val=prefix_weight(counts,prices,r)
            if up:
                assert val*G*G <= (a_lo+4)*Q*z.hi
            else:
                assert val*G*G >= (a_hi-4)*Q*z.lo
        previous=0
        for f in TARGETS:
            allowance=(1000-f)*(z.hi if up else z.lo)-(0 if up else 1000*extra)
            assert allowance>0
            rank,j=need(counts,prices,allowance*Q//(1000*G))
            assert rank>=previous
            previous=rank
            results[f,up]=rank,j
    return results


def main():
    for u in (2,4):
        results=table(u)
        for f in TARGETS:
            low,lo_energy=results[f,True]
            high,hi_energy=results[f,False]
            assert low<=high
            goal = 10*high<11*low if u==2 else high<2*low
            print('fraction',f,'rank',low,high,'factor',f'{high/low:.8g}',
                  'boundary_bins',lo_energy,hi_energy,'accuracy',goal)
        for f,t in ([(900,4096),(990,10**6)] if u==2 else [(990,10**30)]):
            print('prediction',f,t,'passed' if results[f,True][0]>t else
                  ('failed' if results[f,False][0]<=t else 'inconclusive'))


if __name__=='__main__':
    main()

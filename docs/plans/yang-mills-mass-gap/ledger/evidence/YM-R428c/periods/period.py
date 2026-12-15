"""Check first periods at fixed whole-slice rank using paired L5e counts."""
import json
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'sides'))
from ranks import G,Q,H,LENGTH,SIZES,read_arrays,a,exp_neg,ceiling
from rankcode import minimum_rank
from reduce import prefix_weight

RANKS=(1,32,64,96,4096)
bound=a.Interval.rational(1,45).transcend('exp')


def read_tails():
    tails={}
    for line in (here.parent/'sides'/'ranks.txt').read_text().splitlines():
        fields=line.split()
        if fields[2:3]==['rank96']:
            rel=Fraction(fields[7])*G
            assert fields[5]=='tails_upper_up_down' and rel.denominator==1
            tails[int(fields[1])]=rel.numerator
    return tails


def price(L,p,upper):
    r=exp_neg((a.PI.lo if upper else a.PI.hi)*p,G*H*L)[int(upper)]
    ans=[Q]
    for _ in range(LENGTH-1):
        x=ans[-1]*r
        ans.append(ceiling(x,Q) if upper else x//Q)
    if 2*p<=3*L:
        assert ans[-1]>0
    return ans


def crossing(L,check):
    left,right=L//2,3*L//2
    if check(left):
        return left
    if not check(right):
        return right+1
    while right>left+1:
        mid=(left+right)//2
        if check(mid):
            right=mid
        else:
            left=mid
    assert check(right) and not check(right-1)
    return right


def study(L,report,relative):
    counts=[read_arrays(L,True,report),read_arrays(L,False,report)]
    # L5e relative is an upward rounding of the tail divided by true Z_lo.
    abs_tail=ceiling(relative*report['true'][1]*Q,G*G)
    @lru_cache(None)
    def thermal(p):
        assert L//2<=p<=3*L
        exponent=a.PI.times(64*(2*p-L)).over(2*L)
        tail=ceiling(abs_tail*(a.ZERO-exponent).transcend('exp').hi,G)
        data=[]
        for upper in (False,True):
            c=counts[int(upper)]
            w=price(L,p,upper)
            z=sum(v*n for v,n in zip(w,c))
            assert z>=Q
            kept={R:prefix_weight(c,w,R) for R in RANKS}
            data.append((z,kept))
            del w
        (zlo,low),(zhi,high)=data
        zhi+=tail
        assert zlo<=zhi
        if 2*p==L:
            assert zlo*G<=report['true'][1]*Q and zhi*G>=report['true'][0]*Q
        values={}
        for R in RANKS:
            assert low[R]<=high[R] and 0<=zlo-low[R]<=zhi-high[R]
            # On the two ordered grids bound prefix and complement separately.
            possible=high[R]>=99*(zlo-low[R])
            enough=low[R]>=99*(zhi-high[R])
            assert not enough or possible
            values[R]=possible,enough
        return zlo,zhi,low,high,tail,values

    def test(p,R,strict):
        zlo,zhi,_,_,_,values=thermal(p)
        if R:
            return values[R][strict]
        dlo,dhi=thermal(2*p)[:2]
        possible=zlo*zlo*G<=bound.hi*Q*dhi
        enough=zhi*zhi*G<=bound.lo*Q*dlo
        assert not enough or possible
        return (possible,enough)[strict]

    independent=set()
    results={}
    for R in (*RANKS,0):
        out=[]
        for strict in (False,True):
            k=crossing(L,lambda p:test(p,R,strict))
            for p in (k-1,k):
                if L<=2*p<=3*L:
                    assert test(p,R,strict)==(p==k)
                    if R:
                        independent.add((p,strict,R))
            out.append(k)
        assert out[0]<=out[1]
        results[R]=out
        print('L',L,'rank' if R else 'H',R,'first',*out,'range',L//2,3*L//2,flush=True)
    for i,j in zip(RANKS,RANKS[1:]):
        assert results[i][1]>=results[j][1]
    # At both neighbors of every reported threshold perform a separate
    # reverse discarded-weight scan using the Qwen routine, including ties.
    for p,strict in sorted({(p,s) for p,s,_ in independent}):
        lo,hi,low,high,tail,values=thermal(p)
        w=price(L,p,strict)
        c=counts[int(strict)]
        for R in RANKS:
            if (p,strict,R) not in independent:
                continue
            allowed=low[R]//99-tail if strict else high[R]//99
            decision=allowed>=0 and minimum_rank(c,w,allowed)<=R
            assert decision==values[R][strict]
        del w
    print('L',L,'checked',len(independent),'reverse decisions',
          'periods',thermal.cache_info().currsize,flush=True)
    return results


def main():
    reports={r['L']:r for r in map(json.loads,Path('bins.jsonl').read_text().splitlines())}
    tails=read_tails()
    assert sorted(tails)==sorted(reports)==list(SIZES)
    wins=unknown=0
    for L in SIZES:
        results=study(L,reports[L],tails[L])
        r,h=results[96],results[0]
        status=('passed' if L//2<r[0]<=r[1]<=L else
                'failed' if r[0]>L or r[1]<=L//2 else 'overlap')
        wins+=h[0]>r[1]
        unknown+=h[0]<=r[1] and h[1]>r[0]
        print('test L',L,'rank96',status,'H_after',h[0]>r[1],flush=True)
    print('test H_after_count',wins,'unknown',unknown,
          'passed' if wins>=4 else 'failed' if wins+unknown<4 else 'overlap')


if __name__=='__main__':
    main()
